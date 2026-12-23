#include "base/nibr.h"      // For disp, SGNTR
#if defined(__clang__)
    #pragma clang diagnostic push
    #pragma clang diagnostic ignored "-Wnullability-extension"
#endif
#include "zip.h"
#if defined(__clang__)
    #pragma clang diagnostic pop
#endif
#include "tractogramWriter_trx.h"

namespace NIBR {

TRXWriter::TRXWriter(std::string _filename) : filename_(std::move(_filename)) {}

TRXWriter::~TRXWriter()
{
    if (is_open_) {
        disp(MSG_WARN, "TRXWriter for %s destroyed without explicit close.", filename_.c_str());
    }
}

void TRXWriter::setTRXReference(const Image<bool>& ref)
{
    ref_affine_ = Eigen::Matrix4f::Identity();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 4; ++j)
            ref_affine_(i, j) = ref.ijk2xyz[i][j];
    ref_dims_ = { static_cast<uint16_t>(ref.imgDims[0]),
                  static_cast<uint16_t>(ref.imgDims[1]),
                  static_cast<uint16_t>(ref.imgDims[2]) };
    has_reference_ = true;
}

void TRXWriter::setTRXFields(const std::vector<TractogramField>& fields)
{
    fields_ = fields;
}

bool TRXWriter::open()
{
    stream_ = trx::TrxStream(dtype_);
    if (has_reference_) {
        stream_.set_voxel_to_rasmm(ref_affine_);
        stream_.set_dimensions(ref_dims_);
    }
    stream_.set_metadata_mode(trx::TrxStream::MetadataMode::OnDisk);
    is_open_ = true;
    return true;
}

bool TRXWriter::writeBatch(const StreamlineBatch& batch)
{
    if (!is_open_) {
        disp(MSG_ERROR, "TRXWriter: File not open for writing.");
        return false;
    }

    for (const auto& streamline : batch) {
        const size_t inputIndex = inputStreamlineCount_++;
        if (streamline.empty()) continue;
        writtenIndices_.push_back(inputIndex);
        stream_.push_streamline(streamline);
        lengths_.push_back(streamline.size());
    }

    return true;
}

// trx-cpp can't write files without streamlines, so the archive is prepared here.
// It has a header, a positions file without any data, and an offsets file with a single zero.
bool TRXWriter::writeEmptyFile()
{
    auto header = trx::_json_set(stream_.header, "NB_VERTICES",    0);
    header      = trx::_json_set(header,         "NB_STREAMLINES", 0);

    const std::string headerText    = header.dump();
    const std::string positionsName = "positions.3." + dtype_;
    const uint64_t    offset        = 0;

    int    err     = 0;
    zip_t* archive = zip_open(filename_.c_str(), ZIP_CREATE | ZIP_TRUNCATE, &err);
    if (archive == nullptr) {
        disp(MSG_ERROR, "TRXWriter: Failed to open %s for writing.", filename_.c_str());
        return false;
    }

    auto addFile = [&](const std::string& name, const void* data, size_t size)->bool {
        zip_source_t* source = zip_source_buffer(archive, data, size, 0);
        if (source == nullptr) return false;
        const zip_int64_t index = zip_file_add(archive, name.c_str(), source, ZIP_FL_ENC_UTF_8);
        if (index < 0) {
            zip_source_free(source);
            return false;
        }
        return zip_set_file_compression(archive, index, ZIP_CM_STORE, 0) == 0;
    };

    const bool added = addFile("header.json",    headerText.data(), headerText.size()) &&
                       addFile(positionsName,    headerText.data(), 0) &&
                       addFile("offsets.uint64", &offset,           sizeof(offset));

    // The files are written to the disk by zip_close
    if (!added || (zip_close(archive) != 0)) {
        disp(MSG_ERROR, "TRXWriter: Failed to write %s. %s", filename_.c_str(), zip_strerror(archive));
        zip_discard(archive);
        return false;
    }

    return true;
}

// Groups have the indices of the input streamlines. These are changed if there are empty streamlines, since they are not written.
bool TRXWriter::writeGroups()
{
    const bool allWritten = (writtenIndices_.size() == inputStreamlineCount_);
    const auto groups     = allWritten ? groups_ : subsetGroups(groups_, writtenIndices_);

    if (groups.empty()) return true;

    try {
        trx::append_groups_to_zip(filename_, groups);
    } catch (const std::exception& e) {
        disp(MSG_ERROR, "TRXWriter: Failed to write groups to %s: %s", filename_.c_str(), e.what());
        return false;
    }

    return true;
}

bool TRXWriter::close(long& finalStreamlineCount, long& finalPointCount)
{
    if (!is_open_) {
        finalStreamlineCount = 0;
        finalPointCount      = 0;
        return true;
    }

    is_open_ = false;

    finalStreamlineCount = static_cast<long>(stream_.num_streamlines());
    finalPointCount      = static_cast<long>(stream_.num_vertices());

    if (finalStreamlineCount == 0) {
        disp(MSG_WARN, "TRXWriter: No streamlines to write for %s.", filename_.c_str());
        return writeEmptyFile() && writeGroups();
    }

    // trx-cpp can only write fields with floating point numbers, so integers are converted
    auto isWritable = [&](const TractogramField& field)->bool {
        if (field.data == nullptr) return false;
        if ((field.datatype == FLOAT32_DT) || (field.datatype == INT32_DT)) return true;
        disp(MSG_WARN, "TRXWriter: Field '%s' is not written, since its data type is not supported.", field.name.c_str());
        return false;
    };

    // Push DPS (STREAMLINE_OWNER) fields
    for (const auto& field : fields_) {
        if (field.owner != STREAMLINE_OWNER) continue;
        if (!isWritable(field))              continue;

        std::vector<float> flat;
        flat.reserve(static_cast<size_t>(finalStreamlineCount) * field.dimension);

        auto flatten = [&](auto** data) {
            for (size_t s : writtenIndices_)
                for (int d = 0; d < field.dimension; ++d)
                    flat.push_back(static_cast<float>(data[s][d]));
        };

        if (field.datatype == INT32_DT) flatten(reinterpret_cast<int**>(field.data));
        else                            flatten(reinterpret_cast<float**>(field.data));

        const std::string dps_name = (field.dimension > 1)
            ? field.name + "." + std::to_string(field.dimension)
            : field.name;

        try {
            stream_.push_dps_from_vector(dps_name, "float32", flat);
        } catch (const std::exception& e) {
            disp(MSG_ERROR, "TRXWriter: Failed to push DPS field '%s': %s",
                 field.name.c_str(), e.what());
        }
    }

    // Push POINT_OWNER fields as DPV before finalizing
    for (const auto& field : fields_) {
        if (field.owner != POINT_OWNER)    continue;
        if (!isWritable(field))            continue;

        // Flatten to row-major interleaved: [p0_d0, p0_d1, ..., p1_d0, ...]
        std::vector<float> flat;
        flat.reserve(static_cast<size_t>(finalPointCount) * field.dimension);

        auto flatten = [&](auto*** data) {
            for (size_t n = 0; n < lengths_.size(); ++n) {
                const size_t s = writtenIndices_[n];
                if (data[s] == nullptr) {
                    // Streamline color was not computed (e.g. allocation failure) — fill with zeros
                    for (size_t p = 0; p < lengths_[n]; ++p)
                        for (int d = 0; d < field.dimension; ++d)
                            flat.push_back(0.0f);
                    continue;
                }
                for (size_t p = 0; p < lengths_[n]; ++p) {
                    for (int d = 0; d < field.dimension; ++d) {
                        flat.push_back(static_cast<float>(data[s][p][d]));
                    }
                }
            }
        };

        if (field.datatype == INT32_DT) flatten(reinterpret_cast<int***>(field.data));
        else                            flatten(reinterpret_cast<float***>(field.data));

        // Embed n_cols in the name for multi-column DPV (e.g. "RGB.3")
        // so the zip entry becomes dpv/RGB.3.float32, which TRX readers parse correctly.
        const std::string dpv_name = (field.dimension > 1)
            ? field.name + "." + std::to_string(field.dimension)
            : field.name;

        try {
            stream_.push_dpv_from_vector(dpv_name, "float32", flat);
        } catch (const std::exception& e) {
            disp(MSG_ERROR, "TRXWriter: Failed to push DPV field '%s': %s",
                 field.name.c_str(), e.what());
        }
    }

    try {
        const trx::TrxScalarType out_dtype = (dtype_ == "float16")
            ? trx::TrxScalarType::Float16
            : trx::TrxScalarType::Float32;
        stream_.finalize(filename_, out_dtype, ZIP_CM_STORE);
    } catch (const std::exception& e) {
        disp(MSG_ERROR, "TRXWriter: Failed to write %s. %s", filename_.c_str(), e.what());
        return false;
    }

    // Append groups after finalize (append_groups_to_zip opens the zip without truncating)
    if (!writeGroups()) return false;

    disp(MSG_DEBUG, "TRXWriter: Successfully closed %s. Streamlines: %ld, Points: %ld",
         filename_.c_str(), finalStreamlineCount, finalPointCount);

    return true;
}

}
