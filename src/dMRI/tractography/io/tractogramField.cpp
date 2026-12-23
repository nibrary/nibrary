#include "tractogramField.h"
#include <type_traits>
#include <cctype>      // For toupper
#include <unordered_map>

using namespace NIBR;

// ---------------------------------------------------------------------------
// Internal helpers for TRX field deep-copy and subsetting
// ---------------------------------------------------------------------------

// Deep-copy a vector of TractogramFields (as produced by loadTrxFields).
// Caller owns the returned allocations and must clearField() each one.
static std::vector<NIBR::TractogramField> deepCopyTrxFields(
    const std::vector<NIBR::TractogramField>& src,
    NIBR::TractogramReader& reader)
{
    const auto& cumLen = reader.getNumberOfPoints();
    std::vector<NIBR::TractogramField> result;
    result.reserve(src.size());

    for (const auto& f : src) {
        NIBR::TractogramField dst;
        dst.owner     = f.owner;
        dst.name      = f.name;
        dst.datatype  = f.datatype;
        dst.dimension = f.dimension;
        dst.data      = nullptr;

        if (f.data == nullptr || f.datatype != NIBR::FLOAT32_DT) {
            result.push_back(dst);
            continue;
        }

        if (f.owner == NIBR::STREAMLINE_OWNER) {
            float** s = reinterpret_cast<float**>(f.data);
            float** d = new float*[reader.numberOfStreamlines];
            for (size_t i = 0; i < reader.numberOfStreamlines; ++i) {
                d[i] = new float[f.dimension];
                for (int k = 0; k < f.dimension; ++k) d[i][k] = s[i][k];
            }
            dst.data = reinterpret_cast<void*>(d);
        } else if (f.owner == NIBR::POINT_OWNER) {
            float*** s = reinterpret_cast<float***>(f.data);
            float*** d = new float**[reader.numberOfStreamlines];
            for (size_t i = 0; i < reader.numberOfStreamlines; ++i) {
                size_t np = cumLen[i+1] - cumLen[i];
                d[i] = new float*[np];
                for (size_t p = 0; p < np; ++p) {
                    d[i][p] = new float[f.dimension];
                    for (int k = 0; k < f.dimension; ++k) d[i][p][k] = s[i][p][k];
                }
            }
            dst.data = reinterpret_cast<void*>(d);
        }
        result.push_back(dst);
    }
    return result;
}

FILE* initFieldReader(TractogramReader& tractogram) {

    CNumericLocaleGuard lockScopeForNumericReading;

    if (tractogram.fileFormat != VTK_BINARY_3) {
        disp(MSG_ERROR,"Can only read binary vtk v3 fields.");
        return nullptr;
    }

    auto input = fopen(tractogram.fileName.c_str(), "rb");

    if (input == nullptr) {
        disp(MSG_ERROR, "Failed to open file %s.", tractogram.fileName.c_str());
        return nullptr;
    }

    // Go to beginning of file
    std::fseek(input, 0, SEEK_SET);

    const size_t strLength = 256;
	char dummy[strLength];

    int majorVersion = 0, minorVersion = 0;
    std::fscanf(input, "# vtk DataFile Version %d.%d\n", &majorVersion, &minorVersion);
    disp(MSG_DEBUG,"Vtk version is: %d.%d", majorVersion,minorVersion);

    fgets(dummy, strLength, input);                        // file description
    std::fscanf(input, "%s ", dummy);                      // ascii or binary
    fgets(dummy, strLength, input);                        // always DATASET POLYDATA, we skip to check this for now
    
    std::size_t numberOfPoints;
    std::fscanf(input, "%*s %zu %*s ", &numberOfPoints);   // number of points and datatype, we assume datatype is float and skip checking this
    disp(MSG_DEBUG,"numberOfPoints: %d", numberOfPoints);

    std::fseek(input, sizeof(float) * numberOfPoints * 3, SEEK_CUR);
    int tmp = std::fgetc(input); if (tmp != '\n') std::ungetc(tmp, input); // Make sure to go end of the line

    std::fgets(dummy,strLength,input); // Skip the line about line number
    std::fseek(input, sizeof(int)*(tractogram.numberOfStreamlines+numberOfPoints),SEEK_CUR);
    tmp = std::fgetc(input);     if (tmp != '\n') std::ungetc(tmp,input);

    tractogram.getNumberOfPoints(); // Computes streamline sizes needed for later access

    return input;
}

std::string toUpperCase(const std::string& input) {
    std::string result = input;
    for (char &c : result) {
        c = std::toupper(static_cast<unsigned char>(c));
    }
    return result;
}

std::vector<NIBR::TractogramField> NIBR::findTractogramFields(TractogramReader& tractogram)
{
    std::vector<NIBR::TractogramField> fieldList;

    if (tractogram.fileFormat == TRX) {
        for (const auto& f : tractogram.getTrxFields()) {
            TractogramField stub;
            stub.owner     = f.owner;
            stub.name      = f.name;
            stub.datatype  = f.datatype;
            stub.dimension = f.dimension;
            stub.data      = nullptr;
            fieldList.push_back(stub);
        }
        return fieldList;
    }

    if (tractogram.fileFormat != VTK_BINARY_3) {
        disp(MSG_ERROR,"Can only read trx or binary vtk v3 fields.");
        return fieldList;
    }

    auto input  = initFieldReader(tractogram);

    const auto& cumLen = tractogram.getNumberOfPoints();

    auto numberOfPoints = cumLen.back();

    const size_t strLength = 256;
	char  dummy[strLength];
    char* name = new char[128];
    char* type = new char[128];
    int   dimension;
    bool  cellDataFound  = false;
    bool  pointDataFound = false;
    int   tmpi;
    
    while(feof(input) == 0) {
        
        std::fgets(dummy,strLength,input);
        
        if (std::string(dummy).find("CELL_DATA")!=std::string::npos) {
            disp(MSG_DEBUG,"Cell data found");
            cellDataFound   = true;
            pointDataFound  = false;
            continue;
        }
    
        if (std::string(dummy).find("POINT_DATA")!=std::string::npos)  {
            disp(MSG_DEBUG,"Point data found");
            cellDataFound  = false;
            pointDataFound = true;
            continue;
        }

        if (std::string(dummy).find("SCALARS")!=std::string::npos) {
            std::sscanf(dummy,"SCALARS %s %s %d\n", name, type, &dimension);
            std::fgets(dummy,strLength,input);

            disp(MSG_DEBUG,"Found field %s", name);

            if (cellDataFound==true) {
                TractogramField f = {STREAMLINE_OWNER,std::string(name),NIBR::getTypeId(toUpperCase(std::string(type))),dimension,NULL};
                fieldList.push_back(f);
                if (std::string(type)=="float") std::fseek(input,sizeof(float)*tractogram.numberOfStreamlines*dimension,SEEK_CUR);
                if (std::string(type)=="int")   std::fseek(input,sizeof(int)*tractogram.numberOfStreamlines*dimension,SEEK_CUR);
            }
            if (pointDataFound==true) {
                TractogramField f = {POINT_OWNER,std::string(name),NIBR::getTypeId(toUpperCase(std::string(type))),dimension,NULL};
                fieldList.push_back(f);
                if (std::string(type)=="float") std::fseek(input,sizeof(float)*numberOfPoints*dimension,SEEK_CUR);
                if (std::string(type)=="int")   std::fseek(input,sizeof(int)*numberOfPoints*dimension,SEEK_CUR);
            }
            tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input); // Make sure to go end of the line
        }

    }

    delete[] name;
    delete[] type;

    disp(MSG_DEBUG,"Found %d fields", fieldList.size());

    fclose(input);
    
    return fieldList;

}

std::vector<NIBR::TractogramField> NIBR::readTractogramFields(TractogramReader& tractogram)
{

    std::vector<NIBR::TractogramField> fieldList;

    if (tractogram.fileFormat == TRX) {
        return deepCopyTrxFields(tractogram.getTrxFields(), tractogram);
    }

    if (tractogram.fileFormat != VTK_BINARY_3) {
        disp(MSG_ERROR,"Can only read trx or binary vtk v3 fields.");
        return fieldList;
    }

    auto input          = initFieldReader(tractogram);
    const auto& cumLen  = tractogram.getNumberOfPoints();

    const size_t strLength = 256;
	char  dummy[strLength];
    char* name = new char[128];
    char* type = new char[128];
    int   dimension;
    bool  cellDataFound  = false;
    bool  pointDataFound = false;
    float tmpf;
    int   tmpi;
    
    while(feof(input) == 0) {    
        
        std::fgets(dummy,strLength,input);
        
        if (std::string(dummy).find("CELL_DATA")!=std::string::npos) {
            disp(MSG_DEBUG,"Found CELL_DATA");
            cellDataFound   = true;
            pointDataFound  = false;
            continue;
        }
    
        if (std::string(dummy).find("POINT_DATA")!=std::string::npos)  {
            disp(MSG_DEBUG,"Found POINT_DATA");
            cellDataFound  = false;
            pointDataFound = true;
            continue;
        }

        if (std::string(dummy).find("SCALARS")!=std::string::npos) {

            std::sscanf(dummy,"SCALARS %s %s %d\n", name, type, &dimension);
            std::fgets(dummy,strLength,input);
            
            disp(MSG_DEBUG,"Reading %s", name);
            
            if (cellDataFound==true) {

                TractogramField field;
                field.name = name;

                float** fdata = NULL;
                int**   idata = NULL;
                
                if (std::string(type)=="float") fdata = new float*[tractogram.numberOfStreamlines];
                if (std::string(type)=="int")   idata = new int*[tractogram.numberOfStreamlines];
                
                for (size_t n=0; n<tractogram.numberOfStreamlines; n++) {
                    
                    if (std::string(type)=="float") fdata[n] = new float[dimension];
                    if (std::string(type)=="int")   idata[n] = new int[dimension];
                    
                    for (int d=0; d<dimension; d++) {
                        if (std::string(type)=="float") {
                            std::fread(&tmpf,sizeof(float),1,input); 
                            swapByteOrder(tmpf);
                            fdata[n][d] = tmpf;
                        }
                        if (std::string(type)=="int") {
                            std::fread(&tmpi,sizeof(int),1,input); 
                            swapByteOrder(tmpi);
                            idata[n][d] = tmpi;
                        }
                    }
                }
                
                field.owner     = STREAMLINE_OWNER;
                field.dimension = dimension;
                if (std::string(type)=="float") {
                    field.datatype = FLOAT32_DT;
                    field.data     = reinterpret_cast<void*>(fdata);
                }
                if (std::string(type)=="int") {
                    field.datatype = INT32_DT;
                    field.data     = reinterpret_cast<void*>(idata);
                }

                fieldList.push_back(field);
                

            }

            if (pointDataFound==true) {

                TractogramField field;
                field.name = name;

                float*** fdata = NULL;
                int***   idata = NULL;
                
                if (std::string(type)=="float") fdata = new float**[tractogram.numberOfStreamlines];
                if (std::string(type)=="int")   idata = new   int**[tractogram.numberOfStreamlines];
                
                for (size_t s=0; s<tractogram.numberOfStreamlines; s++) {

                    auto len = cumLen[s+1]-cumLen[s];

                    if (std::string(type)=="float") fdata[s] = new float*[len];
                    if (std::string(type)=="int")   idata[s] = new   int*[len];

                    for (uint32_t l=0; l<len; l++) {
                    
                        if (std::string(type)=="float") fdata[s][l] = new float[dimension];
                        if (std::string(type)=="int")   idata[s][l] = new   int[dimension];
                        
                        for (int d=0; d<dimension; d++) {
                            if (std::string(type)=="float") {
                                std::fread(&tmpf,sizeof(float),1,input); 
                                swapByteOrder(tmpf);
                                fdata[s][l][d] = tmpf;
                            }
                            if (std::string(type)=="int") {
                                std::fread(&tmpi,sizeof(int),1,input); 
                                swapByteOrder(tmpi);
                                idata[s][l][d] = tmpi;
                            }
                        }

                    }

                }
                
                field.owner     = POINT_OWNER;
                field.dimension = dimension;
                if (std::string(type)=="float") {
                    field.datatype = FLOAT32_DT;
                    field.data     = reinterpret_cast<void*>(fdata);
                }
                if (std::string(type)=="int") {
                    field.datatype = INT32_DT;
                    field.data     = reinterpret_cast<void*>(idata);
                }

                fieldList.push_back(field);
                
            }
            tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input); // Make sure to go end of the line
            
        }
        
    }

    delete[] name;
    delete[] type;

    fclose(input);

    return fieldList;

}

std::vector<NIBR::TractogramField> NIBR::readTractogramFields(TractogramReader& tractogram, const std::vector<size_t>& indices)
{
    std::vector<NIBR::TractogramField> fieldList;

    // TRX: subset in-memory fields
    if (tractogram.fileFormat == TRX) {
        const auto& trx = tractogram.getTrxFields();
        const auto& cumLen = tractogram.getNumberOfPoints();

        for (const auto& f : trx) {
            TractogramField field;
            field.name = f.name;
            field.owner = f.owner;
            field.datatype = f.datatype;
            field.dimension = f.dimension;
            field.data = nullptr;

            if (f.data == nullptr) {
                fieldList.push_back(field);
                continue;
            }

            if (f.datatype == FLOAT32_DT) {
                if (f.owner == STREAMLINE_OWNER) {
                    float** src = reinterpret_cast<float**>(f.data);
                    float** dst = new float*[indices.size()];
                    for (size_t j = 0; j < indices.size(); ++j) {
                        size_t sidx = indices[j];
                        dst[j] = new float[f.dimension];
                        for (int d = 0; d < f.dimension; ++d) dst[j][d] = src[sidx][d];
                    }
                    field.data = reinterpret_cast<void*>(dst);
                } else if (f.owner == POINT_OWNER) {
                    float*** src = reinterpret_cast<float***>(f.data);
                    float*** dst = new float**[indices.size()];
                    for (size_t j = 0; j < indices.size(); ++j) {
                        size_t sidx = indices[j];
                        size_t len = static_cast<size_t>(cumLen[sidx+1] - cumLen[sidx]);
                        dst[j] = new float*[len];
                        for (size_t p = 0; p < len; ++p) {
                            dst[j][p] = new float[f.dimension];
                            for (int d = 0; d < f.dimension; ++d) dst[j][p][d] = src[sidx][p][d];
                        }
                    }
                    field.data = reinterpret_cast<void*>(dst);
                }
            } else if (f.datatype == INT32_DT) {
                if (f.owner == STREAMLINE_OWNER) {
                    int** src = reinterpret_cast<int**>(f.data);
                    int** dst = new int*[indices.size()];
                    for (size_t j = 0; j < indices.size(); ++j) {
                        size_t sidx = indices[j];
                        dst[j] = new int[f.dimension];
                        for (int d = 0; d < f.dimension; ++d) dst[j][d] = src[sidx][d];
                    }
                    field.data = reinterpret_cast<void*>(dst);
                } else if (f.owner == POINT_OWNER) {
                    int*** src = reinterpret_cast<int***>(f.data);
                    int*** dst = new int**[indices.size()];
                    for (size_t j = 0; j < indices.size(); ++j) {
                        size_t sidx = indices[j];
                        size_t len = static_cast<size_t>(cumLen[sidx+1] - cumLen[sidx]);
                        dst[j] = new int*[len];
                        for (size_t p = 0; p < len; ++p) {
                            dst[j][p] = new int[f.dimension];
                            for (int d = 0; d < f.dimension; ++d) dst[j][p][d] = src[sidx][p][d];
                        }
                    }
                    field.data = reinterpret_cast<void*>(dst);
                }
            }

            fieldList.push_back(field);
        }

        return fieldList;
    }

    if (tractogram.fileFormat != VTK_BINARY_3) {
        disp(MSG_ERROR,"Can only read trx or binary vtk v3 fields.");
        return fieldList;
    }

    auto input = initFieldReader(tractogram);
    const auto& cumLen = tractogram.getNumberOfPoints();
    auto numberOfPoints = cumLen.back();

    const size_t strLength = 256;
    char  dummy[strLength];
    char* cname = new char[128];
    char* type = new char[128];
    int   dimension;
    bool  cellDataFound  = false;
    bool  pointDataFound = false;
    float tmpf;
    int   tmpi;

    while(feof(input) == 0) {
        std::fgets(dummy,strLength,input);

        if (std::string(dummy).find("CELL_DATA")!=std::string::npos) {
            cellDataFound   = true;
            pointDataFound  = false;
            continue;
        }

        if (std::string(dummy).find("POINT_DATA")!=std::string::npos)  {
            cellDataFound  = false;
            pointDataFound = true;
            continue;
        }

        if (std::string(dummy).find("SCALARS")!=std::string::npos) {

            std::sscanf(dummy,"SCALARS %s %s %d\n", cname, type, &dimension);
            std::fgets(dummy,strLength,input); // skip LOOKUP_TABLE

            disp(MSG_DEBUG,"Reading %s (subset)", cname);

            // start of raw data for this field
            long dataStart = std::ftell(input);

            TractogramField field;
            field.name = cname;
            field.dimension = dimension;

            if (cellDataFound==true) {

                field.owner = STREAMLINE_OWNER;

                if (std::string(type)=="float") {
                    field.datatype = FLOAT32_DT;
                    float** fdata = new float*[indices.size()];
                    for (size_t j=0;j<indices.size();++j) {
                        fdata[j] = new float[dimension];
                        long offset = dataStart + static_cast<long>(indices[j]) * sizeof(float) * dimension;
                        std::fseek(input, offset, SEEK_SET);
                        for (int d=0; d<dimension; ++d) {
                            std::fread(&tmpf,sizeof(float),1,input);
                            swapByteOrder(tmpf);
                            fdata[j][d] = tmpf;
                        }
                    }
                    // seek to end of this full field block
                    std::fseek(input, dataStart + static_cast<long>(tractogram.numberOfStreamlines) * sizeof(float) * dimension, SEEK_SET);
                    field.data = reinterpret_cast<void*>(fdata);
                }

                if (std::string(type)=="int") {
                    field.datatype = INT32_DT;
                    int** fdata = new int*[indices.size()];
                    for (size_t j=0;j<indices.size();++j) {
                        fdata[j] = new int[dimension];
                        long offset = dataStart + static_cast<long>(indices[j]) * sizeof(int) * dimension;
                        std::fseek(input, offset, SEEK_SET);
                        for (int d=0; d<dimension; ++d) {
                            std::fread(&tmpi,sizeof(int),1,input);
                            swapByteOrder(tmpi);
                            fdata[j][d] = tmpi;
                        }
                    }
                    std::fseek(input, dataStart + static_cast<long>(tractogram.numberOfStreamlines) * sizeof(int) * dimension, SEEK_SET);
                    field.data = reinterpret_cast<void*>(fdata);
                }

                tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input);
                fieldList.push_back(field);
            }

            if (pointDataFound==true) {

                field.owner = POINT_OWNER;

                if (std::string(type)=="float") {
                    field.datatype = FLOAT32_DT;
                    float*** fdata = new float**[indices.size()];
                    for (size_t j=0;j<indices.size();++j) {
                        size_t s = indices[j];
                        size_t len = static_cast<size_t>(cumLen[s+1]-cumLen[s]);
                        fdata[j] = new float*[len];
                        size_t startPoint = static_cast<size_t>(cumLen[s]);
                        long offset = dataStart + static_cast<long>(startPoint) * sizeof(float) * dimension;
                        std::fseek(input, offset, SEEK_SET);
                        for (size_t l=0; l<len; ++l) {
                            fdata[j][l] = new float[dimension];
                            for (int d=0; d<dimension; ++d) {
                                std::fread(&tmpf,sizeof(float),1,input);
                                swapByteOrder(tmpf);
                                fdata[j][l][d] = tmpf;
                            }
                        }
                    }
                    // seek to end of full point-data block
                    std::fseek(input, dataStart + static_cast<long>(numberOfPoints) * sizeof(float) * dimension, SEEK_SET);
                    field.data = reinterpret_cast<void*>(fdata);
                }

                if (std::string(type)=="int") {
                    field.datatype = INT32_DT;
                    int*** fdata = new int**[indices.size()];
                    for (size_t j=0;j<indices.size();++j) {
                        size_t s = indices[j];
                        size_t len = static_cast<size_t>(cumLen[s+1]-cumLen[s]);
                        fdata[j] = new int*[len];
                        size_t startPoint = static_cast<size_t>(cumLen[s]);
                        long offset = dataStart + static_cast<long>(startPoint) * sizeof(int) * dimension;
                        std::fseek(input, offset, SEEK_SET);
                        for (size_t l=0; l<len; ++l) {
                            fdata[j][l] = new int[dimension];
                            for (int d=0; d<dimension; ++d) {
                                std::fread(&tmpi,sizeof(int),1,input);
                                swapByteOrder(tmpi);
                                fdata[j][l][d] = tmpi;
                            }
                        }
                    }
                    std::fseek(input, dataStart + static_cast<long>(numberOfPoints) * sizeof(int) * dimension, SEEK_SET);
                    field.data = reinterpret_cast<void*>(fdata);
                }

                tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input);
                fieldList.push_back(field);
            }

        }
    }

    delete[] cname; delete[] type;
    fclose(input);

    return fieldList;
}

TractogramField NIBR::readTractogramField(TractogramReader& tractogram,std::string fieldName) {

    TractogramField field;

    if (tractogram.fileFormat == TRX) {
        for (const auto& f : tractogram.getTrxFields()) {
            if (f.name == fieldName) {
                auto copies = deepCopyTrxFields({f}, tractogram);
                return copies.empty() ? TractogramField{} : copies[0];
            }
        }
        return field; // not found
    }

    if (tractogram.fileFormat != VTK_BINARY_3) {
        disp(MSG_ERROR,"Can only read binary vtk v3 fields.");
        return field;
    }
    
    field.name = fieldName;

    auto input = initFieldReader(tractogram);

    const auto& cumLen  = tractogram.getNumberOfPoints();
    auto numberOfPoints = cumLen.back();

    const size_t strLength = 256;
	char  dummy[strLength];
    char* name = new char[128];
    char* type = new char[128];
    int   dimension;
    bool  cellDataFound  = false;
    bool  pointDataFound = false;
    float tmpf;
    int   tmpi;
    
    while(feof(input) == 0) {    
        
        std::fgets(dummy,strLength,input);
        
        if (std::string(dummy).find("CELL_DATA")!=std::string::npos) {
            cellDataFound   = true;
            pointDataFound  = false;
            continue;
        }
    
        if (std::string(dummy).find("POINT_DATA")!=std::string::npos)  {
            cellDataFound  = false;
            pointDataFound = true;
            continue;
        }

        if (std::string(dummy).find("SCALARS")!=std::string::npos) {
            std::sscanf(dummy,"SCALARS %s %s %d\n", name, type, &dimension);
            std::fgets(dummy,strLength,input);
            
            if (name==fieldName) {
            
                if (cellDataFound==true) {

                    float** fdata = NULL;
                    int**   idata = NULL;
                    
                    if (std::string(type)=="float") fdata = new float*[tractogram.numberOfStreamlines];
                    if (std::string(type)=="int")   idata = new int*[tractogram.numberOfStreamlines];
                    
                    for (size_t n=0; n<tractogram.numberOfStreamlines; n++) {
                        
                        if (std::string(type)=="float") fdata[n] = new float[dimension];
                        if (std::string(type)=="int")   idata[n] = new int[dimension];
                        
                        for (int d=0; d<dimension; d++) {
                            if (std::string(type)=="float") {
                                std::fread(&tmpf,sizeof(float),1,input); 
                                swapByteOrder(tmpf);
                                fdata[n][d] = tmpf;
                            }
                            if (std::string(type)=="int") {
                                std::fread(&tmpi,sizeof(int),1,input); 
                                swapByteOrder(tmpi);
                                idata[n][d] = tmpi;
                            }
                        }
                    }
                    
                    field.owner     = STREAMLINE_OWNER;
                    field.dimension = dimension;
                    if (std::string(type)=="float") {
                        field.datatype = FLOAT32_DT;
                        field.data     = reinterpret_cast<void*>(fdata);
                    }
                    if (std::string(type)=="int") {
                        field.datatype = INT32_DT;
                        field.data     = reinterpret_cast<void*>(idata);
                    }
                    

                }

                if (pointDataFound==true) {

                    float*** fdata = NULL;
                    int***   idata = NULL;
                    
                    if (std::string(type)=="float") fdata = new float**[tractogram.numberOfStreamlines];
                    if (std::string(type)=="int")   idata = new   int**[tractogram.numberOfStreamlines];
                    
                    for (size_t s=0; s<tractogram.numberOfStreamlines; s++) {

                        auto len = cumLen[s+1]-cumLen[s];

                        if (std::string(type)=="float") fdata[s] = new float*[len];
                        if (std::string(type)=="int")   idata[s] = new   int*[len];

                        for (uint32_t l=0; l<(len); l++) {
                        
                            if (std::string(type)=="float") fdata[s][l] = new float[dimension];
                            if (std::string(type)=="int")   idata[s][l] = new   int[dimension];
                            
                            for (int d=0; d<dimension; d++) {
                                if (std::string(type)=="float") {
                                    std::fread(&tmpf,sizeof(float),1,input); 
                                    swapByteOrder(tmpf);
                                    fdata[s][l][d] = tmpf;
                                }
                                if (std::string(type)=="int") {
                                    std::fread(&tmpi,sizeof(int),1,input); 
                                    swapByteOrder(tmpi);
                                    idata[s][l][d] = tmpi;
                                }
                            }

                        }

                    }
                    
                    field.owner     = POINT_OWNER;
                    field.dimension = dimension;
                    if (std::string(type)=="float") {
                        field.datatype = FLOAT32_DT;
                        field.data     = reinterpret_cast<void*>(fdata);
                    }
                    if (std::string(type)=="int") {
                        field.datatype = INT32_DT;
                        field.data     = reinterpret_cast<void*>(idata);
                    }
                    
                }
                tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input); // Make sure to go end of the line
                break;
            
            } else {
                
                if (cellDataFound==true) {
                    if (std::string(type)=="float") std::fseek(input,sizeof(float)*tractogram.numberOfStreamlines*dimension,SEEK_CUR);
                    if (std::string(type)=="int")   std::fseek(input,sizeof(int)*tractogram.numberOfStreamlines*dimension,SEEK_CUR);
                }
                if (pointDataFound==true) {
                    if (std::string(type)=="float") std::fseek(input,sizeof(float)*numberOfPoints*dimension,SEEK_CUR);
                    if (std::string(type)=="int")   std::fseek(input,sizeof(int)*numberOfPoints*dimension,SEEK_CUR);
                }
                tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input); // Make sure to go end of the line
                
            }
            
            
        }
        
    }

    delete[] name;
    delete[] type;
    
    fclose(input);

    return field;
}

TractogramField NIBR::readTractogramField(TractogramReader& tractogram, std::string name, const std::vector<size_t>& indices)
{
    // Efficiently read only the field data for the selected streamlines for given indices
    TractogramField field;

    // Handle TRX (in-memory) case by copying only requested indices
    if (tractogram.fileFormat == TRX) {
        const auto& trx = tractogram.getTrxFields();
        for (const auto& f : trx) {
            if (f.name == name) {
                field.name      = f.name;
                field.owner     = f.owner;
                field.datatype  = f.datatype;
                field.dimension = f.dimension;

                if (f.data == nullptr) return field;

                if (f.datatype == FLOAT32_DT) {
                    if (f.owner == STREAMLINE_OWNER) {
                        float** src = reinterpret_cast<float**>(f.data);
                        float** dst = new float*[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            size_t sidx = indices[j];
                            dst[j] = new float[f.dimension];
                            for (int d = 0; d < f.dimension; ++d) dst[j][d] = src[sidx][d];
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    } else if (f.owner == POINT_OWNER) {
                        float*** src = reinterpret_cast<float***>(f.data);
                        const auto& cumLen = tractogram.getNumberOfPoints();
                        float*** dst = new float**[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            size_t sidx = indices[j];
                            size_t len = static_cast<size_t>(cumLen[sidx+1] - cumLen[sidx]);
                            dst[j] = new float*[len];
                            for (size_t p = 0; p < len; ++p) {
                                dst[j][p] = new float[f.dimension];
                                for (int d = 0; d < f.dimension; ++d) dst[j][p][d] = src[sidx][p][d];
                            }
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    }
                } else if (f.datatype == INT32_DT) {
                    if (f.owner == STREAMLINE_OWNER) {
                        int** src = reinterpret_cast<int**>(f.data);
                        int** dst = new int*[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            size_t sidx = indices[j];
                            dst[j] = new int[f.dimension];
                            for (int d = 0; d < f.dimension; ++d) dst[j][d] = src[sidx][d];
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    } else if (f.owner == POINT_OWNER) {
                        int*** src = reinterpret_cast<int***>(f.data);
                        const auto& cumLen = tractogram.getNumberOfPoints();
                        int*** dst = new int**[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            size_t sidx = indices[j];
                            size_t len = static_cast<size_t>(cumLen[sidx+1] - cumLen[sidx]);
                            dst[j] = new int*[len];
                            for (size_t p = 0; p < len; ++p) {
                                dst[j][p] = new int[f.dimension];
                                for (int d = 0; d < f.dimension; ++d) dst[j][p][d] = src[sidx][p][d];
                            }
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    }
                }

                return field;
            }
        }
        return field; // not found
    }

    // VTK binary case: seek and read only requested indices
    if (tractogram.fileFormat != VTK_BINARY_3) {
        disp(MSG_ERROR,"Can only read trx or binary vtk v3 fields.");
        return field;
    }

    field.name = name;

    auto    input           = initFieldReader(tractogram);
    auto&   cumLen          = tractogram.getNumberOfPoints();
    auto    numberOfPoints  = cumLen.back();

    const size_t strLength = 256;

    char    dummy[strLength];
    char*   cname   = new char[128];
    char*   type    = new char[128];
    int     dimension;
    bool    cellDataFound  = false;
    bool    pointDataFound = false;
    float   tmpf;
    int     tmpi;

    while (feof(input) == 0) {
        std::fgets(dummy, strLength, input);

        if (std::string(dummy).find("CELL_DATA") != std::string::npos) {
            cellDataFound = true;
            pointDataFound = false;
            continue;
        }

        if (std::string(dummy).find("POINT_DATA") != std::string::npos) {
            cellDataFound = false;
            pointDataFound = true;
            continue;
        }

        if (std::string(dummy).find("SCALARS") != std::string::npos) {
            std::sscanf(dummy, "SCALARS %s %s %d\n", cname, type, &dimension);
            std::fgets(dummy, strLength, input); // skip LOOKUP_TABLE line

            if (std::string(cname) == name) {

                // File position is start of raw data for this field
                long dataStart = std::ftell(input);

                if (cellDataFound) {
                    // STREAMLINE_OWNER: there are tractogram.numberOfStreamlines entries
                    field.owner = STREAMLINE_OWNER;
                    field.dimension = dimension;

                    if (std::string(type) == "float") {
                        field.datatype = FLOAT32_DT;
                        float** dst = new float*[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            dst[j] = new float[dimension];
                            long offset = dataStart + static_cast<long>(indices[j]) * sizeof(float) * dimension;
                            std::fseek(input, offset, SEEK_SET);
                            for (int d = 0; d < dimension; ++d) {
                                std::fread(&tmpf, sizeof(float), 1, input);
                                swapByteOrder(tmpf);
                                dst[j][d] = tmpf;
                            }
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    } else if (std::string(type) == "int") {
                        field.datatype = INT32_DT;
                        int** dst = new int*[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            dst[j] = new int[dimension];
                            long offset = dataStart + static_cast<long>(indices[j]) * sizeof(int) * dimension;
                            std::fseek(input, offset, SEEK_SET);
                            for (int d = 0; d < dimension; ++d) {
                                std::fread(&tmpi, sizeof(int), 1, input);
                                swapByteOrder(tmpi);
                                dst[j][d] = tmpi;
                            }
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    }

                    tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi, input);
                    delete[] cname; delete[] type; fclose(input);
                    return field;
                }

                if (pointDataFound) {
                    // POINT_OWNER: data is concatenated per-point across streamlines
                    field.owner = POINT_OWNER;
                    field.dimension = dimension;

                    if (std::string(type) == "float") {
                        field.datatype = FLOAT32_DT;
                        float*** dst = new float**[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            size_t sidx = indices[j];
                            size_t len = static_cast<size_t>(cumLen[sidx+1] - cumLen[sidx]);
                            dst[j] = new float*[len];
                            // compute start point index
                            size_t startPoint = static_cast<size_t>(cumLen[sidx]);
                            long offset = dataStart + static_cast<long>(startPoint) * sizeof(float) * dimension;
                            std::fseek(input, offset, SEEK_SET);
                            for (size_t p = 0; p < len; ++p) {
                                dst[j][p] = new float[dimension];
                                for (int d = 0; d < dimension; ++d) {
                                    std::fread(&tmpf, sizeof(float), 1, input);
                                    swapByteOrder(tmpf);
                                    dst[j][p][d] = tmpf;
                                }
                            }
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    } else if (std::string(type) == "int") {
                        field.datatype = INT32_DT;
                        int*** dst = new int**[indices.size()];
                        for (size_t j = 0; j < indices.size(); ++j) {
                            size_t sidx = indices[j];
                            size_t len = static_cast<size_t>(cumLen[sidx+1] - cumLen[sidx]);
                            dst[j] = new int*[len];
                            size_t startPoint = static_cast<size_t>(cumLen[sidx]);
                            long offset = dataStart + static_cast<long>(startPoint) * sizeof(int) * dimension;
                            std::fseek(input, offset, SEEK_SET);
                            for (size_t p = 0; p < len; ++p) {
                                dst[j][p] = new int[dimension];
                                for (int d = 0; d < dimension; ++d) {
                                    std::fread(&tmpi, sizeof(int), 1, input);
                                    swapByteOrder(tmpi);
                                    dst[j][p][d] = tmpi;
                                }
                            }
                        }
                        field.data = reinterpret_cast<void*>(dst);
                    }

                    tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi, input);
                    delete[] cname; delete[] type; fclose(input);
                    return field;
                }
            } else {
                // not the requested field, skip as before
                if (cellDataFound==true) {
                    if (std::string(type)=="float") std::fseek(input,sizeof(float)*tractogram.numberOfStreamlines*dimension,SEEK_CUR);
                    if (std::string(type)=="int")   std::fseek(input,sizeof(int)*tractogram.numberOfStreamlines*dimension,SEEK_CUR);
                }
                if (pointDataFound==true) {
                    if (std::string(type)=="float") std::fseek(input,sizeof(float)*numberOfPoints*dimension,SEEK_CUR);
                    if (std::string(type)=="int")   std::fseek(input,sizeof(int)*numberOfPoints*dimension,SEEK_CUR);
                }
                tmpi = std::fgetc(input); if (tmpi != '\n') std::ungetc(tmpi,input);
            }
        }
    }

    delete[] cname; delete[] type; fclose(input);
    return field;
}

void NIBR::clearField(TractogramField& field,TractogramReader& tractogram)
{

    switch (field.datatype) {

        case UNKNOWN_DT:       break;
        case BOOL_DT:          clearFieldWrapper<bool>(field,tractogram);           break;
        case UINT8_DT:         clearFieldWrapper<uint8_t>(field,tractogram);        break;
        case INT8_DT:          clearFieldWrapper<int8_t>(field,tractogram);         break;
        case UINT16_DT:        clearFieldWrapper<uint16_t>(field,tractogram);       break;
        case INT16_DT:         clearFieldWrapper<int16_t>(field,tractogram);        break;
        case UINT32_DT:        clearFieldWrapper<uint32_t>(field,tractogram);       break;
        case INT32_DT:         clearFieldWrapper<int32_t>(field,tractogram);        break;
        case UINT64_DT:        clearFieldWrapper<uint64_t>(field,tractogram);       break;
        case INT64_DT:         clearFieldWrapper<int64_t>(field,tractogram);        break;
        case FLOAT32_DT:       clearFieldWrapper<float>(field,tractogram);          break;
        case FLOAT64_DT:       clearFieldWrapper<double>(field,tractogram);         break;
        case FLOAT128_DT:      clearFieldWrapper<long double>(field,tractogram);    break;
        // case COMPLEX64_DT:     clearFieldWrapper<std::complex<double>>(field,tractogram);            break;
        // case COMPLEX128_DT:    clearFieldWrapper<std::complex<long double>>(field,tractogram);       break;
        // case COMPLEX256_DT:    clearFieldWrapper<std::complex<long long double>>(field,tractogram);  break;

        default:
            disp(MSG_FATAL,"Unknown datatype");
            break;
    }

}

void NIBR::clearField(TractogramField& field, Tractogram& tractogram)
{

    switch (field.datatype) {

        case UNKNOWN_DT:       break;
        case BOOL_DT:          clearFieldWrapper<bool>(field,tractogram);           break;
        case UINT8_DT:         clearFieldWrapper<uint8_t>(field,tractogram);        break;
        case INT8_DT:          clearFieldWrapper<int8_t>(field,tractogram);         break;
        case UINT16_DT:        clearFieldWrapper<uint16_t>(field,tractogram);       break;
        case INT16_DT:         clearFieldWrapper<int16_t>(field,tractogram);        break;
        case UINT32_DT:        clearFieldWrapper<uint32_t>(field,tractogram);       break;
        case INT32_DT:         clearFieldWrapper<int32_t>(field,tractogram);        break;
        case UINT64_DT:        clearFieldWrapper<uint64_t>(field,tractogram);       break;
        case INT64_DT:         clearFieldWrapper<int64_t>(field,tractogram);        break;
        case FLOAT32_DT:       clearFieldWrapper<float>(field,tractogram);          break;
        case FLOAT64_DT:       clearFieldWrapper<double>(field,tractogram);         break;
        case FLOAT128_DT:      clearFieldWrapper<long double>(field,tractogram);    break;
        // case COMPLEX64_DT:     clearFieldWrapper<std::complex<double>>(field,tractogram);            break;
        // case COMPLEX128_DT:    clearFieldWrapper<std::complex<long double>>(field,tractogram);       break;
        // case COMPLEX256_DT:    clearFieldWrapper<std::complex<long long double>>(field,tractogram);  break;

        default:
            disp(MSG_FATAL,"Unknown datatype");
            break;
    }

}

void NIBR::clearField(TractogramField& field,TractogramReader& tractogram, const std::vector<size_t>& indices)
{

    switch (field.datatype) {

        case UNKNOWN_DT:       break;
        case BOOL_DT:          clearFieldWrapper<bool>(field,tractogram, indices);           break;
        case UINT8_DT:         clearFieldWrapper<uint8_t>(field,tractogram, indices);        break;
        case INT8_DT:          clearFieldWrapper<int8_t>(field,tractogram, indices);         break;
        case UINT16_DT:        clearFieldWrapper<uint16_t>(field,tractogram, indices);       break;
        case INT16_DT:         clearFieldWrapper<int16_t>(field,tractogram, indices);        break;
        case UINT32_DT:        clearFieldWrapper<uint32_t>(field,tractogram, indices);       break;
        case INT32_DT:         clearFieldWrapper<int32_t>(field,tractogram, indices);        break;
        case UINT64_DT:        clearFieldWrapper<uint64_t>(field,tractogram, indices);       break;
        case INT64_DT:         clearFieldWrapper<int64_t>(field,tractogram, indices);        break;
        case FLOAT32_DT:       clearFieldWrapper<float>(field,tractogram, indices);          break;
        case FLOAT64_DT:       clearFieldWrapper<double>(field,tractogram, indices);         break;
        case FLOAT128_DT:      clearFieldWrapper<long double>(field,tractogram, indices);    break;
        // case COMPLEX64_DT:     clearFieldWrapper<std::complex<double>>(field,tractogram, indices);            break;
        // case COMPLEX128_DT:    clearFieldWrapper<std::complex<long double>>(field,tractogram, indices);       break;
        // case COMPLEX256_DT:    clearFieldWrapper<std::complex<long long double>>(field,tractogram, indices);  break;

        default:
            disp(MSG_FATAL,"Unknown datatype");
            break;
    }

}

void NIBR::clearField(TractogramField& field, Tractogram& tractogram, const std::vector<size_t>& indices)
{

    switch (field.datatype) {

        case UNKNOWN_DT:       break;
        case BOOL_DT:          clearFieldWrapper<bool>(field,tractogram, indices);           break;
        case UINT8_DT:         clearFieldWrapper<uint8_t>(field,tractogram, indices);        break;
        case INT8_DT:          clearFieldWrapper<int8_t>(field,tractogram, indices);         break;
        case UINT16_DT:        clearFieldWrapper<uint16_t>(field,tractogram, indices);       break;
        case INT16_DT:         clearFieldWrapper<int16_t>(field,tractogram, indices);        break;
        case UINT32_DT:        clearFieldWrapper<uint32_t>(field,tractogram, indices);       break;
        case INT32_DT:         clearFieldWrapper<int32_t>(field,tractogram, indices);        break;
        case UINT64_DT:        clearFieldWrapper<uint64_t>(field,tractogram, indices);       break;
        case INT64_DT:         clearFieldWrapper<int64_t>(field,tractogram, indices);        break;
        case FLOAT32_DT:       clearFieldWrapper<float>(field,tractogram, indices);          break;
        case FLOAT64_DT:       clearFieldWrapper<double>(field,tractogram, indices);         break;
        case FLOAT128_DT:      clearFieldWrapper<long double>(field,tractogram, indices);    break;
        // case COMPLEX64_DT:     clearFieldWrapper<std::complex<double>>(field,tractogram, indices);            break;
        // case COMPLEX128_DT:    clearFieldWrapper<std::complex<long double>>(field,tractogram, indices);       break;
        // case COMPLEX256_DT:    clearFieldWrapper<std::complex<long long double>>(field,tractogram, indices);  break;

        default:
            disp(MSG_FATAL,"Unknown datatype");
            break;
    }

}

TractogramField NIBR::makeTractogramFieldFromFile(TractogramReader& tractogram, std::string filePath, std::string name, std::string owner, std::string dataType, int dimension, bool isASCII) {

    CNumericLocaleGuard lockScopeForNumericReading;

    // Create fields for vtk output
    TractogramField field;
    
    if (owner == "POINT") {
        field.owner = POINT_OWNER;
    } else if (owner == "STREAMLINE") {
        field.owner = STREAMLINE_OWNER;
    } else {
        disp(MSG_ERROR,"Unknown owner type. Owner can be either \"POINT\" or \"STREAMLINE\"");
        return field;
    }

    if (getTypeId(toUpperCase(dataType)) == UNKNOWN_DT) {
        disp(MSG_ERROR,"Unknown data type. Data type can be either \"float\" or \"int\"");
        return field;
    }

    field.name      = name;
    field.dimension = dimension;
    field.datatype  = getTypeId(toUpperCase(dataType));

    // Read field values
    FILE *input;
	input = fopen(filePath.c_str(),"rb");

    if (input == NULL) {
        disp(MSG_ERROR,"Can't open file: %s", filePath.c_str());
        return TractogramField();
    }

    bool readOk = true;

    auto readStreamlineData = [&](auto data, auto t) {
        for (size_t s = 0; s < tractogram.numberOfStreamlines; s++) {
            data[s] = new decltype(t)[field.dimension];

            if (!isASCII) {
                if (std::fread(data[s], sizeof(decltype(t)), field.dimension, input) != size_t(field.dimension)) readOk = false;
            } else {
                for (int d = 0; d < field.dimension; d++) {
                    if (field.datatype == FLOAT32_DT) {
                        float tmp = 0;
                        if (std::fscanf(input, "%f", &tmp) != 1) readOk = false;
                        data[s][d] = tmp;
                    } else if (field.datatype == INT32_DT) {
                        int tmp = 0;
                        if (std::fscanf(input, "%i", &tmp) != 1) readOk = false;
                        data[s][d] = tmp;
                    }
                }
                std::fscanf(input, "\n");
            }
        }
    };

    const auto& cumLen = tractogram.getNumberOfPoints();


    auto readPointData = [&](auto data, auto t) {
        for (size_t s = 0; s < tractogram.numberOfStreamlines; s++) {

            auto len = cumLen[s+1] - cumLen[s];

            data[s] = new decltype(&t)[len];

            for (uint32_t l = 0; l < len; l++) {
                data[s][l] = new decltype(t)[field.dimension];
                
                if (!isASCII) {
                    if (std::fread(data[s][l], sizeof(decltype(t)), field.dimension, input) != size_t(field.dimension)) readOk = false;
                } else {
                    for (int d = 0; d < field.dimension; d++) {
                        if (field.datatype == FLOAT32_DT) {
                            float tmp = 0;
                            if (std::fscanf(input, "%f", &tmp) != 1) readOk = false;
                            data[s][l][d] = tmp;
                        } else if (field.datatype == INT32_DT) {
                            int tmp = 0;
                            if (std::fscanf(input, "%i", &tmp) != 1) readOk = false;
                            data[s][l][d] = tmp;
                        }
                    }
                    std::fscanf(input, "\n");
                }
            }
        }
    };


    if (field.datatype == FLOAT32_DT) {

        if (field.owner == STREAMLINE_OWNER) {
            float** data = new float*[tractogram.numberOfStreamlines];
            readStreamlineData(data,float(0));
            field.data = (void*)data;
        }

        if (field.owner == POINT_OWNER) {
            float*** data = new float**[tractogram.numberOfStreamlines];
            readPointData(data,float(0));
            field.data = (void*)data;
        }

    }

    if (field.datatype == INT32_DT) {

        if (field.owner == STREAMLINE_OWNER) {
            int** data = new int*[tractogram.numberOfStreamlines];
            readStreamlineData(data,int(0));
            field.data = (void*)data;
        }

        if (field.owner == POINT_OWNER) {
            int*** data = new int**[tractogram.numberOfStreamlines];
            readPointData(data,int(0));
            field.data = (void*)data;
        }

    }
    
    fclose(input);

    if (!readOk) {
        disp(MSG_ERROR,"File does not have enough values for the field: %s", filePath.c_str());
        clearField(field,tractogram);
        return TractogramField();
    }

    disp(MSG_DEBUG,"field.name  %s", field.name.c_str());
    if (field.owner == POINT_OWNER)         disp(MSG_DEBUG,"field.owner POINT");
    if (field.owner == STREAMLINE_OWNER)    disp(MSG_DEBUG,"field.owner STREAMLINE");
    disp(MSG_DEBUG,"field.dimension %d", field.dimension);
    disp(MSG_DEBUG,"field.data %d", field.data);

    disp(MSG_DEBUG, "Read field");

    return field;

}

std::map<std::string, std::vector<uint32_t>> NIBR::subsetGroups(
    const std::map<std::string, std::vector<uint32_t>>& groups,
    const std::vector<size_t>& indices)
{
    // Build reverse map: original_index -> new_index
    std::unordered_map<uint32_t, uint32_t> remap;
    remap.reserve(indices.size());
    for (size_t j = 0; j < indices.size(); ++j)
        remap[static_cast<uint32_t>(indices[j])] = static_cast<uint32_t>(j);

    std::map<std::string, std::vector<uint32_t>> result;
    for (const auto& kv : groups) {
        std::vector<uint32_t> remapped;
        for (uint32_t orig : kv.second) {
            auto it = remap.find(orig);
            if (it != remap.end()) remapped.push_back(it->second);
        }
        if (!remapped.empty()) result[kv.first] = std::move(remapped);
    }
    return result;
}
