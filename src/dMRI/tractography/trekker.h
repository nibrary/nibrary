#pragma once

#include <vector>
#include "base/nibr.h"

namespace NIBR {

class Trekker {

public:
    
    Trekker();
    Trekker(std::string    a);
    ~Trekker();

    bool        run(void* writer = NULL);   // Runs the tracker and populates TRACKER::tractogram. Returns false if tracking can't be started
    void        reset();                    // Clears TRACKER::tractogram. run() will generate a new TRACKER::tractogram with the same settings.

    // General options
    void        numberOfThreads(int n);
    void        runTimeLimit(int t);
    void        idleTimeLimit(int t);
    bool        useCuda(bool q);            // Streamlines are propagated on the GPU. Returns false if nibrary was built without CUDA.

    // Seeding options
    void        seed_clear();   // All seed options are deleted

    void        seed_count(long count);
    void        seed_density(double density);
    void        seed_trials(int n);

    void        seed_surface_faceDensity(std::string surf_faceDensity_fname);
    void        seed_surface_vertDensity(std::string surf_vertDensity_fname);
    void        seed_surface_fieldDensity(std::string surf_fieldDensity);
    void        seed_surface_density_fileDataType(std::string  densityFileDataType);
    void        seed_surface_useNormForDir(bool useNorm);
    void        seed_surface_useInside(bool useInside);

    // Pathway options
    bool        pathway_addSeed(std::vector<std::string> rule);
    bool        pathway_addRule(std::vector<std::string> rule);
    bool        pathway_harp(std::string harp_fname, int options = 0);   // Replaces the seed. See parseHarpInput.
    bool        pathway_remove(int ruleInd);
    
    bool        pathway_minLength(double len);
    bool        pathway_maxLength(double len);
    bool        pathway_stopAtMax(bool q);
    bool        pathway_oneSided (bool q);
    bool        pathway_fastInsideTest(bool q);     // See Surface::useFastInsideTest. Default is false. Must be set before harp.
    bool        pathway_skipSeed (bool q);
    bool        pathway_inOrder  (bool q);
    // bool        pathway_noEdgeSeed(bool q);

    // HARP. Each streamline is checked as soon as it is computed, and discarded if it is not in classesToKeep, e.g. "LN_GM-RN_GM,trj1". See Harp::setClassesToKeep.
    // By default, all plausible streamlines are kept. Seed count is the number of streamlines that are kept.
    // Use together with pathway_harp, so that streamlines end in the HARP regions. An empty harp_fname turns this off.
    // After run(), TRACKER::getHarpLabels() has the labels. Use "all" to only label the streamlines.
    bool        harp(std::string harp_fname, std::string classesToKeep = "");
    
    // Algorithm options
    void        algorithm_clear();    // Everything about the algorithm is deleted. All algorithm parameters can always be changed without using this function.

    // FOD options
    void        fod(std::string img_FOD_path);
    void        fodSphere(std::string fod_sphere_path);
    void        fodIsSym(bool fodIsSym);
    void        fodDiscretization(bool fodDiscretization);
    void        orderOfDirections(std::string orderOfDirectionsTextInput);

    // Tracking options
    void        ignoreWeakLinks(double      weakLinkThresh);

    void        writeStepSize(float _writeStepSize);
    void        writeStepSize(std::string paramStr);
    void        stepSize(double      stepSize);
    void        stepSize(std::string paramStr);

    void        minRadiusOfCurvature(double      minRadiusOfCurvature);
    void        minRadiusOfCurvature(std::string paramStr);
    void        minDataSupport(double      minDataSupport);
    void        minDataSupport(std::string paramStr);
    void        dataSupportExponent(double      dataSupportExponent);
    void        dataSupportExponent(std::string paramStr);

    // Sampling options
    void        useBestAtInit(bool     useBestAtInit);    
    void        useLegacySampling(bool useLegacySampling);
    void        samplingQuality(int         samplingQuality);

    void        maxEstInterval(int         maxEstInterval);
    void        maxEstInterval(std::string paramStr);
    void        initMaxEstTrials(int         initMaxEstTrials);
    void        initMaxEstTrials(std::string paramStr);
    void        propMaxEstTrials(int         propMaxEstTrials);
    void        propMaxEstTrials(std::string paramStr);
    void        maxSamplingPerStep(int         triesPerRejectionSampling);
    void        maxSamplingPerStep(std::string paramStr);
    
    // Probe options
    void        probeCount(int         probeCount);
    void        probeCount(std::string paramStr);
    void        probeRadius(double      probeRadius);
    void        probeRadius(std::string paramStr);
    void        probeLength(double      probeLength);
    void        probeLength(std::string paramStr);
    void        probeQuality(int         probeQuality);
    void        probeQuality(std::string paramStr);

    // Superpeaks. They are only used where the superbias image is not NAN.
    void        superpeaks(std::string peaks_fname);
    void        superbias(std::string bias_fname);

    // Makes a parameter change with the superbias. atCortex is used where superbias is 1, and atDeepWM where it is 0.
    // Names are the same as the functions above, e.g., minDataSupport. Where superbias is NAN, the ordinary value of the parameter is used.
    // Returns false if the parameter can't change.
    bool        superParam(std::string name, float atCortex, float atDeepWM);

    // Output options
    void        saveSeedIndex (bool q);
    
    
};

}
