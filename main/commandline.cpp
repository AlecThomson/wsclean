#include "commandline.h"
#include "wsclean.h"

#include <wscversion.h>

#include "../structures/numberlist.h"

#include <aocommon/fits/fitswriter.h>
#include <aocommon/logger.h>
#include <aocommon/radeccoord.h>
#include <aocommon/units/angle.h>
#include <aocommon/units/fluxdensity.h>

#include <schaapcommon/fitters/spectralfitter.h>
#include <schaapcommon/h5parm/jonesparameters.h>
#include <schaapcommon/threading/threadpool.h>

#include <boost/algorithm/string.hpp>

#ifdef HAVE_EVERYBEAM
#include <EveryBeam/elementresponse.h>
#endif

#include <fftw3.h>

#include <algorithm>
#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <sstream>

using aocommon::Logger;
using aocommon::units::Angle;
using aocommon::units::FluxDensity;

namespace wsclean {

namespace {
void IncArgi(int& argi, int argc) {
  ++argi;
  if (argi >= argc) throw std::runtime_error("Unexpected end of command line arguments");
}

void Deprecated(bool is_slave, const std::string& param, const std::string& replacement) {
  if (!is_slave)
    Logger::Warn << "!!! WARNING: Parameter \'-" << param
                 << "\' is deprecated and will be removed in a future version "
                    "of WSClean.\n"
                 << "!!!          Use parameter \'-" << replacement << "\' instead.\n";
}

void CheckDeprecated(bool is_slave, const std::string& param, const std::string& replacement) {
  if (param != replacement) {
    Deprecated(is_slave, param, replacement);
  }
}

void PrintHeader(bool print_commit_hash = false) {
  Logger::Info << "\n"
                  "WSClean version " WSCLEAN_VERSION_STR " (" WSCLEAN_VERSION_DATE ")\n";

  if (print_commit_hash) {
    std::string git_commit_hash =
        std::string(WSCLEAN_GIT_HASH).empty() ? "not available" : std::string(WSCLEAN_GIT_HASH);
    Logger::Info << "Git commit hash: " << git_commit_hash << "\n";
  }
  Logger::Info << "This software package is released under the GPL version 3.\n"
                  "Author: André Offringa (offringa@gmail.com).\n\n";
#ifndef NDEBUG
  Logger::Info << "\n"
                  "WARNING: Symbol NDEBUG was not defined; this WSClean version was\n"
                  "compiled as a DEBUG version. This can seriously affect "
                  "performance!\n\n";
#endif
}

/**
 * The part of the help of -beam-model that lists the models that EveryBeam has.
 */
std::string BeamModelHelp() {
#ifdef HAVE_EVERYBEAM
  // The names are wrapped at 100 characters, like the rest of the help.
  std::string help = "   The available models are:";
  size_t line_start = 0;
  for (const std::string& name : everybeam::ElementResponseModelNames()) {
    if (help.size() - line_start + 1 + name.size() + 1 > 100) {
      help += "\n  ";
      line_start = help.size() - 2;
    }
    help += " " + name;
  }
  return help + ".";
#else
  return "   EveryBeam is not available in this build, so no beam model can be used.";
#endif
}

void PrintHelp() {
  std::cout << R"(Syntax: wsclean [options] <input-ms> [<2nd-ms> [..]]
Will create cleaned images of the input ms(es).
If multiple mses are specified, they need to be phase-rotated to the same point on the sky.

Options can be:

  ** GENERAL OPTIONS **
-version
   Print WSClean's version and exit.
-j <threads>
   Specify number of computing threads to use, i.e., number of cpu cores that will be used.
   Default: use all cpu cores.
-parallel-gridding <n>
   Will execute multiple gridders simultaneously. This can make things faster in certain cases,
   but will increase memory usage.
-parallel-reordering <n>
   Process the reordering with multiple threads.
   Default: Use 4 threads.
-no-work-on-master
   In MPI runs, do not use the master for gridding. This may be useful if the
   resources such as memory of the master are limited.
-channel-to-node <list>
   In MPI runs, override the default channel-to-node assignment. The
   comma-separated list must contain a node index for each output channel.
-max-mpi-message-size <size>
   In MPI runs, use a different maximum message size. The default value is 2 GB.
   If size ends with g or m, the value is interpreted as gigabytes or megabytes.
-mem <percentage>
   Limit memory usage to the given fraction of the total system memory. This is an approximate value.
   Default: 100.
-abs-mem <memory limit>
   Like -mem, but this specifies a fixed amount of memory in gigabytes.
-verbose (or -v)
   Increase verbosity of output.
-log-time
   Add date and time to each line in the output.
-quiet
   Do not output anything but errors.
-reorder
-no-reorder
   Force or disable reordering of Measurement Set. This can be faster when the measurement set needs to
   be iterated several times, such as with many major iterations or in channel imaging mode.
   Default: only reorder when in channel imaging mode.
-distributed-reorder
   Experimental: with wsclean-mp, each node reorders the measurement sets for its own output channels.
-in-memory
   Read entire data into memory at the start of the run.
-sort-ms
   Sort the measurement set in time before processing. Most observatories make sure data is ordered in
   time, but some observatories order by e.g. subband. For timestep selection, time ordering is required.
   This option allows doing so (at a small cost).
-temp-dir <directory>
   Set the temporary directory used when reordering files. Default: same directory as input measurement set.
-node-local-temp-dir <directory>
   Set the directory for temporary files that are only read by the node that writes them, e.g. on a fast
   local disk. With wsclean-mp, the directory does not need to be shared between nodes. Default: in the same
   directory as the other temporary images.
-reuse-reordered
   Reuse generated reordered temporary files (data, weights & metadata). These files can be generated by a
   previous run of wsclean (with -save-reordered) or with DP3's 'reorder' step. Default: false.
-save-reordered
   Keep the reordered files instead of deleting them when finished. Implicitly sets -reorder.
-update-model-required (default), and
-no-update-model-required
   These two options specify whether the model data column is required to
   contain valid model data after imaging. It can save time to not update
   the model data column.
-no-dirty
   Do not save the dirty image.
-save-first-residual
   Save the residual after the first iteration.
-save-iteration-residuals
   Save the residual after every iteration.
-save-weights
   Save the gridded weights in the a fits file named <image-prefix>-weights.fits.
-save-uv
   Save the gridded uv plane, i.e., the FFT of the residual image. The UV plane is complex, hence
   two images will be output: <prefix>-uv-real.fits and <prefix>-uv-imag.fits.
-reuse-psf <prefix>
   Load the psf(s) from the given prefix and skip the inversion for the psf image.
-reuse-dirty <prefix>
   Load the dirty from the given prefix and skip the inversion for the dirty image.
-apply-primary-beam
   Calculate and apply the primary beam and save images for the Jones components, with weighting identical to the
   weighting as used by the imager. Only available for instruments
   supported by EveryBeam.
-reuse-primary-beam
   If a primary beam image exists on disk, reuse those images.
-use-differential-lofar-beam
   Assume the visibilities have already been beam-corrected for the reference direction.
   By default, WSClean will use the information in the measurement set to determine
   if the differential beam should be applied for obtaining proper flux levels.
-primary-beam-limit <limit>
   Level at which to trim the beam when performing image-based beam
   correction,. Default: 0.005.
-scalar-beam
   In the case of Stokes I imaging, this will take the average of
   1/XX and 1/YY instead of the inverted Mueller matrix.
-mwa-path <path>
   Set path where to find the MWA beam file(s).
-save-psf-pb
   When applying beam correction, also save the primary-beam corrected PSF image.
-pb-grid-size <npixel>
   Specify the grid size in number of pixels at which to evaluate the primary beam.
   Typically, the primary beam is calculated at a coarse resolution grid
   and interpolated, to reduce the time spent in evaluating the beam.
   This parameter controls the resolution of the grid at which to evaluate
   the primary beam. Default: 32.
-dd-psf-grid <width> <height>
   This parameter enables direction-dependent psfs.
   Select the grid size (number of cells in both directions).
   Default: 1 1 (no direction-dependent psfs).
-beam-model
   Specify the element response model of the beam, as named by EveryBeam. Input is case
   insensitive. Default is the default model of the telescope, e.g. Hamaker for LOFAR and
   OskarSphericalWave for SKA.
)" << BeamModelHelp()
            << R"(
-beam-mode
   [DEBUGGING ONLY] Manually specify the beam mode. Only relevant for simulated SKA measurement sets.
   Available modes are array_factor, element and full.
   Input is case insensitive. Default is full.
-beam-normalisation-mode
    [DEBUGGING ONLY] Manually specify the normalisation of the beam. Only relevant for simulated SKA measurement sets.
    Available modes are none, preapplied, full, and amplitude. Default is preapplied.
-dry-run
   Parses the command line and quits afterwards. No imaging is done.

  ** WEIGHTING OPTIONS **
-weight <weightmode>
   Weightmode can be: natural, uniform, briggs. Default: uniform. When using Briggs' weighting,
   add the robustness parameter, like: "-weight briggs 0.5".
-super-weight <factor>
   Increase the weight gridding box size, similar to Casa's superuniform weighting scheme. Default: 1.0
   The factor can be rational and can be less than one for subpixel weighting.
-mf-weighting
   In spectral mode, calculate the weights as if the image was made using MF. This makes sure that the sum of
   channel images equals the MF weights. Otherwise, the channel image will become a bit more naturally weighted.
   This is only relevant for weighting modes that require gridding (i.e., Uniform, Briggs').
   Default: off, unless -join-channels is specified.
-no-mf-weighting
   Opposite of -ms-weighting; can be used to turn off MF weighting in -join-channels mode.
-weighting-rank-filter <level>
   Filter the weights and set high weights to the local mean. The level parameter specifies
   the filter level; any value larger than level*localmean will be set to level*localmean.
-weighting-rank-filter-size <size>
   Set size of weighting rank filter. Default: 16.
-taper-gaussian <beamsize>
   Taper the weights with a Gaussian function. This will reduce the contribution of long baselines.
   The beamsize is by default in asec, but a unit can be specified ("2amin").
-taper-tukey <lambda>
   Taper the outer weights with a Tukey transition. Lambda specifies the size of the transition; use in
   combination with -maxuv-l.
-taper-inner-tukey <lambda>
   Taper the weights with a Tukey transition. Lambda specifies the size of the transition; use in
   combination with -minuv-l.
-taper-edge <lambda>
   Taper the weights with a rectangle, to keep a space of lambda between the edge and gridded visibilities.
-taper-edge-tukey <lambda>
   Taper the edge weights with a Tukey window. Lambda is the size of the Tukey transition. When -taper-edge
   is also specified, the Tukey transition starts inside the inner rectangle.
-use-weights-as-taper
   Will not use visibility weights when determining the imaging weights.
   This has the effect that e.g. uniform weighting can be modified by increasing
   the visibility weight of certain baselines. Without this option, uniform imaging
   weights absorb the visibility weight to make the weighting truly uniform.
-store-imaging-weights
   Will store the imaging weights in a column named 'IMAGING_WEIGHT_SPECTRUM'.

  ** INVERSION OPTIONS **
-name <image-prefix>
   Use image-prefix as prefix for output files. Default is 'wsclean'.
-size <width> <height>
   Set the output image size in number of pixels (without padding).
-padding <factor>
   Pad images by the given factor during inversion to avoid aliasing. Default: 1.2 (=20%).
-scale <pixel-scale>
   Scale of a pixel. Default unit is degrees, but can be specificied, e.g. -scale 20asec. Default: 0.01deg.
-predict
   Only perform a single prediction for an existing image. Doesn't do any imaging or cleaning.
   The input images should have the same name as the model output images would have in normal imaging mode.
-continue
   Will continue an earlier WSClean run. Earlier model images will be read and model visibilities will be
   subtracted to create the first dirty residual. For this to work, the earlier run should have updated
   the model data (and thus mgain should not have been set to 1). Default: off.
-subtract-model
   Subtract the model from the data column in the first iteration. This can be used to reimage
   an already cleaned image, e.g. at a different resolution.
-gridder <type>
   Set gridder type: direct-ft, idg, wgridder, or wstacking. Default: wgridder.
-channels-out <count>
   Splits the bandwidth and makes count nr. of images. Default: 1.
-shift <ra> <dec>
   Shift the phase centre to the given location. The shift is along
   the tangential plane.
-correct-pa, and
-no-correct-pa (default)
   Rotate the final Stokes Q and U images to north at each pixel, as the IAU convention requires.
   Without this, polarization angles are relative to north at a single direction, which is
   increasingly wrong away from that direction and towards the poles. Requires imaging both Q and U.
   Should not be used when the applied beam or solutions already set the polarization frame at each
   pixel, as is the case for phased arrays.
-pol-ref-direction <ra> <dec>
   The direction at which Q and U are referenced to north before correction. Normally this is the
   pointing direction of the antennas. Default: DELAY_DIR of the measurement sets.
-facet-regions <facets.reg>
   Split the image into facets using the facet regions defined in  the facets.reg file. Default: off.
-select-facets <facet-list>
   When doing a facet-based predict, this allows prediction of one or a few facets from the region
   file instead of all. Facets are specified by name in a comma-separated list. Default: predict all facets.
-feather-size <npixels>
   Set the size of the feathered facet boundaries. Setting this to zero will disable feathering.
   Default: 10% of the average facet dimensions, i.e., 1% of sqrt(width * height).
-gap-channel-division
   In case of irregular frequency spacing, this option can be used to not try and split channels
   to make the output channel bandwidth similar, but instead to split largest gaps first.
-channel-division-frequencies <list>
   Split the bandwidth at the specified frequencies (in Hz) before the normal bandwidth
   division is performed. This can e.g. be useful for imaging multiple bands with irregular
   number of channels.
-no-min-grid-resolution and -min-grid-resolution
   Perform prediction and inversion at the Nyquist resolution and upscale the image to the requested image
   size afterwards. This speeds up inversion and prediction considerably, but makes aliasing slightly worse.
   This effect is in most cases <1%. Default: on.
-make-psf
   Always make the psf, even when no cleaning is performed.
-make-psf-only
   Only make the psf, no images are made.
-skip-final-iteration
   Skip the prediction-gridding round after finishing deconvolution. The final images may have slightly lower
   quality, but the model (images/list) is complete. This is therefore useful in self-calibration when the
   model image or model component list is used instead of the visibilities.
-visibility-weighting-mode [normal/squared/unit]
   Specify visibility weighting modi. Affects how the weights (normally) stored in
   WEIGHT_SPECTRUM column are applied. Useful for estimating e.g. EoR power spectra errors.
-baseline-averaging <size-in-wavelengths>
   Enable baseline-dependent averaging. The specified size is in number of wavelengths (i.e., uvw-units). One way
   to calculate this is with <baseline in nr. of lambdas> * 2pi * <acceptable integration in s> / (24*60*60).
-simulate-noise <stddev-in-jy>
   Will replace every visibility by a Gaussian distributed value with given standard deviation before imaging.
-simulate-baseline-noise <filename>
   Like -simulate-noise, but the stddevs are provided per baseline, in a text file
   with antenna1 and antenna2 indices and the stddev per line, separated by spaces, e.g. "0 1 3.14".
-idg-mode [cpu/gpu/hybrid]
   Sets the IDG mode. Default: cpu. Hybrid is recommended when a GPU is available.

  ** GRIDDER-SPECIFIC SETTINGS **
-wstack-nwlayers <nwlayers>
   Number of w-layers to use. Default: minimum suggested #w-layers for first MS.
-wstack-nwlayers-factor <factor>
   Use automatic calculation of the number of w-layers, but multiple that number by
   the given factor. This can e.g. be useful for increasing w-accuracy.
-wstack-nwlayers-for-size <width> <height>
   Use the minimum suggested w-layers for an image of the given size. Can e.g. be used to increase
   accuracy when predicting small part of full image.
-wstack-grid-mode <"nn", "kb" or "rect">
   Kernel and mode used for gridding: kb = Kaiser-Bessel (default with 7 pixels), nn = nearest
   neighbour (no kernel), more options: rect, kb-no-sinc, gaus, bn. Default: kb.
-wstack-kernel-size <size>
   Gridding antialiasing kernel size. Default: 7.
-wstack-oversampling <factor>
   Oversampling factor used during gridding. Default: 1023.
-wgridder-accuracy <value>
   Set the w-gridding accuracy. Default: 1e-4
   Useful range: 1e-2 to 1e-6
-wtowers-subgrid-size <value>
   Set w-towers subgrid size. Default: 256
-wtowers-kernel-size <value>
-wtowers-w-kernel-size <value>
-wtowers-padding <value>
-wtowers-w-padding <value>
   Gridding antialiasing kernel sizes and padding. Defaults: 8, 8, 1.5, 1.5.
-wtowers-accuracy <value>
   Set the w-towers accuracy for the purpose of w-tower height calculation. Default: 0
   When zero, w-towers will set it to the gridder's accuracy (depends on kernel size)
   Useful range: 1e-2 to 1e-4 (will fail if base accuracy of gridder is worse!)
-direct-ft-precision <float / double / ldouble>
   Set numerical precision of the direct Fourier transforming gridder: 32, 64 or 80-128 bit, respectively.
-compound-jobs
   Schedule compound gridding jobs which contain all facets for a single image.
-shared-facet-reads
   When parallel gridding with multiple facets read data only once per compound gridding job into a shared data buffer and share this buffer for the gridders of all facets within the job. Implicitly sets -compound-jobs.
-shared-facet-writes
   When parallel gridding with multiple facets, sum all predicted data from all facets in a compound gridding job in a single shared memory data buffer and then write this buffer once. This can be more efficient than having each facet write independently. Implicitly sets -compound-jobs.

  ** A-TERM GRIDDING **
-aterm-config <filename>
   Specify a parameter set describing how a-terms should be applied. Please refer to the documentation for
   details of the configuration file format. Applying a-terms is only possible when IDG is enabled.
-grid-with-beam
   Apply a-terms to correct for the primary beam. This is only possible when IDG is enabled.
-beam-aterm-update <seconds>
   Set the ATerm update time in seconds. The default is every 300 seconds.
   It also sets the interval over which to calculate the primary beam when using
   -apply-primary-beam when not gridding with the beam.
-aterm-kernel-size <double>
   Kernel size reserved for aterms by IDG.
-apply-facet-solutions <path-to-file> <name1[,name2]>
   Apply solutions from the provided (h5) file per facet when gridding facet based images.
   Provided file is assumed to be in H5Parm format.
   Filename is followed by a comma separated list of strings specifying which sol tabs from the provided H5Parm file are used.
-apply-time-frequency-smearing
   Takes time frequency smearing over the integration interval of the visibilities into account
   in the computation of the psf and when predicting visibilities. This only affects directions
   away from the phase centre, so this option only has an effect when
   the -dd-psf and/or the -facet-regions option is enabled.
-no-solution-directions-check
   Disable the check that requires the number of solution directions to be equal to the number of directions in the region
   file.
-scalar-visibilities
   Only read the visibilities as a single polarization (e.g. Stokes I). When imaging a single polarization and when the solutions
   are also scalar, this option may make IO faster. By default, all four correlated visibilities (e.g. xx, xy, yx, yy) are read
   when solutions (or beam gain) are applied, and the solutions are applied to those four.
-diagonal-visibilities
   Will read only diagonal visibilities (e.g. xx/yy) and apply solutions separately to these visibilities. This allows
   separate correction of XX and YY while only making Stokes I images, without needing all the visibilities.
-apply-facet-beam
   Apply beam gains to facet center when gridding facet based images or direction dependent psfs
-facet-beam-update <seconds>
   Set the facet beam update time in seconds. The default is every 120 seconds.
-save-aterms
   Output a fits file for every aterm update, containing the applied image for every station.

  ** DATA SELECTION OPTIONS **
-pol <list>
   Default: 'I'. Possible values: XX, XY, YX, YY, I, Q, U, V, RR, RL, LR or LL (case insensitive).
   It is allowed but not necessary to separate with commas, e.g.: 'xx,xy,yx,yy'.   Two or four polarizations can be joinedly cleaned (see '-joinpolarizations'), but
   this is not the default. I, Q, U and V polarizations will be directly calculated from
   the visibilities, which might require correction to get to real IQUV values. The
   'xy' polarization will output both a real and an imaginary image, which allows calculating
   true Stokes polarizations for those telescopes.
-interval <start-index> <end-index>
   Only image the given time interval. Indices specify the timesteps, end index is exclusive.
   Default: image all time steps.
-intervals-out <count>
   Number of intervals to image inside the selected global interval. Default: 1
-even-timesteps
   Only select even timesteps. Can be used together with -odd-timesteps to determine noise values.
-odd-timesteps
   Only select odd timesteps.
-channel-range <start-channel> <end-channel>
   Only image the given channel range. Indices specify channel indices, end index is exclusive.
   Default: image all channels.
-field <list>
   Image the given field id(s). A comma-separated list of field ids can be provided. When multiple
   fields are given, all fields should have the same phase centre. Specifying '-field all' will image
   all fields in the measurement set. Default: first field (id 0).
-spws <list>
   Selects only the spws given in the list. list should be a comma-separated list of integers. Default: all spws.
-data-column <column name>
   Default: CORRECTED_DATA if it exists, otherwise DATA will be used.
-model-column <column name>
   Column to which the predicted data is written. Default: MODEL_DATA.
-model-storage-manager <type>
   If a new model column needs to be written, create the model using this storage manager. Supported types:
   "default", "stokes-i", "sisco", "sisco-stokes-i" and "sisco-diagonal".
-maxuvw-m <meters>
-minuvw-m <meters>
   Set the min/max baseline distance in meters.
-maxuv-l <lambda>
-minuv-l <lambda>
   Set the min/max uv distance in lambda.
-maxw <percentage>
   Do not grid visibilities with a w-value higher than the given percentage of the max w, to save speed.
   Default: grid everything

  ** DECONVOLUTION OPTIONS **
-niter <niter>
   Maximum number of clean iterations to perform. Default: 0 (=no cleaning)
-nmiter <nmiter>
   Maximum number of major clean (inversion/prediction) iterations. Default: 12.   A value of 0 means no limit.
-auto-threshold <sigma>
   Relative clean threshold. Estimate noise level using a robust estimator and stop at sigma x stddev.
-abs-threshold <threshold>
   Absolute stopping clean thresholding in Jy. The auto-threshold parameter should normally be preferred over
   -abs-threshold.
-auto-mask <sigma>
   Relative stopping threshold for the mask generation stage. Construct a mask from found components and when
   the threshold is reached, continue cleaning with the mask down to the normal threshold.
-abs-auto-mask <abs-threshold>
   Absolute stopping threshold for the mask generation stage. See -auto-mask.
-auto-mask-nmiter <max iterations>
   Limit for the number of major iterations after having reached the auto-mask threshold. Default: 2.
-local-rms
   Instead of using a single RMS for auto thresholding/masking, use a spatially varying
   RMS image.
-local-rms-strength <strength>
   A value between 0 and (normally) 1 that balances the effect of local RMS: a value of zero turns local RMS off,
   whereas a value of 1 uses the local RMS directly to flatten the noise in the image. Default: 1.
-local-rms-window
   Size of window for creating the RMS background map, in number of PSFs. Default: 25 psfs.
-local-rms-method
   Either 'rms' (default, uses sliding window RMS) or 'rms-with-min' (use max(window rms, 0.3 x window min)).
-gain <gain>
   Cleaning gain: Ratio of peak that will be subtracted in each iteration. Default: 0.1
-mgain <gain>
   Cleaning gain for major iterations: Ratio of peak that will be subtracted in each major
   iteration. To use major iterations, 0.85 is a good value. Default: 1.0
-mgain-boosting <boost value>
   Values higher than 1 will cause a higher mgain value in the first two iterations. The first
   iterations uses mgain' = 1 - (1 - mgain) ^ boost_value, the second iteration uses half the boost.
   Default: 1.0
-major-iteration-mode <single/dual/full>
   Alters the behaviour of major iterations when using auto-masking. In single mode, every iteration
   ends once the mgain is reached. In dual mode, during the mask-creation stage, a second major iteration
   is started in which the so-far constructed mask is used to constrain the cleaning. Full mode is
   like dual, but ignores mgain in the repeated iteration. Dual was found to be a good average strategy,
   but can occasionally be too aggressive. If cleaning diverges, single is recommended. Default: dual.
-join-polarizations
   Perform deconvolution by searching for peaks in the sum of squares of the polarizations,
   but subtract components from the individual images. Only possible when imaging two or four Stokes
   or linear parameters. Default: off.
-link-polarizations <pollist>
   Links all polarizations to be cleaned from the given list: components are found in the
   given list, but cleaned from all polarizations.
-join-channels
   Perform deconvolution by searching for peaks in the MF image,
but subtract components from individual channels.
   This will turn on mf-weighting by default. Default: off.
-component-optimization <mode>
   Optimization algorithm for determining component levels after the auto mask threshold has been reached.
   Options: clean, gradient-descent, linear-solver.
-spectral-correction <reffreq> <term list>
   Enable correction of the given spectral function inside deconvolution.
   This can e.g. avoid downweighting higher frequencies because of
   reduced flux density. 1st term is total flux, 2nd is si, 3rd curvature, etc.
   Example: -spectral-correction 150e6 83.084,-0.699,-0.110
-no-fast-subminor
   Do not use the subminor loop optimization during cleaning. Default: use the optimization.
-multiscale
   Clean on different scales. Default: off.
   This parameter invokes the optimized multiscale algorithm published by Offringa & Smirnov (2017).
-multiscale-scale-bias
   Parameter to prevent cleaning small scales in the large-scale iterations. A lower
   bias will give more focus to larger scales. Default: 0.6
-multiscale-max-scales <n>
   Set the maximum number of scales that WSClean should use in multiscale cleaning.
   Only relevant when -multiscale-scales is not set. Default: unlimited.
-multiscale-scales <comma-separated list of sizes in pixels>
   Sets a list of scales to use in multi-scale cleaning. If unset, WSClean will select the delta
   (zero) scale, scales starting at four times the synthesized PSF, and increase by a factor of
   two until the maximum scale is reached or the maximum number of scales is reached.
   Example: -multiscale-scales 0,5,12.5
-multiscale-shape <shape>
   Sets the shape function used during multi-scale clean. Either 'tapered-quadratic' (default) or 'gaussian'.
-multiscale-gain <gain>
   Size of step made in the subminor loop of multi-scale. Default currently 0.2, but shows sign of instability.
   A value of 0.1 might be more stable.
-multiscale-convolution-padding <padding>
   Size of zero-padding for convolutions during the multi-scale cleaning. Default: 1.1
-rm-deconvolution
   Uses the RM deconvolution algorithm that performs peak finding in RM space.
-asp
   Use the adaptive scale pixel algorithm.
-python-deconvolution <filename>
   Run a custom deconvolution algorithm written in Python. See manual
   for the interface.
-iuwt
   Use the IUWT deconvolution algorithm.
-iuwt-snr-test / -no-iuwt-snr-test
   Stop (/do not stop) IUWT when the SNR decreases. This might help limitting divergence, but can
   occasionally also stop the algorithm too early. Default: no SNR test.
-moresane-ext <location>
   Use the MoreSane deconvolution algorithm, installed at the specified location.
-moresane-arg <arguments>
   Pass the specified arguments to moresane. Note that multiple parameters have to be
   enclosed in quotes.
-moresane-sl <sl1,sl2,...>
   MoreSane --sigmalevel setting for each major loop iteration. Useful to start at high
   levels and go down with subsequent loops, e.g. 20,10,5
-save-source-list
   Saves the found clean components as a BBS/DP3 text sky model. This parameter
   enables Gaussian shapes during multi-scale cleaning (-multiscale-shape gaussian).
-clean-border <percentage>
   Set the border size in which no cleaning is performed, in percentage of the width/height of the image.
   With an image size of 1000 and clean border of 1%, each border is 10 pixels. Default: 0%
-fits-mask <mask>
   Use the specified fits-file as mask during cleaning.
-multiscale-fits-mask <scalemask>
   Use the specified fits-file as per-scale mask during multi-scale cleaning. The n'th bit of a pixel
   value allows the n'th scale at that pixel. Uses about one byte of memory per pixel per scale in use.
-casa-mask <mask>
   Use the specified CASA mask as mask during cleaning.
-horizon-mask <distance>
   Use a mask that avoids cleaning emission beyond the horizon. Distance is an angle (e.g. "5deg")
   that (when positive) decreases the size of the mask to stay further away from the horizon.
-no-negative
   Do not allow negative components during cleaning. Not the default.
-negative
   Default on: opposite of -nonegative.
-stop-negative
   Stop on negative components. Not the default.
-fit-spectral-pol <nterms>
   Fit a polynomial over frequency to each clean component. This has only effect
   when the channels are joined with -join-channels.
-fit-spectral-log-pol <nterms>
   Like fit-spectral-pol, but fits a logarithmic polynomial over frequency instead.
-fit-rm
   Fits each spectrum to a wavelength-squared sinusodial signal, thereby performing RM synthesis
   during cleaning. This option only works when imaging the Stokes Q and U polarizations.
-force-spectrum <fitsfile>
   Uses the FITS file to force spectral indices (or other/more terms) during the deconvolution.
-deconvolution-channels <nchannels>
   Decrease the number of channels as specified by -channels-out to the given number for
   deconvolution. Only possible in combination with one of the -fit-spectral options.
   Proper residuals/restored images will only be returned when mgain < 1.
-squared-channel-joining
   Use with -join-channels to perform peak finding in the sum of squared values over
   channels, instead of the normal sum. This is useful for imaging QU polarizations
   with non-zero rotation measures, for which the normal sum is insensitive.
-parallel-deconvolution <maxsize>
   Deconvolve subimages in parallel. Subimages will be at most of the given size.
-deconvolution-threads <n>
   Number of threads to use during deconvolution. On machines with a large nr of cores, this may be used to decrease the memory usage.
   If not specified, the number of threads during deconvolution is controlled with the -j option.
  ** SKY MODEL DRAWING OPTIONS**
-draw-model <input model>
   Create a FITS image from a sky model, provided in the BBS/DP3 text format. Use -name to specify the prefix of the output image(s).
-draw-centre <ra> <dec>
  Draw the sky model at the given phase centre. Takes precedent over observation phase centre, if a MS is provided.
-draw-frequencies <central frequency> <bandwidth>
   Sets the central fequency and bandwidth of the image that is to be rendered (in Hz).
-sinc-window-size <window size in pixels>
   Sinc convolution window size (in pixels). Default: 127.
-draw-spectral-terms <nterms>
   Number of spectral terms to draw; for each term a seperate image will be rendered. Defaults to 1, to only draw the first term image.
-restore <input residual> <input model> <output image>
   Restore the model image onto the residual image and save it in output image. By
   default, the beam parameters are read from the residual image. If this parameter
   is given, wsclean will do the restoring and then exit: no cleaning is performed.
-restore-list <input residual> <input list> <output image>
   Restore a source list onto the residual image and save it in output image. Except
   for the model input format, this parameter behaves equal to -restore.
-beam-size <arcsec>
   Set a circular beam size (FWHM) in arcsec for restoring the clean components. This is
   the same as -beam-shape <size> <size> 0.
-beam-shape <maj in arcsec> <min in arcsec> <position angle in deg>
   Set the FWHM beam shape for restoring the clean components. Defaults units for maj and min are arcsec, and
   degrees for PA. Can be overriden, e.g. '-beam-shape 1amin 1amin 3deg'. Default: shape of PSF.
-fit-beam
   Determine beam shape by fitting the PSF (default if PSF is made).
-no-fit-beam
   Do not determine beam shape from the PSF.
-beam-fitting-size <factor>
   Use a fitting box the size of <factor> times the theoretical beam size for fitting a Gaussian to the PSF.
-fit-beam-with-negatives / -fit-beam-without-negatives
   Include or don't include negative values when fitting a Gaussian to the PSF. Default: with negatives.
-theoretic-beam
   Write the beam in output fits files as calculated from the longest projected baseline.
   This method results in slightly less accurate beam size/integrated fluxes, but provides a beam size
   without making the PSF for quick imaging. Default: off.
-circular-beam
   Force the beam to be circular: bmin will be set to bmaj.
-elliptical-beam
   Allow the beam to be elliptical. Default.

For detailed help, check the WSClean website: https://wsclean.readthedocs.io/ .
)";
}

std::vector<std::string> ParseStringList(const char* param) {
  std::vector<std::string> list;
  boost::split(list, param, [](char c) { return c == ','; });
  return list;
}

size_t ParseSizeT(const char* param, const char* name) {
  char* endptr;
  errno = 0;
  long v = strtol(param, &endptr, 0);
  if (*endptr == 'g' || *endptr == 'G') {
    v *= 1024 * 1024 * 1024;
    ++endptr;
  } else if (*endptr == 'm' || *endptr == 'M') {
    v *= 1024 * 1024;
    ++endptr;
  } else if (*endptr == 'k' || *endptr == 'K') {
    v *= 1024;
    ++endptr;
  }
  if (*endptr != 0 || endptr == param || errno != 0) {
    std::ostringstream msg;
    msg << "Could not parse value '" << param << "' for parameter -" << name << " to an integer";
    throw std::runtime_error(msg.str());
  }
  if (v < 0) {
    std::ostringstream msg;
    msg << "Invalid value (" << v << ") for parameter -" << name;
    throw std::runtime_error(msg.str());
  }
  return v;
}

size_t ParseSizeT(const char* param, const std::string& name) {
  return ParseSizeT(param, name.c_str());
}

double ParseDouble(const char* param, const char* name) {
  char* endptr;
  const double v = std::strtod(param, &endptr);
  if (*endptr != 0 || endptr == param || !std::isfinite(v)) {
    std::ostringstream msg;
    msg << "Could not parse value '" << param << "' for parameter -" << name
        << " to a (double-precision) floating point value";
    throw std::runtime_error(msg.str());
  }
  return v;
}

double ParseDouble(const char* param, double lowerLimit, const char* name, bool inclusive = true) {
  const double v = ParseDouble(param, name);
  if (v < lowerLimit || (v <= lowerLimit && !inclusive)) {
    std::ostringstream msg;
    msg << "Parameter value for -" << name << " was " << v << " but ";
    if (inclusive)
      msg << "is not allowed to be smaller than " << lowerLimit;
    else
      msg << "has to be larger than " << lowerLimit;
    throw std::runtime_error(msg.str());
  }
  return v;
}

}  // namespace

bool CommandLine::ParseWithoutValidation(WSClean& wsclean, int argc, const char* argv[],
                                         bool is_slave, bool use_in_memory_data,
                                         std::string_view prefix_name) {
  if (argc < 2) {
    if (!is_slave) {
      PrintHeader();
      PrintHelp();
    }
    return false;
  }

  Settings& settings = wsclean.GetSettings();
  settings.in_memory_data = use_in_memory_data;

  int argi = 1;
  bool mfWeighting = false, noMFWeighting = false, dryRun = false;
  std::optional<double> atermKernelSize;
  Logger::SetVerbosity(aocommon::LogVerbosityLevel::kNormal);
  while (argi < argc && argv[argi][0] == '-') {
    const std::string param = argv[argi][1] == '-' ? (&argv[argi][2]) : (&argv[argi][1]);
    if (param == "version") {
      if (!is_slave) {
        PrintHeader(true);
#ifdef HAVE_EVERYBEAM
        Logger::Info << "EveryBeam is available.\n";
#endif
#ifdef HAVE_IDG
        Logger::Info << "IDG is available.\n";
#endif
        Logger::Info << "WGridder is available.\n";
#ifdef BUILD_WTOWERS
        Logger::Info << "W-Towers is available.\n";
#endif
      }
      return false;
    } else if (param == "help") {
      if (!is_slave) {
        PrintHeader();
        PrintHelp();
      }
      return false;
    } else if (param == "quiet") {
      Logger::SetVerbosity(aocommon::LogVerbosityLevel::kQuiet);
    } else if (param == "v" || param == "verbose") {
      Logger::SetVerbosity(aocommon::LogVerbosityLevel::kVerbose);
    } else if (param == "log-time") {
      Logger::SetLogTime(true);
    } else if (param == "temp-dir") {
      IncArgi(argi, argc);
      settings.temporary_directory = argv[argi];
    } else if (param == "node-local-temp-dir") {
      IncArgi(argi, argc);
      settings.node_local_temporary_directory = argv[argi];
    } else if (param == "save-weights") {
      settings.is_weight_image_saved = true;
    } else if (param == "save-uv") {
      settings.is_uv_image_saved = true;
    } else if (param == "reuse-psf") {
      IncArgi(argi, argc);
      settings.reuse_psf = true;
      settings.reuse_psf_prefix = argv[argi];
    } else if (param == "reuse-dirty") {
      IncArgi(argi, argc);
      settings.reuse_dirty = true;
      settings.reuse_dirty_prefix = argv[argi];
    } else if (param == "predict") {
      settings.mode = Settings::PredictMode;
    } else if (param == "continue") {
      settings.continued_run = true;
      // Always make a PSF -- otherwise no beam size is available for
      // restoring the existing model.
      settings.make_psf = true;
    } else if (param == "subtract-model") {
      settings.subtract_model = true;
    } else if (param == "size") {
      IncArgi(argi, argc);
      settings.trimmed_image_width = ParseSizeT(argv[argi], "size");
      IncArgi(argi, argc);
      settings.trimmed_image_height = ParseSizeT(argv[argi], "size");
    } else if (param == "padding") {
      IncArgi(argi, argc);
      settings.image_padding = ParseDouble(argv[argi], 1.0, "padding");
    } else if (param == "scale") {
      IncArgi(argi, argc);
      settings.pixel_scale_x = Angle::Parse(argv[argi], "scale parameter", Angle::kDegrees);
      settings.pixel_scale_y = settings.pixel_scale_x;
    }
    // == w-stacking-specific parameters ==
    else if (param == "nwlayers" || param == "wstack-nwlayers") {
      CheckDeprecated(is_slave, param, "wstack-nwlayers");
      IncArgi(argi, argc);
      settings.n_w_layers = ParseSizeT(argv[argi], param);
    } else if (param == "nwlayers-factor" || param == "wstack-nwlayers-factor") {
      CheckDeprecated(is_slave, param, "wstack-nwlayers-factor");
      IncArgi(argi, argc);
      settings.n_w_layers_factor = ParseDouble(argv[argi], 0.0, "nwlayers-factor", false);
    } else if (param == "nwlayers-for-size" || param == "wstack-nwlayers-for-size") {
      CheckDeprecated(is_slave, param, "wstack-nwlayers-for-size");
      IncArgi(argi, argc);
      settings.width_for_nw_calculation = ParseSizeT(argv[argi], param);
      IncArgi(argi, argc);
      settings.height_for_nw_calculation = ParseSizeT(argv[argi], param);
    } else if (param == "grid-mode" || param == "wstack-grid-mode") {
      CheckDeprecated(is_slave, param, "wstack-grid-mode");
      IncArgi(argi, argc);
      std::string gridModeStr = argv[argi];
      boost::to_lower(gridModeStr);
      if (gridModeStr == "kb" || gridModeStr == "kaiserbessel" || gridModeStr == "kaiser-bessel")
        settings.grid_mode = GriddingKernelMode::KaiserBessel;
      else if (gridModeStr == "bn")
        settings.grid_mode = GriddingKernelMode::BlackmanNuttall;
      else if (gridModeStr == "bh")
        settings.grid_mode = GriddingKernelMode::BlackmanHarris;
      else if (gridModeStr == "gaus")
        settings.grid_mode = GriddingKernelMode::Gaussian;
      else if (gridModeStr == "rect")
        settings.grid_mode = GriddingKernelMode::Rectangular;
      else if (gridModeStr == "kb-no-sinc")
        settings.grid_mode = GriddingKernelMode::KaiserBesselWithoutSinc;
      else if (gridModeStr == "nn" || gridModeStr == "nearestneighbour")
        settings.grid_mode = GriddingKernelMode::NearestNeighbour;
      else
        throw std::runtime_error(
            "Invalid gridding mode: should be either kb (Kaiser-Bessel), nn "
            "(NearestNeighbour), bn, bh, gaus, kb-no-sinc or rect");
    } else if (param == "kernel-size" || param == "wstack-kernel-size") {
      CheckDeprecated(is_slave, param, "wstack-kernel-size");
      IncArgi(argi, argc);
      settings.antialiasing_kernel_size = ParseSizeT(argv[argi], "wstack-kernel-size");
    } else if (param == "oversampling" || param == "wstack-oversampling") {
      CheckDeprecated(is_slave, param, "wstack-oversampling");
      IncArgi(argi, argc);
      settings.over_sampling_factor = ParseSizeT(argv[argi], param);
    }
    // == End of gridder specific settings ==
    else if (param == "gain") {
      IncArgi(argi, argc);
      settings.deconvolution_gain = ParseDouble(argv[argi], 0.0, "gain", false);
    } else if (param == "mgain") {
      IncArgi(argi, argc);
      settings.deconvolution_m_gain = ParseDouble(argv[argi], 0.0, "mgain");
    } else if (param == "mgain-boosting") {
      IncArgi(argi, argc);
      settings.deconvolution_boosting = ParseDouble(argv[argi], 0.0, "mgain-boosting", false);
    } else if (param == "major-iteration-mode") {
      IncArgi(argi, argc);
      const std::string_view mode(argv[argi]);
      if (mode == "single")
        settings.major_iteration_strategy = radler::MajorIterationStrategy::kNormal;
      else if (mode == "dual")
        settings.major_iteration_strategy = radler::MajorIterationStrategy::kDual;
      else if (mode == "full")
        settings.major_iteration_strategy = radler::MajorIterationStrategy::kFull;
      else
        throw std::runtime_error("Invalid major iteration strategy specified: " +
                                 std::string(mode));
    } else if (param == "niter") {
      IncArgi(argi, argc);
      settings.deconvolution_iteration_count = ParseSizeT(argv[argi], "niter");
    } else if (param == "nmiter") {
      IncArgi(argi, argc);
      settings.major_iteration_count = ParseSizeT(argv[argi], "nmiter");
    } else if (param == "threshold" || param == "abs-threshold") {
      CheckDeprecated(is_slave, param, "abs-threshold");
      IncArgi(argi, argc);
      settings.absolute_deconvolution_threshold =
          FluxDensity::Parse(argv[argi], "absolute threshold parameter", FluxDensity::kJansky);
    } else if (param == "auto-threshold") {
      IncArgi(argi, argc);
      settings.auto_deconvolution_threshold_sigma = ParseDouble(argv[argi], 0.0, "auto-threshold");
    } else if (param == "auto-mask") {
      IncArgi(argi, argc);
      settings.auto_mask_sigma = ParseDouble(argv[argi], 0.0, "auto-mask");
    } else if (param == "abs-auto-mask") {
      IncArgi(argi, argc);
      settings.absolute_auto_mask_threshold =
          FluxDensity::Parse(argv[argi], "absolute threshold parameter", FluxDensity::kJansky);
    } else if (param == "auto-mask-nmiter") {
      IncArgi(argi, argc);
      settings.major_auto_mask_iterations = ParseSizeT(argv[argi], "auto-mask-nmiter");
    } else if (param == "local-rms") {
      settings.local_rms_method = radler::LocalRmsMethod::kRmsWindow;
    } else if (param == "local-rms-strength") {
      IncArgi(argi, argc);
      settings.local_rms_strength = ParseDouble(argv[argi], 0.0, "local-rms-strength");
    } else if (param == "local-rms-window") {
      IncArgi(argi, argc);
      settings.local_rms_method = radler::LocalRmsMethod::kRmsWindow;
      settings.local_rms_window = ParseDouble(argv[argi], 0.0, "local-rms-window", false);
    } else if (param == "local-rms-image") {
      IncArgi(argi, argc);
      settings.local_rms_method = radler::LocalRmsMethod::kRmsWindow;
      settings.local_rms_image = argv[argi];
    } else if (param == "local-rms-method") {
      IncArgi(argi, argc);
      const std::string method = argv[argi];
      if (method == "rms")
        settings.local_rms_method = radler::LocalRmsMethod::kRmsWindow;
      else if (method == "rms-with-min")
        settings.local_rms_method = radler::LocalRmsMethod::kRmsAndMinimumWindow;
      else
        throw std::runtime_error("Unknown RMS background method specified");
    } else if (param == "data-column") {
      IncArgi(argi, argc);
      settings.data_column_name = argv[argi];
    } else if (param == "model-column") {
      IncArgi(argi, argc);
      settings.model_column_name = argv[argi];
    } else if (param == "model-storage-manager") {
      IncArgi(argi, argc);
      settings.model_storage_manager = schaapcommon::reordering::GetStorageManagerType(argv[argi]);
    } else if (param == "pol") {
      IncArgi(argi, argc);
      settings.polarizations = aocommon::polarization::ParseList(argv[argi]);
    } else if (param == "beam-model") {
      IncArgi(argi, argc);
      std::string beamModel = argv[argi];
      boost::to_upper(beamModel);
#ifdef HAVE_EVERYBEAM
      // EveryBeam knows which models it has, so that new models can be used without a change
      // here. It throws for a model that it does not have.
      try {
        everybeam::ElementResponseModelFromString(argv[argi]);
      } catch (const std::runtime_error& e) {
        throw std::runtime_error("Invalid -beam-model: " + std::string(e.what()));
      }
#endif
      settings.beam_model = beamModel;
    } else if (param == "beam-mode") {
      IncArgi(argi, argc);
      std::string beamMode = argv[argi];
      boost::to_upper(beamMode);
      if (beamMode == "ARRAY_FACTOR" || beamMode == "ELEMENT" || beamMode == "FULL") {
        settings.beam_mode = beamMode;
      } else {
        throw std::runtime_error(
            "Invalid beam-mode: should be either array_factor, element or full "
            "(case insensitive)");
      }
    } else if (param == "beam-normalisation-mode") {
      IncArgi(argi, argc);
      std::string beamNormalisationMode = argv[argi];
      boost::to_upper(beamNormalisationMode);
      if (beamNormalisationMode == "NONE" || beamNormalisationMode == "PREAPPLIED" ||
          beamNormalisationMode == "AMPLITUDE" || beamNormalisationMode == "FULL") {
        settings.beam_normalisation_mode = beamNormalisationMode;
      } else {
        throw std::runtime_error(
            "Invalid beam-normalisation-mode: should be either none, "
            "preapplied, amplitude or full "
            "(case insensitive)");
      }
    } else if (param == "apply-primary-beam") {
      settings.apply_primary_beam = true;
    } else if (param == "reuse-primary-beam") {
      settings.reuse_primary_beam = true;
    } else if (param == "use-differential-lofar-beam") {
      // pre_applied_or_full is the beam normalisation mode
      // that implements the behaviour of
      // the old use_differential_beam option of EveryBeam
      settings.beam_normalisation_mode = "preapplied_or_full";
    } else if (param == "primary-beam-limit") {
      IncArgi(argi, argc);
      settings.primary_beam_limit = ParseDouble(argv[argi], 0.0, "primary-beam-limit");
    } else if (param == "mwa-path") {
      IncArgi(argi, argc);
      settings.mwa_path = argv[argi];
    } else if (param == "dry-run") {
      dryRun = true;
    } else if (param == "save-psf-pb") {
      settings.save_psf_pb = true;
    } else if (param == "pb-grid-size") {
      IncArgi(argi, argc);
      settings.primary_beam_grid_size = ParseSizeT(argv[argi], "pb-grid-size");
    } else if (param == "dd-psf-grid") {
      IncArgi(argi, argc);
      settings.dd_psf_grid_width = ParseSizeT(argv[argi], "dd-psf-grid");
      IncArgi(argi, argc);
      settings.dd_psf_grid_height = ParseSizeT(argv[argi], "dd-psf-grid");
    } else if (param == "negative") {
      settings.allow_negative_components = true;
    } else if (param == "no-negative") {
      settings.allow_negative_components = false;
    } else if (param == "stop-negative") {
      settings.stop_on_negative_components = true;
    } else if (param == "python-deconvolution") {
      IncArgi(argi, argc);
      settings.algorithm_type = radler::AlgorithmType::kPython;
      settings.python_deconvolution_filename = argv[argi];
      settings.deconvolution_iteration_count =
          std::max(size_t{1}, settings.deconvolution_iteration_count);
    } else if (param == "iuwt") {
      settings.algorithm_type = radler::AlgorithmType::kIuwt;
      // Currently (WSClean 1.9, 2015-08-19) IUWT deconvolution
      // seems not to work when allowing negative components. The algorithm
      // becomes unstable. Hence, turn negative components off.
      settings.allow_negative_components = false;
    } else if (param == "iuwt-snr-test") {
      settings.iuwt_snr_test = true;
    } else if (param == "no-iuwt-snr-test") {
      settings.iuwt_snr_test = false;
    } else if (param == "moresane-ext") {
      IncArgi(argi, argc);
      settings.algorithm_type = radler::AlgorithmType::kMoreSane;
      settings.more_sane_location = argv[argi];
    } else if (param == "moresane-arg") {
      IncArgi(argi, argc);
      settings.more_sane_args = argv[argi];
    } else if (param == "moresane-sl") {
      IncArgi(argi, argc);
      settings.more_sane_sigma_levels = NumberList::ParseDoubleList(argv[argi]);
    } else if (param == "make-psf") {
      settings.make_psf = true;
    } else if (param == "make-psf-only") {
      settings.make_psf_only = true;
    } else if (param == "skip-final-iteration") {
      settings.skip_final_iteration = true;
    } else if (param == "name") {
      IncArgi(argi, argc);
      settings.prefix_name = argv[argi];
    } else if (param == "min-grid-resolution" || param == "small-inversion") {
      CheckDeprecated(is_slave, param, "min-grid-resolution");
      settings.min_grid_resolution = true;
    } else if (param == "no-min-grid-resolution" || param == "no-small-inversion") {
      CheckDeprecated(is_slave, param, "no-min-grid-resolution");
      settings.min_grid_resolution = false;
    } else if (param == "interval") {
      IncArgi(argi, argc);
      settings.start_timestep = ParseSizeT(argv[argi], "interval");
      IncArgi(argi, argc);
      settings.end_timestep = ParseSizeT(argv[argi], "interval");
    } else if (param == "intervals-out") {
      IncArgi(argi, argc);
      settings.intervals_out = atoi(argv[argi]);
    } else if (param == "even-timesteps") {
      settings.even_odd_timesteps = MSSelection::kEvenTimesteps;
    } else if (param == "odd-timesteps") {
      settings.even_odd_timesteps = MSSelection::kOddTimesteps;
    } else if (param == "channel-range") {
      IncArgi(argi, argc);
      settings.start_channel = ParseSizeT(argv[argi], "channel-range");
      IncArgi(argi, argc);
      settings.end_channel = ParseSizeT(argv[argi], "channel-range");
    } else if (param == "shift") {
      settings.has_shift = true;
      IncArgi(argi, argc);
      settings.shift_ra = aocommon::RaDecCoord::ParseRA(argv[argi]);
      IncArgi(argi, argc);
      settings.shift_dec = aocommon::RaDecCoord::ParseDec(argv[argi]);
    } else if (param == "correct-pa") {
      settings.correct_pa = true;
    } else if (param == "no-correct-pa") {
      settings.correct_pa = false;
    } else if (param == "pol-ref-direction") {
      IncArgi(argi, argc);
      const double ra = aocommon::RaDecCoord::ParseRA(argv[argi]);
      IncArgi(argi, argc);
      const double dec = aocommon::RaDecCoord::ParseDec(argv[argi]);
      settings.pol_ref_direction = {ra, dec};
    } else if (param == "channels-out") {
      IncArgi(argi, argc);
      settings.channels_out = ParseSizeT(argv[argi], "channels-out");
    } else if (param == "gap-channel-division") {
      settings.divide_channels_by_gaps = true;
    } else if (param == "channel-division-frequencies") {
      IncArgi(argi, argc);
      settings.divide_channel_frequencies = NumberList::ParseDoubleList(argv[argi]);
    } else if (param == "facet-regions") {
      IncArgi(argi, argc);
      settings.facet_region_filename = argv[argi];
    } else if (param == "select-facets") {
      IncArgi(argi, argc);
      settings.selected_facets = ParseStringList(argv[argi]);
    } else if (param == "feather-size") {
      IncArgi(argi, argc);
      settings.feather_size = ParseSizeT(argv[argi], "feather-size");
    } else if (param == "join-polarizations") {
      settings.joined_polarization_deconvolution = true;
    } else if (param == "link-polarizations") {
      IncArgi(argi, argc);
      settings.joined_polarization_deconvolution = true;
      settings.linked_polarizations = aocommon::polarization::ParseList(argv[argi]);
    } else if (param == "join-channels") {
      settings.joined_frequency_deconvolution = true;
    } else if (param == "component-optimization") {
      IncArgi(argi, argc);
      const std::string mode = boost::to_lower_copy(std::string(argv[argi]));
      if (mode == "clean")
        settings.component_optimization_algorithm = radler::OptimizationAlgorithm::kClean;
      else if (mode == "linear-solver")
        settings.component_optimization_algorithm =
            radler::OptimizationAlgorithm::kLinearEquationSolver;
      else if (mode == "gradient-descent")
        settings.component_optimization_algorithm = radler::OptimizationAlgorithm::kGradientDescent;
      else
        throw std::runtime_error("Invalid value for component-optimization: " + mode);
    } else if (param == "mf-weighting" || param == "mfs-weighting") {
      mfWeighting = true;
      // mfs was renamed to mf in wsclean 2.7
      CheckDeprecated(is_slave, param, "mf-weighting");
    } else if (param == "no-mf-weighting" || param == "no-mfs-weighting") {
      noMFWeighting = true;
      // mfs was renamed to mf in wsclean 2.7
      CheckDeprecated(is_slave, param, "no-mf-weighting");
    } else if (param == "spectral-correction") {
      IncArgi(argi, argc);
      settings.spectral_correction_frequency =
          ParseDouble(argv[argi], 0.0, "spectral-correction", false);
      IncArgi(argi, argc);
      aocommon::UVector<double> list = NumberList::ParseDoubleList(argv[argi]);
      settings.spectral_correction.assign(list.begin(), list.end());
    } else if (param == "taper-gaussian") {
      IncArgi(argi, argc);
      double taperBeamSize = Angle::Parse(argv[argi], "Gaussian taper", Angle::kArcseconds);
      settings.gaussian_taper_beam_size = taperBeamSize;
    } else if (param == "taper-edge") {
      IncArgi(argi, argc);
      settings.edge_taper_in_lambda = ParseDouble(argv[argi], 0.0, "taper-edge");
    } else if (param == "taper-edge-tukey") {
      IncArgi(argi, argc);
      settings.edge_tukey_taper_in_lambda = ParseDouble(argv[argi], 0.0, "taper-edge-tukey");
    } else if (param == "taper-tukey") {
      IncArgi(argi, argc);
      settings.tukey_taper_in_lambda = ParseDouble(argv[argi], 0.0, "taper-tukey");
    } else if (param == "taper-inner-tukey") {
      IncArgi(argi, argc);
      settings.tukey_inner_taper_in_lambda = ParseDouble(argv[argi], 0.0, "taper-inner-tukey");
    } else if (param == "use-weights-as-taper") {
      settings.use_weights_as_taper = true;
    } else if (param == "store-imaging-weights") {
      settings.write_imaging_weight_spectrum_column = true;
    } else if (param == "no-fast-subminor") {
      settings.use_sub_minor_optimization = false;
    } else if (param == "multiscale") {
      if (settings.algorithm_type == radler::AlgorithmType::kRmDeconvolution)
        settings.algorithm_type = radler::AlgorithmType::kMsRmDeconvolution;
      else
        settings.algorithm_type = radler::AlgorithmType::kMultiscale;
    } else if (param == "multiscale-gain") {
      IncArgi(argi, argc);
      settings.multiscale_gain = ParseDouble(argv[argi], 0.0, "multiscale-gain", false);
    } else if (param == "multiscale-scale-bias") {
      IncArgi(argi, argc);
      settings.multiscale_deconvolution_scale_bias =
          ParseDouble(argv[argi], 0.0, "multiscale-scale-bias", false);
    } else if (param == "multiscale-max-scales") {
      IncArgi(argi, argc);
      settings.multiscale_max_scales = ParseSizeT(argv[argi], "multiscale-max-scales");
    } else if (param == "multiscale-scales") {
      IncArgi(argi, argc);
      settings.multiscale_scale_list = NumberList::ParseDoubleList(argv[argi]);
    } else if (param == "multiscale-shape") {
      IncArgi(argi, argc);
      std::string shape = argv[argi];
      if (shape == "tapered-quadratic")
        settings.multiscale_shape_function = radler::MultiscaleShape::kTaperedQuadraticShape;
      else if (shape == "gaussian")
        settings.multiscale_shape_function = radler::MultiscaleShape::kGaussianShape;
      else
        throw std::runtime_error("Unknown multiscale shape function given");
    } else if (param == "multiscale-convolution-padding") {
      IncArgi(argi, argc);
      settings.multiscale_convolution_padding =
          ParseDouble(argv[argi], 1.0, "multiscale-convolution-padding");
    } else if (param == "no-multiscale-fast-subminor") {
      // Deprecated July 2026
      Deprecated(is_slave, param, "no-fast-subminor");
      settings.use_sub_minor_optimization = false;
    } else if (param == "rm-deconvolution") {
      if (settings.algorithm_type == radler::AlgorithmType::kMultiscale)
        settings.algorithm_type = radler::AlgorithmType::kMsRmDeconvolution;
      else
        settings.algorithm_type = radler::AlgorithmType::kRmDeconvolution;
      settings.spectral_fitting_mode = schaapcommon::fitters::SpectralFittingMode::kRotationMeasure;
    } else if (param == "asp") {
      settings.algorithm_type = radler::AlgorithmType::kAdaptiveScalePixel;
    } else if (param == "weighting-rank-filter") {
      IncArgi(argi, argc);
      settings.rank_filter_level = ParseDouble(argv[argi], 0.0, "weighting-rank-filter");
    } else if (param == "weighting-rank-filter-size") {
      IncArgi(argi, argc);
      settings.rank_filter_size = ParseSizeT(argv[argi], "weighting-rank-filter-size");
    } else if (param == "save-source-list") {
      settings.save_source_list = true;
      settings.multiscale_shape_function = radler::MultiscaleShape::kGaussianShape;
    } else if (param == "clean-border") {
      IncArgi(argi, argc);
      settings.deconvolution_border_ratio = ParseDouble(argv[argi], 0.0, "clean-border") * 0.01;
    } else if (param == "fits-mask") {
      IncArgi(argi, argc);
      settings.fits_deconvolution_mask = argv[argi];
    } else if (param == "multiscale-fits-mask") {
      IncArgi(argi, argc);
      settings.fits_scales_mask = argv[argi];
    } else if (param == "casa-mask") {
      IncArgi(argi, argc);
      settings.casa_deconvolution_mask = argv[argi];
    } else if (param == "horizon-mask") {
      IncArgi(argi, argc);
      settings.horizon_mask = true;
      settings.horizon_mask_distance =
          Angle::Parse(argv[argi], "horizon mask distance", Angle::kDegrees);
    } else if (param == "fit-spectral-pol") {
      IncArgi(argi, argc);
      settings.spectral_fitting_mode = schaapcommon::fitters::SpectralFittingMode::kPolynomial;
      settings.spectral_fitting_terms = ParseSizeT(argv[argi], "fit-spectral-pol");
    } else if (param == "fit-spectral-log-pol") {
      IncArgi(argi, argc);
      settings.spectral_fitting_mode = schaapcommon::fitters::SpectralFittingMode::kLogPolynomial;
      settings.spectral_fitting_terms = ParseSizeT(argv[argi], "fit-spectral-log-pol");
    } else if (param == "fit-rm") {
      settings.spectral_fitting_mode = schaapcommon::fitters::SpectralFittingMode::kRotationMeasure;
      settings.spectral_fitting_terms = 1;
    } else if (param == "force-spectrum") {
      IncArgi(argi, argc);
      settings.forced_spectrum_filename = argv[argi];
    } else if (param == "deconvolution-channels") {
      IncArgi(argi, argc);
      settings.deconvolution_channel_count = ParseSizeT(argv[argi], "deconvolution-channels");
    } else if (param == "squared-channel-joining") {
      settings.squared_joins = true;
    } else if (param == "parallel-deconvolution") {
      IncArgi(argi, argc);
      settings.parallel_deconvolution_max_size = ParseSizeT(argv[argi], "parallel-deconvolution");
    } else if (param == "deconvolution-threads") {
      IncArgi(argi, argc);
      settings.parallel_deconvolution_max_threads = ParseSizeT(argv[argi], "deconvolution-threads");
    } else if (param == "field") {
      IncArgi(argi, argc);
      if (argv[argi] == std::string("all"))
        settings.field_ids.assign(1, MSSelection::kAllFields);
      else {
        aocommon::UVector<int> list = NumberList::ParseIntList(argv[argi]);
        settings.field_ids.assign(list.begin(), list.end());
      }
    } else if (param == "spws") {
      IncArgi(argi, argc);
      aocommon::UVector<int> list = NumberList::ParseIntList(argv[argi]);
      settings.spectral_windows.insert(list.begin(), list.end());
    } else if (param == "weight") {
      IncArgi(argi, argc);
      std::string weightArg = argv[argi];
      if (weightArg == "natural")
        settings.weight_mode = WeightMode(WeightClass::Natural);
      else if (weightArg == "uniform")
        settings.weight_mode = WeightMode(WeightClass::Uniform);
      else if (weightArg == "briggs") {
        IncArgi(argi, argc);
        settings.weight_mode = WeightMode::Briggs(ParseDouble(argv[argi], "weight briggs"));
      } else
        throw std::runtime_error("Unknown weighting mode specified");
    } else if (param == "super-weight") {
      IncArgi(argi, argc);
      settings.weight_mode.SetSuperWeight(ParseDouble(argv[argi], 0.0, "super-weight"));
    } else if (param == "draw-model") {
      settings.mode = Settings::DrawModelMode;
      IncArgi(argi, argc);
      settings.input_sky_model_filename = argv[argi];
    } else if (param == "draw-centre") {
      settings.use_manual_phase_centre = true;
      IncArgi(argi, argc);
      settings.drawn_phase_centre_ra = aocommon::RaDecCoord::ParseRA(argv[argi]);
      IncArgi(argi, argc);
      settings.drawn_phase_centre_dec = aocommon::RaDecCoord::ParseDec(argv[argi]);
    } else if (param == "draw-frequencies") {
      IncArgi(argi, argc);
      settings.drawn_sky_model_frequency = ParseDouble(argv[argi], "centre frequency");
      IncArgi(argi, argc);
      settings.drawn_sky_model_bandwidth = ParseDouble(argv[argi], "bandwidth");
    } else if (param == "sinc-window-size") {
      IncArgi(argi, argc);
      settings.sinc_window_size = ParseSizeT(argv[argi], "sinc window size");
    } else if (param == "draw-spectral-terms") {
      IncArgi(argi, argc);
      settings.drawn_spectral_term_count = ParseSizeT(argv[argi], "spectral terms");
    } else if (param == "restore" || param == "restore-list") {
      if (param == "restore")
        settings.mode = Settings::RestoreMode;
      else
        settings.mode = Settings::RestoreListMode;
      IncArgi(argi, argc);
      settings.restore_input = argv[argi];
      IncArgi(argi, argc);
      settings.restore_model = argv[argi];
      IncArgi(argi, argc);
      settings.restore_output = argv[argi];
    } else if (param == "beam-size") {
      IncArgi(argi, argc);
      double beam = Angle::Parse(argv[argi], "beam size", Angle::kArcseconds);
      settings.manual_beam_major_size = beam;
      settings.manual_beam_minor_size = beam;
      settings.manual_beam_pa = 0.0;
    } else if (param == "beam-shape") {
      IncArgi(argi, argc);
      settings.manual_beam_major_size =
          Angle::Parse(argv[argi], "beam shape, major axis", Angle::kArcseconds);
      IncArgi(argi, argc);
      settings.manual_beam_minor_size =
          Angle::Parse(argv[argi], "beam shape, minor axis", Angle::kArcseconds);
      IncArgi(argi, argc);
      settings.manual_beam_pa =
          Angle::Parse(argv[argi], "beam shape, position angle", Angle::kDegrees);
    } else if (param == "fit-beam") {
      settings.fitted_beam = true;
    } else if (param == "no-fit-beam") {
      settings.fitted_beam = false;
    } else if (param == "beam-fitting-size") {
      IncArgi(argi, argc);
      settings.beam_fitting_box_size = ParseDouble(argv[argi], 0.0, "beam-fitting-size", false);
    } else if (param == "theoretic-beam") {
      settings.theoretic_beam = true;
      settings.fitted_beam = false;
    } else if (param == "circular-beam") {
      settings.circular_beam = true;
    } else if (param == "elliptical-beam") {
      settings.circular_beam = false;
    } else if (param == "fit-beam-with-negatives") {
      settings.fit_beam_with_negatives = true;
    } else if (param == "fit-beam-without-negatives") {
      settings.fit_beam_with_negatives = false;
    } else if (param == "reuse-reordered") {
      settings.reuse_reorder = true;
      settings.force_reorder = true;
      settings.force_no_reorder = false;
    } else if (param == "save-reordered") {
      settings.save_reorder = true;
      settings.force_reorder = true;
      settings.force_no_reorder = false;
    } else if (param == "reorder") {
      settings.force_reorder = true;
      settings.force_no_reorder = false;
    } else if (param == "distributed-reorder") {
      settings.distributed_reorder = true;
    } else if (param == "no-reorder") {
      settings.force_no_reorder = true;
      settings.force_reorder = false;
    } else if (param == "in-memory") {
      settings.in_memory_data = true;
    } else if (param == "sort-ms") {
      settings.sort_ms_in_time = true;
    } else if (param == "update-model-required") {
      settings.model_update_required = true;
    } else if (param == "no-update-model-required") {
      settings.model_update_required = false;
    } else if (param == "j") {
      IncArgi(argi, argc);
      settings.thread_count = ParseSizeT(argv[argi], "j");
    } else if (param == "parallel-reordering") {
      IncArgi(argi, argc);
      settings.parallel_reordering = ParseSizeT(argv[argi], "parallel-reordering");
    } else if (param == "parallel-gridding") {
      IncArgi(argi, argc);
      settings.parallel_gridding = ParseSizeT(argv[argi], "parallel-gridding");
    } else if (param == "no-work-on-master") {
      settings.master_does_work = false;
    } else if (param == "channel-to-node") {
      IncArgi(argi, argc);
      const aocommon::UVector<int> list = NumberList::ParseIntList(argv[argi]);
      settings.channel_to_node.assign(list.begin(), list.end());
    } else if (param == "max-mpi-message-size") {
      IncArgi(argi, argc);
      settings.max_mpi_message_size = ParseSizeT(argv[argi], "max-mpi-message-size");
    } else if (param == "mem") {
      IncArgi(argi, argc);
      settings.mem_fraction = ParseDouble(argv[argi], 0.0, "mem", false) / 100.0;
    } else if (param == "abs-mem") {
      IncArgi(argi, argc);
      settings.abs_mem_limit = ParseDouble(argv[argi], 0.0, "abs-mem", false);
    } else if (param == "maxuvw-m") {
      IncArgi(argi, argc);
      settings.max_uvw_in_meters = ParseDouble(argv[argi], 0.0, "maxuvw-m", false);
    } else if (param == "minuvw-m") {
      IncArgi(argi, argc);
      settings.min_uvw_in_meters = ParseDouble(argv[argi], 0.0, "minuvw-m");
    } else if (param == "maxuv-l") {
      IncArgi(argi, argc);
      settings.max_uv_in_lambda = ParseDouble(argv[argi], 0.0, "maxuv-l", false);
    } else if (param == "minuv-l") {
      IncArgi(argi, argc);
      settings.min_uv_in_lambda = ParseDouble(argv[argi], 0.0, "minuv-l");
    } else if (param == "maxw") {
      // This was to test the optimization suggested in Tasse et al., 2013,
      // Appendix C.
      IncArgi(argi, argc);
      settings.w_limit = ParseDouble(argv[argi], 0.0, "maxw");
    } else if (param == "baseline-averaging") {
      IncArgi(argi, argc);
      settings.baseline_dependent_averaging_in_wavelengths =
          ParseDouble(argv[argi], 0.0, "baseline-averaging", false);
    } else if (param == "simulate-noise") {
      IncArgi(argi, argc);
      settings.simulate_noise = true;
      settings.simulated_noise_std_dev = ParseDouble(argv[argi], 0.0, "simulate-noise");
    } else if (param == "simulate-baseline-noise") {
      IncArgi(argi, argc);
      settings.simulate_noise = true;
      settings.simulated_baseline_noise_filename = argv[argi];
    } else if (param == "compound-jobs" || param == "compound-tasks") {
      CheckDeprecated(is_slave, param, "compound-jobs");
      settings.compound_jobs = true;
    } else if (param == "shared-facet-reads") {
      settings.compound_jobs = true;
      settings.shared_facet_reads = true;
    } else if (param == "shared-facet-writes") {
      settings.compound_jobs = true;
      settings.shared_facet_writes = true;
    } else if (param == "aterm-config") {
      IncArgi(argi, argc);
      settings.aterm_config_filename = argv[argi];
    } else if (param == "grid-with-beam") {
      settings.grid_with_beam = true;
    } else if (param == "beam-aterm-update") {
      IncArgi(argi, argc);
      double val = ParseDouble(argv[argi], 0.0, "beam-aterm-update");
      settings.beam_aterm_update_time = val;
      settings.primary_beam_update_time = std::max<size_t>(val, 1.0);
    } else if (param == "aterm-kernel-size") {
      IncArgi(argi, argc);
      atermKernelSize = ParseDouble(argv[argi], 0.0, "aterm-kernel-size");
    } else if (param == "apply-facet-solutions") {
      IncArgi(argi, argc);
      settings.facet_solution_files = ParseStringList(argv[argi]);
      IncArgi(argi, argc);
      settings.facet_solution_tables = ParseStringList(argv[argi]);
      if (settings.facet_solution_tables.size() > 2) {
        throw std::runtime_error(
            "List of solution tables (soltabs) should contain at most two "
            "entries.");
      }
    } else if (param == "no-solution-directions-check") {
      settings.solution_directions_check = false;
    } else if (param == "scalar-visibilities") {
      settings.visibility_read_mode = VisibilityReadMode::kScalar;
    } else if (param == "diagonal-solutions" || param == "diagonal-visibilities") {
      // Deprecated July 2024
      CheckDeprecated(is_slave, param, "diagonal-visibilities");
      settings.visibility_read_mode = VisibilityReadMode::kDiagonal;
    } else if (param == "apply-facet-beam") {
      settings.apply_facet_beam = true;
    } else if (param == "apply-time-frequency-smearing") {
      settings.apply_time_frequency_smearing = true;
    } else if (param == "facet-beam-update") {
      IncArgi(argi, argc);
      settings.facet_beam_update_time = ParseDouble(argv[argi], 0.0, "facet-beam-update");
    } else if (param == "save-aterms") {
      settings.save_a_terms = true;
    } else if (param == "visibility-weighting-mode") {
      IncArgi(argi, argc);
      std::string modeStr = argv[argi];
      boost::to_lower(modeStr);
      if (modeStr == "normal")
        settings.visibility_weighting_mode = VisibilityWeightingMode::NormalVisibilityWeighting;
      else if (modeStr == "squared")
        settings.visibility_weighting_mode = VisibilityWeightingMode::SquaredVisibilityWeighting;
      else if (modeStr == "unit")
        settings.visibility_weighting_mode = VisibilityWeightingMode::UnitVisibilityWeighting;
      else
        throw std::runtime_error("Unknown weighting mode: " + modeStr);
    } else if (param == "direct-ft") {
      Deprecated(is_slave, param, "gridder");
      settings.gridder_type = GridderType::DirectFT;
      settings.image_padding = 1.0;
      settings.min_grid_resolution = false;
    } else if (param == "direct-ft-precision") {
      IncArgi(argi, argc);
      std::string precStr = argv[argi];
      if (precStr == "float")
        settings.direct_ft_precision = DirectFTPrecision::Float;
      else if (precStr == "double")
        settings.direct_ft_precision = DirectFTPrecision::Double;
      else if (precStr == "ldouble")
        settings.direct_ft_precision = DirectFTPrecision::LongDouble;
      else
        throw std::runtime_error(
            "Invalid direct ft precision specified. Allowed options: float, "
            "double and ldouble.");
    } else if (param == "gridder") {
      IncArgi(argi, argc);
      const std::string gridder_str = argv[argi];
      if (gridder_str == "idg") {
#if !defined(HAVE_IDG)
        throw std::runtime_error(
            "WSClean was not compiled with IDG: to use it, install IDG and "
            "recompile WSClean");
#endif
        settings.gridder_type = GridderType::IDG;
        settings.min_grid_resolution = false;
      } else if (gridder_str == "facet-idg") {
#if !defined(HAVE_IDG)
        throw std::runtime_error(
            "WSClean was not compiled with IDG: to use it, install IDG and "
            "recompile WSClean");
#endif
        settings.gridder_type = GridderType::FacetIDG;
        settings.min_grid_resolution = false;
      } else if (gridder_str == "wgridder") {
        settings.gridder_type = GridderType::WGridder;
      } else if (gridder_str == "wtowers") {
        settings.gridder_type = GridderType::WTowers;
      } else if (gridder_str == "wstacking") {
        settings.gridder_type = GridderType::WStacking;
      } else if (gridder_str == "direct-ft") {
        settings.gridder_type = GridderType::DirectFT;
      } else
        throw std::runtime_error("Invalid gridder requested: '" + gridder_str + "'");
    } else if (param == "use-idg") {
      Deprecated(is_slave, param, "gridder");
#if !defined(HAVE_IDG)
      throw std::runtime_error(
          "WSClean was not compiled with IDG: to use it, install IDG and "
          "recompile WSClean");
#endif
      settings.gridder_type = GridderType::IDG;
      settings.min_grid_resolution = false;
    } else if (param == "idg-mode") {
      IncArgi(argi, argc);
      std::string mode = boost::algorithm::to_lower_copy(std::string(argv[argi]));
      if (mode == "cpu")
        settings.idg_mode = Settings::IDG_CPU;
      else if (mode == "gpu")
        settings.idg_mode = Settings::IDG_GPU;
      else if (mode == "hybrid")
        settings.idg_mode = Settings::IDG_HYBRID;
      else
        throw std::runtime_error("Unknown IDG mode: " + mode);
    } else if (param == "use-wgridder") {
      Deprecated(is_slave, param, "gridder");
      settings.gridder_type = GridderType::WGridder;
    } else if (param == "wgridder-accuracy") {
      IncArgi(argi, argc);
      settings.gridder_accuracy = ParseDouble(argv[argi], 0.0, "wgridder-accuracy", false);
    } else if (param == "wtowers-accuracy") {
      IncArgi(argi, argc);
      settings.gridder_accuracy = ParseDouble(argv[argi], 0.0, "wtowers-accuracy", false);
    } else if (param == "wtowers-subgrid-size") {
      IncArgi(argi, argc);
      settings.wtowers_subgrid_size =
          int(ceil(ParseDouble(argv[argi], 0.0, "wtowers-subgrid-size", false)));
    } else if (param == "wtowers-support") {
      IncArgi(argi, argc);
      settings.wtowers_support = int(ceil(ParseDouble(argv[argi], 0.0, "wtowers-support", false)));
    } else if (param == "wtowers-w-support") {
      IncArgi(argi, argc);
      settings.wtowers_w_support =
          int(ceil(ParseDouble(argv[argi], 0.0, "wtowers-w-support", false)));
    } else if (param == "wtowers-padding") {
      IncArgi(argi, argc);
      settings.wtowers_padding = ParseDouble(argv[argi], 0.0, "wtowers-padding", false);
    } else if (param == "wtowers-w-padding") {
      IncArgi(argi, argc);
      settings.wtowers_padding = ParseDouble(argv[argi], 0.0, "wtowers-w-padding", false);
    } else if (param == "no-dirty") {
      settings.is_dirty_saved = false;
    } else if (param == "save-first-residual") {
      Deprecated(is_slave, param, "save-iteration-residuals");
      settings.are_iteration_residuals_saved = true;
    } else if (param == "save-iteration-residuals") {
      settings.are_iteration_residuals_saved = true;
    } else {
      throw std::runtime_error("Unknown parameter: " + param);
    }

    ++argi;
  }

  // Allow overwriting the image name prefix when using the in-memory interface.
  if (!prefix_name.empty()) {
    settings.prefix_name = prefix_name;
  }

  if (argi == argc && !use_in_memory_data && settings.mode != Settings::RestoreMode &&
      settings.mode != Settings::RestoreListMode && settings.mode != Settings::DrawModelMode)
    throw std::runtime_error("No input measurement sets given.");

  // Done parsing.

  // We print the header only now, because the logger has now been set up
  // and possibly set to quiet.
  if (!is_slave) PrintHeader();

  if (settings.shared_facet_reads && settings.gridder_type != GridderType::WGridder) {
    throw std::runtime_error(
        "-shared-facet-reads are currently only compatible with -gridder "
        "wgridder");
  }
  if (settings.shared_facet_writes && settings.gridder_type != GridderType::WGridder) {
    throw std::runtime_error(
        "-shared_facet_writes are currently only compatible with -gridder "
        "wgridder");
  }

  if (settings.gridder_accuracy == 0.0f && settings.gridder_type == GridderType::WGridder) {
    settings.gridder_accuracy = 1e-4;
  }

  const size_t defaultAtermSize = settings.aterm_config_filename.empty() ? 5 : 16;
  settings.aterm_kernel_size = atermKernelSize.value_or(defaultAtermSize);

  settings.mf_weighting =
      (settings.joined_frequency_deconvolution && !noMFWeighting) || mfWeighting;

  // Joined polarizations is implemented by linking all polarizations
  if (settings.joined_polarization_deconvolution && settings.linked_polarizations.empty()) {
    settings.linked_polarizations = settings.polarizations;
  }

  for (int i = argi; i != argc; ++i) settings.filenames.push_back(argv[i]);

  if (!settings.in_memory_data) {
    settings.parallel_reordering =
        std::min(settings.parallel_reordering, settings.filenames.size());
  }

  std::ostringstream commandLineStr;
  commandLineStr << "wsclean";
  for (int i = 1; i != argc; ++i) commandLineStr << ' ' << argv[i];
  settings.SetCommandLine(commandLineStr.str());

  return !dryRun;
}

void CommandLine::Validate(WSClean& wsclean) {
  wsclean.GetSettings().Validate();
  wsclean.GetSettings().Propagate();
}

void CommandLine::InitializeLibraries(const Settings& settings) {
  // Implicitly initialise cfitsio to prevent a race condition that can
  // otherwise occur inside `fits_open_file` and other functions.
  fits_init_cfitsio();
  // Without a reentrant cfitsio, all FITS reads and writes are serialized, see io::FitsIOMutex().
  if (!fits_is_reentrant()) {
    Logger::Warn << "Warning: The cfitsio library is not reentrant, so FITS files are read and "
                    "written one at a time. Compile cfitsio with --enable-reentrant to remove this "
                    "warning and read and write them in parallel.\n";
  }
  schaapcommon::ThreadPool::GetInstance().SetNThreads(settings.thread_count);
  // FFTW plans are made from several threads, e.g. by gridders that run in parallel.
  fftw_make_planner_thread_safe();
  fftwf_make_planner_thread_safe();
}

void CommandLine::Run(class WSClean& wsclean) {
  const Settings& settings = wsclean.GetSettings();
  InitializeLibraries(settings);
  switch (settings.mode) {
    case Settings::RestoreMode:
      WSCFitsWriter::Restore(settings);
      break;
    case Settings::RestoreListMode:
      WSCFitsWriter::RestoreList(settings);
      break;
    case Settings::PredictMode:
      wsclean.RunPredict();
      break;
    case Settings::ImagingMode:
      wsclean.RunClean();
      break;
    case Settings::DrawModelMode:
      wsclean.DrawModel();
      break;
  }
}

}  // namespace wsclean
