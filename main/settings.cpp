#include "settings.h"

#include <algorithm>
#include <sstream>

#include <aocommon/logger.h>

#include <schaapcommon/h5parm/h5parm.h>
#include <schaapcommon/facets/ds9facetfile.h>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/tables/Tables/TableRecord.h>

#include "../io/facetreader.h"

using aocommon::Logger;
using aocommon::Polarization;

namespace wsclean {

namespace {
/**
 * Determines the number of images in one dimension of an image grid.
 * @param image_size Size of the image, in some dimension.
 * @param max_grid_size Maximum size of a grid cell, in the same dimension.
 *        Zero indicates using a single grid cell.
 * @return The number of grid cells.
 */
size_t GetNumCells(const size_t image_size, const size_t max_grid_size) {
  size_t images = 1;
  if (max_grid_size > 0) {
    images = (image_size + max_grid_size - 1) / max_grid_size;
    // Since an image typically has an interesting object at its center,
    // ensure that the number of grid cells is odd. That object then resides in
    // one grid cell instead of two.
    images |= 1;
  }
  return images;
}
}  // namespace

void Settings::Validate() const {
  if (mode == ImagingMode) {
    if (trimmed_image_width == 0 && trimmed_image_height == 0)
      throw std::runtime_error("Image size has not been set.");

    if (trimmed_image_width == 0 || trimmed_image_height == 0)
      throw std::runtime_error("Invalid image size given: one of the dimensions was zero.");

    if (pixel_scale_x == 0.0 && pixel_scale_y == 0.0)
      throw std::runtime_error("Pixel scale has not been set.");

    if (pixel_scale_x == 0.0 || pixel_scale_y == 0.0)
      throw std::runtime_error("Invalid pixel scale given: one direction was set to zero.");
  } else if (mode == PredictMode) {
    if (joined_frequency_deconvolution)
      throw std::runtime_error(
          "Joined frequency deconvolution specified for prediction: "
          "prediction doesn't clean, parameter invalid");
    if (joined_polarization_deconvolution)
      throw std::runtime_error(
          "Joined polarization deconvolution specified for prediction: "
          "prediction doesn't clean, parameter invalid");
  }

  if (thread_count == 0) throw std::runtime_error("A thread count of zero (-j 0) is not valid");

  // antialiasing_kernel_size should be odd
  if (antialiasing_kernel_size % 2 == 0) {
    std::stringstream s;
    s << "Bad anti-aliasing kernel size given of " << antialiasing_kernel_size
      << ". The kernel size has to be odd.";
    throw std::runtime_error(s.str());
  }

  if (visibility_read_mode != VisibilityReadMode::kFull) {
    if (!UseFacetCorrections()) {
      throw std::runtime_error(
          "-scalar-visibilities and -diagonal-visibilities must be combined "
          "with -apply-facet-solutions or -apply-facet-beam");
    }
    if (visibility_read_mode == VisibilityReadMode::kDiagonal &&
        (polarizations.size() != 1 || *polarizations.begin() != Polarization::StokesI)) {
      throw std::runtime_error(
          "-diagonal-visibilities can only be used when making Stokes I "
          "images");
    }
  }

  if (facet_region_filename.empty() && apply_time_frequency_smearing) {
    throw std::runtime_error(
        "Time and frequency smearing corrections can only be applied when using facets: specify "
        "-facet-regions.");
  }

  const bool uses_dd_psf = !(dd_psf_grid_width == 1 && dd_psf_grid_height == 1);
  const bool apply_facet_solutions = !facet_solution_files.empty();
  if (facet_region_filename.empty() && !uses_dd_psf) {
    if (apply_facet_solutions)
      throw std::runtime_error(
          "A facet solution file can only be specified in conjunction with a "
          "facet regions file. Either remove -apply-facet-solutions from the "
          "command line, or specify a facet regions file with -facet-regions,"
          " or specify a grid of dd-psfs with -dd-psf-grid.");
    if (apply_facet_beam)
      throw std::runtime_error(
          "A facet beam can only applied if a facet regions file is specified, "
          "or if a dd-psf is used. "
          "Either remove -apply-facet-beam from the command line, or specify a "
          "regions file with -facet-regions, or specify a grid of dd-psfs with "
          "-dd-psf-grid.");
  } else {
    // Either DD PSFs or facets are used in this branch.
    if (polarizations.size() > 1) {
      // -join-polarizations required in order to write the pb.fits images
      // in PrimaryBeam::CorrectImages
      if (apply_facet_beam && !joined_polarization_deconvolution &&
          deconvolution_iteration_count != 0) {
        throw std::runtime_error(
            "Can not apply the facet beam of multiple polarizations "
            "independently. Add -join-polarizations to the command line to "
            "apply the facet beam for multiple polarizations");
      }
    }

    if (apply_facet_solutions || apply_facet_beam) {
      if (polarizations != std::set{Polarization::XX, Polarization::YY}) {
        for (Polarization p : polarizations) {
          if (!IsStokes(p)) {
            throw std::runtime_error(
                "A polarized facet correction was requested that is not "
                "implemented: facet corrections can only be applied on Stokes "
                "images or on the combination of XX and YY.");
          }
        }
      }
    }

    if (apply_facet_solutions) {
      if (facet_solution_files.size() != 1 && facet_solution_files.size() != filenames.size()) {
        throw std::runtime_error(
            "Incorrect number of facet solution files provided. The number of "
            "facet solution files should be either 1 or match the number of "
            "input measurement sets.");
      }

      schaapcommon::facets::DS9FacetFile facet_file(facet_region_filename);
      const schaapcommon::facets::Facet::InitializationData facet_data(
          pixel_scale_x, pixel_scale_y, trimmed_image_width, trimmed_image_height);
      const std::vector<schaapcommon::facets::Facet> facets = facet_file.Read(facet_data);
      std::set<std::string> unique_facet_names;
      for (const schaapcommon::facets::Facet& facet : facets) {
        unique_facet_names.insert(facet.DirectionLabel());
      }
      for (const std::string& facetSolutionFile : facet_solution_files) {
        schaapcommon::h5parm::H5Parm h5parm = schaapcommon::h5parm::H5Parm(facetSolutionFile);
        const size_t n_sources = h5parm.GetSources().size();
        if (n_sources != unique_facet_names.size() && n_sources != facets.size()) {
          const std::string message =
              "The number of source directions (" + std::to_string(n_sources) +
              ") in h5 facet solution file " + facetSolutionFile +
              " does not match the number of facets with unique direction names (" +
              std::to_string(unique_facet_names.size()) + ") or the total number of directions (" +
              std::to_string(facets.size()) + ") in the facet region file.";
          if (solution_directions_check)
            throw std::runtime_error(message +
                                     " If this is expected, this error may be disabled with "
                                     "-no-solution-directions-check.");
          else
            Logger::Warn << message << '\n';
        }
      }
    }
  }

  if (!fits_scales_mask.empty() && algorithm_type != radler::AlgorithmType::kMultiscale) {
    throw std::runtime_error(
        "Parameter -multiscale-fits-mask can only be used with multi-scale deconvolution "
        "(-multiscale).");
  }

  if (facet_region_filename.empty() && feather_size && *feather_size != 0) {
    throw std::runtime_error("Parameter -feather-size was specified without enabling facetting.");
  }

  if (shared_facet_reads && write_imaging_weight_spectrum_column) {
    throw std::runtime_error(
        "-store-imaging-weights is currently not possible to combine with "
        "-shared-facet-reads.");
  }

  if (use_wgridrs) {
#ifndef BUILD_WGRIDRS
    throw std::runtime_error("WSClean not built with wgridrs support");
#endif
    if (GriddingUsesATerms()) {
#ifndef HAVE_EVERYBEAM
      throw std::runtime_error("Gridding with a-terms requires WSClean to be built with EveryBeam");
#endif
      if (wgridrs_gpu == -1)
        throw std::runtime_error("wgridrs needs a GPU to apply a-terms: specify -wgridrs-gpu");
      const bool is_full_stokes =
          polarizations.size() == 4 && HasFullStokesPolarization(polarizations);
      if (polarizations != std::set{aocommon::Polarization::StokesI} && !is_full_stokes)
        throw std::runtime_error(
            "wgridrs can only apply a-terms to Stokes I or to all 4 Stokes polarizations: use "
            "-pol i or -pol iquv");
      if (is_full_stokes && !joined_polarization_deconvolution &&
          deconvolution_iteration_count != 0)
        throw std::runtime_error(
            "Deconvolving images of multiple polarizations with a-terms is only possible in "
            "joined polarization mode: use -join-polarizations or -link-polarizations");
      if (!facet_region_filename.empty() || dd_psf_grid_width > 1 || dd_psf_grid_height > 1)
        throw std::runtime_error(
            "wgridrs can not combine a-terms with facets or direction-dependent PSFs yet");
      if (apply_primary_beam)
        throw std::runtime_error("-apply-primary-beam can not be combined with a-terms");
      if (baseline_dependent_averaging_in_wavelengths != 0.0)
        throw std::runtime_error("wgridrs can not combine a-terms with -baseline-averaging yet");
    }
  } else if (wgridrs_gpu != -1) {
    throw std::runtime_error("-wgridrs-gpu requires -gridder wgridrs");
  }

  if (gridder_type == GridderType::WTowers) {
#ifndef BUILD_WTOWERS
    throw std::runtime_error("WSClean not built with w-towers support");
#endif
  }

  if (gridder_type == GridderType::IDG) {
    const bool stokesIOnly =
        polarizations.size() == 1 && *polarizations.begin() == aocommon::Polarization::StokesI;
    const bool allStokes = HasFullStokesPolarization(polarizations) && polarizations.size() == 4;
    if (!allStokes && !stokesIOnly) {
      throw std::runtime_error(
          "When using IDG, it is only possible to either image Stokes I or to "
          "image all 4 Stokes polarizations: use -pol i or -pol iquv.");
    }
    if (polarizations.size() > 1 && !joined_polarization_deconvolution &&
        deconvolution_iteration_count != 0)
      throw std::runtime_error(
          "Deconvolving IDG images with multiple polarizations is only "
          "possible in joined "
          "polarization mode: use -join-polarizations or -link-polarizations.");
    if (trimmed_image_width != trimmed_image_height)
      throw std::runtime_error(
          "IDG can not yet make rectangular images -- this will be implemented "
          "at a later time.");
    if (parallel_gridding != 1)
      throw std::runtime_error("Parallel gridding can not be combined with IDG");
    if (apply_primary_beam)
      throw std::runtime_error(
          "IDG currently does not support -apply-primary-beam. Use a-term "
          "correction with -grid-with-beam instead.");
    if (apply_facet_beam)
      throw std::runtime_error(
          "IDG cannot apply facet based beam corrections. Remove facet related "
          "command line arguments and use -grid-with-beam "
          "instead.");
    if (!facet_solution_files.empty())
      throw std::runtime_error(
          "IDG cannot apply facet based direction dependent corrections. "
          "Remove -apply-facet-solution from the command line instruction.");

    if (baseline_dependent_averaging_in_wavelengths != 0.0) {
      throw std::runtime_error(
          "IDG cannot be combined with (internally computed) "
          "baseline-dependent averaging. Please remove baseline-averaging "
          "option from your command.");
    }

    for (const auto& filename : filenames) {
      casacore::MeasurementSet ms(filename);
      const std::string& bda_factors = "BDA_FACTORS";
      const bool has_bda = ms.keywordSet().isDefined(bda_factors) &&
                           (ms.keywordSet().asTable(bda_factors).nrow() > 0);
      if (has_bda) {
        throw std::runtime_error(
            "IDG cannot be combined with the baseline-dependently averaged "
            "measurement set " +
            filename);
      }
    }
  }

  if (gridder_type == GridderType::FacetIDG) {
    if (trimmed_image_width != trimmed_image_height) {
      throw std::runtime_error(
          "IDG can not yet make rectangular images -- this will be implemented "
          "at a later time.");
    }

    if (parallel_gridding != 1) {
      throw std::runtime_error("Parallel gridding can not be combined with IDG");
    }

    if (baseline_dependent_averaging_in_wavelengths != 0.0) {
      throw std::runtime_error(
          "IDG cannot be combined with baseline-dependent averaging. Please "
          "remove baseline-averaging "
          "option from your command.");
    }

    for (const auto& filename : filenames) {
      casacore::MeasurementSet ms(filename);
      const std::string& bda_factors = "BDA_FACTORS";
      const bool has_bda = ms.keywordSet().isDefined(bda_factors) &&
                           (ms.keywordSet().asTable(bda_factors).nrow() > 0);
      if (has_bda) {
        throw std::runtime_error(
            "IDG cannot be combined with the baseline-dependently averaged "
            "measurement set " +
            filename);
      }
    }
  }

  if (UseMpi()) {
    if (!master_does_work && n_mpi_nodes <= 1) {
      throw std::runtime_error("Master was told not to work, but no other workers available.");
    }
    if (channel_to_node.size() != channels_out) {
      throw std::runtime_error("Channel-to-node map should have exactly channels-out entries.");
    }
    for (size_t node : channel_to_node) {
      if (!master_does_work && node == 0) {
        throw std::runtime_error(
            "Master was told not to work, but the channel-to-node map assigned "
            "a channel to node 0.");
      }
      if (node >= n_mpi_nodes) {
        throw std::runtime_error("Invalid node number in channel-to-node map.");
      }
    }
    const std::size_t kMessageLimit{std::numeric_limits<std::int32_t>::max()};
    if (max_mpi_message_size > kMessageLimit) {
      throw std::runtime_error("MPI message size larger than " + std::to_string(kMessageLimit) +
                               " is not supported.");
    }
  }

  const bool gridder_has_aterms = gridder_type == GridderType::IDG || use_wgridrs;
  if (grid_with_beam && !gridder_has_aterms)
    throw std::runtime_error(
        "Can't grid with the beam without IDG or wgridrs: specify '-gridder idg' or "
        "'-gridder wgridrs'.");
  if (grid_with_beam && apply_primary_beam)
    throw std::runtime_error(
        "Can't simultaneously grid with the beam and apply the average beam: "
        "use either one.");
  if (grid_with_beam && !aterm_config_filename.empty())
    throw std::runtime_error(
        "Use of an aterm config file can't be combined with -grid-with-beam: "
        "add the beam to your aterm config and remove -grid-with-beam from the "
        "command line");
  if (!gridder_has_aterms && !aterm_config_filename.empty())
    throw std::runtime_error(
        "Use of an aterm config file requires IDG or wgridrs: specify '-gridder idg' or "
        "'-gridder wgridrs'.");

  if (baseline_dependent_averaging_in_wavelengths != 0.0) {
    if (force_no_reorder)
      throw std::runtime_error(
          "Baseline dependent averaging can not be performed without "
          "reordering.");
    if (model_update_required)
      throw std::runtime_error(
          "Baseline dependent averaging can not update the model column (yet) "
          "-- you have to add -no-update-model-required.");
  }

  if (simulate_noise) {
    if (force_no_reorder)
      throw std::runtime_error("Noise simulation can not be performed without reordering.");
  }

  if (channels_out == 0)
    throw std::runtime_error(
        "You have specified 0 output channels -- at least one output channel "
        "is required.");

  if (joined_frequency_deconvolution && channels_out == 1)
    throw std::runtime_error(
        "Joined frequency deconvolution was requested, but only one output "
        "channel is being requested. Did you forget -channels-out?");

  if (force_reorder && force_no_reorder)
    throw std::runtime_error("Can not both force reordering and force not reordering!");

  if (distributed_reorder) {
    if (!UseMpi()) throw std::runtime_error("-distributed-reorder requires wsclean-mp.");
    if (reuse_reorder)
      throw std::runtime_error(
          "-distributed-reorder can not be combined with -reuse-reordered yet.");
    bool single_node = true;
    for (size_t node : channel_to_node) {
      if (node != channel_to_node[0]) {
        single_node = false;
        break;
      }
    }
    if (single_node)
      throw std::runtime_error("-distributed-reorder requires at least two nodes that grid.");
    if (model_update_required)
      throw std::runtime_error(
          "-distributed-reorder does not support writing the model data back to the "
          "measurement set: the pieces would write the same rows concurrently and overwrite "
          "each other's model data. Use -no-update-model-required.");
    // Without MF weighting, the weights are gridded on the main node, which would have to
    // read the piece files of the other nodes. The MF weights are gridded by jobs on the
    // node of their channels, see InitializeMfWeights().
    if (!mf_weighting)
      throw std::runtime_error(
          "-distributed-reorder requires MF weighting, since without it the weights are "
          "gridded on the main node, which can not read the pieces of the other nodes: use "
          "-join-channels.");
    if (force_no_reorder)
      throw std::runtime_error(
          "-distributed-reorder always writes reordered piece files; it can not be combined "
          "with -no-reorder.");
  }

  if (deconvolution_channel_count > channels_out) {
    throw std::runtime_error("The '-deconvolution-channels' option is set to " +
                             std::to_string(deconvolution_channel_count) +
                             ", whereas the number of output channels is " +
                             std::to_string(channels_out) +
                             ". The deconvolution channels must be equal to or "
                             "less than the number of output channels.");
  }

  if (deconvolution_channel_count != 0 && deconvolution_channel_count != channels_out &&
      spectral_fitting_mode == schaapcommon::fitters::SpectralFittingMode::kNoFitting)
    throw std::runtime_error(
        "You have requested to deconvolve with a decreased number of channels "
        "(-deconvolution-channels), but you have not enabled spectral fitting. "
        "You should specify an interpolation function by enabling spectral "
        "fitting in order to interpolate the deconvolved channels back to the "
        "full number of channels. The most useful and common spectral fitting "
        "function is -fit-spectral-pol.");

  if (spectral_fitting_mode == schaapcommon::fitters::SpectralFittingMode::kRotationMeasure) {
    if (polarizations !=
        std::set{aocommon::Polarization::StokesQ, aocommon::Polarization::StokesU}) {
      throw std::runtime_error(
          "RM fitting is only possible when imaging Stokes Q and U "
          "polarizations");
    }
    if (!joined_polarization_deconvolution)
      throw std::runtime_error("Joined polarization deconvolution must be enabled for RM fitting");
  }

  if (save_psf_pb && !(apply_primary_beam || grid_with_beam))
    throw std::runtime_error(
        "You can not save the primary-beam corrected PSF without enabling "
        "primary beam correction: add -apply-primary-beam to your commandline "
        "or use IDG to apply the beam.");

  if (save_source_list) {
    if (polarizations.size() != 1 || (*polarizations.begin() != aocommon::Polarization::StokesI &&
                                      *polarizations.begin() != aocommon::Polarization::XX &&
                                      *polarizations.begin() != aocommon::Polarization::YY &&
                                      *polarizations.begin() != aocommon::Polarization::LL &&
                                      *polarizations.begin() != aocommon::Polarization::RR)) {
      throw std::runtime_error(
          "Saving a source list currently only works for Stokes I or pseudo "
          "Stokes I (XX, YY, LL or RR) imaging.");
    } else if (!IsSpectralFittingEnabled() && channels_out > 1 && joined_frequency_deconvolution) {
      throw std::runtime_error(
          "Saving a source list with multiple channels requires specifying a "
          "fitting method");
    }
  }

  if (save_source_list && deconvolution_iteration_count == 0)
    throw std::runtime_error("A source list cannot be saved without cleaning.");

  if (!forced_spectrum_filename.empty() &&
      spectral_fitting_mode != schaapcommon::fitters::SpectralFittingMode::kLogPolynomial)
    throw std::runtime_error(
        "When using forced spectrum mode, it is required to fit logarithmic"
        "polynomials (i.e. spectral index + further terms). This "
        "implies you have to specify -fit-spectral-log-pol <N>, with N the"
        "number of terms.");

  if (parallel_gridding != 1 && UseFacetCorrections() &&
      !schaapcommon::h5parm::H5Parm::IsThreadSafe()) {
    throw std::runtime_error(
        "Parallel gridding in combination with a facet beam or facet solutions,"
        " requires an HDF5 library that supports multi-threading.");
  }

  if (UseFacetCorrections() && polarizations.size() > 1 && !joined_polarization_deconvolution) {
    throw std::runtime_error(
        "Applying beam or solutions per facet for multiple polarizations "
        "required joining or linking the polarizations.");
  }

  if (UseFacetCorrections() && baseline_dependent_averaging_in_wavelengths != 0.0) {
    throw std::runtime_error(
        "Baseline-dependent averaging can not be combined with facet "
        "corrections.");
  }

  if (reuse_dirty && (grid_with_beam || !aterm_config_filename.empty())) {
    throw std::runtime_error(
        "Reusing dirty image and beam/aterm corrections"
        " can not be combined, because the average beam is"
        " computed when the dirty image is made.");
  }

  if (!selected_facets.empty()) {
    if (mode != PredictMode) {
      throw std::runtime_error("Option -select-facets can only be used for prediction");
    }
    if (facet_region_filename.empty()) {
      throw std::runtime_error(
          "Option -select-facets can only be used used when facets are used, but no facet region "
          "file was specified");
    }
  }

  checkPolarizations();
}

void Settings::checkPolarizations() const {
  const bool hasXY = polarizations.count(aocommon::Polarization::XY) != 0;
  const bool hasYX = polarizations.count(aocommon::Polarization::YX) != 0;
  if (joined_polarization_deconvolution) {
    if (polarizations.size() == 1)
      throw std::runtime_error(
          "Joined/linked polarization deconvolution requested, but only one "
          "polarization is being imaged. Specify multiple polarizations, or do "
          "not request to join the polarizations.");
  } else {
    if ((hasXY || hasYX) && deconvolution_iteration_count != 0)
      throw std::runtime_error(
          "You are imaging XY and/or YX polarizations and have enabled "
          "cleaning (niter!=0). This is not possible -- you have to specify "
          "'-join-polarizations' or disable cleaning.");
  }

  for (Polarization p : linked_polarizations) {
    if (polarizations.count(p) == 0) {
      std::ostringstream str;
      str << "Linked polarization cleaning was requested for polarization " << ToFullString(p)
          << ", but this polarization is not imaged.";
      throw std::runtime_error(str.str());
    }
  }

  if ((hasXY && !hasYX) || (!hasXY && hasYX))
    throw std::runtime_error(
        "You are imaging only one of the XY or YX polarizations. This is not "
        "possible -- you have to specify both XY and YX polarizations (the "
        "output of imaging both polarizations will be the XY and imaginary XY "
        "images).");
  if (IsSpectralFittingEnabled()) {
    if (!joined_frequency_deconvolution)
      throw std::runtime_error(
          "You have requested spectral fitting, but you are not joining "
          "channels. This is not possible: you probably want to turn channel "
          "joining on (add -join-channels).");
  }

  if (auto_deconvolution_threshold_sigma && auto_mask_sigma) {
    if (*auto_deconvolution_threshold_sigma >= *auto_mask_sigma)
      throw std::runtime_error(
          "The auto-masking threshold was smaller or equal to the "
          "auto-threshold. This does not make sense. Did you accidentally "
          "reverse the auto-mask and auto-threshold values?");
  }
  if (hasXY && hasYX && gridder_type != GridderType::WStacking) {
    throw std::runtime_error(
        "Combined XY/YX imaging is not possible with gridders other than the "
        "w-stacking gridder. Either add '-gridder wstacking' to the command "
        "line, or image a different set of polarizations (e.g. iquv).");
  }

  if (in_memory_data && subtract_model) {
    throw std::runtime_error(
        "In-memory data can not be combined with subtracting the model column");
  }
}

void Settings::Propagate(bool verbose) {
  if (verbose) logImportantSettings();

  if (trimmed_image_width % 2 != 0) {
    ++trimmed_image_width;
    Logger::Warn << "Image width is not divisable by two: changing width to " << trimmed_image_width
                 << '\n';
  }
  if (trimmed_image_height % 2 != 0) {
    ++trimmed_image_height;
    Logger::Warn << "Image height is not divisable by two: changing height to "
                 << trimmed_image_height << '\n';
  }

  if (parallel_deconvolution_max_threads == 0) {
    parallel_deconvolution_max_threads = thread_count;
  }

  if (UseMpi() && channels_out == 1 && polarizations.size() == 1 && facet_region_filename.empty() &&
      dd_psf_grid_width == 1 && dd_psf_grid_height == 1) {
    // In this case, WSClean keeps the images in memory (single image mode),
    // which requires that the main node does all gridding. Other nodes could
    // not do work anyway: work is distributed over the nodes per channel.
    if (!master_does_work || channel_to_node != std::vector<size_t>{0}) {
      Logger::Warn << "Warning: imaging a single channel and polarization without facets with "
                      "MPI: all gridding is done by the main node. Use the normal wsclean "
                      "executable to avoid this warning.\n";
      master_does_work = true;
      channel_to_node.assign(1, 0);
    }
  }

  // In these cases we have to directly ask for all four polarizations.
  request_polarizations_at_once =
      polarizations.size() > 1 &&
      (gridder_type == GridderType::IDG || (use_wgridrs && GriddingUsesATerms()));

  // When using IDG or asking for all polarizations, they should always be joined
  if (gridder_type == GridderType::IDG || request_polarizations_at_once) {
    joined_polarization_deconvolution = true;
  }

  if (mode == ImagingMode || mode == PredictMode) {
    RecalculateDerivedDimensions(verbose);
    do_reorder = determineReorder();
    // Skip determining column when in-memory data is provided
    if (!filenames.empty()) data_column_name = determineDataColumn(verbose);
  }

  // In case XY/YX polarizations are requested, we should not parallelize over
  // those since they need to be combined after imaging, and this currently
  // requires XY before YX.
  const bool has_xy = polarizations.count(aocommon::Polarization::XY) != 0;
  const bool has_yx = polarizations.count(aocommon::Polarization::YX) != 0;
  // Without reordering, the predictions of all polarizations are stored in the
  // same model column of the measurement set. Storing Stokes Q keeps the I that
  // the column already holds (and V keeps U), so I has to be predicted before Q
  // and U before V. Instrumental polarizations are stored in their own
  // correlations, and in-memory data keeps the model of each polarization.
  const size_t n_stokes = std::count_if(polarizations.begin(), polarizations.end(),
                                        [](aocommon::Polarization p) { return IsStokes(p); });
  const bool shares_model_column = !do_reorder && !in_memory_data && n_stokes > 1;
  parallelize_polarizations = !request_polarizations_at_once && polarizations.size() > 1 &&
                              (!has_xy || !has_yx) && !shares_model_column;
}

void Settings::RecalculateDerivedDimensions(bool verbose) {
  padded_image_width = static_cast<size_t>(ceil(trimmed_image_width * image_padding));
  padded_image_height = static_cast<size_t>(ceil(trimmed_image_height * image_padding));
  // Make the width and height divisable by four.
  padded_image_width += (4 - (padded_image_width % 4)) % 4;
  padded_image_height += (4 - (padded_image_height % 4)) % 4;
  if (trimmed_image_width != 0 && trimmed_image_height != 0) {
    if (verbose)
      Logger::Debug << "Using image size of " << trimmed_image_width << " x "
                    << trimmed_image_height << ", padded to " << padded_image_width << " x "
                    << padded_image_height << ".\n";

    if (!make_psf_only || parallel_deconvolution_max_size > 0) {
      parallel_deconvolution_grid_width =
          GetNumCells(trimmed_image_width, parallel_deconvolution_max_size);
      parallel_deconvolution_grid_height =
          GetNumCells(trimmed_image_height, parallel_deconvolution_max_size);
      if (dd_psf_grid_width > parallel_deconvolution_grid_width ||
          dd_psf_grid_height > parallel_deconvolution_grid_height) {
        Logger::Warn << "Warning: The DD PSF grid (" << dd_psf_grid_width << "x"
                     << dd_psf_grid_height << ") has more cells than parallel deconvolution grid ("
                     << parallel_deconvolution_grid_width << "x"
                     << parallel_deconvolution_grid_height
                     << ") in at least one dimension. Reducing the DD PSF grid to ";
        dd_psf_grid_width = std::min(dd_psf_grid_width, parallel_deconvolution_grid_width);
        dd_psf_grid_height = std::min(dd_psf_grid_height, parallel_deconvolution_grid_height);
        Logger::Warn << dd_psf_grid_width << "x" << dd_psf_grid_height << ".\n";
      }
    }
  }
}

radler::Settings Settings::GetRadlerSettings() const {
  radler::Settings radler_settings;

  radler_settings.trimmed_image_width = trimmed_image_width;
  radler_settings.trimmed_image_height = trimmed_image_height;
  radler_settings.channels_out = channels_out;
  radler_settings.pixel_scale.x = pixel_scale_x;
  radler_settings.pixel_scale.y = pixel_scale_y;
  radler_settings.thread_count = thread_count;
  radler_settings.prefix_name = prefix_name;
  radler_settings.linked_polarizations = linked_polarizations;
  radler_settings.component_optimization_algorithm = component_optimization_algorithm;
  radler_settings.parallel.grid_width = parallel_deconvolution_grid_width;
  radler_settings.parallel.grid_height = parallel_deconvolution_grid_height;
  radler_settings.parallel.max_threads = parallel_deconvolution_max_threads;
  radler_settings.auto_threshold_sigma = auto_deconvolution_threshold_sigma;
  radler_settings.absolute_threshold = absolute_deconvolution_threshold.value_or(0.0);
  radler_settings.auto_mask_sigma = auto_mask_sigma;
  radler_settings.absolute_auto_mask_threshold = absolute_auto_mask_threshold;
  radler_settings.major_auto_mask_iteration_count = major_auto_mask_iterations;
  radler_settings.minor_loop_gain = deconvolution_gain;
  radler_settings.major_loop_gain = deconvolution_m_gain;
  radler_settings.initial_iteration_boost = deconvolution_boosting;
  radler_settings.major_iteration_strategy = major_iteration_strategy;
  radler_settings.local_rms.method = local_rms_method;
  radler_settings.local_rms.strength = local_rms_strength;
  radler_settings.local_rms.window = local_rms_window;
  radler_settings.local_rms.image = local_rms_image;
  radler_settings.save_source_list = save_source_list;
  radler_settings.minor_iteration_count = deconvolution_iteration_count;
  radler_settings.major_iteration_count = major_iteration_count;
  radler_settings.allow_negative_components = allow_negative_components;
  radler_settings.stop_on_negative_components = stop_on_negative_components;
  radler_settings.squared_joins = squared_joins;
  radler_settings.spectral_correction_frequency = spectral_correction_frequency;
  radler_settings.spectral_correction = spectral_correction;
  radler_settings.border_ratio = deconvolution_border_ratio;
  radler_settings.fits_mask = fits_deconvolution_mask;
  radler_settings.casa_mask = casa_deconvolution_mask;
  if (horizon_mask) {
    radler_settings.horizon_mask_distance = horizon_mask_distance;
  }
  if (!forced_spectrum_filename.empty())
    radler_settings.spectral_fitting.mode =
        schaapcommon::fitters::SpectralFittingMode::kForcedTerms;
  else
    radler_settings.spectral_fitting.mode = spectral_fitting_mode;
  radler_settings.spectral_fitting.terms = spectral_fitting_terms;
  radler_settings.spectral_fitting.forced_filename = forced_spectrum_filename;
  radler_settings.algorithm_type = algorithm_type;
  radler_settings.use_sub_minor_optimization = use_sub_minor_optimization;

  switch (algorithm_type) {
    case radler::AlgorithmType::kAdaptiveScalePixel:
    case radler::AlgorithmType::kMultiscale:
      radler_settings.multiscale.sub_minor_loop_gain = multiscale_gain;
      radler_settings.multiscale.scale_bias = multiscale_deconvolution_scale_bias;
      radler_settings.multiscale.max_scales = multiscale_max_scales;
      radler_settings.multiscale.convolution_padding = multiscale_convolution_padding;
      radler_settings.multiscale.scale_list.assign(multiscale_scale_list.begin(),
                                                   multiscale_scale_list.end());
      radler_settings.multiscale.shape = multiscale_shape_function;
      radler_settings.multiscale.scale_mask_filename = fits_scales_mask;
      break;
    case radler::AlgorithmType::kMoreSane:
      radler_settings.more_sane.location = more_sane_location;
      radler_settings.more_sane.arguments = more_sane_args;
      radler_settings.more_sane.sigma_levels.assign(more_sane_sigma_levels.begin(),
                                                    more_sane_sigma_levels.end());
      break;
    case radler::AlgorithmType::kPython:
      radler_settings.python.filename = python_deconvolution_filename;
      break;
    case radler::AlgorithmType::kIuwt:
    case radler::AlgorithmType::kGenericClean:
    case radler::AlgorithmType::kRmDeconvolution:
    case radler::AlgorithmType::kMsRmDeconvolution:
      // These have no algorithm-specific settings
      break;
  }

  return radler_settings;
}

Polarization Settings::GetProviderPolarization(Polarization entry_polarization) const {
  const bool xx_and_yy = polarizations == std::set{Polarization::XX, Polarization::YY};
  const bool stokes_i =
      polarizations.size() == 1 && (*polarizations.begin()) == aocommon::Polarization::StokesI;
  if (use_wgridrs && GriddingUsesATerms()) {
    return stokes_i ? aocommon::Polarization::DiagonalInstrumental
                    : aocommon::Polarization::Instrumental;
  } else if (gridder_type == GridderType::IDG) {
    if (stokes_i) {
      if ((dd_psf_grid_width > 1 || dd_psf_grid_height > 1) && grid_with_beam) {
        return aocommon::Polarization::StokesI;
      } else {
        return aocommon::Polarization::DiagonalInstrumental;
      }
    } else {
      return aocommon::Polarization::Instrumental;
    }
  } else if (visibility_read_mode == VisibilityReadMode::kDiagonal) {
    return aocommon::Polarization::DiagonalInstrumental;
  } else if (visibility_read_mode == VisibilityReadMode::kScalar) {
    return entry_polarization;
  } else if ((xx_and_yy || stokes_i) && UseFacetCorrections()) {
    return aocommon::Polarization::Instrumental;
  } else {
    bool requires_instrumental = false;
    for (Polarization p : polarizations) {
      if (IsStokes(p) && p != Polarization::StokesI) {
        requires_instrumental = UseFacetCorrections();
        break;
      }
    }
    if (requires_instrumental) {
      return aocommon::Polarization::Instrumental;
    } else {
      return entry_polarization;
    }
  }
}

bool Settings::determineReorder() const {
  const bool prefer_reordering = (channels_out != 1) || (polarizations.size() >= 4) ||
                                 (deconvolution_m_gain != 1.0) ||
                                 (baseline_dependent_averaging_in_wavelengths != 0.0) ||
                                 simulate_noise || !facet_region_filename.empty();
  return (prefer_reordering || force_reorder) && !force_no_reorder;
}

std::string Settings::determineDataColumn(bool verbose) const {
  // If no column specified, determine column to use
  if (mode == PredictMode) return "DATA";
  std::string col = data_column_name;
  if (col.empty()) {
    casacore::MeasurementSet ms(filenames.front());
    bool hasCorrected = ms.tableDesc().isColumn("CORRECTED_DATA");
    if (hasCorrected) {
      if (verbose)
        Logger::Info << "First measurement set has corrected data: tasks will be "
                        "applied on the corrected data column.\n";
      col = "CORRECTED_DATA";
    } else {
      if (verbose)
        Logger::Info << "No corrected data in first measurement set: tasks will "
                        "be applied on the data column.\n";
      col = "DATA";
    }
  }
  return col;
}

void Settings::logImportantSettings() const {
  Logger::Debug << "Number of threads selected: " << thread_count << '\n';
}

}  // namespace wsclean
