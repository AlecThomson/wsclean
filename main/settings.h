#ifndef WSCLEAN_SETTINGS_H
#define WSCLEAN_SETTINGS_H

#include <cassert>
#include <cstdint>
#include <limits>
#include <optional>

#include "../gridding/visibilityweightingmode.h"
#include "../gridding/wstackinggridder.h"

#include "../structures/msselection.h"
#include "../structures/weightmode.h"

#include <aocommon/system.h>

#include <schaapcommon/fitters/spectralfitter.h>
#include <schaapcommon/reordering/msselection.h>
#include <schaapcommon/reordering/storagemanagertype.h>

#include <radler/settings.h>

using schaapcommon::reordering::MSSelection;

namespace wsclean {

enum class DirectFTPrecision { Float, Double, LongDouble };
enum class GridderType { WStacking, WGridder, WTowers, DirectFT, IDG, FacetIDG };
enum class VisibilityReadMode { kScalar, kDiagonal, kFull };

/**
 * This class describes all settings for a single WSClean run.
 * @sa WSClean
 */
class Settings {
 public:
  Settings() = default;

  void Validate() const;

  void Propagate(bool verbose = true);

  void RecalculateDerivedDimensions(bool verbose = true);

  std::vector<std::string> filenames;
  enum Mode {
    ImagingMode,
    PredictMode,
    RestoreMode,
    RestoreListMode,
    DrawModelMode
  } mode = ImagingMode;
  GridderType gridder_type = GridderType::WGridder;
  size_t padded_image_width = 0;
  size_t padded_image_height = 0;
  size_t trimmed_image_width = 0;
  size_t trimmed_image_height = 0;
  bool has_shift = false;
  double shift_ra = 0.0;
  double shift_dec = 0.0;
  double image_padding = 1.2;
  size_t width_for_nw_calculation = 0;
  size_t height_for_nw_calculation = 0;
  size_t channels_out = 1;
  size_t intervals_out = 1;
  MSSelection::EvenOddSelection even_odd_timesteps = MSSelection::kAllTimesteps;
  bool divide_channels_by_gaps = false;
  aocommon::UVector<double> divide_channel_frequencies;
  double pixel_scale_x = 0.0;
  double pixel_scale_y = 0.0;
  std::string restore_model;
  std::string restore_input;
  std::string restore_output;
  double manual_beam_major_size = 0.0;
  double manual_beam_minor_size = 0.0;
  double manual_beam_pa = 0.0;
  bool fitted_beam = true;
  bool theoretic_beam = false;
  bool circular_beam = false;
  bool fit_beam_with_negatives = true;
  double beam_fitting_box_size = 10.0;
  bool continued_run = false;
  double mem_fraction = 1.0;
  double abs_mem_limit = 0.0;
  double min_uvw_in_meters = 0.0;
  double max_uvw_in_meters = 0.0;
  double min_uv_in_lambda = 0.0;
  double max_uv_in_lambda = 0.0;
  double w_limit = 0.0;
  double rank_filter_level = 3.0;
  size_t rank_filter_size = 16;
  double gaussian_taper_beam_size = 0.0;
  double tukey_taper_in_lambda = 0.0;
  double tukey_inner_taper_in_lambda = 0.0;
  double edge_taper_in_lambda = 0.0;
  double edge_tukey_taper_in_lambda = 0.0;
  bool use_weights_as_taper = false;
  size_t n_w_layers = 0;
  double n_w_layers_factor = 1.0;
  size_t antialiasing_kernel_size = 7;
  size_t over_sampling_factor = 1023;
  size_t thread_count = aocommon::system::ProcessorCount();
  size_t parallel_reordering = 4;
  size_t parallel_gridding = 1;
  size_t n_mpi_nodes = 0;  // 0 if MPI is disabled.
  size_t max_mpi_message_size =
      std::numeric_limits<std::int32_t>::max();  // Only used if MPI is enabled.
  bool master_does_work = true;
  /// Maps output channel indices to node indices, when using MPI.
  std::vector<size_t> channel_to_node;
  std::vector<size_t> field_ids{0};
  size_t start_timestep = 0;
  size_t end_timestep = 0;
  size_t start_channel = 0;
  size_t end_channel = 0;
  std::string data_column_name;
  std::string model_column_name = "MODEL_DATA";
  schaapcommon::reordering::StorageManagerType model_storage_manager =
      schaapcommon::reordering::StorageManagerType::Default;
  std::set<aocommon::Polarization> polarizations{aocommon::Polarization::StokesI};
  bool request_polarizations_at_once = false;
  bool parallelize_polarizations = false;
  std::string facet_region_filename;
  std::vector<std::string> selected_facets;
  std::optional<size_t> feather_size;
  std::set<size_t> spectral_windows;
  WeightMode weight_mode{WeightClass::Uniform};
  std::string prefix_name = "wsclean";
  bool joined_polarization_deconvolution = false;
  bool joined_frequency_deconvolution = false;
  bool min_grid_resolution = true;
  bool make_psf = false;
  bool make_psf_only = false;
  bool skip_final_iteration = false;
  bool is_weight_image_saved = false;
  bool is_uv_image_saved = false;
  bool is_dirty_saved = true;
  bool are_iteration_residuals_saved = false;
  bool reuse_psf = false;
  bool reuse_dirty = false;
  std::string reuse_psf_prefix;
  std::string reuse_dirty_prefix;
  bool write_imaging_weight_spectrum_column = false;
  std::string temporary_directory;
  // See -node-local-temp-dir. If empty, the files are stored next to the other temporary images.
  std::string node_local_temporary_directory;
  bool force_reorder = false;
  bool force_no_reorder = false;
  bool do_reorder = true;
  bool reuse_reorder = false;
  // See -distributed-reorder.
  bool distributed_reorder = false;
  bool save_reorder = false;
  bool in_memory_data = false;
  bool sort_ms_in_time = false;
  bool subtract_model = false;
  bool model_update_required = true;
  bool mf_weighting = false;
  size_t full_res_offset = 0;
  size_t full_res_width = 0;
  size_t full_res_pad = 0;
  std::string beam_model;
  std::string beam_mode = "default";
  std::string beam_normalisation_mode = "preapplied";
  bool apply_primary_beam = false;
  bool reuse_primary_beam = false;
  bool save_psf_pb = false;
  double primary_beam_limit = 0.005;
  std::string mwa_path;
  size_t primary_beam_grid_size = 32;
  size_t primary_beam_update_time = 1800;
  size_t dd_psf_grid_height = 1;
  size_t dd_psf_grid_width = 1;
  DirectFTPrecision direct_ft_precision = DirectFTPrecision::Double;
  double gridder_accuracy = 0.0f;
  /// Whether the w-gridder uses the wgridrs library instead of DUCC.
  bool use_wgridrs = false;
  /// Index of the GPU for wgridrs, or -1 for the CPU.
  int wgridrs_gpu = -1;
  // TODO: W-towers parameters should be determined automatically from
  // gridder accuracy. Will need systematic testing / optimisation
  int wtowers_subgrid_size = 256;
  int wtowers_support = 8;
  int wtowers_w_support = 8;
  double wtowers_padding = 1.5;
  double wtowers_w_padding = 1.5;
  std::string aterm_config_filename;
  /// Width of the kernel for the a-terms in uv cells. With wgridrs, zero derives
  /// it from the diameter of the dishes.
  double aterm_kernel_size = 5.0;
  bool grid_with_beam = false;
  double beam_aterm_update_time = 300.0;  // in seconds.
  std::vector<std::string> facet_solution_files;
  std::vector<std::string> facet_solution_tables;
  bool solution_directions_check = true;
  VisibilityReadMode visibility_read_mode = VisibilityReadMode::kFull;
  bool apply_facet_beam = false;
  bool apply_time_frequency_smearing = false;
  double facet_beam_update_time = 120.0;  // in seconds.
  bool save_a_terms = false;
  enum IDGMode { IDG_DEFAULT, IDG_GPU, IDG_CPU, IDG_HYBRID } idg_mode = IDG_DEFAULT;
  enum GriddingKernelMode grid_mode = GriddingKernelMode::KaiserBessel;
  enum VisibilityWeightingMode visibility_weighting_mode =
      VisibilityWeightingMode::NormalVisibilityWeighting;
  double baseline_dependent_averaging_in_wavelengths = 0.0;
  bool simulate_noise = false;
  double simulated_noise_std_dev = 0.0;
  std::string simulated_baseline_noise_filename;
  bool compound_jobs = false;
  bool shared_facet_reads = false;
  bool shared_facet_writes = false;

  /** @{
   * These settings all relate to the deconvolution.
   */
  std::set<aocommon::Polarization> linked_polarizations;
  size_t parallel_deconvolution_max_size = 0;
  size_t parallel_deconvolution_grid_width = 0;   // derived setting
  size_t parallel_deconvolution_grid_height = 0;  // derived setting
  size_t parallel_deconvolution_max_threads = 0;
  std::optional<double> auto_deconvolution_threshold_sigma;
  std::optional<double> absolute_deconvolution_threshold;
  std::optional<double> auto_mask_sigma;
  std::optional<double> absolute_auto_mask_threshold;
  size_t major_auto_mask_iterations = 2;
  double deconvolution_gain = 0.1;
  double deconvolution_m_gain = 1.0;
  double deconvolution_boosting = 1.0;
  radler::MajorIterationStrategy major_iteration_strategy = radler::MajorIterationStrategy::kDual;
  double local_rms_window = 25.0;
  double local_rms_strength = 1.0;
  radler::LocalRmsMethod local_rms_method = radler::LocalRmsMethod::kNone;
  radler::OptimizationAlgorithm component_optimization_algorithm =
      radler::OptimizationAlgorithm::kClean;
  bool save_source_list = false;
  size_t deconvolution_iteration_count = 0;
  size_t major_iteration_count = 12;
  bool allow_negative_components = true;
  bool stop_on_negative_components = false;
  bool use_sub_minor_optimization = true;
  bool squared_joins = false;
  double spectral_correction_frequency = 0.0;
  std::vector<float> spectral_correction;
  double multiscale_gain = 0.2;
  double multiscale_deconvolution_scale_bias = 0.6;
  size_t multiscale_max_scales = 0;
  double multiscale_convolution_padding = 1.1;
  aocommon::UVector<double> multiscale_scale_list;
  radler::MultiscaleShape multiscale_shape_function =
      radler::MultiscaleShape::kTaperedQuadraticShape;
  double deconvolution_border_ratio = 0.0;
  std::string fits_deconvolution_mask;
  std::string casa_deconvolution_mask;
  // Bit-mapped per-scale clean mask for multi-scale deconvolution
  std::string fits_scales_mask;
  bool horizon_mask = false;
  double horizon_mask_distance = 0.0;
  std::string local_rms_image;
  std::string python_deconvolution_filename;
  bool iuwt_snr_test = false;
  std::string more_sane_location;
  std::string more_sane_args;
  aocommon::UVector<double> more_sane_sigma_levels;
  schaapcommon::fitters::SpectralFittingMode spectral_fitting_mode =
      schaapcommon::fitters::SpectralFittingMode::kNoFitting;
  size_t spectral_fitting_terms = 0;
  std::string forced_spectrum_filename;
  std::string input_sky_model_filename;
  size_t sinc_window_size = 127;
  size_t drawn_spectral_term_count = 1;
  double drawn_sky_model_frequency = 0.0;
  double drawn_sky_model_bandwidth = 0.0;
  bool use_manual_phase_centre = false;
  double drawn_phase_centre_ra = 0.0;
  double drawn_phase_centre_dec = 0.0;
  /**
   * The number of channels used during deconvolution. This can be used to
   * image with more channels than deconvolution. Before deconvolution,
   * channels are averaged, and after deconvolution they are interpolated.
   * It is 0 when all channels should be used.
   */
  size_t deconvolution_channel_count = 0;

  /**
   * Type of deconvolution algorithm.
   */
  radler::AlgorithmType algorithm_type = radler::AlgorithmType::kGenericClean;
  /**
   * @}
   */

  /**
   * @brief Extract the settings that are relevant to the deconvolution.
   * Currently, it duplicates the existing settings into a DeconvolutionSettings
   * object.
   */
  radler::Settings GetRadlerSettings() const;

  schaapcommon::reordering::MSSelection GetMSSelection() const {
    schaapcommon::reordering::MSSelection selection;
    selection.SetInterval(start_timestep, end_timestep);
    selection.SetFieldIds(field_ids);
    selection.SetMinUVWInM(min_uvw_in_meters);
    selection.SetMaxUVWInM(max_uvw_in_meters);
    selection.SetEvenOrOddTimesteps(even_odd_timesteps);
    return selection;
  }

  bool IsSpectralFittingEnabled() const {
    return spectral_fitting_mode != schaapcommon::fitters::SpectralFittingMode::kNoFitting;
  }

  size_t GetFeatherSize() const {
    if (feather_size) {
      return *feather_size;
    } else {
      // Return the default: 1% of sqrt(width * height)
      return std::ceil(std::sqrt(trimmed_image_width * trimmed_image_height) * 0.01);
    }
  }

  bool UseMpi() const { return n_mpi_nodes > 0; }

  bool IsBandSelected(size_t band_index) const {
    // An empty selection means that all bands are selected
    return spectral_windows.empty() || spectral_windows.find(band_index) != spectral_windows.end();
  }

  /**
   * Determines if the gridder uses diagonal instrumental or full instrumental
   * polarizations.
   */
  aocommon::Polarization GetProviderPolarization(aocommon::Polarization entry_polarization) const;

  /**
   * True if either a h5parm solution file was specified or the beam is applied
   * while faceting.
   */
  bool UseFacetCorrections() const { return apply_facet_beam || !facet_solution_files.empty(); }

  /**
   * True when gridding is done with a-terms. This can either be enabled by
   * setting grid_with_beam to true or by providing an aterm config file.
   */
  bool GriddingUsesATerms() const { return grid_with_beam || !aterm_config_filename.empty(); }

  /**
   * True when the imaging uses any of the methods to apply a beam.
   * A beam can be applied through facetting (with solutions or beam),
   * through gridding with the beam or by correcting for the beam
   * in image space after imaging.
   */
  bool UsesBeam() const {
    return apply_primary_beam || apply_facet_beam || !facet_solution_files.empty() ||
           GriddingUsesATerms();
  }

  /**
   * Stores a copy of the command line used to launch WSClean.
   *
   * This is intended purely for informational purposes, such as writing
   * metadata to output FITS files.
   */
  void SetCommandLine(const std::string& command_line) { command_line_ = command_line; }
  const std::string& CommandLine() const { return command_line_; }

 private:
  void checkPolarizations() const;
  bool determineReorder() const;
  std::string determineDataColumn(bool verbose) const;
  void logImportantSettings() const;

  std::string command_line_;
};

}  // namespace wsclean

#endif
