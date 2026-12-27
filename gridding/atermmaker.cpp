#include "atermmaker.h"

#ifdef HAVE_EVERYBEAM

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <EveryBeam/aterms/atermconfig.h>
#include <EveryBeam/load.h>
#include <EveryBeam/options.h>

#include "../io/findmwacoefffile.h"
#include "../io/parsetreader.h"
#include "../main/settings.h"
#include "../msproviders/msprovider.h"

using everybeam::aterms::ATermBase;
using everybeam::aterms::ATermBeam;
using everybeam::aterms::ATermConfig;

namespace wsclean {

std::unique_ptr<ATermBase> MakeATermMaker(const Settings& settings, MSProvider& ms_provider,
                                          const aocommon::CoordinateSystem& system) {
  if (settings.aterm_config_filename.empty() && !settings.grid_with_beam) return nullptr;

  const size_t nr_stations = ms_provider.NAntennas();
  everybeam::ATermSettings aterm_settings;
  aterm_settings.save_aterms_prefix = settings.prefix_name;
  aterm_settings.data_column_name = settings.data_column_name;
  aterm_settings.filenames = settings.filenames;
  aterm_settings.aterm_update_interval = settings.beam_aterm_update_time;
  aterm_settings.padded_image_width = settings.padded_image_width;
  aterm_settings.trimmed_image_width = settings.trimmed_image_width;
  aterm_settings.max_support = settings.aterm_kernel_size;

  std::optional<SynchronizedMS> optional_ms = ms_provider.MsIfAvailable();
  if (!optional_ms) {
    throw std::runtime_error(
        "Gridding with beam or a-term configuration file is currently not "
        "supported without an on-disk measurement set");
  }
  if (!settings.aterm_config_filename.empty()) {
    ParsetReader parset_aterms(settings.aterm_config_filename);
    // If MWA MS and "beam" in aterms, get the path to the coefficient file
    if (everybeam::GetTelescopeType(**optional_ms) == everybeam::TelescopeType::kMWATelescope) {
      std::vector<std::string> aterms = parset_aterms.GetStringList("aterms");
      if (std::find(aterms.begin(), aterms.end(), "beam") != aterms.end()) {
        aterm_settings.coeff_path = wsclean::mwa::FindCoeffFile(settings.mwa_path);
      }
    }

    std::unique_ptr<ATermConfig> config(new ATermConfig(nr_stations, system, aterm_settings));
    config->SetSaveATerms(settings.save_a_terms, settings.prefix_name);
    config->Read(**optional_ms, parset_aterms, optional_ms->Filename());
    return config;
  } else {
    // If MWA MS, get the path to the coefficient file
    if (everybeam::GetTelescopeType(**optional_ms) == everybeam::TelescopeType::kMWATelescope) {
      aterm_settings.coeff_path = wsclean::mwa::FindCoeffFile(settings.mwa_path);
    }
    bool frequencyInterpolation = true;
    bool useChannelFrequency = true;
    std::string elementResponseModel =
        !settings.beam_model.empty() ? settings.beam_model : "DEFAULT";

    std::unique_ptr<ATermBeam> beam =
        ATermConfig::GetATermBeam(**optional_ms, system, aterm_settings, frequencyInterpolation,
                                  settings.beam_normalisation_mode, useChannelFrequency,
                                  elementResponseModel, settings.beam_mode);
    beam->SetSaveATerms(settings.save_a_terms, settings.prefix_name);
    beam->SetUpdateInterval(settings.beam_aterm_update_time);
    return beam;
  }
}

}  // namespace wsclean

#endif  // HAVE_EVERYBEAM
