#include "sourcelistjob.h"

#include <radler/radler.h>
#include <radler/work_table.h>

#include "../../io/componentlistwriter.h"
#include "../settings.h"

namespace wsclean {

std::unique_ptr<JobResult> SourceListJob::Run(JobContext& context) {
  const Settings& settings = context.settings;
  const double ra = observation_info_.phaseCentreRA;
  const double dec = observation_info_.phaseCentreDec;

  std::unique_ptr<radler::WorkTable> deconvolution_table = table_.CreateDeconvolutionTable(
      settings.deconvolution_channel_count, *psf_images_, *model_images_, *residual_images_);
  ComponentListWriter component_list_writer(settings, std::move(deconvolution_table));
  component_list_writer.SaveSourceList(*radler_, ra, dec, l_shift_, m_shift_);
  if (settings.UsesBeam()) {
    component_list_writer.SavePbCorrectedSourceList(*radler_, ra, dec, l_shift_, m_shift_);
    if (settings.UseFacetCorrections()) {
      const std::vector<std::vector<double>> corrections =
          GetFacetPbCorrectionMap(*info_per_channel_);
      std::vector<double> weights(info_per_channel_->size());
      for (size_t i = 0; i != info_per_channel_->size(); ++i)
        weights[i] = (*info_per_channel_)[i].weight;
      component_list_writer.SaveFacetPbCorrectedSourceList(
          *radler_, corrections, weights, *imaging_table_, ra, dec, l_shift_, m_shift_);
    }
  }
  return std::make_unique<EmptyJobResult>();
}

}  // namespace wsclean
