#ifndef WSC_FITS_WRITER_H
#define WSC_FITS_WRITER_H

#include <optional>
#include <string>
#include <vector>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>

#include <schaapcommon/facets/facetimage.h>

#include <radler/radler.h>

#include "imagefilename.h"
#include "../main/settings.h"
#include "../scheduling/griddingjob.h"
#include "../structures/observationinfo.h"
#include "../structures/outputchannelinfo.h"
#include "../structures/imagingtable.h"

namespace wsclean {

/**
 * @brief Class to write FITS images with the appropriate generic and WSClean
 * specific keywords
 *
 * The configuration is set in the constructor. This includes a pointing,
 * possibly a shift and a default image size. The underlying FitsWriter object
 * can be obtained by a call to the Writer() function. This can be used to write
 * images of default size from a raw pointer.
 *
 * Images of different sizes can be written using the WriteImage() and
 * WriteFullNameImage() functions. These accept an Image as argument, which can
 * be of a different size than the default size supplied to the constructor.
 *
 * The WriteFullNameImage function also accepts facets, writing the correct size
 * and shift onto the FITS file.
 */
class WSCFitsWriter {
 public:
  WSCFitsWriter(const ImagingTableEntry& entry, bool is_imaginary, const Settings& settings,
                const std::optional<radler::Radler>& deconvolution,
                const ObservationInfo& observation_info, double l_shift, double m_shift,
                size_t major_iteration, const std::string& command_line,
                const OutputChannelInfo& channel_info, bool is_model, double start_time)
      : WSCFitsWriter(entry, entry.polarization, is_imaginary, settings, deconvolution,
                      observation_info, l_shift, m_shift, major_iteration, command_line,
                      channel_info, is_model, start_time) {}

  WSCFitsWriter(const ImagingTableEntry& entry, aocommon::PolarizationEnum polarization,
                bool is_imaginary, const Settings& settings,
                const std::optional<radler::Radler>& deconvolution,
                const ObservationInfo& observation_info, double l_shift, double m_shift,
                size_t major_iteration, const std::string& command_line,
                const OutputChannelInfo& channel_info, bool is_model, double start_time)
      : WSCFitsWriter(entry.bandStartFrequency, entry.bandEndFrequency, entry.outputChannelIndex,
                      entry.outputIntervalIndex, polarization, is_imaginary, settings,
                      deconvolution, observation_info, l_shift, m_shift, major_iteration,
                      command_line, channel_info, is_model, start_time) {}

  WSCFitsWriter(double band_start_frequency, double band_end_frequency, size_t output_channel_index,
                size_t output_interval_index, aocommon::PolarizationEnum polarization,
                bool is_imaginary, const Settings& settings,
                const std::optional<radler::Radler>& deconvolution,
                const ObservationInfo& observation_info, double l_shift, double m_shift,
                size_t major_iteration, const std::string& command_line,
                const OutputChannelInfo& channel_info, bool is_model, double start_time);

  explicit WSCFitsWriter(aocommon::FitsReader& templateReader);

  explicit WSCFitsWriter(const aocommon::FitsWriter& writer);

  aocommon::FitsWriter& Writer() { return _writer; }
  const aocommon::FitsWriter& Writer() const { return _writer; }

  size_t Width() const { return _writer.Width(); }
  size_t Height() const { return _writer.Height(); }
  void SetImageDimensions(size_t width, size_t height) {
    _writer.SetImageDimensions(width, height);
  }

  void WriteImage(const std::string& suffix, const aocommon::Image& image);

  void WriteFullNameImage(const std::string& fullname, const aocommon::Image& image);

  void WriteFullNameImage(const std::string& fullname, const aocommon::Image& image,
                          const schaapcommon::facets::Facet& facet);

  void WriteFullNameImage(const std::string& fullname,
                          const schaapcommon::facets::FacetImage& facetimage);

  void WriteUV(const std::string& suffix, const aocommon::Image& image);

  /**
   * Restore an elliptical beam using a FFT deconvolution directly from images.
   */
  static void Restore(const class Settings& settings);

  static void RestoreList(const class Settings& settings);

 private:
  void setSettingsKeywords(const Settings& settings, const std::string& commandLine);

  void setGridderConfiguration(const Settings& settings, const ObservationInfo& observationInfo,
                               double l_shift, double m_shift, double startTime);

  void setDeconvolutionKeywords(const Settings& settings);

  void setDeconvolutionResultKeywords(size_t minorIterationNr, size_t majorIterationNr);

  void setChannelKeywords(double band_start, double band_end,
                          aocommon::PolarizationEnum polarization,
                          const OutputChannelInfo& channelInfo);

  void copyWSCleanKeywords(aocommon::FitsReader& reader);

 private:
  aocommon::FitsWriter _writer;
  std::string _filenamePrefix;
};

/**
 * Creates WSCFitsWriters for the images of imaging table entries. It holds
 * the state of the run that goes into the fits headers, so that jobs can write
 * images with the same FITS keywords as the images written in wsclean.cpp. The
 * referenced objects must outlive the factory.
 */
class WSCFitsWriterFactory {
 public:
  WSCFitsWriterFactory(const Settings& settings, const std::optional<radler::Radler>& deconvolution,
                       const ObservationInfo& observation_info, double l_shift, double m_shift,
                       size_t major_iteration_nr,
                       const std::vector<OutputChannelInfo>& info_per_channel, double start_time)
      : settings_(&settings),
        deconvolution_(&deconvolution),
        observation_info_(&observation_info),
        l_shift_(l_shift),
        m_shift_(m_shift),
        major_iteration_nr_(major_iteration_nr),
        info_per_channel_(&info_per_channel),
        start_time_(start_time) {}

  // Creates a writer for the polarization of the entry.
  WSCFitsWriter Create(const ImagingTableEntry& entry, bool is_imaginary, bool is_model) const {
    return Create(entry, entry.polarization, is_imaginary, is_model);
  }

  WSCFitsWriter Create(const ImagingTableEntry& entry, aocommon::PolarizationEnum polarization,
                       bool is_imaginary, bool is_model) const {
    return Create(entry, polarization, (*info_per_channel_)[entry.outputChannelIndex], is_imaginary,
                  is_model);
  }

  // Creates a writer with the given channel info, instead of the info of
  // the entry's output channel.
  WSCFitsWriter Create(const ImagingTableEntry& entry, aocommon::PolarizationEnum polarization,
                       const OutputChannelInfo& channel_info, bool is_imaginary,
                       bool is_model) const {
    return WSCFitsWriter(entry, polarization, is_imaginary, *settings_, *deconvolution_,
                         *observation_info_, l_shift_, m_shift_, major_iteration_nr_,
                         settings_->CommandLine(), channel_info, is_model, start_time_);
  }

 private:
  const Settings* settings_;
  const std::optional<radler::Radler>* deconvolution_;
  const ObservationInfo* observation_info_;
  double l_shift_;
  double m_shift_;
  size_t major_iteration_nr_;
  const std::vector<OutputChannelInfo>* info_per_channel_;
  double start_time_;
};

/**
 * Creates a fits writer for the images of a gridding job.
 * @param start_time Start time of the gridded data, for the fits header.
 */
WSCFitsWriter CreateJobFitsWriter(const GriddingJob& job, const Settings& settings,
                                  const OutputChannelInfo& channel_info,
                                  aocommon::PolarizationEnum polarization, bool is_imaginary,
                                  bool is_model, double start_time);

}  // namespace wsclean

#endif
