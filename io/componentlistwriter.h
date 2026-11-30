#ifndef WSCLEAN_IO_COMPONENT_LIST_WRITER_H_
#define WSCLEAN_IO_COMPONENT_LIST_WRITER_H_

#include <functional>
#include <string>
#include <vector>

#include <aocommon/polarization.h>

#include <radler/radler.h>
#include <radler/work_table.h>
#include <radler/work_table_entry.h>

#include "../structures/primarybeamimageset.h"

namespace wsclean {

class OutputChannelInfo;
class Settings;
class ImagingTable;

/**
 * @brief Class for extracting the component list from the deconvolution
 * algorithm and writing it to a text file on disk - optionally, components are
 * corrected for the primary beam before writing to disk.
 *
 * When multiple polarizations are deconvolved jointly (-join-polarizations),
 * Radler stores the values of all polarizations in a single component list.
 * In that case, one file is written per polarization, named like the images,
 * e.g. "<prefix>-XX-sources.txt" and, for the imaginary part of XY,
 * "<prefix>-XYi-sources.txt". All files contain the same components in the
 * same order with the same names, which allows e.g. predicting the
 * instrumental polarizations for full-Jones or diagonal calibration.
 */
class ComponentListWriter {
 public:
  ComponentListWriter(const Settings& settings, std::unique_ptr<radler::WorkTable> table)
      : settings_(settings), deconvolution_table_(std::move(table)) {}

  /**
   * @brief Save source component list to disk.
   */
  void SaveSourceList(const radler::Radler& deconvolution, long double phase_centre_ra,
                      long double phase_centre_dec, long double l_shift, long double m_shift) const;

  /**
   * @brief Save primary beam corrected source components to disk.
   */
  void SavePbCorrectedSourceList(const radler::Radler& deconvolution, long double phase_centre_ra,
                                 long double phase_centre_dec, long double l_shift,
                                 long double m_shift) const;

  /**
   * Saves the 'fpb' source component list, in which sources are corrected for the piece-wise facet
   * beam. The correction_factors can be constructed using @ref GetFacetPbCorrectionMap().
   */
  void SaveFacetPbCorrectedSourceList(const radler::Radler& deconvolution,
                                      const std::vector<std::vector<double>>& correction_factors,
                                      std::span<const double> weights_per_channel,
                                      const ImagingTable& imaging_table,
                                      long double phase_centre_ra, long double phase_centre_dec,
                                      long double l_shift, long double m_shift) const;

 private:
  /**
   * A polarization as stored in the deconvolution: XY and YX are complex and
   * are stored as a real and imaginary part.
   */
  struct PolarizationSlot {
    aocommon::PolarizationEnum polarization;
    bool is_imaginary;
  };

  /**
   * The polarizations in the order of their values inside a component, as
   * given by the order of entries in a channel group of the deconvolution
   * table.
   */
  std::vector<PolarizationSlot> GetPolarizationSlots() const;

  /**
   * Splits the component list per polarization, applies @p correct to each
   * list and writes it to "<prefix>[-<pol>]<suffix>". With a single
   * polarization, the polarization is not added to the filename, which keeps
   * the original name "<prefix>-sources.txt".
   * @param only_scalar_correctable If true, polarizations for which a scalar
   * (Stokes I) primary beam correction is not meaningful are skipped.
   */
  void WritePerPolarization(const radler::Radler& deconvolution, const std::string& suffix,
                            bool only_scalar_correctable,
                            const std::function<void(radler::ComponentList&)>& correct,
                            long double phase_centre_ra, long double phase_centre_dec,
                            long double l_shift, long double m_shift) const;

  void CorrectChannelForPrimaryBeam(radler::ComponentList& list,
                                    const radler::WorkTableEntry& entry) const;

  PrimaryBeamImageSet LoadAveragePrimaryBeam(size_t image_index) const;

  const Settings& settings_;
  std::unique_ptr<radler::WorkTable> deconvolution_table_;
};

/**
 * Returns a vector such that vector[channel][facet] returns the Stokes I correction factor.
 */
std::vector<std::vector<double>> GetFacetPbCorrectionMap(
    std::span<const OutputChannelInfo> channel_infos);

}  // namespace wsclean

#endif
