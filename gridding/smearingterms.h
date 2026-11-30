#ifndef WSCLEAN_GRIDDING_SMEARING_TERMS_H_
#define WSCLEAN_GRIDDING_SMEARING_TERMS_H_

#include <cmath>

#include <aocommon/banddata.h>

namespace wsclean {
namespace internal {
inline double Sinc(double x) { return std::abs(x) < 1e-6 ? 1.0 : std::sin(x) / x; }
}  // namespace internal

/**
 * The two parts of the time and frequency smearing of a visibility: the
 * frequency smearing term, which multiplied with the width of a channel gives
 * the argument of the sinc for the frequency smearing of that channel, and the
 * time smearing term, which multiplied with a channel frequency gives the
 * argument of the sinc for the time smearing of that channel.
 */
struct SmearingTerms {
  /// Bandwidth smearing coefficient (π × geometric delay)
  double delta_frequency = 0.0;
  /// The differential time associated with the baseline rotation
  double delta_time = 0.0;

  /**
   * The smearing factor of a channel. The width is taken per channel,
   * because the channels of a band can differ in width. With BDA, the last
   * channel of a band is wider when the averaging factor does not divide the
   * number of channels (when the BDA data is made with DP3).
   */
  double Factor(const aocommon::BandData& band, size_t channel) const {
    return internal::Sinc(delta_frequency * band.ChannelWidth(channel)) *
           internal::Sinc(delta_time * band.ChannelFrequency(channel));
  }
};

inline SmearingTerms ComputeSmearingTerms(const double* dlmn, double cos_phase_centre_dec,
                                          double sin_phase_centre_dec, const double* uvw,
                                          double interval) {
  /**
   * Length of a sidereal day in seconds.
   */
  constexpr double kSiderealDay = 86164.0905;
  constexpr double kSpeedFactor = 2.0 * M_PI / kSiderealDay;

  const double angular_speed = interval * kSpeedFactor;

  // scaled_ncp_uvw is initialized with the NCP for epoch J2000.
  // The expression is simpler than for the the current epoch (of the
  // observation). The first element is zero and that is currently assumed where
  // scaled_ncp_uvw_ is used. If the initialization here is modified to the more
  // accurate current epoch with a non-zero first element, please update the
  // usage as well
  const double scaled_ncp_uvw[3]{0.0, angular_speed * cos_phase_centre_dec,
                                 angular_speed * sin_phase_centre_dec};

  const double delta_frequency =
      M_PI * (uvw[0] * dlmn[0] + uvw[1] * dlmn[1] + uvw[2] * dlmn[2]) / aocommon::kSpeedOfLight;

  // Below terms with scaled_ncp_uvw_[0] are commented out because for epoch
  // J2000 this element is zero. In case the initialization of
  // scaled_ncp_uvw_ is modified to the current epoch,
  // these terms need to be uncommented, because then they are non-zero.
  const double delta_time =
      M_PI *
      (dlmn[0] * (uvw[1] * scaled_ncp_uvw[2] - uvw[2] * scaled_ncp_uvw[1]) +
       dlmn[1] * (/* uvw[2] * scaled_ncp_uvw[0] */ -uvw[0] * scaled_ncp_uvw[2]) +
       dlmn[2] * (uvw[0] * scaled_ncp_uvw[1] /* - uvw[1] * scaled_ncp_uvw[0] */)) /
      aocommon::kSpeedOfLight;
  return {delta_frequency, delta_time};
}

}  // namespace wsclean

#endif
