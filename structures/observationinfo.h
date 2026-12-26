#ifndef OBSERVATION_INFO_H
#define OBSERVATION_INFO_H

#include <aocommon/io/serialstreamfwd.h>

#include <string>
#include <utility>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>

namespace wsclean {

struct ObservationInfo {
  double phaseCentreRA = 0.0;
  double phaseCentreDec = 0.0;
  std::string telescopeName;
  std::string observer;
  std::string fieldName;
  /// Direction at which the gridded Q and U are referenced to north. Only set for -correct-pa.
  double polRefRA = 0.0;
  double polRefDec = 0.0;

  /// Comparison operator, for use in tests.
  bool operator==(const ObservationInfo& other) const {
    return phaseCentreRA == other.phaseCentreRA && phaseCentreDec == other.phaseCentreDec &&
           polRefRA == other.polRefRA && polRefDec == other.polRefDec &&
           telescopeName == other.telescopeName && observer == other.observer &&
           fieldName == other.fieldName;
  }

  void Serialize(aocommon::SerialOStream& stream) const;
  void Unserialize(aocommon::SerialIStream& stream);
};

/// Generates observation info from the measurement set tables.
struct ObservationInfo ReadObservationInfo(casacore::MeasurementSet& ms, size_t fieldId);

/// Reads the J2000 right ascension and declination of DELAY_DIR in radians. This is the pointing
/// direction of dishes, and unlike the phase centre it is not changed by chgcentre.
std::pair<double, double> ReadDelayDirection(casacore::MeasurementSet& ms, size_t field_id);

}  // namespace wsclean

#endif
