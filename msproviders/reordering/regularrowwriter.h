#ifndef WSCLEAN_MSPROVIDERS_REORDERING_STANDARD_ROW_WRITER_H_
#define WSCLEAN_MSPROVIDERS_REORDERING_STANDARD_ROW_WRITER_H_

#include "rowwriter.h"

namespace wsclean {

class RegularRowWriter final : public RowWriter {
 public:
  RegularRowWriter(const casacore::MeasurementSet& ms,
                   const schaapcommon::reordering::HandleData& handle,
                   casacore::ArrayColumn<std::complex<float>>& data_column,
                   casacore::ArrayColumn<std::complex<float>>& model_column, bool had_model_column)
      : RowWriter(ms, handle, data_column, model_column, had_model_column) {}

  void Write(size_t row_nr, const casacore::Array<std::complex<float>>& data) override;
};

}  // namespace wsclean

#endif
