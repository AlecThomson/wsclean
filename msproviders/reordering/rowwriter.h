#ifndef WSCLEAN_MSPROVIDERS_REORDERING_ROW_WRITER_H_
#define WSCLEAN_MSPROVIDERS_REORDERING_ROW_WRITER_H_

#include <optional>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/IO/AipsIO.h>
#include <casacore/tables/Tables/ScalarColumn.h>

namespace casacore {
template <typename T>
class ArrayColumn;
class MeasurementSet;
}  // namespace casacore

namespace schaapcommon::reordering {
class HandleData;
class MSSelection;
}  // namespace schaapcommon::reordering

namespace wsclean {

class RowWriter {
 public:
  virtual ~RowWriter() = default;

  virtual void Write(size_t row_nr, const casacore::Array<std::complex<float>>& data) = 0;
  virtual void Finish();

 protected:
  RowWriter(const casacore::MeasurementSet& ms, const schaapcommon::reordering::HandleData& handle,
            casacore::ArrayColumn<std::complex<float>>& data_column,
            casacore::ArrayColumn<std::complex<float>>& model_column, bool had_model_column);

  void FillGap(size_t up_to_row_nr);

  casacore::ArrayColumn<std::complex<float>>& data_column_;
  casacore::ArrayColumn<std::complex<float>>& model_column_;
  size_t current_row_ = 0;

 private:
  const schaapcommon::reordering::MSSelection& selection_;
  casacore::ScalarColumn<int> field_id_column_;
  const bool is_sisco_;
  std::optional<casacore::AipsIO> preserved_model_;
  casacore::Array<std::complex<float>> scratch_;
};

}  // namespace wsclean

#endif
