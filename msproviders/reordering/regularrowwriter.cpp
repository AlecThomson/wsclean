#include "regularrowwriter.h"

#include <casacore/tables/Tables/ArrayColumn.h>

namespace wsclean {

void RegularRowWriter::Write(size_t row_nr, const casacore::Array<std::complex<float>>& data) {
  FillGap(row_nr);
  model_column_.put(row_nr, data);
  ++current_row_;
}

}  // namespace wsclean
