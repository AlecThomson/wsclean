#include "rowwriter.h"

#include <cassert>

#include <casacore/casa/IO/ArrayIO.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/tables/Tables/ArrayColumn.h>

#include <schaapcommon/reordering/handledata.h>
#include <schaapcommon/reordering/reordering.h>

namespace wsclean {

RowWriter::RowWriter(const casacore::MeasurementSet& ms,
                     const schaapcommon::reordering::HandleData& handle,
                     casacore::ArrayColumn<std::complex<float>>& data_column,
                     casacore::ArrayColumn<std::complex<float>>& model_column,
                     bool had_model_column)
    : data_column_(data_column),
      model_column_(model_column),
      selection_(handle.selection_),
      field_id_column_(ms, casacore::MS::columnName(casacore::MS::FIELD_ID)),
      is_sisco_(ms.actualTableDesc().columnDesc(handle.model_column_name_).dataManagerType() ==
                "SiscoStMan") {
  if (is_sisco_ && had_model_column && model_column_.isDefined(0) &&
      selection_.FieldIds().front() != schaapcommon::reordering::MSSelection::kAllFields) {
    // Sisco replaces the entire column on write. Save the rows in other fields
    // before writing, since Sisco's reader and writer share baseline state.
    for (size_t row = 0; row != model_column_.nrow(); ++row) {
      if (selection_.IsFieldSelected(field_id_column_(row))) continue;
      if (!preserved_model_) {
        const std::string prefix = schaapcommon::reordering::GetFilenamePrefix(
            handle.ms_path_, handle.temporary_directory_);
        preserved_model_.emplace(prefix + "-preserved-model.tmp", casacore::ByteIO::Scratch);
      }
      model_column_.get(row, scratch_, true);
      *preserved_model_ << scratch_;
    }
    if (preserved_model_) preserved_model_->setpos(0);
  }
}

void RowWriter::FillGap(size_t up_to_row_nr) {
  assert(current_row_ <= up_to_row_nr);
  for (; current_row_ < up_to_row_nr; ++current_row_) {
    if (!selection_.IsFieldSelected(field_id_column_(current_row_))) {
      if (preserved_model_) {
        *preserved_model_ >> scratch_;
        model_column_.put(current_row_, scratch_);
        continue;
      }
      if (!is_sisco_ && model_column_.isDefined(current_row_)) continue;
    }
    scratch_.resize(data_column_.shape(current_row_));
    scratch_ = 0.0f;
    model_column_.put(current_row_, scratch_);
  }
}

void RowWriter::Finish() { FillGap(data_column_.nrow()); }

}  // namespace wsclean
