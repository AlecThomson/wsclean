#ifndef WSCLEAN_MSPROVIDERS_REORDERMS_H_
#define WSCLEAN_MSPROVIDERS_REORDERMS_H_

#include <string>
#include <vector>

#include <aocommon/vectormap.h>

#include <schaapcommon/reordering/storagemanagertype.h>

#include "reorderedhandle.h"

namespace schaapcommon::reordering {
struct ChannelRange;
class MSSelection;
}  // namespace schaapcommon::reordering

namespace wsclean {

class Settings;

/**
 * Reorders the measurement set into part files, one part for each entry of
 * @p channels.
 * @param temporary_directory The directory for the part files. If empty, the
 * temporary directory of the settings is used.
 */
ReorderedHandle ReorderMS(
    const std::string& ms_path,
    const std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>>& channels,
    const schaapcommon::reordering::MSSelection& selection, const std::string& data_column_name,
    const std::string& model_column_name,
    schaapcommon::reordering::StorageManagerType model_storage_manager, bool is_predict_mode,
    const Settings& settings, const std::string& temporary_directory = {});

}  // namespace wsclean

#endif
