#include "wgridder_implementation.h"

template class wsclean::WGridder<double>;

template <typename NumT>
template <typename Tms>
void wsclean::WGridder<NumT>::AddInversionMs(size_t n_rows, const double *uvw,
                                             const ducc0::cmav<double, 1> &freq, Tms &ms,
                                             const ducc0::cmav<size_t, 1> &freqlist_id,
                                             const ducc0::cmav<size_t, 1> &freqlist_nfreqs) {
  AddInversionMsImplementation(n_rows, uvw, freq, ms, freqlist_id, freqlist_nfreqs);
}
template void wsclean::WGridder<double>::AddInversionMs<
    wsclean::VisibilityCallbackBuffer<std::complex<float>> const>(
    size_t n_rows, const double *uvw, const ducc0::cmav<double, 1> &freq,
    wsclean::VisibilityCallbackBuffer<std::complex<float>> const &ms,
    const ducc0::cmav<size_t, 1> &freqlist_id, const ducc0::cmav<size_t, 1> &freqlist_nfreqs);
