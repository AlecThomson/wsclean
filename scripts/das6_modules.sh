module purge

module load spack/2026.12.23

module load boost
module load casacore
module load cfitsio
module load dp3
module load everybeam
module load fftw
module load gsl
module load hdf5
module load idg
module load openblas
module load openmpi

# Use Python 3.14 from Spack, since the Python packages below only work with 3.14.
module load python
module load py-astropy
module load py-casacore
module load py-h5py
module load py-numpy
module load py-pybind11
module load py-pytest

# Python dependencies. The modules only load the main package.
module load py-astropy-iers-data
module load py-pyerfa
module load py-iniconfig
module load py-packaging
module load py-pluggy
module load py-pygments
module load py-pyyaml
