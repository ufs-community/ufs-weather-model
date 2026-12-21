help([[
loads UFS Model prerequisites for Ursa/Intel LLVM
]])

source_sh("bash", "/opt/intel/oneapi/setvars.sh")
source_sh("bash", "/opt/intel/oneapi/compiler/2026.1/env/vars.sh")
source_sh("bash", "/opt/intel/oneapi/mpi/2021.18/env/vars.sh")
source_sh("bash", "/opt/intel/oneapi/mkl/2026.1/env/vars.sh")

prepend_path("MODULEPATH", "/lfs-c1b/work/alexander_richert/stack/spack-stack/envs/nco-sci-oneapi-2026.1.0/modules_flat/Core")

load("glibc/2.34")
load("gettext/1.0")
load("zlib/1.3.2")
load("sqlite/3.53.1")
load("util-linux-uuid/2.41")
load("python/3.11.15")
load("python-venv/1.0")
load("openblas/0.3.33")
load("libjpeg/3.1.3")
load("nghttp2/1.67.1")
load("curl/8.20.0")
load("zstd/1.5.7")
load("libyaml/0.2.5")
load("parallel-netcdf/1.12.3")
load("crtm-fix/3.1.2.0")
load("git-lfs/3.7.1")
load("bacio/2.4.1")
load("w3emc/2.13.0")
load("gftl/1.17.0")
load("udunits/2.2.28")


local ufs_modules = {
  {["jasper"]          = "4.2.8"},
  {["libpng"]          = "1.6.55"},
  {["hdf5"]            = "1.14.5"},
  {["netcdf-c"]        = "4.9.2"},
  {["netcdf-fortran"]  = "4.6.1"},
  {["py-pyyaml"]       = "6.0.3"},
  {["parallelio"]      = "2.6.2"},
  {["esmf"]            = "8.8.0"},
  {["fms"]             = "2024.03-gfs-constants"},
  {["bacio"]           = "2.4.1"},
  {["crtm"]            = "3.1.2"},
  {["g2"]              = "3.5.1"},
  {["g2tmpl"]          = "1.17.0"},
  {["ip"]              = "5.4.0"},
  {["sp"]              = "2.5.0"},
  {["w3emc"]           = "2.13.0"},
  {["gftl-shared"]     = "1.12.0"},
  {["mapl"]            = "2.53.4-esmf-8.8.0"},
  {["scotch"]          = "7.0.7"},
}

for i = 1, #ufs_modules do
  for name, default_version in pairs(ufs_modules[i]) do
    local env_version_name = string.gsub(name, "-", "_") .. "_ver"
    load(pathJoin(name, os.getenv(env_version_name) or default_version))
  end
end

nccmp_ver=os.getenv("nccmp_ver") or "1.9.0.1"
load(pathJoin("nccmp", nccmp_ver))
load("pmix/5.0.11")
load("libfabric/2.6.0")

setenv("CC", "mpiicx")
setenv("CXX", "mpiicpx")
setenv("FC", "mpiifx")
setenv("I_MPI_CC", "icx")
setenv("I_MPI_CXX", "icpx")
setenv("I_MPI_FC", "ifx")

setenv("CMAKE_Platform", "ursa.oneapi")

whatis("Description: UFS build environment")
