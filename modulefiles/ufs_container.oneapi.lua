help([[
Load environment to compile ufs-weather-model in a container using Intel Classic w/spack-stack v1.9.2. 
This modulefile will switch to OneAPI compilers in the near future. 
]])

prepend_path("MODULEPATH", "/opt/intel/oneapi/2025.3/etc/modulefiles")
prepend_path("MODULEPATH", "/opt/spack-stack/spack-stack-2.1.1/envs/ufs-wm-env/modules/Core")

load("tbb/2022.3")
load("umf/1.0.2")
load("compiler-rt/2025.3.2")
load("compiler/2025.3.2")
load("mkl/2025.3")

stack_oneapi_ver=os.getenv("stack_oneapi_ver") or "2025.3.3"
stack_impi_ver=os.getenv("stack_impi_ver") or "2021.17"

load(pathJoin("stack-intel-oneapi-compilers", stack_oneapi_ver))
load(pathJoin("stack-intel-oneapi-mpi", stack_impi_ver))

cmake_ver=os.getenv("cmake_ver") or "3.31.8"
load(pathJoin("cmake", cmake_ver))

load("ufs_common")

nccmp_ver=os.getenv("nccmp_ver") or "1.9.0.1"
load(pathJoin("nccmp", nccmp_ver))

setenv("CC", "mpiicx")
setenv("CXX", "mpiicpx")
setenv("FC", "mpiifx")
setenv("I_MPI_CC", "icx")
setenv("I_MPI_CXX", "icpx")
setenv("I_MPI_F90", "ifx")

setenv("CMAKE_Platform", "container.oneapi")

whatis("Description: UFS build environment")
