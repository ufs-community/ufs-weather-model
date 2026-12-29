help([[
  This module loads libraries required for building and running UFS Weather Model 
  on the NOAA RDHPC machine Gaea C7 using Intel-2025.3.1.
]])

whatis([===[Loads libraries needed for building the UFS Weather Model on Gaea C7]===])

local root = "/ncrc/proj/epic/spack-stack/c7/spack-stack-2.1.1/envs/ue-oneapi-2025.3.1/modules"

-- higher priority = searched first; all are ahead of system (unprioritized) paths
prepend_path{"MODULEPATH", pathJoin(root, "cray-mpich/9.2.0/intel-oneapi-compilers/2025.3.1"), priority=150}
prepend_path{"MODULEPATH", pathJoin(root, "cray-mpich/9.2.0/gcc/16.1.0"), priority=140}
prepend_path{"MODULEPATH", pathJoin(root, "intel-oneapi-compilers/2025.3.1"), priority=130}
prepend_path{"MODULEPATH", pathJoin(root, "gcc/16.1.0"), priority=120}
prepend_path{"MODULEPATH", pathJoin(root, "Core"), priority=110}

stack_intel_ver=os.getenv("stack_intel_ver") or "2025.3.1"
load(pathJoin("stack-intel-oneapi-compilers", stack_intel_ver))

stack_cray_mpich_ver=os.getenv("stack_cray_mpich_ver") or "9.2.0"
load(pathJoin("stack-cray-mpich", stack_cray_mpich_ver))

cmake_ver=os.getenv("cmake_ver") or "3.31.8"
load(pathJoin("cmake", cmake_ver))

load("ufs_common")

nccmp_ver=os.getenv("nccmp_ver") or "1.9.0.1"
load(pathJoin("nccmp", nccmp_ver))

setenv("I_MPI_CC", "icx")
setenv("I_MPI_CXX", "icpx")
setenv("I_MPI_FC", "ifx")

setenv("CC","icx")
setenv("CXX","icpx")
setenv("FC","ifx")
setenv("CMAKE_Platform","gaeac7.oneapi")
