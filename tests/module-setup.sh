#!/bin/bash
set -eu

# shellcheck disable=SC1091
if [[ ${MACHINE_ID} = hera ]] ; then
    # We are on NOAA Hera
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /apps/lmod/lmod/init/bash
    fi
    module purge

elif [[ ${MACHINE_ID} = ursa ]] ; then
    # We are on NOAA Ursa
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /apps/lmod/lmod/init/bash
    fi
    module purge

elif [[ ${MACHINE_ID} = orion ]] ; then
    # We are on Orion
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /apps/other/lmod/lmod/init/bash
    fi
    module purge

elif [[ ${MACHINE_ID} = hercules ]] ; then
    # We are on Hercules
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source  /apps/other/lmod/lmod/init/bash
    fi
    module purge

elif [[ ${MACHINE_ID} = wcoss2 ]] ; then
    # We are on NOAA Cactus or Dogwood
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /usr/share/lmod/lmod/init/bash
    fi
    module purge
    module reset
    
elif [[ ${MACHINE_ID} = nimbus ]] ; then
    # We are on NIMBUS
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /usr/share/lmod/lmod/init/bash
    fi
    module --force purge

elif [[ ${MACHINE_ID} = derecho ]] ; then
    # We are on NCAR Derecho
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /glade/u/apps/derecho/24.12/spack/opt/spack/lmod/8.7.37/gcc/12.4.0/nr3e/lmod/lmod/init/bash
    fi
    module --force purge
    
elif [[ ${MACHINE_ID} = gaeac5 ]] ; then
    # We are on GAEA
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        # We cannot simply load the module command.  The GAEA
        # /etc/profile modifies a number of module-related variables
        # before loading the module command.  Without those variables,
        # the module command fails.  Hence we actually have to source
        # /etc/profile here.
        source /etc/profile
    fi
    module reset
elif [[ ${MACHINE_ID} = gaeac6 ]]; then
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /opt/cray/pe/lmod/lmod/init/bash
    fi
    module reset

elif [[ ${MACHINE_ID} = gaeac7 ]]; then
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /opt/cray/pe/lmod/lmod/init/bash
    fi
    module reset

elif [[ ${MACHINE_ID} = container ]] ; then
    # We are in a container
    # Lmod init scripts reference FPATH (a ksh/zsh variable); disable nounset
    # temporarily so a clean bash environment does not trigger an unbound error.
    set +u
    if [[ -e /usr/share/lmod/lmod/init/bash ]] ; then
        source /usr/share/lmod/lmod/init/bash
    else
        source /usr/lmod/lmod/init/bash
    fi
    set -u
    module purge

elif [[ ${MACHINE_ID} = noaacloud ]] ; then
    # We are on NOAA Cloud
    module purge

elif [[ ${MACHINE_ID} = aws-ec2 ]] ; then
    # We are in a container
    if ( ! eval module help > /dev/null 2>&1 ) ; then
        source /usr/share/lmod/lmod/init/bash
    fi
    module purge

else
    echo WARNING: UNKNOWN PLATFORM 1>&2
fi
