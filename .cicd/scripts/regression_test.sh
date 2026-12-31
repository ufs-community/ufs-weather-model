#!/bin/bash -x

export PATH=${PATH}:~/bin
echo "USER=${USER}"
echo "WORKSPACE=${WORKSPACE}"
export ACCNR=epic

export account="-a ${ACCNR}"
export workflow="-e"

export opt="-l"
export suite="rt.conf"
	[[ -n ${WM_OPERATIONAL_TESTS}                 ]] && opt="-n" && suite="${WM_OPERATIONAL_TESTS} ${UFS_COMPILER}" || return 0
	[[    ${WM_OPERATIONAL_TESTS} = default       ]] && opt="-n" && suite="control_p8 ${UFS_COMPILER}"
	[[    ${WM_OPERATIONAL_TESTS} = comprehensive ]] && opt="-l" && suite="rt.conf"
	[[    ${WM_OPERATIONAL_TESTS} = rt.conf       ]] && opt="-l" && suite="rt.conf"
	[[   "${suite}"               = rt.conf       ]] && opt="-l"

set -eu

export machine=${NODE_NAME}

SCRIPT_REALPATH=$(realpath "${BASH_SOURCE[0]}")
SCRIPTS_DIR=$(dirname "${SCRIPT_REALPATH}")
UFS_MODEL_DIR=$(realpath "${SCRIPTS_DIR}/../..")
readonly UFS_MODEL_DIR
echo "UFS MODEL DIR: ${UFS_MODEL_DIR}"

BUILD_DIR=${BUILD_DIR:-${UFS_MODEL_DIR}/build}
TESTS_DIR=${TESTS_DIR:-${UFS_MODEL_DIR}/tests}

pwd

function regression_test() {
	local machine=${1:-${NODE_NAME}}
	local machine_id=${machine,,} # tolower
	local WORKSPACE
	WORKSPACE="$(pwd)"
	local status=0

	git submodule update --init --recursive
	pwd
	ls -al .cicd/*
	cd tests
		pwd

		if [[ ${machine} =~ "Hercules" ]]
		then
		    echo "Running regression tests on ${machine}"
		    export dprefix=/work2/noaa/${ACCNR}/${USER}
		    sed "s|/noaa/stmp/|/noaa/${ACCNR}/stmp/|g" -i rt.sh
		    export ACCNR=epic
		    ./rt.sh -a "${ACCNR}" "${workflow}" "${opt}" "${suite}" | tee "${WORKSPACE}/tests/logs/RT-run-${machine}.log"
		    status=${PIPESTATUS[0]}
		    cd logs/
		    cp "RegressionTests_${machine_id}.log" "$(dirname "${WORKSPACE}")" #/work2/noaa/epic/role-epic/jenkins/workspace
		    git remote -v
		    git fetch --no-recurse-submodules origin
		    git reset FETCH_HEAD --hard
		    cd ../../..
		    pwd
		    cp "$(dirname "${WORKSPACE}")/RegressionTests_${machine_id}.log" "${WORKSPACE}/tests/logs/"
		    cd "${WORKSPACE}/tests/"
		elif [[ ${machine} =~ "Orion" ]]
		then
		    echo "Running regression tests on ${machine}"
		    cd ..
		    git --version
		    git submodule update --init --recursive
		    cd tests
		    export dprefix=/work2/noaa/${ACCNR}/${USER}
		    sed "s|/noaa/stmp/|/noaa/${ACCNR}/stmp/|g" -i rt.sh
		    ./rt.sh -a "${ACCNR}" "${workflow}" "${opt}" "${suite}" | tee "${WORKSPACE}/tests/logs/RT-run-${machine}.log"
		    status=${PIPESTATUS[0]}
		    cd logs/
		    cp "RegressionTests_${machine_id}.log" "$(dirname "${WORKSPACE}")" #/work3/noaa/epic/role-epic/jenkins/workspace
		    git remote -v
		    git fetch --no-recurse-submodules origin
		    git reset FETCH_HEAD --hard
		    cd ../../..
		    pwd
		    cp "$(dirname "${WORKSPACE}")/RegressionTests_${machine_id}.log" "${WORKSPACE}/tests/logs/"
		    cd "${WORKSPACE}/tests/"
		elif [[ ${machine} =~ "Gaea" ]]
		then
		    echo "Running regression tests on ${machine}"
		    ./rt.sh -a "${ACCNR}" "${workflow}" "${opt}" "${suite}" | tee "${WORKSPACE}/tests/logs/RT-run-${machine}.log"
		    status=${PIPESTATUS[0]}
		    unset LD_LIBRARY_PATH
		    cd logs/
		    cp "RegressionTests_${machine_id}.log" "$(dirname "${WORKSPACE}")" #/gpfs/f5/epic/scratch/role.epic/jenkins/workspace
		    git remote -v
		    git fetch --no-recurse-submodules origin
		    git reset FETCH_HEAD --hard
		    cd ../../..
		    pwd
		    cp "$(dirname "${WORKSPACE}")/RegressionTests_${machine_id}.log" "${WORKSPACE}/tests/logs/"
		    cd "${WORKSPACE}/tests/"
		elif [[ ${machine} =~ "Ursa" ]]
		then
		    echo "Running regression tests on ${machine}"
		    export ACCNR=epic
		    local workflow="-e"
		    ./rt.sh -a "${ACCNR}" "${workflow}" "${opt}" "${suite}" | tee "${WORKSPACE}/tests/logs/RT-run-${machine}.log"
		    status=${PIPESTATUS[0]}
		    cd logs/
		    cp "RegressionTests_${machine_id}.log" "$(dirname "${WORKSPACE}")" #/scratch2/NAGAPE/epic/role.epic/jenkins/workspace
		    git remote -v
		    git fetch --no-recurse-submodules origin
		    git reset FETCH_HEAD --hard
		    cd ../../..
		    pwd
		    cp "$(dirname "${WORKSPACE}")/RegressionTests_${machine_id}.log" "${WORKSPACE}/tests/logs/"
		    cd "${WORKSPACE}/tests/"
		elif [[ ${machine} =~ "Derecho" ]]
		then
		    echo "Running regression tests on ${machine}"
		    export ACCNR=nral0032
		    local workflow="-e"
		    ./rt.sh -a "${ACCNR}" "${workflow}" "${opt}" "${suite}" | tee "${WORKSPACE}/tests/logs/RT-run-${machine}.log"
		    status=${PIPESTATUS[0]}
		    cd logs/
		    cp "RegressionTests_${machine_id}.log" "$(dirname "${WORKSPACE}")" #/glade/derecho/scratch/epicufsrt/jenkins/workspace
		    git remote -v
		    git fetch --no-recurse-submodules origin
		    git reset FETCH_HEAD --hard
		    cd ../../..
		    pwd
		    cp "$(dirname "${WORKSPACE}")/RegressionTests_${machine_id}.log" "${WORKSPACE}/tests/logs/"
		    cd "${WORKSPACE}/tests/"
		else
		    echo "Running regression tests on ${machine}"
		    local workflow="-r"
		    ./rt.sh -a "${ACCNR}" "${workflow}" "${opt}" "${suite}" | tee "${WORKSPACE}/tests/logs/RT-run-${machine}.log"
		    status=${PIPESTATUS[0]}
		fi

	cd "${WORKSPACE}"

	echo "Testing concluded for ${machine}. status=${status}"
	return "${status}"
}

regression_test "${machine}"
