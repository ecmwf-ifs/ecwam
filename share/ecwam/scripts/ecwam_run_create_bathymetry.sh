#!/usr/bin/env bash

# (C) Copyright 2021- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

set -o pipefail
set +v

SCRIPTS_DIR="$( cd $( dirname "${BASH_SOURCE[0]}" ) && pwd -P )"
if [[ $(basename ${SCRIPTS_DIR}) == "bin" ]]; then
  SCRIPTS_DIR="$( cd $( dirname "${SCRIPTS_DIR}/$(readlink "${BASH_SOURCE[0]}")" ) && pwd -P )"
fi

source ${SCRIPTS_DIR}/ecwam_runtime.sh
ECWAM_CONTEXT=create_bathymetry
source ${SCRIPTS_DIR}/ecwam_parse_commandline.sh
source ${SCRIPTS_DIR}/ecwam_helper_functions.sh

function link_bathymetry_input() {
  local input_file="$1"
  local link_name="$2"
  if [[ ${input_file} == /* ]]; then
    if [[ ! -f ${input_file} || ! -r ${input_file} ]]; then
      echo "ERROR: Absolute bathymetry input is not a readable file: ${input_file}"
      return 1
    fi
  else
    log "${SCRIPTS_DIR}/ecwam_retrieve.sh" "${input_file}" "${DATA_DIR}/${input_file}" || return 1
    input_file="${DATA_DIR}/${input_file}"
  fi
  ln -sf -- "${input_file}" "${link_name}"
}

function cleanup() {
  shopt -s nullglob
  LOG_DIR=${RUN_DIR}/logs/create_bathymetry
  mkdir -p ${LOG_DIR}
  rm -rf ${LOG_DIR}/*
  mv ${WORK_DIR}/stdout.log ${LOG_DIR}/
  mv ${WORK_DIR}/stderr.log ${LOG_DIR}/

  unset -f echo
  echo
  echo "Log files have been copied to    ${LOG_DIR}"

  cd ${RUN_DIR}
  rm -rf ${WORK_DIR}

  shopt -u nullglob
}

#.############################################################################
#.
#. run_bathymetry generates unformatted bathymetry input files
#. for use by run_preproc 
#.
#. THE INPUT BATHYMETRY FILES CAN BE ANY OF 
#.  - ETOPO2: etopo2_2006apr.dat.gz
#.  - ETOPO1: ETOPO1_Ice_g_int.xyz.gz
#.
#.############################################################################

#. There are three possible ways to produce the bathymetry for WAM
#. It is controlled by llobstrct and wambathy.
#. If llobstrct is set to false then you will need to supply the mean bathymetry in the prescribed
#. format (see bathymetry_global_1.0). !!! This is the old way !!!.
#. You will NOT be using the unresolved bathymetry scheme that is now available
#. in this version of WAM.
#. If llobstrct is true (the default at ECMWF), then
#. The mean bathymetry and unresolved bathymetry attenuations coefficients will be created 
#. from the high resolution bathymetry data etopo2 (see data file etopo2_2006apr.dat.gz). 
#. (as obtained from the US NGDC web site. This is the version of April 2006).
#. Note that the input bathymetry is ETOP02, which means that it has a resolution of 2 arc minutes
#.
#. or with ETOPO1 (1 arc minute data set)
#. you will need to get it from NOAA web site:
#. https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO1/data/ice_surface/grid_registered/xyz/
#. 
# Bathymetry source (ETOPO1 or ETOPO2)
# For fine horizontal resolution (< 0.1 degree), use at least 36 directions !!!!!!!!
#
# The "reference_levels" input file is used to reset the reference level in the high resolution data set
# within specified areas (see create_wam_bathymetry). It is used to blank some land areas
# that would otherwise be interpreted as below sea level (hence sea) and sea areas that
# are outside the area of interest.

# MODEL SETUP:
##############

wamresol=$(read_config grid)
wamnfre=$(read_config frequencies)
wambathy=$(read_config bathymetry)

# Directory where the output from this job will be saved
########################################################
mkdir -p ${RUN_DIR}
cd ${RUN_DIR}

WORK_DIR=${RUN_DIR}/workdir_create_bathymetry_$(date "+%Y.%m.%d-%H.%M.%S")
mkdir -p ${WORK_DIR}
cd ${WORK_DIR}


#. PRODUCE BATHYMETRY TO BE USED BY WAM
#######################################

source ${SCRIPTS_DIR}/ecwam_configure.sh
ecwam_configure $wamresol $wamnfre $wambathy

if [[ $wambathy = "aqua" ]] ; then
  rm -f ${RUN_DIR}/wam_topo
  touch ${RUN_DIR}/wam_topo
  echo "\n\t aqua bathymetry: empty file ${RUN_DIR}/wam_topo created"
  exit 0
elif [[ $wambathy = "ETOPO1" ]] ; then
  REFERENCE_LEVELS=${ETOPO1_reference_levels}
elif [[ $wambathy = "ETOPO2" ]] ; then
  REFERENCE_LEVELS=${ETOPO2_reference_levels}
else
  echo "\n\n\t UNSUPPORTED value for bathymetry: ${wambathy}\n"
  abort 1
fi

if [[ ${wambathy} == ETOPO1 ]]; then
  subgrid_selection=${ECWAM_IPROPAGS_LIST-2}
else
  subgrid_selection=0,1,2
  if [[ ${ECWAM_IPROPAGS_LIST+x} ]]; then
    echo "Subgrid selection is ignored by ${wambathy}; using all schemes"
  fi
fi
if [[ ! ${subgrid_selection} =~ ^[012](,[012])*$ ]]; then
  echo "ERROR: ECWAM_IPROPAGS_LIST must be a comma-separated selection of 0, 1 and 2"
  exit 1
fi
IFS=, read -r -a selected_schemes <<< "${subgrid_selection}"
seen_schemes=,
for ip in "${selected_schemes[@]}"; do
  if [[ ${seen_schemes} == *",${ip},"* ]]; then
    echo "ERROR: Duplicate subgrid scheme ${ip} in ECWAM_IPROPAGS_LIST"
    exit 1
  fi
  seen_schemes+="${ip},"
done
selected_schemes=()
for ip in 0 1 2; do
  if [[ ${seen_schemes} == *",${ip},"* ]]; then
    selected_schemes+=("$ip")
  elif [[ -e ${RUN_DIR}/wam_subgrid_${ip} || -L ${RUN_DIR}/wam_subgrid_${ip} ]]; then
    echo "ERROR: Unselected ${RUN_DIR}/wam_subgrid_${ip} already exists; remove it or use a clean run directory"
    exit 1
  fi
done
link_bathymetry_input "${REFERENCE_LEVELS}" "${WORK_DIR}/reference_levels" || exit 1

cat > for_md5 <<EOF
${ecwam_bathymetry_version}
EOF

if [ -f grid_description ]; then
  cat grid_description >> for_md5
else
  cat >> for_md5 <<EOF
${xdella}
${amosop}
${amonop}
${amowep}
${amoeap}
${iper}
${irgg}
${fr1}
${wamnfre}
${ifre1}
EOF
fi

cat reference_levels >> for_md5
md5=$(cat for_md5 | md5sum | awk '{print $1}')

function set_bathymetry_filenames() {
  local precision="$1" ip
  WAM_TOPO=v${ecwam_bathymetry_version}/bathymetry_${precision}_${wamresol}_nfre${wamnfre}_${wambathy}_${md5}
  subgrid_files=()
  for ip in "${selected_schemes[@]}"; do
    subgrid_files[$ip]=v${ecwam_bathymetry_version}/wam_grib_subgrid_${precision}_${wamresol}_${ip}_${wamnfre}_${wambathy}_${md5}
  done
}

# Only double-precision files are cached
set_bathymetry_filenames dp
grid_files_found=true
if [[ ${regenerate} == true ]]; then
  grid_files_found=false
  echo "\n\n\t Regenerating bathymetry and subgrid files; generated-product caches will not be retrieved\n"
else
  for file in "${WAM_TOPO}" "${subgrid_files[@]}"; do
      ${SCRIPTS_DIR}/ecwam_retrieve.sh data/bathymetry/${file} ${DATA_DIR}/data/bathymetry/${file} || {
        grid_files_found=false
        echo "Could not retrieve data/bathymetry/${file}"
        break
      }
  done
fi

if [[ ${grid_files_found} == true ]]; then
  echo "\n\n\t File ${WAM_TOPO} and subgrid files have been found\n"
else
  echo "\n\n\t File ${DATA_DIR}/data/bathymetry/${WAM_TOPO} and/or subgrid files were not found\n"
  echo     "\t They need to be computed from the $wambathy data set\n"

  # We update the file names with the current precision to ensure we never accidentally
  # cache single-precision files
  set_bathymetry_filenames "${prec}"

  if [[ $wambathy = "ETOPO1" ]] ; then
    echo "\n\n\t Getting ETOPO1 data set\n"
    link_bathymetry_input "${ETOPO1}" ETOPO1_Ice_g_int.bin || exit 1
    CREATE_WAM_BATHYMETRY_EXE=${CREATE_WAM_BATHYMETRY_ETOPO1}-${prec}
  else
    echo "\n\n\t Getting ETOPO2 data set\n"
    link_bathymetry_input "${ETOPO2}" etopo2_2006apr.dat || exit 1
    CREATE_WAM_BATHYMETRY_EXE=${CREATE_WAM_BATHYMETRY_ETOPO2}-${prec}
  fi

  assert_executable_is_available ${CREATE_WAM_BATHYMETRY_EXE} || abort 4

  #. input files to create_wam_bathymetry
  cat > input_to_wam_bathymetry <<EOF
#User input to create_wam_bathymetry
EOF
  if [[ $wambathy = "ETOPO1" ]] ; then
    cat >> input_to_wam_bathymetry <<EOF
#Grib input of high resolution bathymetry:
F
#output of unresolved bathymetry obstruction coefficients:
${llobstrout}
#Grib output of unresolved bathymetry obstruction coefficients (if llobstrout is true} :
${llgribout}
EOF
  fi

  cat >> input_to_wam_bathymetry <<EOF
#Grid resolution (XDELLA):
${xdella}
#Domain boundaries S,N,W,E (DAMOSOP DAMONOP DAMOWEP DAMOEAP) :
${amosop} ${amonop} ${amowep} ${amoeap}
#PERIODIC DOMAIN (IPER=0 for NON-periodic domain, IPER=1 for periodic domain):
${iper}
#REGULAR LATLON GRID (IRGG=0) OR IRREGULAR GRID (IRGG=1):
${irgg}
#REFERENCE INITIAL FREQUENCY (FR1):
${fr1}
#TOTAL NUMBER OF FREQUENCIES (NFRE) AND INDEX OF FR1 (IFRE1)
${wamnfre} ${ifre1} 
#DO YOU WANT TO CREATE OUTPUT FILES TO PLOT WITH METVIEW AS GEOPOINTS
F
#OVER WHICH AREA (WEST-EAST-SOUTH-NORTH):
-6 36 30 46
#DO YOU ALSO WANT THE ORIGINAl BATHYMETRY ON THAT AREA AS A METVIEW FILE WITH GEOPOINTS
F
# Comma-separated subgrid schemes for IPROPAGS 0, 1, 2:
${subgrid_selection}
EOF

  trace_ls $(pwd)

  echo "\n\n\t Starting ${LAUNCH_SERIAL} $(which ${CREATE_WAM_BATHYMETRY_EXE}) with input: \n"
  log cat input_to_wam_bathymetry
  echo "\n+ ${LAUNCH_SERIAL} $(which ${CREATE_WAM_BATHYMETRY_EXE}) < input_to_wam_bathymetry\n"
  START=$(date +%s)
  log ${LAUNCH_SERIAL} ${CREATE_WAM_BATHYMETRY_EXE} < input_to_wam_bathymetry || {
    echo "${CREATE_WAM_BATHYMETRY_EXE} FAILED"
    cleanup
    exit 1
  }
  END=$(date +%s)
  DIFF=$(( $END - $START ))
  echo "\n\n\t Running ${LAUNCH_SERIAL} $(which ${CREATE_WAM_BATHYMETRY_EXE}) took $DIFF seconds\n"

  trace_ls $(pwd)

  cwamresol=${cwamresol:-$(python3 -c "print(\"{:05d}\".format(int(1000*${xdella})))")}

  if [[ ! -r wam_topo_${cwamresol} ]] ; then
    echo "\n\n\t File wam_topo_${cwamresol} does not exist\n\n"
    abort 9
  fi
  mkdir -p ${DATA_DIR}/data/bathymetry/$(dirname ${WAM_TOPO})
  mv wam_topo_${cwamresol} ${DATA_DIR}/data/bathymetry/${WAM_TOPO}

  if [[ $llobstrout = T ]] ; then
    for ip in "${selected_schemes[@]}"; do
      if [[ ! -r wam_grib_subgrid_${ip} ]] ; then
        echo "\n\n\t File wam_grib_subgrid_${ip} does not exist\n\n"
        abort 9
      fi
       mv wam_grib_subgrid_${ip} ${DATA_DIR}/data/bathymetry/${subgrid_files[$ip]}
    done
  else
    for ip in "${selected_schemes[@]}"
    do
      echo "llobstrout was set to false. No need for this file"
      rm -f ${DATA_DIR}/data/bathymetry/${subgrid_files[$ip]}
      touch ${DATA_DIR}/data/bathymetry/${subgrid_files[$ip]}
    done
  fi

fi

cd ${RUN_DIR}

ln -sf ${DATA_DIR}/data/bathymetry/${WAM_TOPO} wam_topo
echo "\n\t Bathymetry is available in DATA_DIR with symlink in RUN_DIR:\n\n\t   ${RUN_DIR}/wam_topo -> ${DATA_DIR}/data/bathymetry/${WAM_TOPO}"
for ip in "${selected_schemes[@]}"; do
   ln -sf ${DATA_DIR}/data/bathymetry/${subgrid_files[$ip]} wam_subgrid_${ip}
   echo "\n\t wam_grib_subgrid_${ip} is available in DATA_DIR with symlink in RUN_DIR:\n\n\t   ${RUN_DIR}/wam_subgrid_${ip} -> ${DATA_DIR}/data/bathymetry/${subgrid_files[$ip]}"
done

cleanup
