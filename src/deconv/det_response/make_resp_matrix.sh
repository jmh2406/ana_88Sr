#!/usr/bin/env bash

if [ "$#" -ne 2 ]; then
    echo Please give a simulation ID. Name or number.
    exit 1
fi


source ../../../env.sh
echo $ana_dir

simname=$1
dir=$2

deconv_dir="${ana_dir}/deconv"
boris_dir="${ana_dir}/external/boris"
resp_dir="${ana_dir}/gen/deconv/det_response"



cd $resp_dir
if [ -d "$dir" ]; then
    if [ -x "$dir/sim_${simname}/$dir_root" ]; then
        echo $dir

        echo ">>> Running makematrix for $dir ..."

        sim_dir=${resp_dir}/${dir}/sim_${simname}
        root_path=${sim_dir}/${dir}_root_hist/
        dat_path=${root_path}/sim_${dir}_${simname}_hists.dat 
        echo ${boris_dir}

        ${boris_dir}/bin/makematrix  --sim-dir $root_path --max-energy 12001 $dat_path ${sim_dir}/resp_matrix_${dir}_${simname}.h5
    else
        echo "Root files are missing. No matrix can be determined "
    fi
fi
