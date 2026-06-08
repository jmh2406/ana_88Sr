#!/usr/bin/env bash



source ../../../env.sh
echo $ana_dir 

deconv_src_dir="${ana_dir}/src/deconv"
deconv_gen_dir="${ana_dir}/gen/deconv"
resp_dir=${deconv_gen_dir}/det_response

cd $resp_dir 

energ_array=($(seq 2000 200 12000 | sed -E '/^(2800|3400|5600|6800)$/d'))

for en in ${energ_array[@]}; do 

${deconv_src_dir}/det_response/sim_root_to_txt.py 1p_0p 10M_GV $en

done 
