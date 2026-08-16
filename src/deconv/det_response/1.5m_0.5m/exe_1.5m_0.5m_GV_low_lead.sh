#!/usr/bin/env bash

source ../../../../env.sh

deconv_src_dir="${ana_dir}/src/deconv"
nutr_dir="${deconv_src_dir}/nutr_sr"
deconv_gen_dir="${ana_dir}/gen/deconv"

echo $ana_dir
nutr_bld="${deconv_gen_dir}/build_nutr_sr_GV_leadlabr"
geom="2022-10-18_to_2022-11-25"
casc="1.5m_0.5m"

if [[ $# -lt 1 ]];then
	echo "Please give a simulation ID. Number or name."
	exit 1 
fi

if [[ $# -lt 2 ]];then
	        echo "Please give a simulation ID (Number or name) and the number of statistics."
		        exit 1
fi

simname="$1_GV_low_lead"

resp_dir=${deconv_gen_dir}/det_response
out_dir="${resp_dir}/${casc}/sim_${simname}/"
out_dir_root="${out_dir}/${casc}_root"
out_dir_root_hists="${out_dir}/${casc}_root_hist"
out_dir_txt="${out_dir}/${casc}_txt"
mkdir -p $out_dir
mkdir -p $out_dir_root
mkdir -p $out_dir_txt
mkdir -p $out_dir_root_hists
cd $out_dir

tot_counts=$2 

energ_array=($(seq 200 100 2000 | sed -E '/^(2800|3400|5600|6200|6600|6800)$/d'))

for i in ${energ_array[@]}; do
	echo "sim_${casc}_${simname}_${i}keV_hists.root: ${i} ${tot_counts}" >> "${out_dir_root_hists}/sim_${casc}_${simname}_hists.dat"; done

cd $out_dir_root

threads=240

init=$(cat << EOF
/run/numberOfThreads ${threads}
/run/initialize
/alpaca/cascade 3/2- 1/2- 3/2-


EOF
)
printf "%s\n" "$init" > "sim_${casc}_$simname.mac"

for en in ${energ_array[@]}; do 
cat >> "sim_${casc}_$simname.mac" << EOF


/alpaca/energies ${en} keV
/analysis/filename sim_${casc}_${simname}_${en}keV.root
/run/beamOn ${tot_counts}
EOF

done

# Ausführen der geant executable mit dem erstellten macro file 
echo "Execute simulation ID${simname} for cascade ${casc} with ${src_energy} keV and ${tot_counts} total statistics..." 


${nutr_bld}/${geom}/angcorr_${geom} --macro sim_${casc}_${simname}.mac


cd $resp_dir 


for en in ${energ_array[@]}; do 

${deconv_src_dir}/det_response/sim_root_to_txt.py $casc $simname $en


done 

${deconv_src_dir}/det_response/root_to_hist_low.py $casc $simname 

${deconv_src_dir}/det_response/make_resp_matrix.sh $simname $casc
