#!/usr/bin/env bash

source /ldas-ikda/local/geant4/11.1.1/bin/geant4.sh


deconv_dir="${ana_dir}/deconv/"
nutr_dir="${deconv_dir}/nutr_zn"
nutr_bld="${deconv_dir}/build_nutr_zn_offset"
geom="2024-10-30_to_2024-12-21"
casc="2p_0p"

if [[ $# -lt 1 ]];then
	echo "Please give a simulation ID. Number or name."
	exit 1 
fi

if [[ $# -lt 2 ]];then
	        echo "Please give a simulation ID (Number or name) and the number of statistics."
		        exit 1
fi

simname=$1

resp_dir=${deconv_dir}/det_response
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

energ_array=$(seq 2000 200 10000)

for i in ${energ_array[@]}; do
	echo "sim_${casc}_${simname}_${i}keV_hists.root: ${i} ${tot_counts}" >> "${out_dir_root_hists}/sim_${casc}_${simname}_hists.dat"; done

cd $out_dir_root

threads=240

init=$(cat << EOF
/run/numberOfThreads ${threads}
/run/initialize
/alpaca/cascade 0+ 2+ 0+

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

./sim_root_to_txt.py $casc $simname $en


done 

./root_to_hist.py $casc $simname 

./make_resp_matrix.sh $simname $casc
