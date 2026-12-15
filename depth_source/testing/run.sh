#!/bin/bash

#SBATCH --job-name=deepDEPTH
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=8-00:00:00
#SBATCH --output=doTrial/%J.out
#SBATCH --error=doTrial/%J.err


var=$(($SLURM_ARRAY_TASK_ID -1))
var2=$(($var * 2))
var2p1=$(($var2 + 1))

cd $SLURM_SUBMIT_DIR
# bash -c "python nohup_submit.py"

source /home/madhu/miniconda3/bin/activate ModelTraining
# bash -c "sleep 8d"
echo $var2
dt=$(date '+%d/%m/%Y %H:%M:%S');
echo "old"
echo "$dt"
bash -c "./only_memb_prob/DEPTH -i /storage/madhu/deep/DEPTH_MAKER/depth_source/depth_source/testing/5gae_memb.pdb -o /storage/madhu/deep/DEPTH_MAKER/depth_source/depth_source/testing/delete_me/5gae_memb_old"
# bash -c "./fixed_memb/DEPTH -i /storage/madhu/deep/DEPTH_MAKER/depth_source/depth_source/testing/5gae_memb.pdb -o /storage/madhu/deep/DEPTH_MAKER/depth_source/depth_source/testing/delete_me/5gae_memb_fixed"

fdt=$(date '+%d/%m/%Y %H:%M:%S');
echo "$fdt"
