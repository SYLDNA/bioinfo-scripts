#!/bin/bash

#SBATCH -p v100
#SBATCH -q gpu
#SBATCH --gres=gpu:1
#SBATCH -c 8

cd /storage/zhangyanxiaoLab/daiyunpeng/Projects/ES_HiRES/analysis/20250311_Nagano_fasthigashi_downsample
chmod +x scripts/run_fasthigashi.py
source ~/.bashrc
conda init
conda activate fasthigashi

ratios=(0.05 0.1 0.2 0.3 0.6)
log_file="logs/run_fasthigashi_500k_serum_downsample.log"

for ratio in "${ratios[@]}"; do
    
    echo "Processing ratio: ${ratio}"
    echo "Logging to: ${log_file}"
    
    job_id=$(sbatch --job-name="fh_${ratio}" \
                    --output="${log_file}" \
                    --error="${log_file}" \
                    <<EOF
#!/bin/bash
#SBATCH -p v100-af
#SBATCH -q gpu
#SBATCH --gres=gpu:1
#SBATCH -c 8

./scripts/run_fasthigashi.py \
    --config configs/config_fasthigashi_Nagano_serum_${ratio}.JSON \
    --embedding_output results/fasthigashi_embeddings_serum_${ratio}.tsv \
    --rwr True \
    --batch_norm True \
    --rank 32 \
    --tol 1e-5 \
    --final_dim 32
EOF
    )
    
    job_id=$(echo $job_id | awk '{print $4}')
    echo "Submitted job ${job_id} for ratio: ${ratio}"
    
    while squeue -j $job_id > /dev/null 2>&1; do
        echo "Waiting for job ${job_id} to complete..."
        sleep 60
    done
    
    echo "Job ${job_id} completed."
    echo "----------------------------------------"
done

echo "All jobs completed!"
