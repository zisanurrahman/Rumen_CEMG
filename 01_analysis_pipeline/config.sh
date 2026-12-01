# config.sh: the only file to edit before running. Every script in this bundle reads its paths from these variables
# (shell: ${VAR}; Python: os.path.expandvars("${VAR}"); R: Sys.getenv). Source it first:  source config.sh
export PROJECT_DIR=/path/to/rumen_cemg_project          # results/, metadata/, scripts/, logs/ live here
export READS_DIR=/path/to/reads                         # *_QC_trimmed_R1/R2.fastq.gz (NCBI BioProject PRJNA1561863)
export WORK_DIR=/path/to/scratch                        # large intermediates (host-removed reads, staging)
export DB_DIR=/path/to/databases                        # bovine/, plant_feed/, kraken2_public_rumen/, kraken2_custom/, checkm2/, gtdbtk/, dbcan/, gunc/, dram/
export TOOLS_DIR=/path/to/tools                         # HydDB/, patches/, envs/
export CONTAINER_DIR=/path/to/containers                # *.sif images named as in environment/software_versions.tsv
export ENV_DIR=/path/to/conda_envs                      # env_mge (HMMER/DIAMOND for HydDB)
export CONDA_BASE=/path/to/miniforge                    # conda installation holding the dbCAN / AMR environments
export FBA_VENV=/path/to/fba_venv                       # python venv with cobra 0.26.2, optlang 1.6.1, swiglpk 5.0.12
export MEDIUM_DIR=${PROJECT_DIR}/medium                 # medium_anaerobic_v2.csv, medium_def_anaerobic.tsv (06_metabolic_modelling/)
export ANNOT_DIR=/path/to/annotation_workdir            # dbCAN/AMR side of the functional annotation
export ANALYSIS_DIR=/path/to/analysis_tables            # downstream tables and figures (tables and figure inputs)
export OUT_DIR=${ANALYSIS_DIR}/out
export BASE_DIR=/path/to/base
export HOME_DIR=${HOME}
export HPC_LOGIN=your_ssh_host_alias                    # only used by the two-host annotation driver
export THREADS=32
# SLURM: every #SBATCH header is a generic example; set --account=YOUR_ACCOUNT and resources for your cluster.
# ${SLURM_TMPDIR} is the node-local scratch directory provided by SLURM.
