##!/usr/bin/python
import argparse
import subprocess
from textwrap import dedent as twdd

#functions
def handle_program_options():
    descr = """\
    Complete pipeline of single-cell decontamination using \
    taxonomic assignation. 
    Program arguments
    -----------------"""

    parser = argparse.ArgumentParser(description=twdd(descr),
                           formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-i', '--input', required=True,
                        help="Path to the trimmed reads folder")
    parser.add_argument('-l', '--sample_list', required=True,
                        help="Path to index file of samples to process.")
    parser.add_argument('-o', '--output', required=True,
                            help="Output path where directories will be built")
    parser.add_argument('-k', '--kraken_db', required=True,
                        help="Path to the kraken database folder")
    parser.add_argument('-n', '--name', required=False, default='Sincere_run',
                            help="Name of the run and main directory")
    parser.add_argument('-b', '--blacklist', required=False, default=None,
                        help="Path to a blacklist file containing the taxon that should be systematically removed from the dataset (one taxid per line). Carefull it will eliminate all the children taxa as well!")
    parser.add_argument('-t', '--threads', type=int ,default=1,
                        help="Number of threads")
    parser.add_argument('-m', '--mem', action='store_true',
                        help="Allow kraken to run on memory (optionnal, otherwise will run kraken2 with the --memory-mapping option that avoid loading kraken database into the memory but require significantly higher computation time. If you want to load kraken2 database into the memory best to make sure you allocated enough memory the PFPplus kraken2 database require 300G and the nt database 750G to run properly for example). ")
    parser.add_argument('-cs', '--confidence_score', required=False, default=0,
                        help="Kraken2 confidence score. See https://github.com/DerrickWood/kraken2/wiki/Manual#confidence-scoring for more details.")
    parser.add_argument('-f', '--fasta', action='store_true',
                        help="Add this argument if you want to generate a file of fasta sequences for the outliers found at the step 2.")
    parser.add_argument('-sp','--splashome', action='store_true',
                        help='Use this option if you want to perform the splashome filter step of the pipeline.')
    parser.add_argument('-ta', '--thres_anomaly', type=float ,default=1,
                        help="Must be a value between 0 and 1, indicate the proportion of the collection allowed to present the same main taxa (default = 1: for no alert for overrepresented main taxa). Only used if '--splashome' option is enabled.")
    parser.add_argument('-ts', '--thres_samples', type=float, default=0.1,
                        help="Allowed proportion for a taxa to be found in samples \
                            and considered as contaminant when less than the float value, must be a value between 0 and 1")
    parser.add_argument('-to', '--thres_outliers', type=float, default=0.2,
                        help="Minimal proportion for a taxa found in outliers to be \
                            considered as contaminant when upper than the float value, must be a value between 0 and 1")
    parser.add_argument('-e', '--email', required=True, 
                        help='An email adress to be provided to Entrez as it is required to use E-utilities.')
    parser.add_argument('-c', '--contaminants', required=False, default='Default',
                        help="Path to a text file containing the tax ID of taxa that should be systematically removed from the dataset (one tax ID per line). Careful it will eliminate all the children taxa as well! Using by default the recommended file generated from the previous steps of this workflow, but it can also be a 'blacklist' file with taxa the user want to exclude. Put 'None' if you don't wish to use a contaminant list.")
    parser.add_argument('-j', '--keep_junk_contigs', action='store_true',
                        help="If this option is selected the contigs discarded by the assembly cleaning will be stored and analyzed for possible mobile elements.")
    parser.add_argument('-a', '--annotation', action='store_true',
                        help="If this option is selected the annotation of the assembly will be performed with bakta.")
    parser.add_argument('-ba', '--bakta_db', required=False,
                        help="The path to bakta database for genome annotation. Required and only needed if '--annotation' option is enabled.")
    parser.add_argument('-p', '--platon_db', required=False, 
                        help="The path to platon database for plasmid identification. Required and only needed if '--keep_junk_contigs' option is enabled.")
    parser.add_argument('-af', '--assembly_filtering', action='store_true',
                         help="Use this option if you want to perform the assembly filtering step of the pipeline.")
    parser.add_argument('-co', '--completeness_threshold', required=False, type=int, default=50,
                        help="Must be an integer between 0 and 100, indicate the minimum completeness percentage to keep the assembly evaluated by CheckM.")
    parser.add_argument('-ct', '--contamination_threshold', required=False, type=int, default=10,
                        help="Must be an integer between 0 and 100, indicate the maximum contamination percentage to keep the assembly evaluated by CheckM.")
    return parser.parse_args()


if __name__ == "__main__":
    ### general parameters 
    arguments = handle_program_options()
    path_input = arguments.input
    path_index_file = arguments.sample_list
    output = arguments.output           
    suffix = arguments.name
    path_blacklist = arguments.blacklist
    kraken_db = arguments.kraken_db
    mem = arguments.mem
    nb_thread = arguments.threads
    confidence_score = arguments.confidence_score
    main_abnormal_threshold= arguments.thres_anomaly
    get_Fasta = arguments.fasta
    splashome = arguments.splashome
    thres_outliers = arguments.thres_outliers       
    thres_samples = arguments.thres_samples
    email = arguments.email
    contaminants = arguments.contaminants
    keep_junk = arguments.keep_junk_contigs
    annotation = arguments.annotation
    bakta_db = arguments.bakta_db
    platon_db = arguments.platon_db
    assembly_filtering = arguments.assembly_filtering
    completeness_threshold = arguments.completeness_threshold
    contamination_threshold = arguments.contamination_threshold

    #Default path of the contaminants list if this parameter was not given
    if contaminants == "Default":
        contaminants = f"{output}/meta_analysis/contaminants_{suffix}.txt"

    ##Option activation
    if mem == True:
        cmd_mem = "-m"
    else:
        cmd_mem = ""

    if get_Fasta == True:
        cmd_fasta = "-f"
    else:
        cmd_fasta = ""

    if annotation == True:
        cmd_annot = f"-a -b {bakta_db}"
    else:
        cmd_annot = ""

    if keep_junk == True:
        cmd_junk = f"-j -p {platon_db}"
    else:
        cmd_junk = ""

    ##Creation of the sample list
    with open(path_index_file, "r") as pi_file:
        sample_list = [line.strip() for line in pi_file.readlines()]

    ##Run Step 1 (Reads filtering)
    print(f"Starting the Step 1 : Reads filtering.")
    for sample in sample_list:
        cmd_step1 = f"python Sincere-data_reads_filtering.py -i {path_input} -d {sample} -o {output} -n {suffix} -k {kraken_db} -b {path_blacklist} -t {nb_thread} -cs {confidence_score} {cmd_mem}"
        print(f"Reads filtering for sample {sample} with the command : {cmd_step1}")
        subprocess.run(cmd_step1, shell=True)

    ##Run splashome filter step (if enabled)
    if splashome == True:
        cmd_sp = f"python splashome_filter.py -l {path_index_file} -o {output} -n {suffix} -b {path_blacklist} -ta {main_abnormal_threshold}"
        print(f"Splashome filter step enabled, starting it with the command : {cmd_sp}")
        subprocess.run(cmd_sp, shell=True)
        cmd_splash = "--splash"
        path_blacklist = f"{output}/meta_analysis/Blacklist_filter_update.txt"
    else:
        print(f"Splashome filter step disabled, skipping it.")
        cmd_splash = ""

    ##Run Step 2 (Outlier prediction)
    print(f"Starting the Step 2 : Outlier prediction.")
    for sample in sample_list:
        cmd_step2 = f"python Sincere-data_outlier_predictor.py -d {sample} -o {output} -n {suffix} -k {kraken_db} -b {path_blacklist} -t {nb_thread} -cs {confidence_score} {cmd_fasta} {cmd_splash} {cmd_mem}"
        print(f"Outlier prediction for sample {sample} with the command : {cmd_step2}")
        subprocess.run(cmd_step2, shell=True)

    ##Run Step 3 (Meta analysis)
    cmd_step3 = f"python Sincere-data_meta_analysis.py -l {path_index_file} -o {output} -n {suffix} -b {path_blacklist} -ts {thres_samples} -to {thres_outliers} -e {email}"
    print(f"Starting the Meta analysis (Step 3) with the command : {cmd_step3}")
    subprocess.run(cmd_step3, shell=True)

    ##Run Step 4(Decontamination)
    print(f"Starting the Step 4 : Decontamination.")
    for sample in sample_list:
        cmd_step4 = f"python Sincere-data_decontamination.py -d {sample} -o {output} -n {suffix} -k {kraken_db} -c {contaminants} -t {nb_thread} -cs {confidence_score} {cmd_annot} {cmd_mem} {cmd_junk}"
        print(f"Decontamination for sample {sample} with the command : {cmd_step4}")
        subprocess.run(cmd_step4, shell=True)

    ##Run assembly filtering step (if enabled)
    if assembly_filtering == True:
        cmd_af = f"python Sincere-data_assembly_filtering.py -l {path_index_file} -o {output} -n {suffix} -t {nb_thread} -co {completeness_threshold} -ct {contamination_threshold}"
        subprocess.run(cmd_af, shell=True)
        print(f"Assembly filtering step enabled, starting it with the command : {cmd_af}")
    else:
        print(f"Assembly filtering step disabled, skipping it.")
    print(f"End of SINCERE-DATA workflow.")