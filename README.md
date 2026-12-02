# Clade3-NosZ
Clade3 NosZ discovery codes

This repository contains code required for reproduce the analyses inlcuded for identification of clade III NosZ

#1 Desulfitobacterium genomes are available from NCBI database and are compiled in folder Desulfitobacterium genome.

#2 Functional annotation using emapper, making the annotation and gff file available.

for filename in *.fasta; do base=${filename}; emapper.py -m diamond --itype genome --no_file_comments -i $filename --output_dir emapper -o  $filename --decorate_gff yes --cpu 56 --genepred prodigal --override & done

#3 Using the gff_extract to withdraw the positions of 4 genes right before and 5 genes right after the target nosZ gene (K00376)

python gff_extract.py -i input_directory -o output directory --prefix NosZ --before 4 --after 5 --target K00376

#4 Use the resource in folder Nos_GENE_CLUSTER to visualize Nos gene cluster encoded on Desulfitobacterium genomes

#5 monomer2dimer.py is a script to duplicate amino acid sequence, which fullfills the data requirement of ColabFold

# Workflow to construct closed/circular genomes are documented in Circularize**.py

# The GraftM folder contains hmm file and taxonomy files for 269 NosZ sequences

# Update on Dec 2, 2026
The tree node ID has brought confusions, and some further clarifications are made here: To determine the node IDs for clade I, II, III, please upload the GraftM269NosZ.tre file to iTOL for visualization, and reroot the tree at mid-point, the node IDs corresponding to clade I, II, III are I126, I128 and I317, which contains respectively 97, 67 and 95 representative sequences.
