#!/usr/bin/env python3
__version__ = "1.0.0"

import argparse
import sys
import os
import shutil
import subprocess
import logging
import tempfile
import pandas as pd
from pathlib import Path
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Data import CodonTable

# Define script and databases paths
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DB_DIR = os.path.join(SCRIPT_DIR, "db")
NT_DB_DIR = os.path.join(DB_DIR, "nt")
AA_DB_DIR = os.path.join(DB_DIR, "aa")

def check_file(input):
    """Verify that the input file exists and is well formated"""

    path = Path(input)

    if not path.exists():
        logging.error(f"{input} not found.")
        exit(1)

    fasta = SeqIO.parse(input, "fasta")
    
    if not any(fasta):
        logging.error(f"{input} is not a fasta file or is empty.")
        exit(1)

def check_dependencies():
    """Check if required dependencies are installed."""
    
    # Blast status
    path = shutil.which("blastn")
    if path is None:
        logging.error("BLAST is not detected. You can try installing it via conda")
        sys.exit(1)

def run_blastn(input, db, threads):
    """Run BLASTn on the input FASTA file against the specified reference database."""

    cmd = ["blastn",
           "-query", input,
           "-db", os.path.join(NT_DB_DIR, db),
           "-outfmt", "6 qseqid sseqid qstart qend sstart send slen", 
           "-evalue", "1e-20",
           "-perc_identity", "90",
           "-max_hsps", "1",
           "-gapopen", "1",
           "-gapextend", "1",
           "-num_threads", str(threads)]

    result = subprocess.run(cmd,
                            check=True,
                            capture_output=True,
                            text=True)
    
    return result.stdout

def get_mutations(ref_seq, query_seq):
    """Find mutations between reference and query sequences and return variants with identity percentage."""

    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(ref_seq, query_seq)[0]

    ref_aligned = alignment[0].upper()
    query_aligned = alignment[1].upper()

    variants = []

    ref_pos = 0
    query_pos = 0
    i = 0
    matches = 0

    while i < len(ref_aligned):

        r = ref_aligned[i]
        q = query_aligned[i]

        # Match
        if r == q:
            if r != "-":
                ref_pos += 1
                query_pos += 1
                matches += 1
            i += 1
            continue

        # Substitution
        if r != "-" and q != "-":
            variants.append(f"{r}{ref_pos + 1}{q}")
            ref_pos += 1
            query_pos += 1
            i += 1
            continue

        # Insertion
        if r == "-":

            inserted = ""
            start = ref_pos

            while i < len(ref_aligned) and ref_aligned[i] == "-":
                inserted += query_aligned[i]
                query_pos += 1
                i += 1

            variants.append(f"ins{len(inserted)}bp({start + 1}-{query_pos})")

            continue

        # Deletion
        if q == "-":

            deleted = ""
            start = ref_pos + 1

            while i < len(ref_aligned) and query_aligned[i] == "-":
                deleted += ref_aligned[i]
                ref_pos += 1
                i += 1

            variants.append(f"del{len(deleted)}bp({start}-{ref_pos})")

            continue
    
    identity = round((matches/len(ref_seq)),3) * 100 if len(ref_seq) > 0 else 0
    
    return variants, identity

def sequences_extraction(genes, blast_output, input_genome, output_dir, best_hit_only=False):
    """Extract nucleotide sequences from the input FASTA file based on BLAST results."""

    # Initialize dictionaries with default values for all analyzed genes
    coordinates = {}
    contig_info = {gene : "Sequence not found" for gene in genes}
    direction_info = {gene : "" for gene in genes}
    alignement_info = {gene : "" for gene in genes}

    for line in blast_output.splitlines():
        fields = line.split("\t")
        qseqid, sseqid, qstart, qend, sstart, send, slen = fields[0], fields[1], int(fields[2]), int(fields[3]), int(fields[4]), int(fields[5]), int(fields[6])

        # Check the direction of the alignment
        direction = "forward" if int(sstart) < int(send) else "reverse"

        # Check if the entire gene is aligned
        aligned_length = "Full"
        if abs(sstart - send) + 1 != int(slen):
            aligned_length = "Partial"
        alignement_info[sseqid] = aligned_length

        # Store coordinates in the dictionaries for sequence extration
        coordinates.setdefault(qseqid, []).append((sseqid, int(qstart), int(qend), direction, aligned_length))
        contig_info[sseqid] = f"{qseqid}:{qstart}-{qend}"
        direction_info[sseqid] = direction

        # For oprD and oprD_prom, keep only the best hit (first line)
        if best_hit_only:
            break

    # Extract sequences from the input FASTA file. Reverse complement the sequence if the direction is reverse.
    genome_fasta = SeqIO.parse(input_genome, "fasta")
    sequences = {}

    for record in genome_fasta:
        if record.id in coordinates:
            # Extract the sequence for each coordinate
            for gene, start, end, direction, aligned_length in coordinates[record.id]:
                extracted_seq = Seq(record.seq[start-1:end]) if direction == "forward" else Seq(record.seq[start-1:end]).reverse_complement()

                # Store the extracted nucleotide sequence with capitals letters
                sequences[gene] = (str(extracted_seq).upper(), aligned_length)

                # Save sequence to a FASTA file if an output directory has been defined:
                if output_dir:
                    os.makedirs(os.path.join(output_dir, "sequences"), exist_ok=True)
                    genome_name = os.path.basename(input_genome)
                    new_record = SeqRecord(extracted_seq, 
                                        id=f"{gene}",
                                        name=f"{gene}", 
                                        description=f"{aligned_length} sequence extracted from {genome_name} at position ({start}-{end})")
                    SeqIO.write(new_record, os.path.join(output_dir, "sequences", f"{gene}.ffn"), "fasta")

    return sequences, contig_info, alignement_info, direction_info

def convert_sequences(sequences, output_dir, results_df):
    """Convert nucleotide sequences to protein sequences if no frameshift mutation detected."""

    # Load codon table to check for first ambiguous codon
    first_codon_table = CodonTable.unambiguous_dna_by_id[11].start_codons

    # Initialize a dictionary to store amino acid sequences
    translated_sequences = {}

    # Iterate through the genes in the dataframe and convert nucleotide sequences to protein sequences
    for gene in results_df["Allele"]:
        alignment = results_df.loc[results_df["Allele"] == gene, "Alignment"].values[0]
        frameshift = results_df.loc[results_df["Allele"] == gene, "Frameshift"].values[0]
        if frameshift == "Yes" or alignment == "Partial" or alignment == "":
            protein = gene[0].upper() + gene[1:]
            translated_sequences[protein] = "Not determined"
            continue

        else:
            # Extract the nucleotide sequence
            extracted_seq = Seq(sequences[gene][0])

            # Check for first ambiguous codon in the sequence and change it for classical ATG if found
            if extracted_seq[:3] in first_codon_table:
                extracted_seq = Seq("ATG") + extracted_seq[3:]

            # Convert to a protein sequence and remove last codon stop if present
            aa_sequence = str(extracted_seq.translate(table=11, cds=False))
            if aa_sequence.endswith("*"):
                aa_sequence = aa_sequence[:-1]
            
            # Add the sequence to the translated_sequences dictionary with the protein name as the key
            protein = gene[0].upper() + gene[1:]
            translated_sequences[protein] = str(aa_sequence)

        # Save sequence to a FASTA file if an output directory has been defined:
        if output_dir:
            new_record_aa = SeqRecord(extracted_seq.translate(),
                                    id=f"{protein}",
                                    name=f"{protein}",
                                    description=f"Translated_sequence")
            SeqIO.write(new_record_aa, os.path.join(output_dir, "sequences", f"{protein}.faa"), "fasta")

    return translated_sequences

def get_nucleotides_variants(genes, ref_seq, query_seq, best_hit_only=False):
    """Find variants between reference and query sequences."""

    # For regulators, iterate through each gene and align the reference with query sequences
    all_variants = {gene: "" for gene in genes}
    identity_values = {gene: "" for gene in genes}
    frameshift_values = {gene: "" for gene in genes}

    if not best_hit_only:
        for gene in ref_seq:
            reference = ref_seq[gene]
            query = query_seq.get(gene, "")

            if not query:
                logging.warning(f"No sequence found for {gene}.")
                continue

            if query[1] == "Partial":
                logging.warning(f"Partial sequence found for {gene}.")
                continue

            variants, identity = get_mutations(ref_seq=reference, query_seq=query[0])
            identity_values[gene] = identity
            frameshift_values[gene] = "No" if len(query[0])%3 == 0 else "Yes"

            # Join as one string
            all_variants[gene] = ", ".join(variants) if variants else ""

    else:
        # If best_hit_only is True, get the reference sequence corresponding to the best hit
        best_hit = list(query_seq.keys())[0]
        reference = ref_seq[best_hit]
        query = query_seq[best_hit][0]

        # Find mutations between the reference and query sequences
        variants, identity = get_mutations(ref_seq=reference, query_seq=query)
        identity_values[best_hit] = identity
        frameshift_values[best_hit] = "No" if len(query)%3 == 0 else "Yes"

        # Join as one string
        all_variants[best_hit] = ", ".join(variants) if variants else ""

    return all_variants, identity_values, frameshift_values

def get_amino_acids_variants(ref_seq, query_seq, strain, results_df):
    """Find amino acid variants between reference strain and query sequences."""

    # Load the mutations catalog and filter on reference
    catalog = pd.read_csv(os.path.join(DB_DIR, "catalog.tsv"), sep="\t")
    catalog= catalog[catalog['Reference'] == strain]

    # For each gene, align the reference strain and query sequences and find variants
    variants = {}
    identity_values = {}

    for gene in results_df["Allele"]:

        # Write the protein name with capital letter
        protein = gene[0].upper() + gene[1:]

        # Get nucleotide variants results from the dataframe
        nt_results = results_df.loc[results_df["Allele"] == gene, "Nuc_variants"].values[0]
        frameshift = results_df.loc[results_df["Allele"] == gene, "Frameshift"].values[0]

        # If no sequence or frameshifted sequence or no nt variant, don't do prot analysis
        if frameshift == "Yes" or nt_results == "" or nt_results == "Sequence not found":
            variants[gene] = ""
            identity_values[gene] = ""
            continue

        # Else, perform amino acid variant analysis
        reference = ref_seq[protein]
        query = query_seq[protein]

        detected_variants, identity = get_mutations(ref_seq=reference, query_seq=query)
        identity_values[gene] = identity

        # Filter mutation catalog on corresponding gene
        filt_catalog = catalog[catalog["Gene"]==gene]

        # Check of the detected variants are in the mutations catalog. If not, write it between brackets
        for index, mutation in enumerate(detected_variants):
            if mutation not in filt_catalog["Mutation"].values:
                detected_variants[index] = f"[{mutation}]"

        variants[gene] = ", ".join(detected_variants)

    return variants, identity_values

def find_pdc_sequence(input, threads):
    """Run BLASTp on the converted ampC sequence to find the corresponding PDC sequence."""

    cmd = ["blastp",
           "-query", input,
           "-db", os.path.join(AA_DB_DIR, "AmpC"),
           "-outfmt", "6", 
           "-evalue", "1e-20",
           "-max_hsps", "1",
           "-num_threads", str(threads)]

    result = subprocess.run(cmd,
                            check=True,
                            capture_output=True,
                            text=True)
    
    best_hit = result.stdout.splitlines()[0]
    best_hit_name = best_hit.split("\t")[1]

    return best_hit_name

def run_regulators_analysis(reference, input, threads, output):
    """Find, extract and analyse regulators gene"""

    ## Reading reference sequences
    ref_seq_nt = {}
    with open(os.path.join(NT_DB_DIR, f"{reference}.ffn"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_nt[record.id] = str(record.seq)

    ref_seq_aa_regulators = {}
    with open(os.path.join(AA_DB_DIR, f"{reference}.faa"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_aa_regulators[record.id] = str(record.seq)

    ## Initialize dataframe
    ref_genes = list(ref_seq_nt.keys())
    df_regulators = pd.DataFrame({"Gene": ref_genes})
    df_regulators["Allele"] = ref_genes

    ## Alignment with Blastn
    logging.info("Regulators : Running BLASTn...")
    blastn_output = run_blastn(input=input,
                               db=reference,
                               threads=threads)
    
    ## Nucleotide sequences extraction
    logging.info("Regulators : Extracting nucleotide sequences...")
    nt_seq, genes_coord, algn_info, dir_info = sequences_extraction(genes=ref_genes,
                                                                    blast_output=blastn_output,
                                                                    input_genome=input,
                                                                    output_dir=output)
    
    df_regulators["Coordinates"] = df_regulators["Allele"].map(genes_coord)
    df_regulators["Direction"] = df_regulators["Allele"].map(dir_info)
    df_regulators["Alignment"] = df_regulators["Allele"].map(algn_info)

    ## Find variants in nt sequences
    logging.info("Regulators : Finding nucleotide variants...")
    nt_variants, nt_identity, frameshift = get_nucleotides_variants(genes=ref_genes,
                                                                    ref_seq=ref_seq_nt,
                                                                    query_seq=nt_seq)
    
    df_regulators["Nuc_identity"] = df_regulators["Gene"].map(nt_identity)
    df_regulators["Frameshift"] = df_regulators["Gene"].map(frameshift)
    df_regulators["Nuc_variants"] = df_regulators["Gene"].map(nt_variants)

    ## Convert nucleotide sequences to protein sequences
    logging.info("Regulators : Converting to protein sequences...")
    aa_sequences = convert_sequences(sequences=nt_seq,
                                     output_dir=output,
                                     results_df=df_regulators)

    ## Find variants in aa sequences
    logging.info("Regulators : Finding protein variants...")
    aa_variants, identity_values = get_amino_acids_variants(ref_seq=ref_seq_aa_regulators,
                                                            query_seq=aa_sequences,
                                                            strain=reference,
                                                            results_df=df_regulators)
    
    df_regulators["Prot_identity"] = df_regulators["Allele"].map(identity_values)
    df_regulators["Prot_variants"] = df_regulators["Allele"].map(aa_variants)

    return df_regulators

def run_oprD_analysis(reference, input, threads, output):
    """Find, extract and analyse oprD gene"""

## Reading reference sequences
    ref_seq_nt = {}
    with open(os.path.join(NT_DB_DIR, "oprD.ffn"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_nt[record.id] = str(record.seq)

    ref_seq_aa = {}
    with open(os.path.join(AA_DB_DIR, "OprD.faa"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_aa[record.id] = str(record.seq)

    ## Alignment with Blastn
    logging.info("oprD : Running BLASTn...")
    blastn_output = run_blastn(input=input,
                               db="oprD",
                               threads=threads)

    ## Nucleotide sequences extraction
    logging.info("oprD : Extracting nucleotide sequences...")
    nt_seq, genes_coord, algn_info, dir_info = sequences_extraction(genes=["oprD"],
                                                                    blast_output=blastn_output,
                                                                    input_genome=input,
                                                                    output_dir=output,
                                                                    best_hit_only=True)

    if len(nt_seq) == 0:
        logging.warning("No sequence found for oprD.")
        df_oprD = pd.DataFrame({"Gene": ["oprD"],
                                "Allele": [""],
                                "Coordinates": ["Sequence not found"],
                                "Direction": [""],
                                "Alignment": [""]})
    else:
        best_hit = list(nt_seq.keys())[0]
        df_oprD = pd.DataFrame({"Gene": ["oprD"],
                                "Allele": [best_hit],
                                "Coordinates": [genes_coord[best_hit]],
                                "Direction": [dir_info[best_hit]],
                                "Alignment": [algn_info[best_hit]]})    
    
        ## Find variants in nt sequences
        logging.info("oprD : Finding nucleotide variants...")
        nt_variants, nt_identity, frameshift = get_nucleotides_variants(genes=["oprD"],
                                                                        ref_seq=ref_seq_nt,
                                                                        query_seq=nt_seq,
                                                                        best_hit_only=True) if len(nt_seq) > 0 else [""]

        df_oprD["Nuc_identity"] = df_oprD["Allele"].map(nt_identity)
        df_oprD["Frameshift"] = df_oprD["Allele"].map(frameshift)
        df_oprD["Nuc_variants"] = df_oprD["Allele"].map(nt_variants)

        ## Convert nucleotide sequences to protein sequences
        logging.info("oprD : Converting to protein sequences...")
        aa_sequences = convert_sequences(sequences=nt_seq,
                                        output_dir=output,
                                        results_df=df_oprD) if len(nt_seq) > 0 else {}

        ## Find variants in aa sequences
        logging.info("oprD : Finding protein variants...")
        aa_variants, identity_values = get_amino_acids_variants(ref_seq=ref_seq_aa,
                                                                query_seq=aa_sequences,
                                                                strain=reference,
                                                                results_df=df_oprD) if len(nt_seq) > 0 else ([""], [""], [])
        
        df_oprD["Prot_identity"] = df_oprD["Allele"].map(identity_values)
        df_oprD["Prot_variants"] = df_oprD["Allele"].map(aa_variants)

    return df_oprD

def run_oprD_prom_analysis(input, threads, output):
    """Find, extract and analyse oprD promoter sequence"""

    ## Reading reference sequences
    ref_seq_nt = {}
    with open(os.path.join(NT_DB_DIR, "oprD_prom.ffn"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_nt[record.id] = str(record.seq)

    ## Alignment with Blastn
    logging.info("oprD promoter : Running BLASTn...")
    blastn_output = run_blastn(input=input,
                               db="oprD_prom",
                               threads=threads)

    ## Nucleotide sequences extraction
    logging.info("oprD promoter : Extracting nucleotide sequences...")
    nt_seq, genes_coord, algn_info, dir_info = sequences_extraction(genes=["oprD_prom"],
                                                                    blast_output=blastn_output,
                                                                    input_genome=input,
                                                                    output_dir=output,
                                                                    best_hit_only=True)

    if len(nt_seq) == 0:
        logging.warning("No sequence found for oprD promoter.")
        df_oprD_prom = pd.DataFrame({"Gene": ["oprD_prom"],
                                     "Allele": [""],
                                     "Coordinates": ["Sequence not found"],
                                     "Direction": [""],
                                     "Alignment": [""]})
    else:
        best_hit = list(nt_seq.keys())[0]
        df_oprD_prom = pd.DataFrame({"Gene": ["oprD_prom"],
                                     "Allele": [best_hit],
                                     "Coordinates": [genes_coord[best_hit]],
                                     "Direction": [dir_info[best_hit]],
                                     "Alignment": [algn_info[best_hit]]})    

        ## Find variants in nt sequences
        logging.info("oprD promoter : Finding nucleotide variants...")
        nt_variants, nt_identity, frameshift = get_nucleotides_variants(genes=["oprD_prom"],
                                                                        ref_seq=ref_seq_nt,
                                                                        query_seq=nt_seq,
                                                                        best_hit_only=True) if len(nt_seq) > 0 else [""]
    
        df_oprD_prom["Nuc_identity"] = df_oprD_prom["Allele"].map(nt_identity)
        df_oprD_prom["Frameshift"] = df_oprD_prom["Allele"].map(frameshift)
        df_oprD_prom["Nuc_variants"] = df_oprD_prom["Allele"].map(nt_variants)

    return df_oprD_prom

def run_ampC_analysis(reference, input, threads, output):
    """Find, extract and analyse ampC sequence"""

    ## Reading reference sequences
    ref_seq_nt = {}
    with open(os.path.join(NT_DB_DIR, "ampC.ffn"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_nt[record.id] = str(record.seq)

    ref_seq_aa = {}
    with open(os.path.join(AA_DB_DIR, "AmpC.faa"), "r") as ref_file:
        for record in SeqIO.parse(ref_file, "fasta"):
            ref_seq_aa[record.id] = str(record.seq)

    ## Alignment with Blastn
    logging.info("ampC : Running BLASTn...")
    blastn_output = run_blastn(input=input,
                               db="ampC",
                               threads=threads)

    ## Nucleotide sequences extraction
    logging.info("ampC : Extracting nucleotide sequences...")
    nt_seq, genes_coord, algn_info, dir_info = sequences_extraction(genes=["ampC"],
                                                                    blast_output=blastn_output,
                                                                    input_genome=input,
                                                                    output_dir=output,
                                                                    best_hit_only=True)
    
    if len(nt_seq) == 0:
        logging.warning("No sequence found for ampC.")
        df_ampC = pd.DataFrame({"Gene": ["ampC"],
                                "Allele": [""],
                                "Coordinates": ["Sequence not found"],
                                "Direction": [""],
                                "Alignment": [""]})
    else:
        df_ampC = pd.DataFrame({"Gene": ["ampC"],
                                "Allele": ["ampC"],
                                "Coordinates": [genes_coord["ampC"]],
                                "Direction": [dir_info["ampC"]],
                                "Alignment": [algn_info["ampC"]]})
    
        ## Find variants in nt sequences
        logging.info("ampC : Finding nucleotide variants...")
        nt_variants, nt_identity, frameshift = get_nucleotides_variants(genes=["ampC"],
                                                                        ref_seq=ref_seq_nt,
                                                                        query_seq=nt_seq,
                                                                        best_hit_only=True) if len(nt_seq) > 0 else [""]

        df_ampC["Nuc_identity"] = df_ampC["Allele"].map(nt_identity)
        df_ampC["Frameshift"] = df_ampC["Allele"].map(frameshift)
        df_ampC["Nuc_variants"] = df_ampC["Allele"].map(nt_variants)

        ## Convert nucleotide sequences to protein sequences
        logging.info("ampC : Converting to protein sequences...")
        aa_sequences = convert_sequences(sequences=nt_seq,
                                        output_dir=output,
                                        results_df=df_ampC) if len(nt_seq) > 0 else {}

        ## Find the corresponding PDC sequence
        logging.info("ampC : Finding corresponding PDC sequence...")
        if aa_sequences["AmpC"] != "Not determined":
            with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as tempfile_aa:
                tempfile_aa.write(f">AmpC\n{aa_sequences.get('AmpC', '')}\n")
                fasta_path = tempfile_aa.name

            best_hit_name = find_pdc_sequence(fasta_path, threads=threads)
            pdc_result = f"{best_hit_name}"

            df_ampC["Allele"] = [pdc_result]

            ## Rename the key for the sequence with the right allele
            aa_sequences[pdc_result] = aa_sequences.pop("AmpC")

            ## Find variants in aa sequences
            logging.info("ampC : Finding protein variants...")
            aa_variants, identity_values = get_amino_acids_variants(ref_seq=ref_seq_aa,
                                                                    query_seq=aa_sequences,
                                                                    strain=reference,
                                                                    results_df=df_ampC) if len(nt_seq) > 0 else ([""], [""], [])
            
            df_ampC["Prot_identity"] = df_ampC["Allele"].map(identity_values)
            df_ampC["Prot_variants"] = df_ampC["Allele"].map(aa_variants)

    return df_ampC

def main():
    parser = argparse.ArgumentParser(description="CarbaProfiler: predict mutations related to carbapenem resistance.")
    parser.add_argument("-v", "--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("-i", "--input", required=True, help="Genome asssembly in FASTA format.")
    parser.add_argument("-r", "--reference", help="Reference strain to use for mutation prediction.", default="PAO1", choices=["PAO1", "PA14"])
    parser.add_argument("-t", "--threads", help="Number of threads to use.", default=1, type=int)
    parser.add_argument("-o", "--output", help="If specified, save all results in output directory.")
    parser.add_argument("--no-info", action="store_true", help="Skip INFO messages.")
    args = parser.parse_args()

    # Configure logging
    logging.basicConfig(level=logging.WARNING if args.no_info else logging.INFO,
                        format="[{asctime}] [{levelname}] {message}",
                        style="{",
                        datefmt="%H:%M:%S")

    # Check input files
    check_file(input=args.input)

    # Starting messages
    logging.info(f"PseudoCarba version {__version__}")
    logging.info(f"Input file: {args.input}")
    logging.info(f"Reference strain: {args.reference}")
    logging.info(f"Threads: {args.threads}")
    
    # Check for installed dependencies
    check_dependencies()
    logging.info("All dependencies installed\n------------------------------------------------")

    # Creation of output directory if required
    if args.output:
        if not os.path.exists(args.output):
            os.makedirs(args.output)
        else:
            logging.warning(f"Output directory {args.output} already exists.")
            sys.exit(1)
    
    # Regulators analysis
    df_regulators = run_regulators_analysis(reference=args.reference,
                                            input=args.input,
                                            threads=args.threads,
                                            output=args.output)
    

    # oprD
    df_oprD = run_oprD_analysis(reference=args.reference,
                                input=args.input,
                                threads=args.threads,
                                output=args.output)

    # oprD promoter
    df_oprD_prom = run_oprD_prom_analysis(input=args.input,
                                          threads=args.threads,
                                          output=args.output)

    # ampC
    df_ampC = run_ampC_analysis(reference=args.reference,
                                input=args.input,
                                threads=args.threads,
                                output=args.output)

    # Merge the 4 dataframes into a single dataframe
    final_df = pd.concat([df_regulators, df_oprD, df_oprD_prom, df_ampC], ignore_index=True)

    # Save variants to TSV if required
    if args.output:
        logging.info("Saving results...")
        final_df.to_csv(os.path.join(args.output, "variants.tsv"), index=False, sep="\t")
    else:
        final_df.to_csv(sys.stdout, sep='\t', index=False)

if __name__ == "__main__":
    main()