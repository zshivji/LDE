# plot operon-org of annotated genes
import requests
import pandas as pd
import glob
from functools import lru_cache
import re
import os
import sys
import json
import ast
import argparse
import warnings
import math
import numbers
import shutil
import subprocess
from pathlib import Path
import re, time, requests
from io import StringIO
from pathlib import Path
from Bio import SeqIO

from Bio import SeqIO
from pygenomeviz import GenomeViz
from helper import load_faa

warnings.filterwarnings("ignore", category=FutureWarning)


def json_safe(value):
    """Convert values unsupported by strict JSON to JSON-compatible values.
    This prevents errors when js renders metadata.json on diazoDB home page."""
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, numbers.Real) and math.isnan(value):
        return None
    return value

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Organize, export, and plot nif genetic neighborhoods. "
            "Gene annotations are derived from microbeannotator."
        )
    )
    parser.add_argument(
        "--prepare",
        action="store_true",
        help="Create operon FASTA inputs for MicrobeAnnotator.",
    )
    parser.add_argument(
        "--data",
        action='store_true',
        help="Pull operon organization from Microbeannotator output.",
    )
    parser.add_argument(
        "--export",
        action='store_true',
        help="Export operon org data to metadata.json for upload to DiazoDB.",
    )

    parser.add_argument(
        "--plot",
        action='store_true',
        help="Plot operon org data."
    )

    parser.add_argument(
        "--blast",
        action='store_true',
        help="Find the best BLASTP match for every sequence in --query_fasta.",
    )
    parser.add_argument(
        "--query_fasta",
        type=Path,
        help="FASTA file containing uploaded PQQ hits for --blast.",
    )
    parser.add_argument(
        "--blast_db",
        type=Path,
        help="Existing BLAST protein database basename for --blast.",
    )
    parser.add_argument(
        "--blast_output",
        type=Path,
        help="TSV destination for best BLAST matches (default: <query>.best.tsv).",
    )
    parser.add_argument(
        "--blastp_bin",
        default="blastp",
        help="blastp executable (default: blastp).",
    )
    parser.add_argument(
        "--blast_evalue",
        type=float,
        default=10.0,
        help="Maximum BLASTP e-value (default: 10).",
    )
    parser.add_argument(
        "--external",
        action="store_true",
        help="Export a cleaned-up nif_final.csv and nif_clusters.csv for external DiazoDB users.",
    )

    parser.add_argument(
        "--proteins_dir",
        help=(
            "Path to input protein directories (GTDB or DiazoDB user input). "
            "Defaults to DIAZODB_PROTEIN_REPS_DIR, then ../protein_faa_reps_232."
        ),
        default="../protein_faa_reps_232",
    )
    parser.add_argument(
        "--clusters_file",
        type=Path,
        default=Path("../results/final/nif_clusters.csv"),
        help="Nif cluster table used to select operon neighborhoods.",
    )
    parser.add_argument(
        "--final_file",
        type=Path,
        default=Path("../results/final/nif_final.csv"),
        help="Detailed nif calls used to restore DiazoDB gene assignments.",
    )
    parser.add_argument(
        "--operon_dir",
        type=Path,
        default=Path("../operon-org"),
        help="Job-local operon working directory.",
    )
    parser.add_argument(
        "--metadata_file",
        type=Path,
        default=Path("../results/final/metadata.json"),
        help="Destination for exported operon metadata JSON.",
    )
    parser.add_argument(
        "--plot_file",
        type=Path,
        default=Path("../operon-org/ALL.png"),
        help="Destination for the operon organization plot.",
    )
       
    return parser.parse_args()


BLAST_FIELDS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
]


def find_best_blast_matches(
    output_file: Path,
) -> pd.DataFrame:
    """Run BLASTP and write one deterministic best hit for every query.

    BLAST is allowed to return multiple alignments per query.  Selecting after
    parsing avoids relying on ``-max_target_seqs 1``'s ranking behavior and
    makes the result reproducible: lowest e-value, then highest bit score,
    identity, and alignment length.
    """
    output_file = Path(output_file)

    # if not query_fasta.is_file():
    #     raise FileNotFoundError(f"Query FASTA does not exist: {query_fasta}")
    # if not shutil.which(blastp_bin) and not Path(blastp_bin).is_file():
    #     raise FileNotFoundError(f"blastp executable not found: {blastp_bin}")
    # if not any(Path(f"{blast_db}{suffix}").is_file() for suffix in (".pin", ".phr", ".psq")):
    #     raise FileNotFoundError(
    #         f"BLAST protein database not found for basename: {blast_db} "
    #         "(expected .pin/.phr/.psq files)"
    #     )

    blast = pd.read_csv(output_file, sep="\t", names=BLAST_FIELDS)
    blast = blast.sort_values(
                    ["qseqid", "evalue", "bitscore", "pident", "length"],
                    ascending=[True, True, False, False, False],
                    kind="mergesort",
                ).drop_duplicates("qseqid", keep="first")
    return blast

KO_OVERRIDES = {'K00532': 'hydA'} # store ko2gene

@lru_cache(maxsize=None)
def ko2gene(ko):
    # if known override exists, return that instead of querying KEGG
    if ko in KO_OVERRIDES:
        return KO_OVERRIDES[ko]

    url = f"https://rest.kegg.jp/get/ko:{ko}"
    r = requests.get(url)
    for line in r.text.splitlines():
        if line.startswith("SYMBOL"):
            return line.split()[-1]

    return ko # fallback

def get_AFDB_operons(protein, operon_dir):

    def get(url, params):
        r = requests.get(url, params=params, timeout=60)
        r.raise_for_status()
        return r.text


    def uniprot_crossrefs(ua):
        txt = get(f"https://rest.uniprot.org/uniprotkb/{ua}.txt", {})
        refs = []

        for line in txt.splitlines():
            if not line.startswith("DR   "):
                continue

            fields = [x.strip() for x in line[5:].split(";")]
            db = fields[0]

            if db == "EMBL" and len(fields) >= 3:
                refs.append(fields[2])
            elif db == "RefSeq" and len(fields) >= 2:
                refs.append(fields[1])

        return refs
    
    def find_nucleotide_record(protein_ids):
        for protein_id in protein_ids:
            try:
                gb = get(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    {"db": "protein", "id": protein_id,
                    "rettype": "gb", "retmode": "text"}
                )

                record = SeqIO.read(StringIO(gb), "genbank")

                for feature in record.features:
                    if feature.type != "CDS":
                        continue
                    coded_by = " ".join(feature.qualifiers.get("coded_by", []))
                    match = re.search(r"([A-Za-z][A-Za-z0-9_.]*):", coded_by)
                    if match:
                        return protein_id, match.group(1)

            except Exception:
                pass

        return None, None

    def extract_flanks(ua):
        if not isinstance(protein, str) or not protein.startswith("AFDB:AF-"):
            print(f"SKIP_INVALID_AFDB_ID\t{protein}")
            return

        ua = protein[len("AFDB:AF-"):]
        if ua.endswith("-F1"):
            ua = ua[:-3]

        # Accept standard six- or ten-character UniProt accessions. This
        # excludes AFDB numeric identifiers such as 0000000018112905, which
        # cannot be resolved through the UniProt REST API.
        valid_ua = re.fullmatch(
            r"(?:[A-Z][0-9][A-Z0-9]{3}[0-9]|[A-Z][0-9][A-Z0-9]{8})",
            ua,
        )
        if valid_ua is None:
            print(f"SKIP_INVALID_UA\t{protein}\t{ua}")
            return

        refs = uniprot_crossrefs(ua)
        protein_id, nucleotide_id = find_nucleotide_record(refs)

        if not nucleotide_id:
            print(f"NO_SOURCE\t{ua}")
            return

        gb = get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            {"db": "nuccore", "id": nucleotide_id,
            "rettype": "gb", "retmode": "text"}
        )
        record = SeqIO.read(StringIO(gb), "genbank")

        cds = [
            f for f in record.features
            if f.type == "CDS" and f.location is not None
        ]

        target = None

        for feature in cds:
            ids = feature.qualifiers.get("protein_id", [])
            if protein_id in ids:
                target = feature
                break

        if target is None:
            print(f"NO_TARGET_CDS\t{ua}\t{nucleotide_id}")
            return

        cds.sort(key=lambda f: int(f.location.start))
        target_i = cds.index(target)

        lo = max(0, target_i - 10)
        hi = min(len(cds), target_i + 11)

        out = Path(operon_dir/"input-fastas"/f"{protein}.fasta")

        with out.open("w") as handle:
            for i in range(lo, hi):
                feature = cds[i]
                offset = i - target_i
                q = feature.qualifiers

                gene = q.get("gene", ["unknown"])[0]
                pid = q.get("protein_id", ["unknown"])[0]
                strand = feature.location.strand

                # Use the source annotation's translated CDS when available.
                # Fall back to translating the CDS with its annotated genetic
                # code, or bacterial table 11 when no code is provided.
                translation = q.get("translation")
                if translation:
                    seq = translation[0]
                else:
                    nuc = feature.extract(record.seq)
                    table = int(q.get("transl_table", [11])[0])
                    seq = str(nuc.translate(table=table, to_stop=True))

                handle.write(
                    f">{ua}|offset={offset:+d}|gene={gene}|"
                    f"protein_id={pid}|contig={record.id}|strand={strand}\n"
                )
                handle.write(seq + "\n")

        print(f"OK\t{ua}\t{nucleotide_id}\t{out}")

    extract_flanks(protein)


# run before microbeannotator
def get_operon_fasta(results, proteins_dir, operon_dir):
    # grab fasts file for +/-5 genes around nif operon
    output_dir = Path(operon_dir) / "input-fastas"
    output_dir.mkdir(parents=True, exist_ok=True)
    proteins_path = str(proteins_dir)

    for _, cluster in results.iterrows(): # iterate through each genome
        contig = cluster['contig']
        genome = cluster['GenomeID']
        operon = cluster['operon']

        # save subsets as fasta
        if genome.startswith("AFDB"):
            get_AFDB_operons(cluster['protein'], operon_dir)
        else:
            # get positions within +/-5 genes of operon
            start = int(cluster['pos_num']) - 10
            end = int(cluster['pos_num']) + 10
            acc = [contig + '_' + str(p) for p in range(start, end)] # get acc
            file = load_faa(proteins_path, genome)
            records = [record for record in SeqIO.parse(file, "fasta") if record.id in set(acc)]
            output = output_dir / (f"{genome}_{contig}_{operon}_operon.fasta")
            SeqIO.write(records, output, "fasta")

# run after mircobeannotator
def get_plot_data(final_file, clusters_file, operon_dir):
    # organize microbeannotator results
    hits = pd.read_csv(final_file)
    annots =[]

    # for each nif cluster, store surrounding operon data
    for acc, row in hits.iterrows():
        genome = row.GenomeID
        contig = row.contig
        operon = row.operon

        file = Path(operon_dir) / "microbeannotator" / "annotation_results" / f"{genome}_{contig}_{operon}_operon.fasta.annot"
        annot = pd.read_csv(file, sep = '\t', index_col = 'query_id')

        # MicrobeAnnotator can emit one row per database hit, so query_id is
        # not always unique (for example, a Swiss-Prot row and a RefSeq row
        # for the same sequence).  Normalize its literal missing values and
        # merge duplicate rows before doing index-aligned Series operations.
        annot = annot.replace({"NA": pd.NA, "": pd.NA})
        if not annot.index.is_unique:
            annot = annot.groupby(level=0, sort=False).first()

        # convert ko_number to gene abv
        annot['ko_number'] = annot['ko_number'].map(
            lambda ko: ko2gene(ko) if pd.notna(ko) else ko
        )
        # update gene column to use ko_number if available, otherwise use protein_id
        annot['gene'] = annot['ko_number'].combine_first(annot['protein_id'])

        # for each annotated gene, grab start, end, and orientation from fasta header
        fasta_file = Path(operon_dir) / "input-fastas" / f"{genome}_{contig}_{operon}_operon.fasta"
        fasta = SeqIO.parse(fasta_file, "fasta")

        for seq in fasta:
            if seq.id not in annot.index:
                continue
            else:
                annot.loc[seq.id, 'start'] = int(seq.description.split('# ')[1])
                annot.loc[seq.id, 'end'] = int(seq.description.split('# ')[2])
                annot.loc[seq.id, 'orientation'] = int(seq.description.split('# ')[3])

        # Prefer the assigned PQQ family (XoxF/MxaF/ExaF) for the detected
        # protein. Without a group, preserve a real MicrobeAnnotator KO gene
        # call; use the pipeline's generic gene call only when MicrobeAnnotator
        # did not provide one.
        group = row.get('Group', '')
        group = str(group).strip() if pd.notna(group) else ''
        microbe_gene = annot.loc[row.protein, 'ko_number'] if row.protein in annot.index else ''
        microbe_gene = str(microbe_gene).strip() if pd.notna(microbe_gene) else ''
        annot.loc[row.protein, 'gene'] = group or microbe_gene or row.gene
        annot.loc[row.protein, 'start'] = int(row.Location.split('-')[0])
        annot.loc[row.protein, 'end'] = int(row.Location.split('-')[1])
        annot.loc[row.protein, 'orientation'] = row.Orientation

        # add info at end, after all rows added (microbeannotator + diazoDB -- microbeannotator may have missed some diazoDB hits (anfO, nifB, etc.))
        annot['genome'] = genome
        annot['contig'] = contig
        annot['operon'] = operon

        annot = annot[['genome', 'contig', 'operon', 'gene', 'start', 'end', 'orientation']]
        annot.reset_index(inplace=True)
        annots.append(annot)

    #gene_data = pd.DataFrame(columns = ['genome', 'contig', 'query_id', 'gene', 'ko_number', 'start', 'end', 'orientation'])
    gene_data = pd.concat(annots, ignore_index=True) if annots else pd.DataFrame(
        columns=['query_id', 'genome', 'contig',
                 'gene', 'start', 'end', 'orientation']
    )
    gene_data.to_csv(Path(operon_dir) / 'operon-org-plot-data.csv', index=False)
    return gene_data

# need tree built with final data to get group/substrate info
#     appends Group info onto exisiting pqq_final.csv and pqq_clusters.csv
def get_group(final_file, clusters_file, external=False):
    pqq = pd.read_csv(final_file)

    # # start with assigning nifH clusters
    # gene = 'H'

    # get clustered datapoints
    tree_clusters = pd.read_csv(f'../trees/config0/GTDB_AFDB_pqq_clustered_cluster.tsv', 
                                sep = '\t', 
                                header = None,
                                names = ['rep', 'acc']) 

    # for external data, first find BLAST best match, then find get group of that hit
    if external:
        output_file = f"{final_file.parent}/pqq_best_blast.tsv"
        blast = find_best_blast_matches(output_file=Path(output_file))
        pqq = pqq.merge(blast[['qseqid', 'sseqid']], left_on='protein', right_on='qseqid', how='left')

    # assign group 
    for group in ['XoxF', 'MxaF', 'ExaF']:#, 'GDH']:
        lines = []
        hits = []
        # for each group, find all matching hits in nif_final.csv
        with open(f'substrate/{group}.txt','r') as f:
            lines = f.read().splitlines()
            for line in lines:
                hit = '_'.join(line.split('|')[-1].strip().replace("'", "").split(' '))
                hits.append(hit) # reformat "hits" to match nif index
                hits.extend(tree_clusters.loc[tree_clusters['rep'] == hit, 'acc'].to_list()) # add clustered hits to list of hits to update
                # if group == '3anfvnf':
                #     hits.extend(pqq.loc[pqq['Gene'].isin(['anfH', 'vnfH']), 'protein'].to_list()) # add anfH/vnfH to group 3anfvnf
        
        # Apply the nifH/anfH/vnfH group to every gene in each matched cluster
        cluster_cols = ['GenomeID', 'contig', 'operon']

        if external:
            pqq.loc[pqq['sseqid'].isin(hits), 'Group'] = f'{group}'
        else:
            grouped_clusters = pqq.loc[pqq['protein'].isin(hits), cluster_cols].drop_duplicates()
            cluster_index = pd.MultiIndex.from_frame(grouped_clusters)
            pqq_index = pd.MultiIndex.from_frame(pqq[cluster_cols])
            pqq.loc[pqq_index.isin(cluster_index), 'Group'] = f'{group}'
    
    # export updated nif_final.csv with group info
    pqq.to_csv(final_file, index=False)

    # export updated nif_clusters.csv with group info
    clusters = pd.read_csv(clusters_file)
    clusters = clusters.drop(columns=['Group', 'Group No', 'Group_x', 'Group_y'], errors='ignore') # make sure no duplicate Group columns exist before merging
    # add Group col to nif_clusters.csv by matching rows GenomID, contig, cluster, and operon to nif_final.csv
        # how='left' --> keep all rows in nif_clusters.csv, even if no match in nif_final.csv
        # validate='many_to_one' --> each row in nif_clusters.csv should match at most one row in nif_final.csv
    clusters = clusters.merge(pqq[['GenomeID', 'contig', 'operon', 'Group']].drop_duplicates(), 
                              on=['GenomeID', 'contig', 'operon'], how='left', validate='many_to_one')
    clusters.to_csv(clusters_file, index=False)

# export metadata.json for displaying hover info on diazoDB phylo tree
def export_metadata(gene_data, operons, metadata_file):
    indexed_gene_data = gene_data.set_index(
        ['genome', 'contig', 'operon']#, 'cluster']
    )

    # known regulon genes (in sort order)
    reg_genes = ['nifA', 'nifL', 'nifR', 'nifI', 'nifI1', 'nifI2', 'glnB', 'glnK', 'draT', 'draG', 'cnfR']

    metadata = {}
    for _, cluster in operons.iterrows():
        genome = cluster['GenomeID']
        contig = cluster['contig']
        # cl = cluster['cluster']
        operonID = cluster['operon']
        taxonomy = cluster.get('GTDB Taxonomy', cluster.get('GTDB', ''))
        environments = cluster.get('Isolation Source', '')
        organism = cluster.get('Organism', genome)
        domain = taxonomy.split(';')[0][2:] if taxonomy else ''
        group = cluster.get('Group No', cluster.get('Group', ''))

        # get operon data for plotting on interactive tree
        genes = []
        regulon = []
        cluster_gene_data = indexed_gene_data.loc[
            [(genome, contig, operonID)]#, cl)]
        ]
        for _, gene in cluster_gene_data.iterrows():
            # for each nif cluster, store surrounding gene info as list
            genes.append({'gene_id': gene.query_id,
                        'gene_name': gene.gene,
                        'start': gene.start,
                        'end': gene.end,
                        'direction': gene.orientation})

            # add gene to regulon
            try:
                if re.fullmatch(r'([a-z]{3}R)', gene.gene):
                    regulon.append(gene.gene)
            except:
                pass
            if (gene.gene in reg_genes):
                regulon.append(gene.gene)

        # add operon info to metadata for each cluster (operon start, end, and genes in operon)
        operon = {'region_start': cluster_gene_data['start'].min(),
                'region_end': cluster_gene_data['end'].max(),
                'genes': genes}

        metadata[f"{organism} | {genome} | {contig} | {operonID}"] = {'organism': organism, 'genome': genome, 
            'taxonomy': taxonomy, 'group': group, 'environment': environments, 'regulon':regulon, 'operon': operon}
        
    Path(metadata_file).parent.mkdir(parents=True, exist_ok=True)
    with open(metadata_file, 'w') as f: # overwrites existing metadata.json
        json.dump(json_safe(metadata), f, indent=2, allow_nan=False)


def plot(gene_data, plot_file): # plot operon organization
    gv = GenomeViz()

    for genome, genome_data in gene_data.groupby('genome', sort=False):
        genes = genome_data.gene.to_list()
        starts = genome_data.start.to_list()
        ends = genome_data.end.to_list()
        orientations = genome_data.orientation.to_list()

        track = gv.add_feature_track(genome, (int(min(starts)), int(max(ends))))
        for idx, gene in enumerate(genes):
            if gene == 'pqq':
                color = 'blue'
            elif gene == 'nifD':
                color = 'red'
            elif gene == 'nifK':
                color = 'green'
            elif gene == 'nifB':
                color = 'purple'
            elif gene == 'nifE':
                color = 'orange'
            elif gene == 'nifN':
                color = 'pink'
            else:
                color = 'grey'
            
            track.add_feature(
                int(starts[idx]),
                int(ends[idx]),
                int(orientations[idx]),
                plotstyle='bigarrow',
                fc = color,
                lw = 1,
                label = gene,
                text_kws=dict(rotation=0, vpos="center", hpos="center"))

    Path(plot_file).parent.mkdir(parents=True, exist_ok=True)
    gv.savefig(plot_file)

def main() -> None:
    args = parse_args()

    # if args.blast:
    #     if args.query_fasta is None or args.blast_db is None:
    #         raise SystemExit("--blast requires both --query_fasta and --blast_db")
    #     output_file = args.blast_output or args.query_fasta.with_suffix(".best.tsv")
    #     matches = find_best_blast_matches(
    #         query_fasta=args.query_fasta,
    #         blast_db=args.blast_db,
    #         output_file=output_file,
    #         blastp_bin=args.blastp_bin,
    #         evalue=args.blast_evalue,
    #     )
    #     print(f"Wrote {len(matches)} best BLAST matches to {output_file}", flush=True)
    #     return

    if args.prepare:
        results = pd.read_csv(args.clusters_file)
        print("Preparing operon FASTA inputs for MicrobeAnnotator", flush=True)
        get_operon_fasta(
            results,
            proteins_dir=args.proteins_dir,
            operon_dir=args.operon_dir,
        )

    if args.data:
        # Group assignment must happen before plot data is assembled so the
        # detected PQQ gene can be labeled with its family instead of "pqq".
        get_group(final_file=args.final_file,
            clusters_file=args.clusters_file,
            external=args.external)

        print("Pulling operon organization data from MicrobeAnnotator output", flush=True)
        gene_data = get_plot_data(
            final_file=args.final_file,
            clusters_file=args.clusters_file,
            operon_dir=args.operon_dir,
        )
        results = pd.read_csv(args.clusters_file)

        print("Exporting operon organization to operon-org-plot-data.csv", flush=True)
        export_metadata(gene_data, results, metadata_file=args.metadata_file)

        if args.plot:
            plot(gene_data, plot_file=args.plot_file)

    elif args.export or args.plot:
        get_group(final_file=args.final_file,
                    clusters_file=args.clusters_file,
                    external=args.external) # make sure nif group info is appended to nif_final.csv and nif_clusters.csv
        results = pd.read_csv(args.clusters_file)
        gene_data = pd.read_csv(args.operon_dir / 'operon-org-plot-data.csv')

        if args.export:
            print("Exporting operon organization to metadata.json", flush=True)
            export_metadata(gene_data, results, metadata_file=args.metadata_file)

        if args.plot:
            print("Plotting operon organization data from existing CSV", flush=True)
            plot(gene_data, plot_file=args.plot_file)


if __name__ == "__main__":
    main()
