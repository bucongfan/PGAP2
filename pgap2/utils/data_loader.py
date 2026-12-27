import io
import os
import re
import gzip
import hashlib
import shutil
import zipfile
import tempfile
import shlex

import numpy as np

from tqdm import tqdm
from typing import IO
from loguru import logger
from functools import partial
from multiprocessing import get_context
from collections import OrderedDict, defaultdict

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation

from pgap2.lib.pangenome import Pangenome
from pgap2.lib.strain import Strain
from pgap2.utils.supply import run_command
from pgap2.utils.supply import sfw, tqdm_

"""

Data loader module for PGAP2.
This module provides functions to load genomic data from various file formats,
including FASTA, GenBank, and GFF3 output.
It includes functions for parsing these files, extracting gene sequences,
and loading annotations into the PGAP2 data structures.

input: 
- indir: Input directory containing genomic files.
- outdir: Output directory for processed data.
- annot: Boolean indicating whether to generate annotation files.
- threads: Number of threads to use for parallel processing.
- disable: Boolean to disable progress bars.
- id_attr_key: Attribute key to use for gene IDs.
- type_filter: Type of features to filter (e.g., 'CDS').
- retrieve: Boolean indicating whether to retrieve sequences.
- falen: Minimum length of gene sequences to consider valid.
- gcode: Genetic code to use for translation.
- prefix: Prefix for output files.

output:
- processed: Boolean indicating whether the data was processed successfully.
- stats: Dictionary containing statistics about the processed data.
- pangenome: Pangenome object containing the loaded strains and genes.

"""


def set_logger(logger_):
    global logger
    logger = logger_


def extract_attr_from_prodigal(file):
    # Compile regex patterns outside the loop
    re_def = re.compile(r'DEFINITION\s+.*seqhdr=')
    re_def_id = re.compile(r'DEFINITION.*seqhdr="(.*)";version')
    re_def_num = re.compile(r'DEFINITION.*seqnum=(\d+);seqlen')
    re_cds = re.compile(r'\s+CDS\s+(\S+)\s*$')
    re_comp = re.compile(r'complement')
    re_coords = re.compile(r'CDS\s+.*?(\d+).*?(\d+)')
    re_note = re.compile(r'\s+\/note=')
    re_score = re.compile(r'.*partial=(\d+).*score=(.*?);cscore')

    total_gene = 0
    complete_gene = 0
    total_score = []
    gene_dict = {}
    # stat_tmp = {'total_gene_num': 0, 'score': 0.0,
    #             'value_complete': 0, 'value_incomplete': 0, 'score_list': []}
    this_seq_id = 'ERROR_WHEN_SAW_ME'
    this_seq_num = 'ERROR_WHEN_SAW_ME'
    gene_num = 0
    with open(file) as fh:
        for line in fh:
            line = line.strip('\n')
            if re_def.match(line):
                try:
                    raw_seq_id = re_def_id.findall(line)[0].strip()
                    this_seq_id = raw_seq_id.split()[0] if raw_seq_id else raw_seq_id
                    this_seq_num = re_def_num.findall(line)[0]
                    gene_num = 0
                except Exception:
                    logger.error(
                        f'Cannot find the correct header from prodigal result {file}')
            elif re_cds.match(line):
                gene_num += 1
                strand, start, end = '', 0, 0
                strand = -1 if re_comp.search(line) else 1
                coords = re_coords.findall(line)[0]
                start = coords[0]
                end = coords[1]
                geneid = f'{this_seq_num}_{gene_num}'
                # biopython FeatureLocation is 0-based coordination.
                start = int(start)-1
                per = SeqFeature(SimpleLocation(int(start), int(end), strand=strand),
                                 type="CDS", id=geneid)
                if this_seq_id not in gene_dict:
                    gene_dict[this_seq_id] = []
                gene_dict[this_seq_id].append(per)

            elif re_note.match(line):
                total_gene += 1
                match = re_score.match(line.strip())
                partial = match.group(1)
                score = match.group(2)
                total_score.append(float(score))
                if partial == '00':
                    complete_gene += 1

    logger.debug(f'Reading the annotation result of {file}...')
    logger.debug(f'#Total gene: {total_gene}')
    logger.debug(f'#Complete gene: {complete_gene}')
    if total_gene > 0:
        logger.debug(
            f'Average gene score: {np.mean(total_score):.2f} +/- {np.std(total_score):.2f}')
    return gene_dict


def fa_parser(genome_file, strain_name, temp_out, strain_index: int, annot: bool, partial: bool = False, retrieve: bool = False, falen: int = 10, gcode: int = 11):
    logger.debug(f'Reding genome file: {genome_file}')
    in_seq_file = genome_file
    if genome_file.endswith(('.gz', '.zip')):
        decompressed = f'{temp_out}/{strain_name}.decompressed.fa'
        with open_file(genome_file) as src, open(decompressed, 'w') as dst:
            shutil.copyfileobj(src, dst)
        in_seq_file = decompressed
    with open_file(in_seq_file) as in_seq_handle:
        seq_dict = SeqIO.to_dict(SeqIO.parse(in_seq_handle, "fasta"))

    safe_genome_file = shlex.quote(in_seq_file)
    safe_out_file = shlex.quote(f"{temp_out}/{strain_name}.prodigal")
    total_bp = sum(len(rec.seq) for rec in seq_dict.values())
    if total_bp > 0:
        prodigal_gcode = int(gcode) if int(gcode) <= 25 else 11
        if int(gcode) > 25:
            logger.warning(
                f"Prodigal only supports translation tables 1-25 (got {gcode}); "
                f"using table 11 for ORF prediction and table {gcode} for translation.")
        mode_arg = "-p meta" if total_bp < 20000 else "-p single"
        run_command(
            f"{sfw.prodigal} -g {prodigal_gcode} {mode_arg} -q -i {safe_genome_file} -o {safe_out_file}")
        gene_dict = extract_attr_from_prodigal(
            f'{temp_out}/{strain_name}.prodigal',)
    else:
        gene_dict = {}

    prot_file = f'{temp_out}/{strain_name}.prot'
    annot_file = f'{temp_out}/{strain_name}.annot'

    bad_gene_num = 0
    good_gene_num = []
    contig_name_out = None
    contig_name_map = {}
    with open(annot_file, 'w') as annot_fh, open(prot_file, 'w') as prot_fh:
        for contig_name in gene_dict:
            if contig_name_out is None:
                contig_name_out = contig_name
                contig_index = 0
                gene_index = 0
                good_gene_num.append(0)
            else:
                if contig_name != contig_name_out:
                    contig_index += 1
                    contig_name_out = contig_name
                    gene_index = 0
                    good_gene_num.append(0)
            contig_name_map[contig_name] = contig_index
            for feature in gene_dict[contig_name]:
                if re.match(r'pgap2_\S+_\d+', feature.id):
                    logger.warning(
                        f"Cannot find right Gene ID in {feature.id} through feature 'Parent=XXX', replace it with CDS id {feature.id}, that may cause some problem when that gene have multiple exons.")

                id_name = feature.id
                nucl_fa = feature.extract(seq_dict[contig_name].seq)
                gene_name = feature.qualifiers.get('gene', '')
                product_name = feature.qualifiers.get('product', '')
                try:
                    prot_fa = nucl_fa.translate(table=gcode, cds=True)
                    gene_len = len(prot_fa)
                    if gene_len < falen:
                        raise ValueError(
                            f'Gene {id_name} translated length is too short. Length: {gene_len} < {falen}')
                    location = feature.location
                    gene_name_index = f'{strain_index}:{contig_index}:{gene_index}'

                    prot_fh.write(f'>{gene_name_index}\n{prot_fa}\n')
                    annot_fh.write(
                        f'{gene_name_index}\t{strain_name}\t{contig_name}\t{location}\t{gene_len}\t{id_name}\t{gene_name}\t{product_name}\t{nucl_fa}\t{prot_fa}\n')
                    gene_index += 1
                    good_gene_num[-1] += 1
                except Exception as e:
                    bad_gene_num += 1
                    logger.debug(
                        f'[Skip unregular gene] {id_name} from {strain_name}: {e}')

    updated_records = []
    if os.path.exists(f'{temp_out}/../../genome_index/'):  # retrieve mode
        dir_index = strain_index // 1000
        strain_index_path = f'{temp_out}/../../genome_index/{dir_index}/{strain_index}'
        os.makedirs(strain_index_path, exist_ok=True)
        with open_file(in_seq_file) as fh_ref:
            records = list(SeqIO.parse(fh_ref, 'fasta'))
        for record in records:
            if record.id in contig_name_map:
                record.id = str(contig_name_map[record.id])
                updated_records.append(record)
            else:
                logger.debug(
                    f'Skipping contig {record.id} from {strain_name}: no valid genes predicted')
        genome_file = f'{strain_index_path}/ref.fa'
        if updated_records:
            SeqIO.write(updated_records, genome_file, 'fasta')
        else:
            open(genome_file, 'w').close()
            logger.warning(f'No contigs with valid genes for {strain_name}')

    if retrieve and updated_records:
        safe_mpi = shlex.quote(f"{strain_index_path}/ref.mpi")
        safe_genome_ref = shlex.quote(genome_file)
        run_command(
            f"{sfw.miniprot} -t 1 -d {safe_mpi} {safe_genome_ref}")

    return good_gene_num, bad_gene_num, annot_file, prot_file


def gbf_parser(gbf_file, strain_name, temp_out, strain_index: int, annot: bool, partial: bool = False, retrieve: bool = False, falen: int = 11, gcode: int = 11, read_type: str = 'CDS', read_attr: str = 'gene'):
    logger.debug(f'Reading genome file: {gbf_file}')

    if annot:
        output_file = f'{temp_out}/{strain_name}.genome.fa'
        with open_file(gbf_file) as gbf_handle:
            records = list(SeqIO.parse(gbf_handle, 'genbank'))
        SeqIO.write(records, output_file, 'fasta')
        good_gene_num, bad_gene_num, annot_file, prot_file = fa_parser(genome_file=output_file, strain_name=strain_name,
                                                                       temp_out=temp_out, strain_index=strain_index, annot=True, partial=partial, falen=falen, retrieve=retrieve, gcode=gcode)
    else:
        with open_file(gbf_file) as in_seq_handle:
            seq_dict = SeqIO.to_dict(SeqIO.parse(in_seq_handle, "genbank"))

        annot_file = f'{temp_out}/{strain_name}.annot'
        prot_file = f'{temp_out}/{strain_name}.prot'

        bad_gene_num = 0
        good_gene_num = []
        contig_name_out = None
        contig_name_map = {}
        with open(annot_file, 'w') as annot_fh, open(prot_file, 'w') as prot_fh:
            for contig_name in seq_dict:
                if contig_name_out is None:
                    contig_name_out = contig_name
                    contig_index = 0
                    gene_index = 0
                    good_gene_num.append(0)
                else:
                    if contig_name != contig_name_out:
                        contig_index += 1
                        contig_name_out = contig_name
                        gene_index = 0
                        good_gene_num.append(0)
                contig_name_map[contig_name] = contig_index
                rec = seq_dict[contig_name]
                gene_order_map = {}
                for per in rec.features:
                    if per.type == read_type:
                        start = per.location.start
                        while start in gene_order_map:
                            logger.debug(
                                f"Duplicate gene start position [{start}] in [{contig_name}].")
                            start += 1
                        gene_order_map[start] = per
                for per_pos in sorted(gene_order_map.keys()):
                    per = gene_order_map[per_pos]
                    gene_name_val = per.qualifiers.get('gene', '')
                    product_name_val = per.qualifiers.get('product', '')
                    id_name_val = per.qualifiers.get(read_attr, '')
                    locus_tag_val = per.qualifiers.get('locus_tag', '')
                    gene_name = gene_name_val[0] if isinstance(gene_name_val, list) and gene_name_val else ('' if isinstance(gene_name_val, list) else gene_name_val)
                    product_name = product_name_val[0] if isinstance(product_name_val, list) and product_name_val else ('' if isinstance(product_name_val, list) else product_name_val)
                    id_name = id_name_val[0] if isinstance(id_name_val, list) and id_name_val else ('' if isinstance(id_name_val, list) else id_name_val)
                    if not id_name:
                        if locus_tag_val:
                            id_name = locus_tag_val[0] if isinstance(locus_tag_val, list) else locus_tag_val
                        elif gene_name:
                            id_name = gene_name
                        else:
                            id_name = str(per.location)
                    nucl_fa = per.extract(rec.seq)
                    try:
                        prot_fa = nucl_fa.translate(table=gcode, cds=True)
                        gene_len = len(prot_fa)
                        if gene_len < falen:
                            raise ValueError(
                                f'Gene {id_name} translated length is too short. Length: {gene_len} < {falen}')
                        location = per.location
                        gene_name_index = f'{strain_index}:{contig_index}:{gene_index}'
                        prot_fh.write(f'>{gene_name_index}\n{prot_fa}\n')
                        annot_fh.write(
                            f'{gene_name_index}\t{strain_name}\t{contig_name}\t{location}\t{gene_len}\t{id_name}\t{gene_name}\t{product_name}\t{nucl_fa}\t{prot_fa}\n')
                        gene_index += 1
                        good_gene_num[-1] += 1
                    except Exception as e:
                        bad_gene_num += 1
                        logger.debug(
                            f'[Skip unregular gene] {id_name} from {strain_name}: {e}')
        updated_records = []
        if os.path.exists(f'{temp_out}/../../genome_index/'):
            dir_index = strain_index // 1000
            strain_index_path = f'{temp_out}/../../genome_index/{dir_index}/{strain_index}'
            os.makedirs(strain_index_path, exist_ok=True)
            with open_file(gbf_file) as gbf_handle:
                records = list(SeqIO.parse(gbf_handle, 'genbank'))
            for record in records:
                if record.id in contig_name_map:
                    record.id = str(contig_name_map[record.id])
                    updated_records.append(record)
                else:
                    logger.debug(
                        f'Skipping contig {record.id} from {strain_name}: no valid genes predicted')
            genome_file = f'{strain_index_path}/ref.fa'
            if updated_records:
                SeqIO.write(updated_records, genome_file, 'fasta')
            else:
                open(genome_file, 'w').close()
                logger.warning(
                    f'No contigs with valid genes for {strain_name}')

        if retrieve and updated_records:
            safe_mpi = shlex.quote(f"{strain_index_path}/ref.mpi")
            safe_genome_ref = shlex.quote(genome_file)
            run_command(
                f"{sfw.miniprot} -t 1 -d {safe_mpi} {safe_genome_ref}")

    return good_gene_num, bad_gene_num, annot_file, prot_file


class _ZipTextHandle:
    """Context manager wrapper keeping ZipFile open while reading text."""

    def __init__(self, zip_path: str):
        self._zf = zipfile.ZipFile(zip_path, 'r')
        self._raw = self._zf.open(self._zf.namelist()[0], 'r')
        self._text = io.TextIOWrapper(self._raw, encoding='utf-8')

    def __iter__(self):
        return iter(self._text)

    def __getattr__(self, name):
        return getattr(self._text, name)

    def close(self):
        try:
            self._text.close()
        finally:
            self._zf.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()


def open_file(file_name) -> IO:
    if file_name.endswith(".gz"):
        return gzip.open(file_name, 'rt', encoding='utf-8')
    elif file_name.endswith(".zip"):
        return _ZipTextHandle(file_name)
    else:
        return open(file_name, 'r', encoding='utf-8')


def dict_to_fasta(dictionary, name_map, output_file):
    records = []
    for key, value in dictionary.items():
        if name_map:
            value.id = str(name_map[key])
        records.append(value)

    with open(output_file, 'w') as handle:
        SeqIO.write(records, handle, 'fasta')

    return output_file


def gffa_parser(gffa_file, fa_file, strain_name, temp_out, strain_index: int, annot: bool, partial: bool = False, retrieve: bool = False, falen: int = 10, gcode: int = 11, read_type: str = 'CDS', read_attr: str = 'ID'):
    logger.debug(f'Reading gffa file: {gffa_file}')
    in_file = gffa_file

    if fa_file and os.path.exists(fa_file):
        with open_file(fa_file) as fa_fh:
            seq_dict = SeqIO.to_dict(SeqIO.parse(fa_fh, "fasta"))
    else:
        with open_file(gffa_file) as gff_fa_fh:
            seq_dict = SeqIO.to_dict(SeqIO.parse(gff_fa_fh, "fasta"))

    if not seq_dict:
        logger.error(
            f'Cannot read the genome file {fa_file} or any sequence in {gffa_file}')
        raise ValueError(
            f'Cannot read the genome file {fa_file} or any sequence in {gffa_file}')

    gene_dict = defaultdict(dict)
    # ATTR_REGEX = re.compile(r'\W')

    def parse_attributes(attributes):
        """
        Parse the attributes column of a GFF3 file line into a dictionary.
        """
        attr_dict = {}
        for attr in attributes.split(';'):
            key_value = attr.split('=', 1)
            if len(key_value) == 2:
                key, value = key_value
                attr_dict[key.lower()] = re.sub(
                    ',', '_', value)  # replace illegal characters with underscores
        return attr_dict

    with open_file(in_file) as fh:
        count = 0
        for line in fh:
            if line.startswith('#'):
                continue
            line_list = line.strip('\n').split('\t')
            if (len(line_list) == 9) and (line_list[2].lower() == read_type.lower()):
                count += 1
                contig_name = line_list[0]
                location = SimpleLocation(
                    int(line_list[3])-1,  # 0-based start
                    int(line_list[4]),  # [)
                    strand=1 if str(line_list[6]) in ('+', '.') else -1)

                attrs = parse_attributes(line_list[8])
                geneid = attrs.get(read_attr.lower(), None)
                parent = attrs.get('parent', geneid)
                name = attrs.get('name', '')
                gene = attrs.get('gene', '')
                product = attrs.get('product', '')
                if geneid is None:
                    logger.warning(
                        f'Cannot find {read_attr} in {line_list[8]}')
                    geneid = f'pgap2_{contig_name}_{count}'
                    if parent is None:
                        parent = geneid

                # if parent is None:
                if read_attr.lower() != 'cds':  # for test simpan
                    parent = geneid

                if parent in gene_dict[contig_name]:
                    logger.debug(f"Duplicate parent ID [{parent}] in contig [{contig_name}], "
                                 f"seems to be a gene with multiple exons.")
                    gene_dict[contig_name][parent].location += location
                else:
                    # add new gene feature
                    feature = SeqFeature(
                        location=location,
                        type="CDS",
                        id=geneid,
                        qualifiers={'product': product,
                                    'gene': gene, 'name': name}
                    )
                    gene_dict[contig_name][parent] = feature

    gff_contigs = set(gene_dict.keys())
    seq_contigs = set(seq_dict.keys())
    keys_to_keep = seq_contigs & gff_contigs
    missing_contigs = gff_contigs - seq_contigs
    if gff_contigs and not keys_to_keep:
        missing_preview = ", ".join(sorted(missing_contigs)[:5])
        seq_preview = ", ".join(sorted(seq_contigs)[:5])
        msg = (
            f"GFF and FASTA contig names do not match for strain '{strain_name}': "
            f"none of the {len(gff_contigs)} annotated contig(s) ({missing_preview}) "
            f"were found in FASTA contigs ({seq_preview})."
        )
        logger.error(msg)
        raise ValueError(msg)
    if missing_contigs:
        skipped_features = sum(len(gene_dict[c]) for c in missing_contigs)
        missing_preview = ", ".join(sorted(missing_contigs)[:5])
        logger.warning(
            f"Strain '{strain_name}': {len(missing_contigs)} annotated contig(s) ({missing_preview}) "
            f"not found in FASTA; skipping {skipped_features} annotated feature(s)."
        )
    seq_dict = {key: seq_dict[key] for key in keys_to_keep}

    for contig_name, ctg_genes in gene_dict.items():
        contig_len = len(seq_dict[contig_name].seq) if contig_name in seq_dict else 0
        for feature in ctg_genes.values():
            if isinstance(feature.location, CompoundLocation):
                parts = list(feature.location.parts)
                if len(parts) > 1 and all(p.strand == -1 for p in parts):
                    starts_p = [int(p.start) for p in parts]
                    ends_p = [int(p.end) for p in parts]
                    wraps_origin = (
                        contig_len >= 2000
                        and min(starts_p) == 0
                        and max(ends_p) == contig_len
                        and (max(starts_p) - min(ends_p)) > contig_len // 2
                    )
                    if not wraps_origin:
                        feature.location = CompoundLocation(
                            sorted(parts, key=lambda p: int(p.start), reverse=True)
                        )

    if annot:
        genome_fa = dict_to_fasta(
            seq_dict, None, f'{temp_out}/{strain_name}.genome.fa')
        good_gene_num, bad_gene_num, annot_file, prot_file = fa_parser(genome_file=genome_fa, strain_name=strain_name, temp_out=temp_out,
                                                                       strain_index=strain_index, annot=True, partial=partial, falen=falen, retrieve=retrieve, gcode=gcode)
    else:
        annot_file = f'{temp_out}/{strain_name}.annot'
        prot_file = f'{temp_out}/{strain_name}.prot'
        bad_gene_num = 0
        good_gene_num = []
        contig_name_out = None
        contig_name_map = {}
        with open(annot_file, 'w') as annot_fh, open(prot_file, 'w') as prot_fh:
            for contig_name in gene_dict:
                if contig_name not in seq_dict:
                    logger.debug(
                        f'Skipping contig {contig_name} from {strain_name}: sequence not found in FASTA')
                    continue
                if contig_name_out is None:
                    contig_name_out = contig_name
                    contig_index = 0
                    gene_index = 0
                    good_gene_num.append(0)
                else:
                    if contig_name != contig_name_out:
                        contig_index += 1
                        contig_name_out = contig_name
                        gene_index = 0
                        good_gene_num.append(0)
                contig_name_map[contig_name] = contig_index
                gene_order_map = {}
                used_starts = set()
                for gene, feature in gene_dict[contig_name].items():
                    start = gene_dict[contig_name][gene].location.start
                    while start in used_starts:
                        logger.debug(
                            f"Duplicate gene start position [{start+1}] in contig [{contig_name}].")
                        start += 1
                    used_starts.add(start)
                    feature.id = gene
                    gene_order_map[start] = feature
                for start in sorted(gene_order_map.keys()):
                    feature = gene_order_map[start]
                    id_name = feature.id
                    nucl_fa = feature.extract(seq_dict[contig_name].seq)
                    gene_name = feature.qualifiers.get('gene', '')
                    product_name = feature.qualifiers.get('product', '')
                    try:
                        prot_fa = nucl_fa.translate(table=gcode, cds=True)
                        gene_len = len(prot_fa)
                        if gene_len < falen:
                            raise ValueError(
                                f'Gene {id_name} translated length is too short. Length: {gene_len} < {falen}')
                        location = feature.location
                        gene_name_index = f'{strain_index}:{contig_index}:{gene_index}'
                        prot_fh.write(
                            f'>{gene_name_index} {location}\n{prot_fa}*\n')
                        annot_fh.write(
                            f'{gene_name_index}\t{strain_name}\t{contig_name}\t{location}\t{gene_len}\t{id_name}\t{gene_name}\t{product_name}\t{nucl_fa}\t{prot_fa}\n')
                        gene_index += 1
                        good_gene_num[-1] += 1
                    except Exception as e:
                        bad_gene_num += 1
                        logger.debug(
                            f'[Skip unregular gene] {id_name} from {strain_name}: {e}')

        genome_file = None
        if os.path.exists(f'{temp_out}/../../genome_index/'):
            dir_index = strain_index // 1000
            strain_index_path = f'{temp_out}/../../genome_index/{dir_index}/{strain_index}'
            os.makedirs(strain_index_path, exist_ok=True)
            genome_file = dict_to_fasta(
                seq_dict, contig_name_map, f'{strain_index_path}/ref.fa')

        if retrieve and genome_file and os.path.exists(genome_file) and os.path.getsize(genome_file) > 0:
            safe_mpi = shlex.quote(f"{strain_index_path}/ref.mpi")
            safe_genome_ref = shlex.quote(genome_file)
            run_command(
                f"{sfw.miniprot} -t 1 -d {safe_mpi} {safe_genome_ref}")
    return good_gene_num, bad_gene_num, annot_file, prot_file


def pool_file_parser(file_dict_with_index, falen, retrieve, annot, temp_out, gcode, id_attr_key, type_filter):
    strain_index, file_list = file_dict_with_index
    strain_name, file_dict = file_list
    dir_index = strain_index//1000
    temp_out = f'{temp_out}/{dir_index}'
    os.makedirs(temp_out, exist_ok=True)

    if 'gbf' in file_dict:
        gbf_file = file_dict['gbf']
        good_gene_num, bad_gene_num, annot_file, prot_file = gbf_parser(gbf_file, strain_name,
                                                                        temp_out, strain_index, annot, retrieve=retrieve, falen=falen, gcode=gcode, read_type=type_filter, read_attr=id_attr_key)

    elif 'gff' in file_dict:
        gffa_file = file_dict['gff']
        fa_file = file_dict.get('fa', None)
        good_gene_num, bad_gene_num, annot_file, prot_file = gffa_parser(gffa_file, fa_file, strain_name,
                                                                         temp_out, strain_index, annot, retrieve=retrieve, falen=falen, gcode=gcode, read_type=type_filter, read_attr=id_attr_key)

    elif ('fa' in file_dict) and annot:
        gffa_file = file_dict['fa']
        good_gene_num, bad_gene_num, annot_file, prot_file = fa_parser(gffa_file, strain_name,
                                                                       temp_out, strain_index, annot, retrieve=retrieve, falen=falen, gcode=gcode)
    else:
        logger.warning(
            f'Skip because [{strain_name}] is not recognized.')
        logger.error(
            f'PGAP2 can only understand gff, fa, gbf file')
        return None, None, None, None, None, None

    return good_gene_num, bad_gene_num, strain_name, strain_index, annot_file, prot_file


def process_file(file_pair):
    """
    read protein and annotation files from a pair of file paths.
    This function is used in multiprocessing to read files concurrently.
    :param file_pair: A tuple containing the annotation file path and protein file path.
    :return: A tuple containing the protein lines and annotation lines.
    """
    annot_file, prot_file = file_pair
    prot_lines = []
    annot_lines = []

    # read protein sequences
    with open(prot_file) as pf:
        prot_lines = pf.readlines()

    # read annotation information
    with open(annot_file) as af:
        annot_lines = af.readlines()

    return prot_lines, annot_lines


def filter_file_dict(file_dict: dict, annot: bool, warn: bool = False) -> OrderedDict:
    """Filter a strain_name -> {fmt: path} mapping to entries parseable under ``annot``."""
    valid_file_dict = OrderedDict()
    for strain_name, fdict in (file_dict or {}).items():
        if 'gbf' in fdict or 'gff' in fdict or (('fa' in fdict) and annot):
            valid_file_dict[strain_name] = fdict
        elif warn:
            logger.warning(
                f'Skip because [{strain_name}] is not recognized.')
            logger.error(
                f'PGAP2 can only understand gff, fa, gbf file')
    return valid_file_dict


def file_parser(indir, outdir, annot, threads: int,  disable: bool = False, id_attr_key: str = 'ID', type_filter: str = 'CDS', retrieve: bool = False, falen: int = 11, gcode: int = 11, prefix='partition', start_index: int = 0, run_type: str = 'total', file_dict: dict = None) -> Pangenome:
    if file_dict is None:
        file_dict = get_file_dict(indir)

    file_dict = filter_file_dict(file_dict, annot=annot, warn=True)

    pg = Pangenome(outdir=outdir, threads=threads,
                   gcode=gcode, disable=disable)

    if not file_dict:
        logger.warning(
            f'No valid input files found; skipping write of {outdir}/{run_type}.involved_prot.fa and {outdir}/{run_type}.involved_annot.tsv to preserve any existing files.')
        return pg

    temp_out = tempfile.mkdtemp(dir=outdir)
    if retrieve or prefix == 'preprocess':
        genome_index_path = f'{outdir}/genome_index'
        if not os.path.exists(genome_index_path):
            try:
                os.makedirs(genome_index_path)
            except OSError as e:
                logger.info(
                    f"Error creating folder '{genome_index_path}': {e}")
        else:
            try:
                shutil.rmtree(genome_index_path)
                os.makedirs(genome_index_path)
            except OSError as e:
                logger.info(
                    f"Error creating folder '{genome_index_path}': {e}")

    logger.debug(f'Sequence extraction in {temp_out}')

    bar = tqdm(range(len(file_dict)),
               unit=" strain", disable=disable, desc=tqdm_.step(1))

    total_gene_num = 0
    per_file_list = []
    parsed_records = []

    with get_context('fork').Pool(processes=threads, initializer=set_logger, initargs=(logger,)) as p:
        total_bad_gene_num = 0
        for result_item in p.imap_unordered(partial(pool_file_parser, falen=falen, retrieve=retrieve, annot=annot, temp_out=temp_out, gcode=gcode, id_attr_key=id_attr_key, type_filter=type_filter), enumerate(file_dict.items(), start=start_index)):
            if result_item[1] is None:
                continue
            parsed_records.append(result_item)
            bar.update()
        bar.close()

    # Sort by strain_index so pg.strain_dict, total.involved_prot.fa, and
    # total.involved_annot.tsv are 100% deterministic regardless of thread count.
    parsed_records.sort(key=lambda r: r[3])
    for good_gene_num, bad_gene_num, strain_name, strain_index, annot_file, prot_file in parsed_records:
        if bad_gene_num > 0:
            logger.warning(
                f'{strain_name} invalid gene count: {bad_gene_num}')
        if sum(good_gene_num) == 0:
            logger.warning(
                f'{strain_name} has no valid gene. Try using -r to retrieve it.')
        per_file_list.append((annot_file, prot_file))
        total_bad_gene_num += bad_gene_num
        strain = Strain(strain_name=strain_name,
                        strain_index=strain_index,
                        bed_gene_num=bad_gene_num,
                        gene_num=good_gene_num)
        total_gene_num += sum(good_gene_num)
        pg.load_strain(strain=strain)

    logger.info(f'Total loaded gene count: {total_gene_num}')
    pg.total_gene_num = total_gene_num
    if total_bad_gene_num > 0:
        logger.info(
            f'Total invalid gene count: {total_bad_gene_num}')
        logger.info(f'Check all record in log file: {outdir}/{prefix}.log')

    if per_file_list:
        logger.info(f'Writing the total involved gene and annotation...')
        prot_out_path = f'{outdir}/{run_type}.involved_prot.fa'
        annot_out_path = f'{outdir}/{run_type}.involved_annot.tsv'
        with open(prot_out_path, 'w') as prot_fh, open(annot_out_path, 'w') as annot_fh:
            annot_fh.write(
                f'#Gene_index\tStrain\tContig\tLocation\tLength\tGene_ID\tGene_name\tProduct_name\tNucleotide_sequence\tProtein_sequence\n')
        batch_size = 1000
        for i in range(0, len(per_file_list), batch_size):
            batch = per_file_list[i:i + batch_size]

            with open(prot_out_path, 'a') as prot_fh, open(annot_out_path, 'a') as annot_fh:
                for annot_file, prot_file in tqdm(batch, unit=' strain', desc=tqdm_.step(1), disable=disable):
                    with open(prot_file) as fh:
                        # prot_lines.extend(fh.readlines())
                        for line in fh:
                            prot_fh.write(line)
                    with open(annot_file) as fh:
                        # annot_lines.extend(fh.readlines())
                        for line in fh:
                            annot_fh.write(line)

        logger.info(
            f'Check the total involved protein sequence in {outdir}/{run_type}.involved_prot.fa')
        logger.info(
            f'Check the total annotation in {outdir}/{run_type}.involved_annot.tsv')
    else:
        logger.warning(
            f'No valid strains were parsed; skipping write of {outdir}/{run_type}.involved_prot.fa and {outdir}/{run_type}.involved_annot.tsv to preserve any existing files.')
    shutil.rmtree(temp_out)  # clean up the temporary directory

    return pg


def get_file_dict(indir):
    support_format = {'gffa': 'gff', 'gff': 'gff',  'gff3': 'gff',
                      'fasta': 'fa', 'fa': 'fa', 'fsa': 'fa', 'fna': 'fa',
                      'gbk': 'gbf', 'gbff': 'gbf', 'gbf': 'gbf'}

    file_dict = {}

    for filename in os.listdir(indir):
        filename = os.path.abspath(f'{indir}/{filename}')
        basename = os.path.basename(filename)

        while basename.endswith(('.gz', '.zip')):
            basename = os.path.splitext(basename)[0]

        suffix = os.path.splitext(basename)[-1][1:]

        file_format = support_format.get(suffix, None)
        if file_format is None:
            logger.warning(
                f'Skip because [{basename}] is not recognized.')
            continue

        # get the strain name from the file name
        strain_name = os.path.splitext(basename)[0]

        if strain_name not in file_dict:
            file_dict[strain_name] = {file_format: filename}
        else:
            file_dict[strain_name].update({file_format: filename})

    if len(file_dict) == 0:
        logger.error(f'No file found in {indir}')
        raise FileNotFoundError(
            f'PGAP2 can only understand {list(support_format.keys())} file, please check the input directory {indir}')

    # sort and put it into the OrderedDict
    file_dict = OrderedDict(sorted(file_dict.items(), key=lambda x: x[0]))
    return file_dict


def normalize_file_dict(file_dict: dict) -> dict:
    """Return a canonical strain_name -> {fmt: realpath} mapping for cache validation."""
    normalized = {}
    for strain_name, fdict in (file_dict or {}).items():
        if isinstance(fdict, dict):
            normalized[strain_name] = {
                fmt: os.path.realpath(path) for fmt, path in fdict.items()
            }
        else:
            normalized[strain_name] = fdict
    return normalized


def file_content_digest(path: str) -> tuple:
    """Return (realpath, size, sha256) for cache integrity checks."""
    real = os.path.realpath(path)
    if not os.path.isfile(real):
        return (real, None, None)
    h = hashlib.sha256()
    size = 0
    with open(real, 'rb') as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            size += len(chunk)
            h.update(chunk)
    return (real, size, h.hexdigest())


def fingerprint_file_dict(file_dict: dict) -> dict:
    """Return strain_name -> {fmt: (realpath, size, sha256)} for all input files."""
    fp = {}
    for strain_name, fdict in (file_dict or {}).items():
        if isinstance(fdict, dict):
            fp[strain_name] = {
                fmt: file_content_digest(path) for fmt, path in fdict.items()
            }
        else:
            fp[strain_name] = fdict
    return fp


def project_output_fingerprints(outdir: str) -> dict:
    """Content-only (size, sha256) digests of paired summary files inside ``outdir``."""
    return {
        'prot': file_content_digest(os.path.join(outdir, 'total.involved_prot.fa'))[1:],
        'annot': file_content_digest(os.path.join(outdir, 'total.involved_annot.tsv'))[1:],
    }


def rebind_cached_project(
    pg: Pangenome,
    tree,
    outdir: str,
    aligner: str,
    threads: int,
    disable: bool,
    need_genome_index: bool = False,
    need_mpi: bool = False,
) -> bool:
    """Rebind cached ``pg`` and ``tree`` file paths/settings to ``outdir``.

    Returns ``False`` if any required local artifact in ``outdir`` is missing so
    the caller rebuilds cleanly instead of reading/writing a stale source dir.
    """
    local_annot = os.path.join(outdir, 'total.involved_annot.tsv')
    local_prot = os.path.join(outdir, 'total.involved_prot.fa')
    if not (os.path.isfile(local_annot) and os.path.isfile(local_prot)):
        logger.warning(
            f'Cached preprocess.pkl in {outdir} is missing local total.involved_annot.tsv or total.involved_prot.fa; rebuilding.')
        return False

    candidates = []
    prev_aln = getattr(tree, 'alignment_result', None) or ''
    if prev_aln:
        candidates.append(os.path.join(outdir, os.path.basename(prev_aln)))
    candidates.append(os.path.join(outdir, f'{aligner}.filtered.result'))
    local_align = next((p for p in candidates if os.path.isfile(p)), None)
    if local_align is None:
        logger.warning(
            f'Cached preprocess.pkl in {outdir} is missing local filtered alignment result; rebuilding.')
        return False

    if need_genome_index or need_mpi:
        for idx in pg.strain_dict:
            sdir = os.path.join(outdir, 'genome_index', str(int(idx) // 1000), str(idx))
            ref_fa = os.path.join(sdir, 'ref.fa')
            ref_mpi = os.path.join(sdir, 'ref.mpi')
            if not os.path.isfile(ref_fa):
                logger.warning(
                    f'Cached preprocess.pkl in {outdir} is missing {ref_fa}; rebuilding.')
                return False
            if need_mpi and os.path.getsize(ref_fa) > 0 and not os.path.isfile(ref_mpi):
                run_command(
                    f"{shlex.quote(sfw.miniprot)} -t 1 -d {shlex.quote(ref_mpi)} {shlex.quote(ref_fa)}")

    pg.outdir = outdir
    pg.threads = threads
    pg.disable_tqdm = disable
    pg.annot_file = local_annot
    pg.prot_file = local_prot
    tree.alignment_result = local_align
    if getattr(tree, 'mcl_result', None):
        tree.mcl_result = os.path.join(outdir, os.path.basename(tree.mcl_result))
    return True
