
import os
import re
import pickle
import shutil
import argparse
import numpy as np
import networkx as nx

from Bio import SeqIO
from tqdm import tqdm
from loguru import logger
from collections import OrderedDict, defaultdict

from pgap2.lib.species import Species
from pgap2.lib.pangenome import Pangenome
from pgap2.lib.tree import Tree
from pgap2.lib.pklcheck import PklCheck

from pgap2.utils.supply import sfw, tqdm_
from pgap2.utils.generate_tree import generate_tree
from pgap2.utils.data_loader import (
    file_parser, filter_file_dict, fingerprint_file_dict, get_file_dict,
    normalize_file_dict, project_output_fingerprints, rebind_cached_project,
)
from pgap2.utils.draw import preprocess_draw, preprocess_draw_vector

"""
preprocsess.py
This module provides functionality for preprocessing genomic data, including loading marker files, indexing strains,
computing average nucleotide identity (ANI), and identifying outlier genomes.
It includes functions for genome feature statistics, pooling genomes, creating symlinks, and preprocessing output
to generate reports and visualizations.

input:
- marker_file: Path to the marker file containing strain information.
- ani: Expected average nucleotide identity threshold.
- outdir: Output directory for storing results.

output:
- Preprocessed data including ANI calculations, outlier identification, and genome statistics.
- postprocess.ANI.pdf: Vector plot of ANI results.
- postprocess.gene_number.pdf: Vector plot of gene number statistics.
- postprocess.half_core.pdf: Vector plot of half-core gene statistics.
- postprocess.proportion.pdf: Vector plot of base composition proportions.
- postprocess.gene_code.pdf: Vector plot of gene code statistics.
- preprocess.stat.tsv: Tab-separated values file containing strain statistics.
- preprocess.gene_code.csv: CSV file containing gene code statistics.
- html_report: HTML report summarizing preprocessing results.
- refined_input: Directory containing symlinks to passed high-quality input files.
- preprocess.pkl: Pickle file containing preprocessed data for future re-use.
"""


def trim_path(ani_result, prefix, suffix):
    trim_result = {}
    for query in ani_result:
        trim_query = re.match(rf'^{prefix}(.*)\.{suffix}$', query).group(1)
        trim_query = trim_query.replace('/', '')
        trim_result[trim_query] = {}
        for reference in ani_result[query]:
            trim_reference = re.match(
                f'^{prefix}(.*).{suffix}$', reference).group(1)
            trim_reference = trim_reference.replace('/', '')
            trim_result[trim_query].update(
                {trim_reference: ani_result[query][reference]})
    return trim_result


def genome_feature_stat(genome):
    BaseSum, chr_count = 0, 0
    no_c, no_g, no_a, no_t, no_n = 0, 0, 0, 0, 0
    for id in genome:
        record = genome[id]
        this_len = len(record.seq)
        BaseSum += this_len
        chr_count += 1
        seq = record.seq.lower()
        no_c += seq.count('c')
        no_g += seq.count('g')
        no_a += seq.count('a')
        no_t += seq.count('t')
        no_n += seq.count('n')
    return (chr_count, BaseSum, {'a': no_a, 't': no_t, 'c': no_c, 'g': no_g, 'n': no_n})


def pool_genome(strain_dict, outdir):
    query = []
    for strain in strain_dict:
        genome_record = strain_dict[strain].genome
        genome_file = f"{outdir}/{strain}.fasta"
        SeqIO.write([genome_record[id]
                    for id in genome_record], genome_file, "fasta")
        query.append(genome_file)
        logger.debug(f"{strain} -- {genome_file}")
    return {'fafile': query}


def create_symlink(source, target):
    target_dir = target
    base_name = os.path.basename(source)
    target = f'{target_dir}/{base_name}'
    if not os.path.exists(target):
        os.symlink(source, target)
    else:
        logger.warning(f"Soft link {target} already exists.")


def preprocess_output(darb_dict, outdir, sp: Species, file_dict: dict):
    refined_input = f'{outdir}/refined_input'
    if not os.path.exists(refined_input):
        os.mkdir(refined_input)
    else:
        logger.warning(f"{refined_input} already exists, will overwrite it.")
        shutil.rmtree(refined_input)
        os.mkdir(refined_input)

    with open(f'{outdir}/preprocess.gene_code.csv', 'w') as fh:
        headers = []
        for i in range(len(sp.strain_dict)):
            strain_name = sp.strain_dict[i].strain_name
            headers.append(strain_name)
        header = ','.join(headers)
        fh.write(f"Gene_code,{header}\n")
        for gene_code, value_dict in sp.gene_code.items():
            counts = []
            for i in range(len(sp.strain_dict)):
                if i in value_dict:
                    counts.append(value_dict[i])
                else:
                    counts.append(0)
            count = ','.join([str(count) for count in counts])
            fh.write(f"{gene_code},{count}\n")

    with open(f'{outdir}/preprocess.stat.tsv', 'w') as fh:
        fh.write("strain\tcontig_num\ttotal_gene_num\tgene_incomplete\thalf_core\tsingle_cloud\tfalen\tA|T|C|G\tani\tis_darb\tis_outlier_ani\tis_outlier_gene\n")
        darb = sp.get_darb()
        genome_attr = sp.genome_attr
        for strain in range(len(sp.strain_dict)):
            genome_attr = sp.genome_attr[strain]
            total_gene_num = genome_attr['total_gene_num']
            value_incomplete = genome_attr['value_incomplete']
            half_core = genome_attr['half_core']
            single_cloud = genome_attr['single_cloud']
            genome_len = genome_attr['genome_len']
            chr_count = genome_attr['chr_count']
            base_a = genome_attr['content']['a']
            base_t = genome_attr['content']['t']
            base_c = genome_attr['content']['c']
            base_g = genome_attr['content']['g']

            is_darb = 1 if strain == darb else 0
            ani = sp.get_ani(strain) if not is_darb else 100
            is_outlier_ani = 1 if strain in darb_dict['ani'] else 0
            is_outlier_gene = 1 if strain in darb_dict['single_gene'] else 0
            is_outlier = True if is_outlier_ani or is_outlier_gene else False

            strain_name = sp.strain_dict[strain].strain_name
            fh.write(f"{strain_name}\t{chr_count}\t{total_gene_num}\t{value_incomplete}\t{half_core}\t{single_cloud}\t{genome_len}\t{base_a}|{base_t}|{base_c}|{base_g}\t{ani}\t{is_darb}\t{is_outlier_ani}\t{is_outlier_gene}\n")
            if not is_outlier:
                for _, file in file_dict[strain_name].items():
                    try:
                        create_symlink(source=file,
                                       target=refined_input)
                    except FileExistsError:
                        pass


def stat_core(tree: Tree, pg: Pangenome):
    STRAIN_NUM = pg.strain_num
    half_num = int(STRAIN_NUM/2)
    symbol_strain_core_stat = defaultdict(int)
    symbol_strain_single_stat = defaultdict(int)
    for nodes in tqdm(nx.connected_components(tree.raw_distance_graph), desc=tqdm_.step(3), unit=' cluster', disable=pg.disable_tqdm):
        strains = set()
        has_para = False
        for node in nodes:
            this_strains = tree.orth_identity_tree.nodes[node]['strains']
            if strains & this_strains:
                has_para = True
                break
            else:
                strains |= this_strains
        if has_para:
            continue
        if len(strains) > half_num:
            for strain in strains:
                symbol_strain_core_stat[int(strain)] += 1
        elif len(strains) == 1:
            for strain in strains:
                symbol_strain_single_stat[int(strain)] += 1

    return symbol_strain_core_stat, symbol_strain_single_stat


def find_outlier_from_cloud(genome_attr):
    data = [v['single_cloud'] for k, v in genome_attr.items()]
    Q1 = np.percentile(data, 1)
    Q3 = np.percentile(data, 99)
    IQR = Q3 - Q1
    # not use lower bound because the lower bound is seems to be a good feature
    upper_bound = Q3 + 1.5 * IQR
    outlier = [k for k, v in genome_attr.items() if v['single_cloud']
               > upper_bound]
    return outlier


def main(indir, outdir, orth_id, para_id, dup_id, id_attr_key, type_filter, max_targets, evalue, aligner, clust_method, accurate, coverage, nodraw, single_file, LD, AS, AL, marker_file, ani_thre, annot, threads, disable, retrieve, falen, gcode, exclude_outlier=False):
    logger.debug(f'----------------')
    raw_file_dict = get_file_dict(indir=indir)
    file_dict = filter_file_dict(raw_file_dict, annot=annot, warn=False)
    decode_status = False
    if os.path.exists(f'{outdir}/preprocess.pkl'):
        logger.info(f'Found {outdir}/preprocess.pkl')
        logger.info(f'Loding...')
        with open(f'{outdir}/preprocess.pkl', 'rb') as fh:
            previous: PklCheck = pickle.load(fh)
            logger.info(f'Check the previous file parameters...')
            decode_status = previous.decode(
                orth_id=orth_id, para_id=para_id, dup_id=dup_id, id_attr_key=id_attr_key, type_filter=type_filter, accurate=accurate, coverage=coverage, falen=falen, annot=annot, retrieve=retrieve, evalue=evalue, aligner=aligner, clust_method=clust_method, LD=LD, AS=AS, AL=AL, gcode=gcode, max_targets=max_targets,)

            if decode_status:
                # success
                pg: Pangenome = previous.data_dump('pangenome')
                tree = previous.data_dump('tree')
                previous_file_dict = previous.data_dump('file_dict')

                # Consistency check: pg.strain_num must match file_dict
                if pg.strain_num != len(previous_file_dict):
                    logger.warning(
                        f'Inconsistent preprocess.pkl: pangenome has {pg.strain_num} strains but file_dict has {len(previous_file_dict)} strains.')
                    logger.warning(
                        f'This may be caused by a previous run that filtered strains. Will re-run from the beginning.')
                    decode_status = False

                if decode_status and normalize_file_dict(previous_file_dict) != normalize_file_dict(file_dict):
                    logger.warning(
                        f'File structure has changed relative to cached {outdir}/preprocess.pkl')
                    total_name = list(previous_file_dict.keys()) + [
                        k for k in file_dict.keys() if k not in previous_file_dict
                    ]
                    max_width = max(
                        [len(name) for name in total_name + ['previous', 'current']])+2
                    logger.warning(
                        f'{"previous":<{max_width}}\t{"current":<{max_width}}')
                    for strain in total_name:
                        cur_name = strain if strain in file_dict else ''
                        pre_name = strain if strain in previous_file_dict else ''
                        if cur_name != pre_name:  # added or removed strain
                            logger.warning(
                                f'{pre_name:<{max_width}}\t{cur_name:<{max_width}}')
                    logger.warning(
                        f'Cached preprocess.pkl does not match current input {indir}; rebuilding from scratch.')
                    decode_status = False
                elif (previous.main_data.get('input_fingerprints') != fingerprint_file_dict(file_dict)
                        or previous.main_data.get('output_fingerprints') != project_output_fingerprints(outdir)):
                    logger.warning(
                        f'Input file contents or paired summary files changed relative to cached {outdir}/preprocess.pkl; rebuilding from scratch.')
                    decode_status = False
                elif not rebind_cached_project(
                        pg, tree, outdir=outdir, aligner=aligner, threads=threads,
                        disable=disable, need_genome_index=True, need_mpi=retrieve):
                    decode_status = False
                elif decode_status:
                    logger.info(
                        f'Load previous file structure from {outdir}/preprocess.pkl')
                    total_bad_gene_num = 0
                    for strain in tqdm(pg.strain_dict, unit=' strain', disable=disable, desc=tqdm_.step(1)):
                        bad_num = pg.strain_dict[strain].bad_gene_num
                        if bad_num > 0:
                            total_bad_gene_num += bad_num
                            logger.warning(
                                f'{strain} invalid gene count: {bad_num}')
                    if total_bad_gene_num > 0:
                        logger.info(
                            f'Total invalid gene count: {total_bad_gene_num}. Check it in log file: {outdir}/preprocess.log')

                    for _ in tqdm([dup_id, orth_id], unit=f" clust iteration", disable=disable, desc=tqdm_.step(2)):
                        ...
            else:
                logger.warning(
                    f'Previous file parameters is not match, start partition from the begining')

    if decode_status is False:
        stale_pkl = f'{outdir}/preprocess.pkl'
        if os.path.exists(stale_pkl):
            os.remove(stale_pkl)
        logger.info(f'Load strain from {indir}')
        pg = file_parser(
            indir=indir, outdir=outdir, annot=annot, threads=threads, disable=disable, retrieve=retrieve, falen=falen, gcode=gcode, id_attr_key=id_attr_key, type_filter=type_filter, prefix='preprocess')
        if pg.strain_num == 0:
            logger.error(
                f'No valid strain could be loaded from {indir}. Aborting preprocess to avoid reusing stale files in {outdir}.')
            raise ValueError(
                f'No valid strain loaded from {indir}.')
        file_prot = f'{outdir}/total.involved_prot.fa'
        file_annot = f'{outdir}/total.involved_annot.tsv'
        pg.load_annot_file(file_annot)
        pg.load_prot_file(file_prot)
        tree = generate_tree(
            input_file=file_prot, orth_list=[dup_id, orth_id], outdir=pg.outdir, max_targets=max_targets, coverage=coverage, ID=para_id, LD=LD, AS=AS, AL=AL, falen=falen, disable=disable, threads=threads, evalue=evalue, aligner=aligner, clust_method=clust_method)

    sp = Species(marker_file=marker_file,
                 strain_dict=pg.strain_dict, ani=ani_thre, outdir=outdir)
    logger.info(f'Extract the feature of each strain ...')
    strain_core_stat, strain_single_stat = stat_core(tree, pg)
    genome_attr = {}
    logger.info(f'Extract the genome attributions of each strain ...')
    for strain_index in tqdm(pg.strain_dict, desc=tqdm_.step(4), unit=' strain', disable=disable):
        genome_record = pg.strain_dict[strain_index].genome
        chr_count, genome_len, atcg_dict = genome_feature_stat(
            genome_record)
        half_core = strain_core_stat[strain_index]
        single_cloud = strain_single_stat[strain_index]
        stat_dict = {'chr_count': chr_count, 'genome_len': genome_len,
                     'total_gene_num': sum(pg.strain_dict[strain_index].gene_num),
                     'value_incomplete': pg.strain_dict[strain_index].bad_gene_num,
                     'content': atcg_dict, 'half_core': half_core, 'single_cloud': single_cloud}
        genome_attr.update({strain_index: stat_dict})

    if sp.has_darb():
        darb_strain = sp.get_darb()
        logger.info(f'Representative strain {darb_strain} has been assigned')
    else:
        logger.info(f'Representative strain selecting ...')
        # darb is strain have the highest half core number
        darb = max(genome_attr, key=lambda x: genome_attr[x]['half_core'])
        sp.load_darb(darb)
        darb_strain_name = sp.strain_dict[darb].strain_name
        logger.info(f'Representative strain {darb_strain_name} selected')

    logger.info(f'Gene code and gene length statistics ...')
    sp.stat_gene_code(pg)

    if sp.has_outgroup():
        logger.info(
            f'Coreect the ani according to the outgroup strain: {sp.get_outgroup()}')
        outgroup = sp.get_outgroup()
        this_ani = float(ani_thre)
        this_outgroup = 'Default'
        for each_outgroup in outgroup:
            query = list(SeqIO.parse(each_outgroup, "fasta"))
            query = (bytes(record.seq) for record in query)
            hits = sp.mapper.query_draft(query)
            if hits:
                if hits[0].identity > this_ani:
                    this_ani = hits[0].identity
                    this_outgroup = each_outgroup
        if this_ani == ani_thre:
            logger.warning(
                f'Still use default ANI threshold: {ani_thre} because the outgroup strain have no effect on it')
        else:
            logger.info(
                f'ANI threshold is corrected to {this_ani} according to the outgroup strain {this_outgroup}')
            sp.expect_ani = this_ani

    logger.info(f'ANI calculating that will take some time...')
    sp.find_outlier(threads=threads)

    gene_outlier = find_outlier_from_cloud(genome_attr)
    sp.load_genmoe_attr(genome_attr)
    sp.load_gene_outlier(gene_outlier, 'single_gene')

    outlier_dict = sp.get_outlier()

    logger.info(f'preprocess results output...')
    preprocess_output(outlier_dict, outdir, sp, file_dict)

    new_file_dict = get_file_dict(indir=f'{outdir}/refined_input')
    # reload the input file, due to unconsist number of input
    if len(new_file_dict) != len(file_dict):
        discard_strains = list(set(list(file_dict.keys())).difference(
            set(list(new_file_dict.keys()))))
        logger.warning('Total {} strain were discarded due to low quality or dissimilirity with others.'.format(
            len(discard_strains)))
        for discard_strain in discard_strains:
            logger.warning(f'discarded strain: {discard_strain}')

        if exclude_outlier:
            logger.warning(
                f'--exclude_outlier is set, re-building pangenome data with filtered strains from {outdir}/refined_input')
            indir = f'{outdir}/refined_input'
            file_dict = new_file_dict
            # Remove old prot/annot files before re-building (file_parser opens with 'a')
            file_prot = f'{outdir}/total.involved_prot.fa'
            file_annot = f'{outdir}/total.involved_annot.tsv'
            if os.path.exists(file_prot):
                os.remove(file_prot)
            if os.path.exists(file_annot):
                os.remove(file_annot)
            # Re-run file_parser to rebuild pg and tree with consistent strain indices
            pg = file_parser(
                indir=indir, outdir=outdir, annot=annot, threads=threads, disable=disable, retrieve=retrieve, falen=falen, gcode=gcode, id_attr_key=id_attr_key, type_filter=type_filter, prefix='preprocess')
            if pg.strain_num == 0:
                logger.error(
                    f'No valid strain remained after outlier exclusion in {indir}. Aborting preprocess.')
                raise ValueError(
                    f'No valid strain remained after outlier exclusion in {indir}.')
            pg.load_annot_file(file_annot)
            pg.load_prot_file(file_prot)
            tree = generate_tree(
                input_file=file_prot, orth_list=[dup_id, orth_id], outdir=pg.outdir, max_targets=max_targets, coverage=coverage, ID=para_id, LD=LD, AS=AS, AL=AL, falen=falen, disable=disable, threads=threads, evalue=evalue, aligner=aligner, clust_method=clust_method)
        else:
            logger.info(
                f'Outlier strains are flagged but kept in the pangenome data (default behavior).')
            logger.info(
                f'To exclude outlier strains, re-run with --exclude_outlier flag.')
            logger.info(
                f'Filtered input files are available at: {outdir}/refined_input')
    else:  # If it is same number after preprocess, it will not rerun the file_parser
        file_dict = file_dict

    for _strain_obj in pg.strain_dict.values():
        _strain_obj.__dict__.pop('genome', None)

    loaded_file_dict = OrderedDict(
        (s.strain_name, file_dict[s.strain_name])
        for _, s in sorted(pg.strain_dict.items())
        if s.strain_name in file_dict
    )
    pickle_preprocess = PklCheck(outdir=outdir, name='preprocess')
    pickle_preprocess.load('file_dict', main_data=loaded_file_dict)
    pickle_preprocess.load('input_fingerprints', main_data=fingerprint_file_dict(loaded_file_dict))
    pickle_preprocess.load('output_fingerprints', main_data=project_output_fingerprints(outdir))
    pickle_preprocess.load('pangenome', main_data=pg, parameter={'orth_id': orth_id, 'para_id': para_id, 'dup_id': dup_id, 'accurate': accurate,
                                                                 'id_attr_key': id_attr_key, 'type_filter': type_filter,
                                                                 'coverage': coverage, 'AS': AS, 'AL': AL, 'LD': LD, 'retrieve': retrieve,
                                                                 'evalue': evalue, 'aligner': aligner, 'clust_method': clust_method,
                                                                 'annot': annot, 'falen': falen, 'gcode': gcode, 'max_targets': max_targets})
    pickle_preprocess.load('tree', main_data=tree)
    pickle_preprocess.pickle_()

    if nodraw:
        logger.info('Drawing is disabled')
    else:
        logger.info(f'preprocess results drawing...')
        html_report = preprocess_draw(outlier_dict, outdir,
                                      sp, genome_attr)

        logger.info(f'Report at {html_report}')
        preprocess_draw_vector(sfw=sfw.draw_prep,
                               outdir=outdir, single_file=single_file,
                               ani_threshold=sp.expect_ani
                               )
        logger.info(f'Vector report at {outdir}:')
        if single_file:
            logger.info(
                f'[1/5] preprocess.ANI.pdf')
            logger.info(
                f'[2/5] preprocess.gene_number.pdf')
            logger.info(
                f'[3/5] preprocess.half_core.pdf')
            logger.info(
                f'[4/5] preprocess.proportion.pdf')
            logger.info(
                f'[5/5] preprocess.gene_code.pdf')
        else:
            logger.info(
                f'[1/1] pgap2.preprocess.pdf')
        logger.info('Done')

    return 0
