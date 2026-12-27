import os
import re
import sys
import json
import shlex
import shutil
import hashlib
import subprocess

from ete3 import Tree
from Bio import SeqIO
from Bio import AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from tajimas_d import tajimas_d, watterson_estimator, pi_estimator

from tqdm import tqdm
from loguru import logger
from datetime import datetime
from multiprocessing import get_context

# deprecated by biopython
# from Bio.Align.Applications import MafftCommandline
# from Bio.Align.Applications import MuscleCommandline
# from Bio.Align.Applications import TCoffeeCommandline

from pgap2.lib.basic import Basic
from pgap2.utils.supply import sfw, tqdm_
from pgap2.utils.supply import set_golbal

"""
core class for phylogeny post-processing.
This class handles the entire workflow of phylogeny post-processing, including:
- Dumping sequences from the basic pangenome data.
- Performing multiple sequence alignment (MSA) using various methods, calling Mafft, Muscle, and TCoffee.
- Performing codon alignment.
- Trimming alignments, calling trimAl.
- Performing Tajima's D test.
- Concatenating alignments.
- Constructing phylogenetic trees using different methods, including FastTree and RAxML.
- Inferring recombination events using clonalFrameML.

"""


def set_logger(logger_):
    global logger
    logger = logger_


class Phylogeny():
    def __init__(self, basic, outdir, threads, disable, msa_method, tree_method, fastbaps_levels=None, fastbaps_prior=None, add_paras=[], no_partition=False) -> None:
        self.basic: Basic = basic
        self.outdir = outdir
        self.threads = threads
        self.disable = disable
        self.msa_method = msa_method
        self.tree_method = tree_method
        self.fastbaps_levels = fastbaps_levels
        self.fastbaps_prior = fastbaps_prior
        self.no_partition = no_partition
        self.add_paras_dict = {2: '', 4: '',
                               6: '', 7: '', 8: '', 9: '', 10: ''}
        self.load_additional_paras(add_paras)

    def load_additional_paras(self, add_paras):
        if not add_paras:
            return
        for this_str in add_paras:
            if ':' not in this_str:
                msg = f"Seprator should be ':', but got {this_str!r} when loading additional parameters"
                logger.error(msg)
                raise ValueError(msg)
            step_str, paras = this_str.split(':', 1)
            try:
                # step should be int
                step = int(step_str)
            except ValueError:
                msg = f"Step should be int, but got {step_str!r} in {this_str!r} when loading additional parameters"
                logger.error(msg)
                raise ValueError(msg)

            if step not in self.add_paras_dict:
                msg = f"Step should be in [2,4,6,7,8,9,10] because only extra software used in these steps, but got {step} in {this_str!r} when loading additional parameters"
                logger.error(msg)
                raise ValueError(msg)
            logger.info(
                f"Additional parameters loaded for step [{step}]: {paras}")
            self.add_paras_dict[step] = paras

    @staticmethod
    def _file_digest(path: str):
        if not path or not os.path.isfile(path):
            return None
        h = hashlib.sha256()
        size = 0
        with open(path, 'rb') as fh:
            while True:
                chunk = fh.read(1024 * 1024)
                if not chunk:
                    break
                size += len(chunk)
                h.update(chunk)
        return [size, h.hexdigest()]

    @staticmethod
    def _clear_fa_dirs(wd: str, subdirs):
        for sub in subdirs:
            d = os.path.join(wd, sub)
            if os.path.isdir(d):
                for fn in os.listdir(d):
                    if fn.endswith('.fa') or fn.startswith('.'):
                        fpath = os.path.join(d, fn)
                        if os.path.isfile(fpath):
                            os.remove(fpath)

    def check_before_run(self, cmd, outdir, input_files=()):
        meta_path = os.path.join(outdir, '.step_cache.json')
        if not os.path.isfile(meta_path):
            return False
        try:
            with open(meta_path, 'r', encoding='utf-8') as fh:
                meta = json.load(fh)
        except (OSError, ValueError):
            return False
        if meta.get('cmd') != cmd:
            return False
        expected_inputs = meta.get('inputs')
        if not isinstance(expected_inputs, dict):
            return False
        cur_inputs = {}
        for inp in input_files:
            if not inp:
                continue
            dig = self._file_digest(inp)
            if dig is None:
                return False
            cur_inputs[os.path.abspath(inp)] = dig
        if cur_inputs != expected_inputs:
            return False
        expected_outputs = meta.get('outputs')
        if not isinstance(expected_outputs, dict):
            return False
        for result in self.results_file:
            if not os.path.exists(result) or os.path.getsize(result) == 0:
                return False
            if os.path.isfile(result):
                if self._file_digest(result) != expected_outputs.get(os.path.abspath(result)):
                    return False
        return True

    def _record_step_done(self, cmd, outdir, input_files=()):
        inputs_map = {}
        for inp in input_files:
            if inp:
                dig = self._file_digest(inp)
                if dig is not None:
                    inputs_map[os.path.abspath(inp)] = dig
        outputs_map = {}
        for result in self.results_file:
            if os.path.isfile(result):
                dig = self._file_digest(result)
                if dig is not None:
                    outputs_map[os.path.abspath(result)] = dig
        meta_path = os.path.join(outdir, '.step_cache.json')
        with open(meta_path, 'w', encoding='utf-8') as fh:
            json.dump({'cmd': cmd, 'inputs': inputs_map, 'outputs': outputs_map}, fh)

    @staticmethod
    def _translate_cds_record(seq: SeqRecord, gcode: int) -> SeqRecord:
        try:
            protein_seq = seq.translate(table=gcode, to_stop=True)
            prot_str = str(protein_seq.seq)
        except ValueError:
            # Dual-meaning stop/sense tables (e.g. 27, 28, 31) forbid to_stop=True in Biopython
            complete_len = len(seq.seq) - (len(seq.seq) % 3)
            raw_prot = str(seq.seq[:complete_len].translate(table=gcode))
            prot_str = raw_prot[:-1] if raw_prot.endswith('*') else raw_prot
        return SeqRecord(Seq(prot_str), id=seq.id, description=seq.description)

    def dump_sequences(self, wd):
        self.results_file = []
        outdir_cds = os.path.join(wd, '01.gene_cds')
        os.makedirs(outdir_cds, exist_ok=True)
        outdir_prot = os.path.join(wd, '01.gene_prot')
        os.makedirs(outdir_prot, exist_ok=True)
        gcode_marker = os.path.join(outdir_prot, '.gcode')
        has_existing_files = (
            any(fn.endswith('.fa') for fn in os.listdir(outdir_prot))
            or any(fn.endswith('.fa') for fn in os.listdir(outdir_cds))
        )
        prev_gcode = None
        if os.path.exists(gcode_marker):
            try:
                with open(gcode_marker, 'r') as fh:
                    prev_gcode = fh.read().strip()
            except OSError:
                prev_gcode = None
        gcode_changed = (
            (prev_gcode is not None and prev_gcode != str(self.basic.gcode))
            or (prev_gcode is None and has_existing_files)
        )
        if gcode_changed:
            logger.warning(
                f"Genetic code marker missing or changed ({prev_gcode} -> {self.basic.gcode}); regenerating FASTAs and clearing downstream alignments.")
            self._clear_fa_dirs(
                wd, ('01.gene_cds', '01.gene_prot', '02.msa_prot', '03.codon_alignment', '04.trim_alignment'))

        dumped_any = False
        for cluster, seqs in tqdm(self.basic.used_cluster.items(), desc=tqdm_.step(1)):
            path_cds = os.path.join(outdir_cds, f'{cluster}.fa')
            path_prot = os.path.join(outdir_prot, f'{cluster}.fa')
            expected_cds = "".join(f">{s.description or s.id}\n{s.seq}\n" for s in seqs)
            cds_sig_file = os.path.join(outdir_cds, f'.{cluster}.sha256')
            cur_cds_sha = hashlib.sha256(expected_cds.encode('utf-8')).hexdigest()
            prev_cds_sha = None
            if os.path.isfile(cds_sig_file):
                try:
                    prev_cds_sha = open(cds_sig_file, 'r').read().strip()
                except OSError:
                    prev_cds_sha = None
            if (not gcode_changed
                    and prev_cds_sha == cur_cds_sha
                    and os.path.exists(path_cds) and os.path.exists(path_prot)
                    and os.path.getsize(path_cds) > 0 and os.path.getsize(path_prot) > 0):
                logger.debug(
                    f"File already exists {path_cds} and {path_prot}. Skip.")
            else:
                dumped_any = True
                with open(path_cds, 'w') as fh_cds, open(path_prot, 'w') as fh_prot:
                    for seq in seqs:
                        SeqIO.write(seq, fh_cds, 'fasta')
                        protein_record = self._translate_cds_record(seq, self.basic.gcode)
                        SeqIO.write(protein_record, fh_prot, 'fasta')
                with open(cds_sig_file, 'w') as sig_fh:
                    sig_fh.write(cur_cds_sha + '\n')
        if not dumped_any:
            logger.warning("Step 1 already finished for all requested clusters. Skip.")
        with open(gcode_marker, 'w') as fh:
            fh.write(f'{self.basic.gcode}\n')
        with open(f'{outdir_cds}_DONE', 'w') as fh:
            fh.write('DONE\n')
        with open(f'{outdir_prot}_DONE', 'w') as fh:
            fh.write('DONE\n')
        self.sequence_cds_path = outdir_cds
        self.sequence_prot_path = outdir_prot
        self.results_file.append(outdir_cds)
        self.results_file.append(outdir_prot)
        logger.info(f'cds: {outdir_cds}')
        logger.info(f'prot: {outdir_prot}')

    @staticmethod
    def _msa(params):
        if len(params) == 5:
            msa_method, cluster, output, cmd, input_prot = params
        else:
            msa_method, cluster, output, cmd = params
            input_prot = None
        up_to_date = (
            os.path.exists(output) and os.path.getsize(output) > 0
            and (not input_prot or not os.path.exists(input_prot)
                 or os.path.getmtime_ns(output) >= os.path.getmtime_ns(input_prot))
        )
        if up_to_date:
            logger.debug(f"File already exists {output}. Skip.")
        else:
            process = subprocess.run(
                cmd, shell=True, capture_output=True, text=True)
            if process.returncode != 0:
                logger.error(
                    f"Error occurred while running MSA: {process.stderr}")
                raise Exception(
                    f"Error occurred while running MSA: {process.stderr}")
            if msa_method == 'mafft' and process.returncode == 0:
                with open(output, "w") as handle:
                    handle.write(process.stdout)
        return ((cluster, output))

    @staticmethod
    def _is_muscle_v5(muscle_bin: str) -> bool:
        for flag in ('-version', '--version'):
            try:
                proc = subprocess.run(
                    [muscle_bin, flag], capture_output=True, text=True, timeout=5)
                out = f"{proc.stdout}\n{proc.stderr}".lower()
                if 'muscle 5' in out or 'muscle v5' in out:
                    return True
                if 'muscle v3' in out or 'muscle 3' in out:
                    return False
            except Exception:
                continue
        return False

    def _generate_msa_commands(self, prot_align_outdir):
        add_paras = self.add_paras_dict[2]
        commands = []
        muscle_v5 = self._is_muscle_v5(sfw.muscle) if self.msa_method == 'muscle' else False
        with open(f'{prot_align_outdir}.work.sh', 'w') as fh:
            for cluster in self.basic.used_cluster:
                expected_output = os.path.join(
                    prot_align_outdir, cluster + '.aln.fa')
                input_prot = os.path.join(
                    self.sequence_prot_path, cluster + '.fa')
                q_in = shlex.quote(input_prot)
                q_out = shlex.quote(expected_output)
                if self.msa_method == 'mafft':
                    cline = f'{shlex.quote(sfw.mafft)} --auto --thread 1 {add_paras} {q_in}'.strip()
                elif self.msa_method == 'muscle':
                    if muscle_v5:
                        cline = f'{shlex.quote(sfw.muscle)} -align {q_in} -output {q_out} {add_paras}'.strip()
                    else:
                        cline = f'{shlex.quote(sfw.muscle)} -in {q_in} -out {q_out} -quiet {add_paras}'.strip()
                elif self.msa_method == 'tcoffee':
                    cline = f'{shlex.quote(sfw.tcoffee)} {q_in} -output fasta -outfile {q_out} -quiet {add_paras}'.strip()
                commands.append((self.msa_method, cluster,
                                expected_output, str(cline), input_prot))
                fh.write(f'{str(cline)}\n')
        return commands

    def msa(self, wd):
        prot_align_outdir = os.path.join(wd, '02.msa_prot')
        os.makedirs(prot_align_outdir, exist_ok=True)
        meta_file = os.path.join(prot_align_outdir, '.msa_meta')
        cur_meta = f"{self.msa_method}\t{self.add_paras_dict[2]}\t{self.basic.gcode}"
        has_existing = any(fn.endswith('.fa') for fn in os.listdir(prot_align_outdir))
        prev_meta = None
        if os.path.exists(meta_file):
            try:
                prev_meta = open(meta_file, 'r').read().strip()
            except OSError:
                prev_meta = None
        if (prev_meta is None and has_existing) or (prev_meta is not None and prev_meta != cur_meta):
            logger.warning(
                f"MSA settings marker missing or changed ({prev_meta!r} -> {cur_meta!r}); clearing cached alignments.")
            self._clear_fa_dirs(wd, ('02.msa_prot', '03.codon_alignment', '04.trim_alignment'))
        commands = self._generate_msa_commands(prot_align_outdir)
        results = {}
        self.results_file = []
        with get_context('fork').Pool(self.threads, initializer=set_golbal, initargs=(logger,)) as p:
            for cluster, output in p.imap_unordered(self._msa, tqdm(commands, desc=tqdm_.step(2))):
                results[cluster] = output
        with open(meta_file, 'w') as fh:
            fh.write(cur_meta + '\n')
        self.results_file.append(prot_align_outdir)
        return results

    @staticmethod
    def _codon_alignment(params):
        cluster, protein_alignment_file, original_dna_file, expected_output = params
        up_to_date = (
            os.path.exists(expected_output) and os.path.getsize(expected_output) > 0
            and os.path.getmtime_ns(expected_output) >= max(
                os.path.getmtime_ns(protein_alignment_file) if os.path.exists(protein_alignment_file) else 0,
                os.path.getmtime_ns(original_dna_file) if os.path.exists(original_dna_file) else 0,
            )
        )
        if up_to_date:
            logger.debug(f"File already exists {expected_output}. Skip.")
        else:
            original_dna = list(SeqIO.parse(original_dna_file, "fasta"))
            protein_alignment = list(SeqIO.parse(
                protein_alignment_file, "fasta"))
            dna_dict = {record.id: record.seq for record in original_dna}
            aligned_dna = []
            for prot_record in protein_alignment:
                dna_seq = dna_dict[prot_record.id]
                codon_aligned_seq = []
                codon_index = 0
                for aa in prot_record.seq:
                    if aa != "-":
                        codon = dna_seq[codon_index:codon_index+3]
                        codon_index += 3
                    else:
                        codon = "---"
                    codon_aligned_seq.append(str(codon))
                aligned_dna_seq = Seq("".join(codon_aligned_seq))
                aligned_dna.append(SeqRecord(
                    aligned_dna_seq, id=prot_record.id, description=prot_record.description))
            with open(expected_output, "w") as handle:
                for record in aligned_dna:
                    SeqIO.write(record, handle, "fasta")
        return ((cluster, expected_output))

    def _generate_codon_alignment_commands(self, codon_align_outdir):
        commands = []
        for cluster in self.msa_results:
            expected_output = os.path.join(
                codon_align_outdir, cluster + '.aln.codon.fa')
            original_dna_file = os.path.join(
                self.sequence_cds_path, cluster + '.fa')
            protein_alignment_file = self.msa_results[cluster]
            commands.append((cluster, protein_alignment_file,
                            original_dna_file, expected_output))
        return commands

    def codon_alignment(self, wd):
        self.results_file = []
        results = {}
        codon_align_outdir = os.path.join(wd, '03.codon_alignment')
        os.makedirs(codon_align_outdir, exist_ok=True)
        cmds = list(self._generate_codon_alignment_commands(
            codon_align_outdir))
        with get_context('fork').Pool(self.threads, initializer=set_golbal, initargs=(logger,)) as p:
            for cluster, exp_output in p.imap_unordered(self._codon_alignment, tqdm(cmds, desc=tqdm_.step(3))):
                results[cluster] = exp_output

        self.results_file.append(codon_align_outdir)
        return results

    @staticmethod
    def _trim_alignment(params):
        cluster, codon_aln, trim_align_outdir, trimmer, add_paras = params
        output = os.path.join(
            trim_align_outdir, cluster + '.aln.codon.trimmed.fa')
        up_to_date = (
            os.path.exists(output) and os.path.getsize(output) > 0
            and (not os.path.exists(codon_aln)
                 or os.path.getmtime_ns(output) >= os.path.getmtime_ns(codon_aln))
        )
        if up_to_date:
            logger.debug(f"File already exists {output}. Skip.")
        else:
            cline = '{} {} --output {} --codon {}'.format(
                shlex.quote(trimmer), shlex.quote(codon_aln), shlex.quote(output), add_paras).strip()
            process = subprocess.run(
                cline, shell=True, capture_output=True, text=True)
            if process.returncode != 0:
                logger.error(
                    f"Error occurred while trimming alignment: {process.stderr}")
                raise Exception(
                    f"Error occurred while trimming alignment: {process.stderr}")
        return ((cluster, output))

    def _generate_trim_alignment_commands(self, trim_align_outdir):
        commands = []
        add_paras = self.add_paras_dict[4]
        for cluster, codon_aln in self.codon_results.items():
            commands.append(
                (cluster, codon_aln, trim_align_outdir, sfw.clipkit, add_paras))
        return commands

    def trim_alignment(self, wd):
        self.results_file = []
        results = {}
        trim_align_outdir = os.path.join(wd, '04.trim_alignment')
        os.makedirs(trim_align_outdir, exist_ok=True)
        trim_meta = os.path.join(trim_align_outdir, '.trim_meta')
        cur_trim_meta = f"{self.add_paras_dict[4]}\t{self.basic.gcode}"
        has_existing = any(fn.endswith('.fa') for fn in os.listdir(trim_align_outdir))
        prev_trim_meta = None
        if os.path.exists(trim_meta):
            try:
                prev_trim_meta = open(trim_meta, 'r').read().strip()
            except OSError:
                prev_trim_meta = None
        if (prev_trim_meta is None and has_existing) or (prev_trim_meta is not None and prev_trim_meta != cur_trim_meta):
            logger.warning(
                f"Trim settings marker missing or changed ({prev_trim_meta!r} -> {cur_trim_meta!r}); clearing cached trimmed alignments.")
            self._clear_fa_dirs(wd, ('04.trim_alignment',))
        cmds = list(self._generate_trim_alignment_commands(trim_align_outdir))
        with get_context('fork').Pool(self.threads, initializer=set_golbal, initargs=(logger,)) as p:
            for cluster, output in p.imap_unordered(self._trim_alignment, tqdm(cmds, desc=tqdm_.step(4))):
                results[cluster] = output
        with open(trim_meta, 'w') as fh:
            fh.write(cur_trim_meta + '\n')
        self.results_file.append(trim_align_outdir)
        return results

    @staticmethod
    def _tajimas_d_test(aln_file):
        # load alignment file with fasta format using biopython
        alignment = AlignIO.read(aln_file, "fasta")
        raw_sequences = [str(rec.seq).upper() for rec in alignment]
        cluster_name = os.path.basename(aln_file).split('.')[0]
        if len(raw_sequences) < 2:
            return (cluster_name, ('NA', 0.0, 0.0), False)

        # Drop columns containing gaps ('-') or ambiguous bases so indels do not
        # inflate segregating sites S, Watterson's theta, or nucleotide diversity pi.
        valid_bases = {'A', 'T', 'C', 'G'}
        ungapped_cols = [
            col for col in zip(*raw_sequences)
            if all(ch in valid_bases for ch in col)
        ]
        if not ungapped_cols:
            return (cluster_name, ('NA', 0.0, 0.0), False)

        sequences = [''.join(chars) for chars in zip(*ungapped_cols)]
        err = False
        try:
            watterson_estimator_value = watterson_estimator(sequences)
            pi_estimator_value = pi_estimator(sequences)
        except Exception:
            watterson_estimator_value = 0.0
            pi_estimator_value = 0.0
            err = True

        if len(sequences) < 4:
            # Tajima's D variance denominator requires n >= 4 sequences.
            tajimas_d_value = 'NA'
        else:
            try:
                tajimas_d_value = tajimas_d(sequences)
            except ZeroDivisionError:
                # Zero segregating sites (invariant alignment) -> undefined D
                tajimas_d_value = 'NA'
            except Exception:
                tajimas_d_value = 'NA'
                err = True

        return (cluster_name, (tajimas_d_value, watterson_estimator_value, pi_estimator_value), err)

    def tajimas_d_test(self, wd):
        # This is the last step of the pipeline, so we don't need to return the results and check before run
        self.results_file = []
        results = {}
        tajimas_d_outdir = os.path.join(wd, '05.tajimas_d')
        os.makedirs(tajimas_d_outdir, exist_ok=True)
        all_files = []
        logger.info('Reading all alignment files...')
        if hasattr(self, 'trim_results') and self.trim_results:
            for each_file in self.trim_results.values():
                if os.path.isfile(each_file) and each_file.endswith('.fa'):
                    all_files.append(each_file)
        else:
            for each_file in os.listdir(os.path.join(wd, '04.trim_alignment')):
                each_file = os.path.join(wd, '04.trim_alignment', each_file)
                if os.path.isfile(each_file) and each_file.endswith('.fa'):
                    all_files.append(each_file)
        logger.info('Calculating Tajima\'s D...')
        with get_context('fork').Pool(self.threads, initializer=set_golbal, initargs=(logger,)) as p:
            for cluster, exp_output, err in p.imap_unordered(self._tajimas_d_test, tqdm(all_files, desc=tqdm_.step(5), disable=self.disable)):
                if err:
                    logger.error(
                        f"Error occurred while calculating Tajima's D for {cluster}. Use 0 instead.")
                results[cluster] = exp_output
        logger.info('Writing results...')
        with open(os.path.join(tajimas_d_outdir, 'tajimas_d.txt'), 'w') as fh:
            fh.write('Cluster\tTajimas_D\tWatterson_estimator\tPi_estimator\n')
            for cluster, values in results.items():
                fh.write(f'{cluster}\t{values[0]}\t{values[1]}\t{values[2]}\n')

        self.results_file.append(os.path.join(
            tajimas_d_outdir, 'tajimas_d.txt'))

    def concatenate_alignment(self, wd):
        self.results_file = []
        concatenated_sequences = {}
        cat_align_outdir = os.path.join(wd, '05.concatenate_alignment')
        os.makedirs(cat_align_outdir, exist_ok=True)
        concatenated_gb = SeqRecord(Seq(''),
                                    id='concatenated', description='postprocess phylogeny concatenated alignment')
        concatenated_gb.annotations['division'] = 'BAC'
        concatenated_gb.annotations['source'] = 'pgap2'
        concatenated_gb.annotations['organism'] = 'Bacteria'
        concatenated_gb.annotations['taxonomy'] = ['Bacteria']
        concatenated_gb.annotations['date'] = datetime.now().strftime(
            "%d-%b-%Y").upper()
        concatenated_gb.annotations['comment'] = 'Concatenated alignment of core genes'
        concatenated_gb.annotations['molecule_type'] = 'DNA'

        position_offset = 0  # Track the concatenated sequence length
        partition_entries = []  # RAxML-style partition definitions

        real_involved_clusters = {
            strain: 0 for strain in self.basic.strain_dict}
        for core_cluster in tqdm(self.basic.phylogeny_dict, desc=tqdm_.step(5)):
            if self.basic.phylogeny_dict[core_cluster]['Type'] != 'Core':
                continue
            core_cluster_path = self.trim_results[core_cluster]
            core_records = list(AlignIO.read(core_cluster_path, "fasta"))
            example_length = len(core_records[0].seq)

            tmp_dict = {}  # Temporary dictionary to hold sequences for this cluster
            for record in core_records:
                sequence = record.seq
                strain = int(record.id.split(':')[0])

                if strain in tmp_dict:
                    # That would happen if the para_strategy is best and the cluster has paralogs
                    if tmp_dict[strain].count('-') > sequence.count('-'):
                        tmp_dict[strain] = sequence
                else:
                    tmp_dict[strain] = sequence

            # Add sequences or gaps to concatenated_sequences
            for strain in self.basic.strain_dict:
                if strain not in tmp_dict:
                    seq = '-' * example_length
                else:
                    seq = str(tmp_dict[strain])
                    real_involved_clusters[strain] += 1

                if strain not in concatenated_sequences:
                    concatenated_sequences[strain] = seq
                else:
                    concatenated_sequences[strain] += seq

            # Add feature for this cluster
            feature = SeqFeature(FeatureLocation(start=position_offset,
                                                 end=position_offset + example_length),
                                 type="region",
                                 qualifiers={"note": core_cluster_path, "locus_tag": core_cluster})
            concatenated_gb.features.append(feature)
            # Record partition range (1-based) for RAxML/IQ-TREE partition model
            partition_entries.append(
                f'GTR+G, {core_cluster} = {position_offset + 1}-{position_offset + example_length}')
            position_offset += example_length  # Update position for the next cluster

        # Save partition file (RAxML-style, also accepted by IQ-TREE with -p)
        if not self.no_partition:
            partition_path = os.path.join(
                cat_align_outdir, 'core_gene_alignment.partitions')
            with open(partition_path, 'w') as fh:
                fh.write('\n'.join(partition_entries) + '\n')
            logger.info(
                f'Partition file: {partition_path} ({len(partition_entries)} partitions)')
        else:
            partition_path = None
            logger.info('Partition file generation skipped (--no-partition)')

        # Populate a valid sequence length so feature coordinates are never out-of-bounds
        if concatenated_sequences:
            first_seq = next(iter(concatenated_sequences.values()))
            concatenated_gb.seq = Seq(re.sub(r'[^ATCG]', 'N', first_seq.upper()))
        else:
            concatenated_gb.seq = Seq('N' * position_offset)
        # Save the concatenated record to a GenBank file
        SeqIO.write(concatenated_gb, os.path.join(
            cat_align_outdir, 'core_gene_alignment.gb'), 'genbank')

        seen_clean_names = {}
        with open(os.path.join(cat_align_outdir, 'core_gene_alignment.aln'), 'w') as fh, open(os.path.join(cat_align_outdir, 'core_gene_alignment.txt'), 'w') as fh2:
            fh2.write('#Clean_strain\tStrain\tSymbol\tInvolved_genes\n')
            for strain, seq in concatenated_sequences.items():
                real_strain, original_strain_name = self.basic.get_real_strain_name(
                    strain)
                if real_strain in seen_clean_names and seen_clean_names[real_strain] != original_strain_name:
                    msg = (
                        f"Strain name collision after sanitizing Newick characters: "
                        f"{seen_clean_names[real_strain]!r} and {original_strain_name!r} both map to {real_strain!r}."
                    )
                    logger.error(msg)
                    raise ValueError(msg)
                seen_clean_names[real_strain] = original_strain_name
                fh2.write(
                    f'{real_strain}\t{original_strain_name}\t{strain}\t{real_involved_clusters[strain]}\n')
                involved = real_involved_clusters[strain]
                if involved == 0:
                    msg = f'BUG: No sequences for strain {real_strain} in core genes. Tell me in github'
                    logger.error(msg)
                    raise ValueError(msg)
                seq = re.sub(r'[^ATCG-]', 'N', seq.upper())
                record = SeqRecord(Seq(
                    seq), id=real_strain, description='')
                SeqIO.write(record, fh, 'fasta')
        self.results_file.append(f'{cat_align_outdir}/core_gene_alignment.aln')
        self.results_file.append(f'{cat_align_outdir}/core_gene_alignment.gb')
        self.results_file.append(f'{cat_align_outdir}/core_gene_alignment.txt')
        if partition_path is not None:
            self.results_file.append(partition_path)
            self.partition_file = partition_path
        return f'{cat_align_outdir}/core_gene_alignment.aln'

    def construct_tree(self, wd):
        _tqdm = tqdm(total=1, desc=tqdm_.step(6))
        self.results_file = []
        tree_outdir = os.path.join(wd, '06.core_alignment_tree')
        os.makedirs(tree_outdir, exist_ok=True)
        tree_path = os.path.join(tree_outdir, 'core_gene_alignment')
        add_paras = self.add_paras_dict[6]
        extra = (add_paras or "").strip()
        model_arg = 'GTR+G'

        n_strains = len(self.basic.strain_dict) if getattr(self.basic, 'strain_dict', None) else 0
        q_aln = shlex.quote(self.first_aln)
        q_tree = shlex.quote(tree_path)

        if self.tree_method == 'raxml':
            cmd = (
                f'{shlex.quote(sfw.raxml)} --msa {q_aln} --model {model_arg} '
                f'--prefix {q_tree} --all --bs-trees 100 --redo {extra}'
            ).strip()
            best_tree = f'{tree_path}.raxml.support'

        elif self.tree_method == 'fasttree':
            cmd = (
                f'{shlex.quote(sfw.fasttree)} -nt -gtr -gamma {extra} '
                f'-log {shlex.quote(f"{tree_path}.log")} {q_aln} > {shlex.quote(f"{tree_path}.treefile")}'
            ).strip()
            best_tree = f'{tree_path}.treefile'

        elif self.tree_method == 'iqtree':
            bb_flags = '-bb 1000 -bnni' if n_strains >= 4 else ''
            if 0 < n_strains < 4:
                logger.warning(
                    f"IQ-TREE ultrafast bootstrap requires >= 4 strains (got {n_strains}); omitting -bb 1000.")
            cmd = (
                f'{shlex.quote(sfw.iqtree)} -s {q_aln} -m {model_arg} '
                f'-pre {q_tree} {bb_flags} -redo -nt AUTO {extra}'
            ).strip()
            best_tree = f'{tree_path}.treefile'

        self.results_file.append(best_tree)
        step6_inputs = [self.first_aln]

        finished_status = self.check_before_run(cmd, tree_outdir, input_files=step6_inputs)
        if finished_status:
            logger.warning(f"Step 6 already finished. Skip.")
        else:
            logger.info(f'Run [{cmd}]')
            with open(os.path.join(tree_outdir, 'work.sh'), 'w') as f:
                f.write(cmd)
            subprocess.run(cmd, shell=True, check=True)
            self._record_step_done(cmd, tree_outdir, input_files=step6_inputs)

        _tqdm.update(1)
        _tqdm.close()
        return best_tree

    def recombination_inference(self, wd):
        _tqdm = tqdm(total=1, desc=tqdm_.step(7))
        self.results_file = []
        recombination_outdir = os.path.join(wd, '07.recombination')
        tree_path = self.first_tree
        aln_path = self.first_aln
        os.makedirs(recombination_outdir, exist_ok=True)
        add_paras = self.add_paras_dict[7]
        prefix_out = f'{recombination_outdir}/recombination'
        cmd = (
            f'{shlex.quote(sfw.cfml)} {shlex.quote(tree_path)} '
            f'{shlex.quote(aln_path)} {shlex.quote(prefix_out)} {add_paras}'
        ).strip()

        self.results_file.append(
            f'{recombination_outdir}/recombination.ML_sequence.fasta')
        self.results_file.append(
            f'{recombination_outdir}/recombination.position_cross_reference.txt')
        self.results_file.append(
            f'{recombination_outdir}/recombination.em.txt')
        self.results_file.append(
            f'{recombination_outdir}/recombination.importation_status.txt')
        self.results_file.append(
            f'{recombination_outdir}/recombination.labelled_tree.newick')

        step7_inputs = [tree_path, aln_path]
        finished_status = self.check_before_run(cmd, recombination_outdir, input_files=step7_inputs)
        if finished_status:
            logger.warning(f"Step 7 already finished. Skip.")
        else:
            logger.info(f'Run [{cmd}]')
            with open(os.path.join(recombination_outdir, 'work.sh'), 'w') as f:
                f.write(cmd)
            subprocess.run(cmd, shell=True, check=True)
            self._record_step_done(cmd, recombination_outdir, input_files=step7_inputs)

        _tqdm.update(1)
        _tqdm.close()
        return f'{recombination_outdir}/recombination'

    def mask_recombination(self, wd):
        _tqdm = tqdm(total=1, desc=tqdm_.step(8))
        self.results_file = []
        recombination_outdir = os.path.join(wd, '08.mask_recombination')
        os.makedirs(recombination_outdir, exist_ok=True)
        add_paras = self.add_paras_dict[8]
        cmd = (
            f'{shlex.quote(sys.executable)} {shlex.quote(sfw.maskrc)} {add_paras} '
            f'--aln {shlex.quote(self.first_aln)} '
            f'--out {shlex.quote(f"{recombination_outdir}/maskrc.aln")} '
            f'--regions {shlex.quote(f"{recombination_outdir}/recombinant_regions.txt")} '
            f'--svg {shlex.quote(f"{recombination_outdir}/recombinant_regions.svg")} '
            f'{shlex.quote(self.recombination_prefix)}'
        ).strip()

        self.results_file.append(f'{recombination_outdir}/maskrc.aln')
        self.results_file.append(
            f'{recombination_outdir}/recombinant_regions.txt')
        self.results_file.append(
            f'{recombination_outdir}/recombinant_regions.svg')

        step8_inputs = [
            self.first_aln,
            f'{self.recombination_prefix}.importation_status.txt',
            f'{self.recombination_prefix}.labelled_tree.newick',
        ]
        finished_status = self.check_before_run(cmd, recombination_outdir, input_files=step8_inputs)
        if finished_status:
            logger.warning(f"Step 8 already finished. Skip.")
        else:
            logger.info(f'Run [{cmd}]')
            with open(os.path.join(recombination_outdir, 'work.sh'), 'w') as f:
                f.write(cmd)
            subprocess.run(cmd, shell=True, check=True)
            self._record_step_done(cmd, recombination_outdir, input_files=step8_inputs)

        _tqdm.update(1)
        _tqdm.close()
        return f'{recombination_outdir}/maskrc.aln'

    def reconstruct_tree(self, wd):
        _tqdm = tqdm(total=1, desc=tqdm_.step(9))
        self.results_file = []
        tree_outdir = os.path.join(wd, '09.reconstructed_tree')
        os.makedirs(tree_outdir, exist_ok=True)
        tree_path = os.path.join(tree_outdir, 'reconstructed_tree')
        add_paras = self.add_paras_dict[9]
        extra = (add_paras or "").strip()

        # Use partition model when partition file is available
        has_partition = hasattr(
            self, 'partition_file') and os.path.exists(self.partition_file)
        n_strains = len(self.basic.strain_dict) if getattr(self.basic, 'strain_dict', None) else 0
        q_mask_aln = shlex.quote(self.maskrc_aln)
        q_tree = shlex.quote(tree_path)

        if self.tree_method == 'raxml':
            model_arg = shlex.quote(self.partition_file) if has_partition else 'GTR+G'
            cmd = (
                f'{shlex.quote(sfw.raxml)} --msa {q_mask_aln} --model {model_arg} '
                f'--prefix {q_tree} --all --bs-trees 100 --redo {extra}'
            ).strip()
            best_tree = f'{tree_path}.raxml.support'   # 带 bootstrap 支持值的最终树

        elif self.tree_method == 'fasttree':
            # FastTree does not support partition models
            cmd = (
                f'{shlex.quote(sfw.fasttree)} -nt -gtr -gamma {extra} '
                f'-log {shlex.quote(f"{tree_path}.log")} {q_mask_aln} > {shlex.quote(f"{tree_path}.treefile")}'
            ).strip()
            best_tree = f'{tree_path}.treefile'

        elif self.tree_method == 'iqtree':
            bb_flags = '-bb 1000 -bnni' if n_strains >= 4 else ''
            if 0 < n_strains < 4:
                logger.warning(
                    f"IQ-TREE ultrafast bootstrap requires >= 4 strains (got {n_strains}); omitting -bb 1000.")
            if has_partition:
                cmd = (
                    f'{shlex.quote(sfw.iqtree)} -s {q_mask_aln} -p {shlex.quote(self.partition_file)} '
                    f'-pre {q_tree} -m MFP+MERGE {bb_flags} -redo -nt AUTO {extra}'
                ).strip()
            else:
                cmd = (
                    f'{shlex.quote(sfw.iqtree)} -s {q_mask_aln} -m GTR+G '
                    f'-pre {q_tree} {bb_flags} -redo -nt AUTO {extra}'
                ).strip()
            best_tree = f'{tree_path}.treefile'

        self.results_file.append(best_tree)
        step9_inputs = [self.maskrc_aln] + ([self.partition_file] if has_partition else [])
        finished_status = self.check_before_run(cmd, tree_outdir, input_files=step9_inputs)
        if finished_status:
            logger.warning(f"File already exists {best_tree}. Skip.")
        else:
            logger.info(f'Run [{cmd}]')
            with open(os.path.join(tree_outdir, 'work.sh'), 'w') as f:
                f.write(cmd)
            subprocess.run(cmd, shell=True, check=True)
            self._record_step_done(cmd, tree_outdir, input_files=step9_inputs)
        # build root use midpoint
        tree = Tree(best_tree)
        mid = tree.get_midpoint_outgroup()
        tree.set_outgroup(mid)

        root_tree_path = os.path.join(
            tree_outdir, 'reconstructed_tree.rooted.treefile')
        # format=0 preserves branch lengths AND internal node support values (bootstraps / SH-aLRT)
        tree.write(format=0, outfile=root_tree_path)
        logger.info(
            f'The tree was rooted using midpoint rooting and saved to {root_tree_path}.')
        self.results_file.append(root_tree_path)
        _tqdm.update(1)
        _tqdm.close()
        return root_tree_path

    def genetic_clustering(self, wd):
        # This is the last step of baps, so we don't need to check before run
        self.results_file = []
        clustering_outdir = os.path.join(wd, '10.genetic_clustering')
        os.makedirs(clustering_outdir, exist_ok=True)
        add_paras = self.add_paras_dict[10]
        cmd = (
            f'Rscript {shlex.quote(sfw.fastbaps)} {add_paras} '
            f'--input {shlex.quote(self.maskrc_aln)} '
            f'--phylogeny {shlex.quote(self.masked_tree)} '
            f'--out {shlex.quote(f"{clustering_outdir}/fastbaps_clusters.csv")} '
            f'--threads {self.threads} --levels {self.fastbaps_levels} --prior {self.fastbaps_prior}'
        ).strip()
        subprocess.run(cmd, shell=True, check=True)
        logger.info(f'Run [{cmd}]')

        self.results_file.append(f'{clustering_outdir}/fastbaps_clusters.csv')
        return f'{clustering_outdir}/fastbaps_clusters.csv'

    def start_at(self, step: int):
        wd = f'{self.outdir}/postprocess_phylogeny'
        if step == 1:
            logger.info(f'01.Extract core cds and proteins')
            self.dump_sequences(wd)
        elif step == 2:
            logger.info(
                f'02.Multiple sequence alignment using {self.msa_method}')
            self.msa_results = self.msa(wd)
        elif step == 3:
            logger.info(f'03.codon alignment')
            self.codon_results = self.codon_alignment(wd)
        elif step == 4:
            logger.info(f'04.Trim alignment')
            self.trim_results = self.trim_alignment(wd)
        elif step == 5:
            logger.info(f'05.Core alignment concatenation')
            self.first_aln = self.concatenate_alignment(wd)
        elif step == 6:
            logger.info(
                f'06.Phylogenetic tree construction using {self.tree_method}')
            self.first_tree = self.construct_tree(wd)
        elif step == 7:
            logger.info(f'07.Recombination inference')
            self.recombination_prefix = self.recombination_inference(wd)
        elif step == 8:
            logger.info(f'08.Musk the recombination region')
            self.maskrc_aln = self.mask_recombination(wd)
        elif step == 9:
            logger.info(f'09.Reconstruct the phylogeny tree')
            self.masked_tree = self.reconstruct_tree(wd)
        elif step == 10:
            logger.info(f'10.Genetic clustering')
            self.genetic_clustering(wd)
            pass
        elif step == 11:
            logger.info(f"5.Apply Tajima's D Test")
            self.tajimas_d_test(wd)
            pass

    def dump_results(self):
        for i, source_path in enumerate(self.results_file):
            source_file_name = os.path.basename(source_path)
            target_path = os.path.join(self.outdir, source_file_name)
            if not os.path.exists(target_path):
                os.symlink(source_path, target_path)
                logger.success(f"result [{i+1}]: {target_path}")
            else:
                logger.warning(
                    f"File already exists {target_path}. Skip symlink.")
                logger.success(f"result [{i+1}]: {source_path}")
