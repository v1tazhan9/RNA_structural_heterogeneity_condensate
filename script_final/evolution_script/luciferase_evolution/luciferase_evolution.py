# test parallel
import os
from typing import Literal, Union
from joblib import Parallel, delayed, cpu_count
import RNA
import numpy as np
import array
import pandas as pd
import random
import csv
# from Bio.Seq import Seq
# from Bio.motifs import Motif


def sequence_identity(seq1, seq2):
    num_nt_changed = sum(c1 != c2 for c1, c2 in zip(seq1, seq2))
    sequence_id = 1 - (num_nt_changed / len(seq1))
    return num_nt_changed, sequence_id


def generate_codons_to_aa(codon_path):
    if codon_path:
        codons_to_aa = {}
        try:
            with open(codon_path, mode="r") as file:
                reader = csv.DictReader(file)
                csv_dict = {row["codon"]: row["aa"] for row in reader}
        except:
            raise ValueError(
                "codon path provided is not formatted correctly, use csv file with codon and aa as the header."
            )
    else:
        codons_to_aa = {
            "uuu": "phe",
            "uuc": "phe",
            "uua": "leu",
            "uug": "leu",
            "cuu": "leu",
            "cuc": "leu",
            "cua": "leu",
            "cug": "leu",
            "auu": "ile",
            "auc": "ile",
            "aua": "ile",
            "aug": "met",
            "guu": "val",
            "guc": "val",
            "gua": "val",
            "gug": "val",
            "ucu": "ser",
            "ucc": "ser",
            "uca": "ser",
            "ucg": "ser",
            "agu": "ser",
            "agc": "ser",
            "ccu": "pro",
            "ccc": "pro",
            "cca": "pro",
            "ccg": "pro",
            "acu": "thr",
            "acc": "thr",
            "aca": "thr",
            "acg": "thr",
            "gcu": "ala",
            "gcc": "ala",
            "gca": "ala",
            "gcg": "ala",
            "uau": "tyr",
            "uac": "tyr",
            "cau": "his",
            "cac": "his",
            "caa": "gln",
            "cag": "gln",
            "aau": "asn",
            "aac": "asn",
            "aaa": "lys",
            "aag": "lys",
            "gau": "asp",
            "gac": "asp",
            "gaa": "glu",
            "gag": "glu",
            "ugu": "cys",
            "ugc": "cys",
            "ugg": "trp",
            "cgu": "arg",
            "cgc": "arg",
            "cga": "arg",
            "cgg": "arg",
            "aga": "arg",
            "agg": "arg",
            "ggu": "gly",
            "ggc": "gly",
            "gga": "gly",
            "ggg": "gly",
            "uaa": "stop",
            "uag": "stop",
            "uga": "stop",
        }
    return codons_to_aa


def change_codon_dict(codons_to_aa, changes_in_codon):
    if changes_in_codon:
        for codon, aa in codons_to_aa.items():
            if codon in changes_in_codon:
                codons_to_aa[codon] = changes_in_codon[codon]
    return codons_to_aa


def generate_aa_to_codon(codons_to_aa):
    aa_to_codons = {}

    for codon, aa in codons_to_aa.items():
        if aa not in aa_to_codons:
            aa_to_codons[aa] = []
        aa_to_codons[aa].append(codon)
    return aa_to_codons


def split_rna_full_seq(rna_full_seq):
    _5_utr_rna = rna_full_seq[:cds_start_index]
    cds_rna = rna_full_seq[cds_start_index:cds_end_index]
    _3_utr_rna = rna_full_seq[cds_end_index:]
    return _5_utr_rna, cds_rna, _3_utr_rna


def parse_sequence_to_codons(sequence):
    codons = [sequence[i : i + 3] for i in range(0, len(sequence), 3)]
    return codons


def dna_to_rna(dna):
    rna = dna.replace("t", "u").replace("T", "U")
    return rna


def rna_to_dna(rna):
    dna = rna.replace("u", "t").replace("U", "T")
    return dna


def rna_to_protein(rna):
    codon_list = rna[cds_start_index:cds_end_index]
    protein_list = [codons_to_aa[codon] for codon in codon_list]
    protein = "".join(protein_list)
    return protein


def pick_two_equivalent_items(list):
    value_to_indices = {}
    for index, item in enumerate(list):
        if item not in value_to_indices:
            value_to_indices[item] = []
        value_to_indices[item].append(index)

    valid_values = [
        indices for indices in value_to_indices.values() if len(indices) >= 2
    ]

    if valid_values:
        selected_indices = random.choice(valid_values)

        i, j = random.sample(selected_indices, 2)

        return i, j
    return None


def swap_list_item(list, i, j):
    list[i], list[j] = list[j], list[i]


def rnaEnsemble(sequence):
    md = RNA.md()
    # noLP=1 avoid lone pair, just like webserver
    md.noLP = noLP
    md.salt = my_salt
    md.temperature = my_temperature
    compound = RNA.fold_compound(sequence, md)
    (mfe_struct, mfe) = compound.mfe()
    ## START: FROM PYTHON DOCS
    # rescale Boltzmann factors for partition function computation
    # compound.exp_params_rescale(mfe)
    # compute partition function
    (pp, pf) = compound.pf()
    # compute centroid structure
    (centroid_struct, dist) = compound.centroid()
    ### END: FROM DOCS
    ensemble_diversity = compound.mean_bp_distance()
    return sequence, mfe, ensemble_diversity


def generate_minimal_invasive_mutants(
    rna_full_seq, num_daughter: Union[int, Literal["num_cpu"]]
):
    _5_utr_dna, cds_rna, _3_utr_dna = split_rna_full_seq(rna_full_seq)
    list_all_possible_mutants_full_seq = []
    aa_number_and_codons_list = []
    for k in range(0, len(cds_rna), 3):
        cur_codon = cds_rna[k : k + 3]
        aa_number = (k + 3) // 3
        cur_aa = codons_to_aa[cur_codon]
        codon_list = aa_to_codons[cur_aa]
        for codon in codon_list:
            if codon != cur_codon:
                mut_cds_rna = cds_rna[:k] + codon + cds_rna[k + 3 :]
                mut_cds_rna_with_utr = _5_utr_rna + mut_cds_rna + _3_utr_rna
                list_all_possible_mutants_full_seq.append(mut_cds_rna_with_utr)
                aa_number_and_codons = str(aa_number) + "," + cur_codon + "," + codon
                aa_number_and_codons_list.append(aa_number_and_codons)
    if num_daughter == "all":
        return list_all_possible_mutants_full_seq
    elif 1 < num_daughter < len(list_all_possible_mutants_full_seq):
        return random.sample(list_all_possible_mutants_full_seq, num_daughter)
    else:
        raise ValueError(
            f"{num_daughter} is not an accepted num_daughter value, has to be between 1 and {len(list_all_possible_mutants_full_seq)}"
        )


# def generate_codon_swapping_mutants(rna_full_seq, num_daughter):
#     # daughter_type:Union[int, Literal["all","num_cpu"]]
#     list_all_possible_mutants_full_seq = []
#     _5_utr_rna, cds_rna, _3_utr_rna = split_rna_full_seq(rna_full_seq)
#     codon_list = parse_sequence_to_codons(cds_rna)
#     aa_list = [codons_to_aa[codon] for codon in codon_list]
#     mutant_cds_list = []
#     new_codon_list=codon_list
#     for daughter in range(num_daughter):
#         new_codon_list=codon_list.copy()
#         i, j = pick_two_equivalent_items(aa_list)
#         if new_codon_list[i]!=new_codon_list[j]:
#             new_codon_list[i],new_codon_list[j]=new_codon_list[j],new_codon_list[i]
#             cds_rna_mutant = "".join(new_codon_list)
#             mutant_cds_list.append(cds_rna_mutant)
#     #remove identical mutants:
#     mutant_cds_set=set(mutant_cds_list)
#     list_all_possible_mutants_full_seq = [
#         _5_utr_rna + mutant_cds + _3_utr_rna for mutant_cds in mutant_cds_set
#     ]
#     # for mutant in list_all_possible_mutants_full_seq:
#     #     nt,seq_id=sequence_identity(mutant,rna_full_seq)
#     return list_all_possible_mutants_full_seq

# def generate_all_possible_mutants(rna_full_seq, model, num_daughter):
#     dictionary_model_to_function = {
#         "minimal_invasive": generate_minimal_invasive_mutants,
#         "codon_swapping": generate_codon_swapping_mutants,
#     }
#     generate_mutant_function = dictionary_model_to_function[model]
#     list_all_possible_mutants_full_seq = generate_mutant_function(
#         rna_full_seq, num_daughter
#     )
#     return list_all_possible_mutants_full_seq


def generate_codon_swapping_mutants(
    rna_full_seq, num_daughter, conserved_codon_indices=None
):
    daughter_type: Union[int, Literal["all", "num_cpu"]]
    list_all_possible_mutants_full_seq = []
    _5_utr_rna, cds_rna, _3_utr_rna = split_rna_full_seq(rna_full_seq)
    codon_list = parse_sequence_to_codons(cds_rna)
    aa_list = [codons_to_aa[codon] for codon in codon_list]
    mutant_cds_list = []
    new_codon_list = codon_list
    for daughter in range(num_daughter):
        new_codon_list = codon_list.copy()

        for attempt in range(10):  # allow multiple tries
            pick = pick_two_equivalent_items(aa_list)
            if pick is None:
                break
            i, j = pick
            if conserved_codon_indices and (
                i in conserved_codon_indices or j in conserved_codon_indices
            ):
                continue
            if new_codon_list[i] != new_codon_list[j]:
                new_codon_list[i], new_codon_list[j] = (
                    new_codon_list[j],
                    new_codon_list[i],
                )
                cds_rna_mutant = "".join(new_codon_list)
                mutant_cds_list.append(cds_rna_mutant)
                break

        # Add return block here
    mutant_cds_set = set(mutant_cds_list)
    list_all_possible_mutants_full_seq = [
        _5_utr_rna + mutant_cds + _3_utr_rna for mutant_cds in mutant_cds_set
    ]
    return list_all_possible_mutants_full_seq


def generate_all_possible_mutants(
    rna_full_seq, model, num_daughter, conserved_codon_indices=None
):
    dictionary_model_to_function = {
        "minimal_invasive": generate_minimal_invasive_mutants,
        "codon_swapping": generate_codon_swapping_mutants,
    }
    generate_mutant_function = dictionary_model_to_function[model]
    list_all_possible_mutants_full_seq = generate_mutant_function(
        rna_full_seq, num_daughter, conserved_codon_indices
    )
    return list_all_possible_mutants_full_seq


def filter_by_sequences(
    seq_full_sequence_list,
    starting_rna,
    nt_fraction_threshold=True,
    codon_usage_threshold=False,
    binding_motif=False,
):
    """filter sequences based on features before running ViennaRNA simulations
    --- parameters ---
    - seq_list: all possible sequences
    - nt_fraction_threshold: False or float
    - codon_usage_threshold: False or float
    - binding motif: False or string
    """
    filtered_seq_list = seq_full_sequence_list
    if nt_fraction_threshold:
        ref_rna_nt_fraction = get_nt_fraction(starting_rna)
        filtered_seq_list = [
            seq
            for seq in filtered_seq_list
            if filter_by_nt_fraction(seq, nt_fraction_threshold, ref_rna_nt_fraction)
        ]
    if codon_usage_threshold:
        ref_rna_codon_usage = get_codon_usage(starting_rna)
        filtered_seq_list = [
            seq
            for seq in filtered_seq_list
            if filter_by_codon_usage(seq, codon_usage_threshold, ref_rna_codon_usage)
        ]
    if binding_motif:
        ref_rna_binding_sites = get_binding_sites(starting_rna, binding_motif)
        filtered_seq_list = [
            seq
            for seq in filtered_seq_list
            if filter_by_binding_sites(seq, binding_motif, ref_rna_binding_sites)
        ]
    return filtered_seq_list


# # Define FUS motif
# fus_counts = {
#     "A": [35, 21, 0, 0, 0, 163, 60, 28, 504, 0, 113, 97],
#     "C": [141, 41, 280, 79, 90, 0, 90, 31, 81, 126, 38, 162],
#     "G": [1164, 76, 662, 204, 1609, 100, 959, 10, 182, 1472, 1276, 356],
#     "T": [0, 124, 26, 314, 0, 213, 30, 28, 0, 0, 0, 0],
# }
# f_m = Motif(counts=fus_counts)
# f_pwm = f_m.counts.normalize(pseudocounts=0.5)
# f_pssm = f_pwm.log_odds()


# def get_conserved_codon_indices_from_rna(
#     rna_seq, cds_start_index, cds_end_index, f_pssm, score_cutoff=4
# ):
#     dna_seq = Seq(rna_seq.replace("u", "t").upper())  # convert RNA to DNA
#     motif_len = len(f_pssm)

#     conserved_positions = set()
#     for position, score in f_pssm.search(dna_seq, threshold=score_cutoff):
#         if position >= 0 and score > score_cutoff:
#             conserved_positions.update(range(position, position + motif_len))

#     conserved_codon_indices = set()
#     for pos in conserved_positions:
#         if cds_start_index <= pos < cds_end_index:
#             codon_index = (pos - cds_start_index) // 3
#             conserved_codon_indices.add(codon_index)

#     return conserved_codon_indices


def get_nt_fraction(seq):
    dict_nt_fraction = {}
    nt_list = ["a", "c", "g", "u"]
    for nt in nt_list:
        fraction = seq.count(nt) / len(seq)
        dict_nt_fraction[nt] = fraction
    return dict_nt_fraction


def get_codon_usage(seq):
    # maybe generate a codon difference score?
    dict_aa_to_dict_codon_count = {}
    cds_rna = seq[cds_start_index:cds_end_index]
    codons = parse_sequence_to_codons(cds_rna)
    for codon in codons:
        this_aa = codons_to_aa[codon]
        if this_aa:
            if this_aa not in dict_aa_to_dict_codon_count:
                dict_aa_to_dict_codon_count[this_aa] = {}
            if codon not in dict_aa_to_dict_codon_count[this_aa]:
                dict_aa_to_dict_codon_count[this_aa][codon] = 0

            dict_aa_to_dict_codon_count[this_aa][codon] += 1
    dict_aa_to_dict_codon_usage = {}
    for aa, codon_counts in dict_aa_to_dict_codon_count.items():
        total_count = sum(codon_counts.values())
        # print(total_count)
        dict_aa_to_dict_codon_usage[aa] = {
            codon: (count / total_count) for codon, count in codon_counts.items()
        }
    # fill in zero values
    for aa, codons in aa_to_codons.items():
        if aa not in dict_aa_to_dict_codon_usage:
            dict_aa_to_dict_codon_usage[aa] = {}
        for codon in codons:
            if codon not in dict_aa_to_dict_codon_usage[aa]:
                dict_aa_to_dict_codon_usage[aa][codon] = 0
    return dict_aa_to_dict_codon_usage


def get_binding_sites(seq, binding_motif):
    binding_site_list = []
    nt_pos = seq.find(binding_motif)
    while nt_pos != -1:
        binding_site_list.append(nt_pos)
        nt_pos = seq.find(binding_motif, nt_pos + 1)
    return binding_site_list


def filter_by_nt_fraction(seq, threshold, ref_nt_fraction):
    mutant_nt_fraction = get_nt_fraction(seq)
    is_all_nt_fraction_change_lower_than_threshold = all(
        abs(ref_nt_fraction[nt] - possible_mutant_fraction) < threshold
        for nt, possible_mutant_fraction in mutant_nt_fraction.items()
    )
    return is_all_nt_fraction_change_lower_than_threshold


def filter_by_codon_usage(seq, threshold, ref_codon_usage):
    mutant_codon_usage = get_codon_usage(seq)
    is_all_codon_usage_lower_than_threshold = all(
        (
            r
            if (
                r := abs(ref_codon_usage[aa][codon] - mutant_codon_usage[aa][codon])
                < threshold
            )
            else (
                print(
                    f"failed! {aa}; codon: {codon}; ref: {ref_codon_usage[aa][codon]}; mutant: {mutant_codon_usage[aa][codon]}"
                )
                or r
            )
        )
        for aa, dict_codon_to_usage in mutant_codon_usage.items()
        for codon in dict_codon_to_usage
    )
    print(is_all_codon_usage_lower_than_threshold)
    return is_all_codon_usage_lower_than_threshold


def filter_by_binding_sites(seq, binding_motif, ref_binding_sites):
    mutant_binding_site_list = get_binding_sites(seq, binding_motif)
    if len(ref_binding_sites) == len(mutant_binding_site_list):
        is_binding_site_identical = set(ref_binding_sites) == set(
            mutant_binding_site_list
        )
    else:
        is_binding_site_identical = False
    return is_binding_site_identical


def reverse_complement_rna(sequence):
    complement = {
        "a": "u",
        "u": "a",
        "g": "c",
        "c": "g",
    }
    complement_seq = "".join(complement[nuc] for nuc in sequence)
    reverse_complement_seq = complement_seq[::-1]
    return reverse_complement_seq


def split_result_into_list_and_array(seq_mfe_ed_list):
    mutant_number = len(seq_mfe_ed_list)
    list_mutants = []
    mfe_ed_array = np.empty((mutant_number, 2))
    for j in range(mutant_number):
        seq = seq_mfe_ed_list[j][0]
        mfe_ed_array[j][0] = seq_mfe_ed_list[j][1]  # mfe
        mfe_ed_array[j][1] = seq_mfe_ed_list[j][2]  # ed
        list_mutants.append(seq)
    return list_mutants, mfe_ed_array


def filter_by_vienna(
    list_mutants, mfe_ed_array, check_correlation=False, check_minus=False
):
    list_selected_mutants, selected_mfe_ed_array = list_mutants, mfe_ed_array
    if check_correlation:
        list_selected_mutants, selected_mfe_ed_array = check_correlation_range(
            list_mutants, mfe_ed_array, linear_func, tolerance
        )
    if check_minus:
        minus_rna_seq_list = []
        for mutant in list_selected_mutants:
            minus_mutant = reverse_complement_rna(mutant)
            minus_rna_seq_list.append(minus_mutant)
        minus_seq_mfe_ed_list = Parallel(n_jobs=num_jobs)(
            delayed(task)(minus_rna_seq_mut) for minus_rna_seq_mut in minus_rna_seq_list
        )
    return list_selected_mutants, selected_mfe_ed_array


def task(item):
    result = rnaEnsemble(item)
    return result

def filter_by_difference(rna_1_list, rna_1_mfe_ed_array, rna_2_mfe_ed_array):
    ed_1 = rna_1_mfe_ed_array[:, 1]
    ed_2 = rna_2_mfe_ed_array[:, 1]
    difference = ed_1 - ed_2
    indices = np.where(np.abs(difference) <= ed_difference_threshold)[0]
    filtered_sequences = [rna_1_list[i] for i in indices]
    filtered_rna_1_mfe_ed_array = rna_1_mfe_ed_array[indices, :]
    return filtered_rna_1_mfe_ed_array, filtered_sequences


def linear_func(x):
    return 1.132 * x + 971.4


def check_correlation_range(list_mutants, mfe_ed_array, func, tolerance):
    # can feed a bunch of sequences to generate a correlation of can feed an actual linear function
    list_selected_mutant = list_mutants
    selected_mfe_ed_array = mfe_ed_array
    for j, seq in enumerate(list_mutants):
        mfe = mfe_ed_array[j][0]
        ed = mfe_ed_array[j][1]
        f_x = func(mfe)
        if np.abs(ed - f_x) > tolerance:
            np.delete(selected_mfe_ed_array, j)
            list_selected_mutants.pop(j)
    return list_selected_mutant, selected_mfe_ed_array  # define range


def pick_best_daughter(
    current_rna_full_seq,
    list_selected_mutants,
    selected_mfe_ed_array,
    cost_function,
    cost_function_direction,
):
    number_selected_mutant = len(list_selected_mutants)
    mfe_array = np.ones(number_selected_mutant)
    ed_array = np.ones(number_selected_mutant)
    _5_utr_rna, cds_rna, _3_utr_rna = split_rna_full_seq(current_rna_full_seq)
    for j in range(len(selected_mfe_ed_array)):
        mfe_array[j] = selected_mfe_ed_array[j][0]
        ed_array[j] = selected_mfe_ed_array[j][1]
    # absolute max
    # max_ed = np.max(ed_array)
    # max_index_ed = np.argmax(ed_array)
    # min_ed = np.min(ed_array)
    # min_index_ed = np.argmin(ed_array)
    # max_mfe = np.max(mfe_array)
    # max_index_mfe = np.argmax(mfe_array)
    # min_mfe = np.min(mfe_array)
    # min_index_mfe = np.argmin(mfe_array)

    # random outof lowest n
    n = 5
    sort_ed_array = np.argsort(ed_array)
    max_index_ed = random.choice(sort_ed_array[-n:])
    min_index_ed = random.choice(sort_ed_array[:n])
    max_ed = ed_array[max_index_ed]
    min_ed = ed_array[min_index_ed]
    sort_mfe_array = np.argsort(mfe_array)
    max_index_mfe = random.choice(sort_mfe_array[-n:])
    min_index_mfe = random.choice(sort_mfe_array[:n])
    max_mfe = mfe_array[max_index_mfe]
    min_mfe = mfe_array[min_index_mfe]
    if cost_function == "ed":
        max_seq = list_selected_mutants[max_index_ed]
        min_seq = list_selected_mutants[min_index_ed]
        if cost_function_direction == "min":
            # if min_ed < current_ed:
            cds_rna = min_seq[len(_5_utr_dna) : len(_5_utr_dna) + len(cds_rna)]
        if cost_function_direction == "max":
            # if max_ed > current_ed:
            cds_rna = max_seq[len(_5_utr_dna) : len(_5_utr_dna) + len(cds_rna)]
    elif cost_function == "mfe":
        max_seq = list_selected_mutants[max_index_mfe]
        min_seq = list_selected_mutants[min_index_mfe]
        if cost_function_direction == "min":
            if min_mfe < current_mfe:
                cds_rna = min_seq[len(_5_utr_dna) : len(_5_utr_dna) + len(cds_rna)]
        if cost_function_direction == "max":
            if max_mfe > current_mfe:
                cds_rna = max_seq[len(_5_utr_dna) : len(_5_utr_dna) + len(cds_rna)]
    else:
        raise ValueError(
            f"cost fucntion {cost_function} is not a supported cost_function"
        )
    current_rna_full_seq = _5_utr_rna + cds_rna + _3_utr_rna
    return current_rna_full_seq


# Choose the number of parallel jobs based on your system's capabilities
num_jobs = cpu_count()
print(f"cpu count={num_jobs}")

# paths are relative to this script: <repo>/script_final/evolution_script/luciferase_evolution/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
starting_fasta = os.path.join(repo_root, "source_data", "01_evolved RNA", "luciferase_ED.fasta")
starting_record = "luciferase_ED69_WT"


def read_fasta(path):
    records, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            else:
                records[name].append(line)
    return {k: "".join(v) for k, v in records.items()}


# starting parent sequence (WT luciferase); UTR regions are conserved
# 5' UTR = T7 promoter + GGG (21 nt), CDS = remainder (AUG ... UAA), no 3' UTR
starting_rna = dna_to_rna(read_fasta(starting_fasta)[starting_record].lower())
cds_start_index = 21
cds_end_index = len(starting_rna)
assert starting_rna[cds_start_index:cds_start_index + 3] == "aug", "CDS does not start with aug"
assert starting_rna[cds_end_index - 3:cds_end_index] in ("uaa", "uag", "uga"), "CDS does not end with a stop codon"
assert (cds_end_index - cds_start_index) % 3 == 0, "CDS length is not a multiple of 3"
_5_utr_rna, cds_rna, _3_utr_rna = split_rna_full_seq(starting_rna)
_5_utr_dna = rna_to_dna(_5_utr_rna)  # only its length is used downstream

evolving_model_list = [
    "most_random",
    "minimal_invasive",
    "codon_swap",
    "parallel_evolve",
]
num_daughter_list = ["cpu_count", "all"]

changes_in_codon = {}

# filter_parameter
threshold_nt = 0.01
threshold_codon = False
binding_motif = False
tolerance = False
# define model detail for Vienna RNA folding algorithm
my_temperature = 25
my_salt = 0.15
noLP = 1
# number of generation
num_generation = 100
num_generation = int(input("num_generation:"))
# evolving_model and cost_function
evolving_model = "codon_swapping"
evolving_model = input("evolving_model:")
number_daughter = 3000
number_daughter = int(input("number_daughter:"))
cost_function_direction = "max"
cost_function_direction = input("cost_function_direction:")
cost_function = "ed"
cost_function = input("cost_function:")
iteration = "1"
iteration = input("iteration:")
ed_difference_threshold = 20

# output is written next to this script
output_path = os.path.join(
    script_dir,
    f"luciferase{evolving_model}_{cost_function}_{cost_function_direction}_{num_generation}_{number_daughter}_{iteration}.csv",
)
dictionary_parameter_to_value = {
    "evolving_model": evolving_model,
    "number_daughter": number_daughter,
    "threshold_nt": threshold_nt,
    "threshold_codon": threshold_codon,
    "binding_motif": binding_motif,
    "my_temperature": my_temperature,
    "my_salt": my_salt,  # mM
    "noLp": noLP,
    "num_generation": num_generation,
    "mfe_ed_linear_correlation": False,
    "tolerance": tolerance,
    "cost_function_direction": cost_function_direction,
    "cost_function": cost_function,
    "codon_path": False,
    "changes_in_codon": changes_in_codon,
    "output_path": output_path,
}
# printing evolving parameters:
for key, value in dictionary_parameter_to_value.items():
    print(f"{key}:{value}")
    # might need to do some class stuff
    # setattr(self,key,value)
# build codon_dictionary
##option to use default codon_library, or input codon to aa table
# this codon list is the default codon->aa, use change_codon_dict to implement any codon changes
codons_to_aa = generate_codons_to_aa(codon_path=False)
codons_to_aa = change_codon_dict(codons_to_aa, changes_in_codon)
aa_to_codons = generate_aa_to_codon(codons_to_aa)


temp1 = 18
temp2 = 37
current_rna_full_seq = starting_rna

# conserved_codon_indices = get_conserved_codon_indices_from_rna(
#     starting_rna, cds_start_index, cds_end_index, f_pssm, score_cutoff=4
# )
# Your list of conserved nucleotide positions (0-based, relative to full RNA)
nt_conserved_indices = [217, 218, 219, 220, 417, 418, 419, 420, 530, 531, 532, 533, 534]

# Only keep conserved indices within the CDS
cds_nt_conserved_indices = [i for i in nt_conserved_indices if cds_start_index <= i < cds_end_index]

# Convert nucleotide indices to codon indices (relative to CDS)
conserved_codon_indices = set((i - cds_start_index) // 3 for i in cds_nt_conserved_indices)

for generation in range(num_generation):
    num_nt_changed, sequence_id = sequence_identity(current_rna_full_seq, starting_rna)
    current_rna_full_seq,current_mfe, current_ed = rnaEnsemble(current_rna_full_seq)
    print(
        f"generation: {generation}\nrna sequence: {current_rna_full_seq}\ned: {current_ed}\nmfe: {current_mfe}\nsequence identity:{sequence_id:.2f}\n#nt changed:{num_nt_changed}"
    )
    with open(output_path, "a") as file:
        file.write(
            f"{generation},{current_rna_full_seq},{current_ed},{current_mfe},{sequence_id:.2f},{num_nt_changed}\n"
        )
    # list_all_possible_mutants_full_seq = generate_all_possible_mutants(
    #     current_rna_full_seq, evolving_model, number_daughter
    # )
    list_all_possible_mutants = generate_all_possible_mutants(
        current_rna_full_seq, evolving_model, number_daughter, conserved_codon_indices
    )
    number_of_all_possible_mutants = len(list_all_possible_mutants)
    list_filtered_mutants = filter_by_sequences(
        list_all_possible_mutants,
        starting_rna,
        threshold_nt,
        threshold_codon,
        binding_motif,
    )
    print(
        f"number of all mutants:{number_of_all_possible_mutants}\nnumber of all filtered mutants:{len(list_filtered_mutants)}"
    )
    # Use Parallel to execute the tasks in parallel

    seq_mfe_ed_list = Parallel(n_jobs=num_jobs)(
        delayed(task)(rna_seq_mut) for rna_seq_mut in list_filtered_mutants
    )

    list_mutants, mfe_ed_array = split_result_into_list_and_array(seq_mfe_ed_list)

    # mfe_ed_array_filtered, list_mutants_filtered = filter_by_difference(
    #     list_mutants, mfe_ed_array
    # )
    mfe_ed_array_filtered =mfe_ed_array
    list_mutants_filtered=list_mutants

    list_selected_mutants, selected_mfe_ed_array = filter_by_vienna(
        list_mutants_filtered, mfe_ed_array_filtered, False, False
    )
    print(
        f"number of all mutants selected via Vienna parameter: {len(list_selected_mutants)}"
    )
    current_rna_full_seq = pick_best_daughter(
        current_rna_full_seq,
        list_selected_mutants,
        selected_mfe_ed_array,
        cost_function,
        cost_function_direction,
    )
