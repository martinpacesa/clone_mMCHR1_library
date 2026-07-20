import os
import random
import pandas as pd
from Bio.Seq import Seq
from Bio.Data import CodonTable

# Input and output file paths
input_csv = 'final_design_stats.csv'
output_csv = 'genes.csv'

# Constants
target_name = 'receptor'

left_PCR_end = 'ctgagctcactcgagaacgtc'
right_PCR_end = 'caagctggagtacaacctgccg'

left_cleavage_site = 'GCTCTTCGGCC'
right_cleavage_site = 'TCTAGAAGAGC'

# List of forbidden subsequences
forbidden_sites = [
    'GCTCTTC', 'GCTAGC', 'GGATCC', 'CGTCTC', 'GGTCTC',
    'CTCGAG', 'GCTAAGC', 'GCTTAGC', 'GCTGAGC', 'GCTCAGC'
]

# Precompute reverse complements of forbidden sites
def reverse_complement(seq: str) -> str:
    return str(Seq(seq).reverse_complement())

forbidden_rc = [reverse_complement(s) for s in forbidden_sites]

# Build a mapping from amino acid to all possible codons (standard table)
standard_table = CodonTable.unambiguous_dna_by_id[1]
aa_to_codons = {}
for codon, aa in standard_table.forward_table.items():
    aa_to_codons.setdefault(aa, []).append(codon)
# Note: stop codons are in standard_table.stop_codons, but we won't encode them here

def avoid_forbidden(seq_str: str) -> bool:
    """
    Return True if seq_str does NOT contain any forbidden subsequence
    (forward or reverse-complement).
    """
    for s in forbidden_sites:
        if s in seq_str:
            return False
    for s in forbidden_rc:
        if s in seq_str:
            return False
    return True

def find_all_occurrences(seq_str: str, sub: str) -> list:
    """
    Return a list of all start indices where substring `sub` occurs in `seq_str`.
    """
    starts = []
    idx = seq_str.find(sub)
    while idx != -1:
        starts.append(idx)
        idx = seq_str.find(sub, idx + 1)
    return starts

def find_forbidden_in_full(full_seq_str: str,
                           left_spacer_len: int,
                           right_spacer_len: int,
                           coding_len: int) -> dict:
    """
    Check for forbidden subsequences in the forward and reverse complement of full_seq_str,
    but allow those occurrences that lie entirely within any of these forward‐strand intervals:
      1. left PCR end               [0, len(left_PCR_end))
      2. left cleavage site         [lpcr_end + left_spacer_len, lpcr_end + left_spacer_len + len(left_cleavage_site))
      3. right cleavage site        [lpcr_end + left_spacer_len + len(left_cleavage_site) + coding_len,
                                       lpcr_end + left_spacer_len + len(left_cleavage_site) + coding_len + len(right_cleavage_site))
      4. right PCR end              [total_len - len(right_PCR_end), total_len)
    Returns a dict with lists of violating substrings (with positions) in 'forward' and 'reverse'.
    """
    violations = {'forward': [], 'reverse': []}
    seq = full_seq_str  # already uppercase
    total_len = len(seq)

    # === Compute forward‐strand allowed intervals ===
    lpcr_len = len(left_PCR_end)
    rcpr_len = len(right_PCR_end)
    lcs_len = len(left_cleavage_site)
    rcs_len = len(right_cleavage_site)

    # Interval 1: left PCR end
    interval_lpcr = (0, lpcr_len)

    # Interval 2: left cleavage site
    start_lcs = lpcr_len + left_spacer_len
    end_lcs = start_lcs + lcs_len
    interval_lcs = (start_lcs, end_lcs)

    # Interval 3: right cleavage site
    start_rcs = end_lcs + coding_len
    end_rcs = start_rcs + rcs_len
    interval_rcs = (start_rcs, end_rcs)

    # Interval 4: right PCR end
    interval_rpcr = (total_len - rcpr_len, total_len)

    forward_allowed = [interval_lpcr, interval_lcs, interval_rcs, interval_rpcr]

    # === Check forbidden_sites in forward strand ===
    for sub in forbidden_sites:
        for pos in find_all_occurrences(seq, sub):
            end_pos = pos + len(sub)
            # Check if fully inside any allowed interval
            inside_allowed = False
            for (start_i, end_i) in forward_allowed:
                if pos >= start_i and end_pos <= end_i:
                    inside_allowed = True
                    break
            if not inside_allowed:
                violations['forward'].append(f"{sub}@{pos}")

    # === Check forbidden_rc in forward strand ===
    for sub_rc in forbidden_rc:
        for pos in find_all_occurrences(seq, sub_rc):
            end_pos = pos + len(sub_rc)
            inside_allowed = False
            for (start_i, end_i) in forward_allowed:
                if pos >= start_i and end_pos <= end_i:
                    inside_allowed = True
                    break
            if not inside_allowed:
                violations['forward'].append(f"{sub_rc}@{pos}")

    # === Compute reverse‐strand allowed intervals ===
    # Reverse complement intervals map as [total_len - b, total_len - a)
    def rc_interval(fwd_interval):
        a, b = fwd_interval
        return (total_len - b, total_len - a)

    rc_allowed = [rc_interval(iv) for iv in forward_allowed]

    rc_seq = reverse_complement(seq)

    # === Check forbidden_sites in reverse strand ===
    for sub in forbidden_sites:
        for pos in find_all_occurrences(rc_seq, sub):
            end_pos = pos + len(sub)
            inside_allowed = False
            for (start_i, end_i) in rc_allowed:
                if pos >= start_i and end_pos <= end_i:
                    inside_allowed = True
                    break
            if not inside_allowed:
                violations['reverse'].append(f"{sub}@{pos}")

    # === Check forbidden_rc in reverse strand ===
    for sub_rc in forbidden_rc:
        for pos in find_all_occurrences(rc_seq, sub_rc):
            end_pos = pos + len(sub_rc)
            inside_allowed = False
            for (start_i, end_i) in rc_allowed:
                if pos >= start_i and end_pos <= end_i:
                    inside_allowed = True
                    break
            if not inside_allowed:
                violations['reverse'].append(f"{sub_rc}@{pos}")

    return violations

def generate_codon_sequence(protein_seq: str) -> Seq:
    """
    Build a DNA coding sequence for the given protein sequence, choosing codons
    so that no forbidden subsequence (or its reverse complement) appears anywhere
    in the growing DNA string.
    Raises a ValueError if it cannot find a valid codon at some position.
    """
    dna_seq = ''
    for idx, aa in enumerate(protein_seq):
        if aa not in aa_to_codons:
            raise ValueError(f"No codons available for amino acid '{aa}' at position {idx}")
        codon_candidates = aa_to_codons[aa][:]
        random.shuffle(codon_candidates)
        placed = False
        for codon in codon_candidates:
            tentative = dna_seq + codon
            if avoid_forbidden(tentative):
                dna_seq = tentative
                placed = True
                break
        if not placed:
            raise ValueError(f"Could not place a codon for amino acid '{aa}' at position {idx} without creating a forbidden site.")
    return Seq(dna_seq)

def generate_spacer(length: int) -> str:
    """
    Generate a random nucleotide sequence of the given length, with no more than
    three identical nucleotides in a row, and containing no forbidden subsequences
    (forward or reverse complement). Retries up to a maximum number of attempts.
    """
    MAX_ATTEMPTS = 10000
    bases = ['A', 'C', 'G', 'T']
    for attempt in range(MAX_ATTEMPTS):
        seq_chars = []
        prev_run = 1
        prev_base = None
        for i in range(length):
            choices = bases[:]
            if prev_base is not None and prev_run >= 3:
                choices.remove(prev_base)
            base = random.choice(choices)
            if base == prev_base:
                prev_run += 1
            else:
                prev_base = base
                prev_run = 1
            seq_chars.append(base)
        candidate = ''.join(seq_chars)
        if avoid_forbidden(candidate):
            return candidate
    raise RuntimeError(f"Unable to generate a valid spacer of length {length} after {MAX_ATTEMPTS} attempts.")

# Attempt to load existing output (if any), to skip duplicates
existing_pairs = set()
file_exists = os.path.exists(output_csv)
if file_exists:
    try:
        existing_df = pd.read_csv(output_csv, dtype=str)
        for _, row in existing_df.iterrows():
            existing_pairs.add((row['Binder_Name'], row['Original_Name']))
    except Exception:
        existing_pairs = set()
        file_exists = False

# Read input CSV
df = pd.read_csv(input_csv)

# Determine length (in nucleotides) of the longest coding sequence
max_protein_len = df['Sequence'].apply(len).max()
max_coding_len = max_protein_len * 3

# Iterate over each design
for _, row in df.iterrows():
    rank = row['Rank']
    original_name = row['Design']
    prot_seq = row['Sequence'].strip()
    binder_name = f"{target_name}_b{rank}"

    if (binder_name, original_name) in existing_pairs:
        #print(f"Skipping {original_name} (already exists).")
        continue

    try:
        coding_seq = generate_codon_sequence(prot_seq)
    except ValueError as e:
        print(f"Error generating coding sequence for {original_name}: {e}")
        continue

    current_coding_len = len(coding_seq)
    total_padding = max_coding_len - current_coding_len
    left_spacer_len = total_padding // 2
    right_spacer_len = total_padding - left_spacer_len

    MAX_FULL_ATTEMPTS = 10000
    last_full_seq = None
    for attempt in range(MAX_FULL_ATTEMPTS):
        left_spacer = generate_spacer(left_spacer_len) if left_spacer_len > 0 else ''
        right_spacer = generate_spacer(right_spacer_len) if right_spacer_len > 0 else ''

        full_seq = (
            left_PCR_end.upper() +
            left_spacer.upper() +
            left_cleavage_site.upper() +
            str(coding_seq).upper() +
            right_cleavage_site.upper() +
            right_spacer.upper() +
            right_PCR_end.upper()
        )
        last_full_seq = full_seq

        violations = find_forbidden_in_full(
            full_seq,
            left_spacer_len=left_spacer_len,
            right_spacer_len=right_spacer_len,
            coding_len=current_coding_len
        )
        if not violations['forward'] and not violations['reverse']:
            break

        if attempt == MAX_FULL_ATTEMPTS - 1:
            msg_lines = [
                f"Failed to generate a valid full sequence for {original_name} after {MAX_FULL_ATTEMPTS} attempts.",
                f"Last candidate length: {len(last_full_seq)}",
                "Violations found:"
            ]
            if violations['forward']:
                msg_lines.append(f"  Forward-strand (outside allowed intervals): {violations['forward']}")
            if violations['reverse']:
                msg_lines.append(f"  Reverse-strand (outside allowed intervals): {violations['reverse']}")
            msg = "\n".join(msg_lines)
            raise RuntimeError(msg)
    else:
        raise RuntimeError(f"Exited attempts loop unexpectedly for {original_name}.")
    print(f"Rank: {rank}")
    length_aa = len(prot_seq)
    df_row = pd.DataFrame([{
        'Binder_Name': binder_name,
        'Original_Name': original_name,
        'Protein Sequence': prot_seq,
        'Length_aa': length_aa,
        'DNA_Sequence': full_seq
    }])

    if not file_exists:
        df_row.to_csv(output_csv, index=False, mode='w', header=True)
        file_exists = True
    else:
        df_row.to_csv(output_csv, index=False, mode='a', header=False)

    existing_pairs.add((binder_name, original_name))
    print(f"Processed {original_name}")
