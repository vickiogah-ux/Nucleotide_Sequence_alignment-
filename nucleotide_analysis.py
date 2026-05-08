# Nucleotide Sequence Analysis
# CSC 442 - Bioinformatics
# Accepts a nucleotide sequence and:
#   i)   Detects whether it is DNA or RNA
#   ii)  If DNA: outputs mRNA, tRNA, 3-letter amino acid sequence, and 1-letter protein sequence
#   iii) If RNA: outputs complement and reverse complement

# ── Codon tables ──────────────────────────────────────────────────────────────

# Standard mRNA codon → (3-letter, 1-letter) amino acid
CODON_TABLE = {
    'UUU': ('Phe', 'F'), 'UUC': ('Phe', 'F'),
    'UUA': ('Leu', 'L'), 'UUG': ('Leu', 'L'),
    'CUU': ('Leu', 'L'), 'CUC': ('Leu', 'L'), 'CUA': ('Leu', 'L'), 'CUG': ('Leu', 'L'),
    'AUU': ('Ile', 'I'), 'AUC': ('Ile', 'I'), 'AUA': ('Ile', 'I'),
    'AUG': ('Met', 'M'),
    'GUU': ('Val', 'V'), 'GUC': ('Val', 'V'), 'GUA': ('Val', 'V'), 'GUG': ('Val', 'V'),
    'UCU': ('Ser', 'S'), 'UCC': ('Ser', 'S'), 'UCA': ('Ser', 'S'), 'UCG': ('Ser', 'S'),
    'CCU': ('Pro', 'P'), 'CCC': ('Pro', 'P'), 'CCA': ('Pro', 'P'), 'CCG': ('Pro', 'P'),
    'ACU': ('Thr', 'T'), 'ACC': ('Thr', 'T'), 'ACA': ('Thr', 'T'), 'ACG': ('Thr', 'T'),
    'GCU': ('Ala', 'A'), 'GCC': ('Ala', 'A'), 'GCA': ('Ala', 'A'), 'GCG': ('Ala', 'A'),
    'UAU': ('Tyr', 'Y'), 'UAC': ('Tyr', 'Y'),
    'UAA': ('Stop', '*'), 'UAG': ('Stop', '*'), 'UGA': ('Stop', '*'),
    'CAU': ('His', 'H'), 'CAC': ('His', 'H'),
    'CAA': ('Gln', 'Q'), 'CAG': ('Gln', 'Q'),
    'AAU': ('Asn', 'N'), 'AAC': ('Asn', 'N'),
    'AAA': ('Lys', 'K'), 'AAG': ('Lys', 'K'),
    'GAU': ('Asp', 'D'), 'GAC': ('Asp', 'D'),
    'GAA': ('Glu', 'E'), 'GAG': ('Glu', 'E'),
    'UGU': ('Cys', 'C'), 'UGC': ('Cys', 'C'),
    'UGG': ('Trp', 'W'),
    'CGU': ('Arg', 'R'), 'CGC': ('Arg', 'R'), 'CGA': ('Arg', 'R'), 'CGG': ('Arg', 'R'),
    'AGU': ('Ser', 'S'), 'AGC': ('Ser', 'S'),
    'AGA': ('Arg', 'R'), 'AGG': ('Arg', 'R'),
    'GGU': ('Gly', 'G'), 'GGC': ('Gly', 'G'), 'GGA': ('Gly', 'G'), 'GGG': ('Gly', 'G'),
}


# ── Helper functions ──────────────────────────────────────────────────────────

def detect_sequence_type(sequence):
    """Return 'DNA', 'RNA', or raise ValueError if invalid."""
    bases = set(sequence)
    if bases <= {'A', 'T', 'G', 'C'}:
        return 'DNA'
    elif bases <= {'A', 'U', 'G', 'C'}:
        return 'RNA'
    else:
        invalid = bases - {'A', 'T', 'G', 'C', 'U'}
        raise ValueError(f"Invalid nucleotide character(s) found: {', '.join(sorted(invalid))}")


def dna_to_mrna(dna):
    """Transcribe DNA template strand → mRNA (T → U)."""
    return dna.replace('T', 'U')


def mrna_to_trna(mrna):
    """Derive anticodon tRNA strand from mRNA (complementary: A↔U, G↔C)."""
    complement = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(complement[b] for b in mrna)


def translate_mrna(mrna):
    """
    Translate mRNA → list of (3-letter, 1-letter) tuples.
    Translation starts at the first AUG codon and stops at a stop codon.
    If no AUG is found, translation uses the sequence from the beginning.
    """
    # Find start codon
    start = mrna.find('AUG')
    if start == -1:
        coding = mrna  # translate from beginning if no AUG
    else:
        coding = mrna[start:]

    amino_acids = []
    for i in range(0, len(coding) - 2, 3):
        codon = coding[i:i+3]
        if len(codon) < 3:
            break
        aa = CODON_TABLE.get(codon, ('???', '?'))
        if aa[0] == 'Stop':
            amino_acids.append(aa)
            break
        amino_acids.append(aa)

    return amino_acids


def rna_complement(rna):
    """Return the complement of an RNA strand (A↔U, G↔C)."""
    complement = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(complement[b] for b in rna)


def rna_reverse_complement(rna):
    """Return the reverse complement of an RNA strand."""
    return rna_complement(rna)[::-1]


# ── Main program ──────────────────────────────────────────────────────────────

def main():
    print("=" * 55)
    print("       NUCLEOTIDE SEQUENCE ANALYSIS TOOL")
    print("=" * 55)

    raw = input("\nEnter nucleotide sequence: ").strip().upper()

    if not raw:
        print("Error: No sequence entered.")
        return

    # i) Detect DNA or RNA
    try:
        seq_type = detect_sequence_type(raw)
    except ValueError as e:
        print(f"\nError: {e}")
        return

    print(f"\ni) Sequence Type  : {seq_type}")
    print(f"   Input Sequence : {raw}")

    # ii) If DNA → mRNA, tRNA, amino acid sequences
    if seq_type == 'DNA':
        mrna = dna_to_mrna(raw)
        trna = mrna_to_trna(mrna)
        amino_acids = translate_mrna(mrna)

        three_letter = '-'.join(aa[0] for aa in amino_acids) if amino_acids else 'N/A'
        one_letter   = ''.join(aa[1] for aa in amino_acids) if amino_acids else 'N/A'

        print("\nii) DNA Analysis:")
        print(f"    mRNA sequence          : {mrna}")
        print(f"    tRNA (anticodon) strand: {trna}")
        print(f"    Amino acids (3-letter) : {three_letter}")
        print(f"    Protein sequence (1-L) : {one_letter}")

    # iii) If RNA → complement and reverse complement
    elif seq_type == 'RNA':
        comp     = rna_complement(raw)
        rev_comp = rna_reverse_complement(raw)

        print("\niii) RNA Analysis:")
        print(f"     Complement         : {comp}")
        print(f"     Reverse Complement : {rev_comp}")

    print("\n" + "=" * 55)


if __name__ == "__main__":
    main()
