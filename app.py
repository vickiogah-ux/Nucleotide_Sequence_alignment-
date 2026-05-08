"""
Nucleotide Sequence Analysis Web Application
CSC 442 - Bioinformatics
Covenant University
"""

from flask import Flask, render_template, request, jsonify
import os

app = Flask(__name__)

# ── Codon table ────────────────────────────────────────────────────────────────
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
    start = mrna.find('AUG')
    if start == -1:
        coding = mrna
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


# ── Routes ──────────────────────────────────────────────────────────────────────

@app.route('/')
def index():
    """Serve the main application page."""
    return render_template('index.html')


@app.route('/api/analyze', methods=['POST'])
def api_analyze():
    """
    Analyze a nucleotide sequence.
    
    Request JSON:
    {
        "sequence": "ATGAAACCCGGGTTTTAA"
    }
    
    Response JSON (on success):
    {
        "success": true,
        "type": "DNA",
        "input": "ATGAAACCCGGGTTTTAA",
        "mrna": "AUGAAACCCGGGUUUUAA",
        "trna": "UACUUUGGGCCCAAAAU",
        "amino_acids_3": [("Met", "M"), ("Lys", "K"), ...],
        "amino_acids_1": "MK...",
        "complement": null,
        "reverse_complement": null
    }
    
    Response JSON (on error):
    {
        "success": false,
        "error": "Error message"
    }
    """
    try:
        data = request.get_json()
        if not data or 'sequence' not in data:
            return jsonify({'success': False, 'error': 'Missing sequence field'}), 400
        
        sequence = data['sequence'].replace(' ', '').upper()
        
        if not sequence:
            return jsonify({'success': False, 'error': 'Sequence cannot be empty'}), 400
        
        # Detect type
        seq_type = detect_sequence_type(sequence)
        
        response = {
            'success': True,
            'type': seq_type,
            'input': sequence,
            'mrna': None,
            'trna': None,
            'amino_acids_3': [],
            'amino_acids_1': '',
            'complement': None,
            'reverse_complement': None,
        }
        
        # DNA analysis
        if seq_type == 'DNA':
            mrna = dna_to_mrna(sequence)
            trna = mrna_to_trna(mrna)
            amino_acids = translate_mrna(mrna)
            
            response['mrna'] = mrna
            response['trna'] = trna
            response['amino_acids_3'] = [{'three': aa[0], 'one': aa[1]} for aa in amino_acids]
            response['amino_acids_1'] = ''.join(aa[1] for aa in amino_acids)
        
        # RNA analysis
        elif seq_type == 'RNA':
            complement = rna_complement(sequence)
            rev_complement = rna_reverse_complement(sequence)
            
            response['complement'] = complement
            response['reverse_complement'] = rev_complement
        
        return jsonify(response), 200
    
    except ValueError as e:
        return jsonify({'success': False, 'error': str(e)}), 400
    except Exception as e:
        return jsonify({'success': False, 'error': f'Server error: {str(e)}'}), 500


@app.route('/api/health', methods=['GET'])
def health_check():
    """Health check endpoint for monitoring."""
    return jsonify({'status': 'healthy', 'service': 'Nucleotide Sequence Analysis'}), 200


# ── Error handlers ──────────────────────────────────────────────────────────────

@app.errorhandler(404)
def not_found(error):
    return jsonify({'error': 'Not found'}), 404


@app.errorhandler(500)
def server_error(error):
    return jsonify({'error': 'Internal server error'}), 500


# ── Main ────────────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    port = int(os.environ.get('PORT', 5000))
    app.run(host='0.0.0.0', port=port, debug=False)
