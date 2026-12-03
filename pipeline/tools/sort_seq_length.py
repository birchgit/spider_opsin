
from Bio import SeqIO

def sort_fasta_by_length(input_fasta_path, output_fasta_path, descending=True):
    """
        Sorts a FASTA file by sequence length using Biopython.

        Parameters:
            input_fasta_path (str): Path to input FASTA file
            output_fasta_path (str): Path to write sorted FASTA file
            descending (bool): If True, sort from longest to shortest (default: True)
        """

    records = list(SeqIO.parse(input_fasta_path, "fasta"))
    records_sorted = sorted(records, key=lambda r: len(r.seq), reverse=descending)
    SeqIO.write(records_sorted, output_fasta_path, "fasta")


if __name__ == "__main__":
    sort_fasta_by_length(
        input_fasta_path="../04_reciprocal_blast/batch_1/SRR1365089.fasta",
        output_fasta_path="../test_outputs/05_deduplication/SRR1365089_sorted.fasta"
    )