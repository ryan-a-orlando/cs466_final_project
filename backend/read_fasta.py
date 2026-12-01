import re
from Bio import Entrez, SeqIO
from config import EMAIL, max_length

Entrez.email = EMAIL

def read_sequence(source, max_length=max_length):
    """
    Read a nucleotide sequence from an NCBI URL or accession ID.

    Parameters:
        source: NCBI nuccore URL or accession ID.
        limit: Maximum number of bases to retrieve (None = all).

    Returns:
        str: DNA/RNA sequence.
    """

    print("\n==============\nReading Fasta\n==============\n")

    # Extract accession ID if a URL was provided
    match = re.search(r"/nuccore/([^/?]+)", source)

    accession = match.group(1) if match else source.strip()

    kwargs = {
        "db": "nuccore",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text"
    }

    # Retrieve only the requested number of bases
    if max_length is not None:
        if max_length <= 0:
            raise ValueError("limit must be a positive integer")
        kwargs["seq_start"] = 1
        kwargs["seq_stop"] = max_length

    with Entrez.efetch(**kwargs) as handle:
        record = SeqIO.read(handle, "fasta")

    print("\n==============\nReading successfull\n==============\n")

    return str(record.seq)


# url = "https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1/"
# url = "https://www.ncbi.nlm.nih.gov/nuccore/JBFSEQ010000001.1"
# print(read_sequence(url, max_length=100000))