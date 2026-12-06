# CS 466 - Fall 2026 - Final Project - DP alignment visualizer

## Intro

Name: Ryan A.

UID: ryana8@illinois.edu

### Abstract

A Proof-of-Concept esque project in demonstrating Global, Fitting and Local Alignment algorithms of sequences. Aims to help users understand the inner workings of the algorithms on a high level.

## Project

A backend-frontend architecture design to seperate the alignment algorithms and the UX aspect of the application. Can be containerized and deployed if required (as part of future work).

### Backend

Built using:
- FastAPI - endpoint construction
- Uvicorn - server deployment
- Matplotlib - for plotting traceback
- Biopython - to read Fasta of given sequence

#### To run the backend:
```sh
cd backend

<make python venv>

pip install -r reqs.txt

python api_endpoints.py
```

`api_endpoints.py` is the main backend file which utilizes other helper and alignment functions to send its results to the frontend.

In `api_endpoints.py`, you can set it to `reload` mode, or in `prod` mode by un-commenting respective line (must comment the other line).

```py
if __name__ == "__main__":
    uvicorn.run(
        "api_endpoints:app",
        host=HOST,
        port=PORT,
        reload=True    # reload - dev mode
        workers=2,     # prod mode
    )
```

#### File descriptions:

- `api_endpoints.py`
    - main backend file containing all endpoints to be used by the frontend
- `config.py`
    - contains main configurable variable to be used by other python-scripts
- `alignment.py`
    - has the basic alignment algorithms
- `utils.py`
    - traceback functions for respective algorithms are present. Other useful functions (such as default scoring matrix and sequence character checker) are present here
- `read_fasta.py`
    - using NIH-nucleotide database (https://www.ncbi.nlm.nih.gov/nuccore) URL or accession number, to read the sequence FASTA reads (to set max_length read value at `config.py`).
- `plot_local_fasta.py`
    - only for FASTA sequence reads, to plot the traceback instead of the entire alignment table with values and pointers.
- `testing_api.py`
    - temporary file to test the endpoints

### Frontend

No frameworks were used. Completely generated using free-version of ChatGPT.

#### File descriptions:

- `index.html`
    - For simple user sequence input and perform the alignment algorithms. Set `const BASE_URL = "http://localhost:8080";` to respective backend base-url.
- `fasta.html`
    - To provide the nucleotide database (https://www.ncbi.nlm.nih.gov/nuccore) URL-link or accession number to get the traceback plotting