from alignment import get_default_scoring, global_align, fitting_align, local_align
from alignment import global_align_affine, fitting_align_affine, local_align_affine
from config import UP, LEFT, TOPLEFT, ORIGIN, HOST, PORT
from plot_local_fasta import plot_optimal_local_traceback
from read_fasta import read_sequence
import utils

from pydantic import BaseModel
from fastapi import FastAPI
from fastapi import HTTPException
from fastapi.middleware.cors import CORSMiddleware
import uvicorn

import io
import base64
import matplotlib.pyplot as plt

app = FastAPI()

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],  # Development only
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

#==========================================

# V = "AGGGTCCCAAGCT"
# W = "AGGTCGTACCCGATATGGCTAAAAAAACGTGATGCTGA"

# score, alignment, pointers = global_align(
#     v = V,
#     w = W,
#     delta = get_default_scoring(keys),
#     _print = False
# )

# print(score)
# print()
# print(alignment)
# print("\n---------------\n")

# for i in range(len(pointers)):
#     for j in range(len(pointers[0])):

#         if pointers[i][j] == ORIGIN:
#             print("_O", end=" ")
#         elif pointers[i][j] == LEFT:
#             print("LE", end=" ")
#         elif pointers[i][j] == UP:
#             print("UP", end=" ")
#         elif pointers[i][j] == TOPLEFT:
#             print("TL", end=" ")
#     print("\n")

# print("\n")

#==========================================

@app.get("/")
async def root():
    return {"message": "Hello World"}

#==========================================

class alignment_req(BaseModel):
    short: str | None = None
    reference: str | None = None
    sigma: list[str] | None = None
    scoring: dict | None = None

class traceback_req(BaseModel):
    short: str
    reference: str
    i: int
    j: int
    sigma: list[str] | None = None
    scoring: dict | None = None

class fasta_alignment_req(BaseModel):
    read1: str
    read2: str
    sigma: list[str] | None = None
    scoring: dict | None = None

class affine_alignment_req(alignment_req):
    gap_open: float
    gap_extend: float


class affine_traceback_req(traceback_req):
    gap_open: float
    gap_extend: float
    state: str

#==========================================
#           UTILS
#==========================================

def prepare_traceback_input(req):
    V = req.short
    W = req.reference

    keys = req.sigma if req.sigma is not None else utils.keys

    if not utils.has_valid_chars(V, chars=keys) or not utils.has_valid_chars(W, chars=keys):
        raise HTTPException(
            status_code=400,
            detail="Short and/or Reference contains invalid characters"
        )

    delta = (
        req.scoring
        if req.scoring is not None
        else get_default_scoring(list_of_chars=list(keys))
    )

    return V, W, delta

#=============================================

@app.post("/get_default_scoring")
async def get_default_scoring(req: alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )
    
    #------------------------------------------

    keys = req.sigma if req.sigma is not None else utils.keys

    return utils.get_default_scoring(list_of_chars=keys)

#==========================================
#           GLOBAL
#==========================================

@app.post("/align/global")
async def get_global(req: alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )

    #------------------------------------------

    V = req.short
    W = req.reference
    keys = None
    delta = None

    #---------------- checks --------------------------

    keys = req.sigma if req.sigma is not None else utils.keys

    if req.scoring is None:
        delta = get_default_scoring(list_of_chars=keys) 
    else:
        delta = req.scoring

    if not utils.has_valid_chars(V, chars=keys) or not utils.has_valid_chars(W, chars=keys):
        raise HTTPException(
            status_code=400,
            detail="Short and/or Reference contains invalid characters"
        )

    #------------------------------------------

    score, alignment, pointers, M = global_align(
        v = V,
        w = W,
        delta = delta,
        _print = False
    )

    return  {
        "algorithm": "global",
        "short": V,
        "reference": W,
        "score": score,
        "alignment": alignment,
        "pointers": utils.parse_pointers(pointers=pointers),
        "dp_matrix": M
    }

#==========================================

@app.post("/align/global/traceback")
async def global_traceback(req: traceback_req):

    V, W, delta = prepare_traceback_input(req)

    i, j = req.i, req.j

    if not (0 <= i <= len(V) and 0 <= j <= len(W)):
        raise HTTPException(
            status_code=400,
            detail="Invalid traceback coordinates"
        )

    score, _, pointers, M = global_align(V, W, delta)

    alignment = utils.traceback_global(
        V, W, pointers,
        init_i=i,
        init_j=j
    )

    return {
        "algorithm": "global",
        "i": i,
        "j": j,
        "score": M[i][j],
        "alignment": alignment
    }

#==========================================
#           FITTING
#==========================================

@app.post("/align/fitting")
async def get_fitting(req: alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )

    #------------------------------------------

    V = req.short
    W = req.reference
    keys = None
    delta = None

    #---------------- checks --------------------------

    keys = req.sigma if req.sigma is not None else utils.keys

    if req.scoring is None:
        delta = get_default_scoring(list_of_chars=keys)
    else:
        delta = req.scoring

    if not utils.has_valid_chars(V, chars=keys) or not utils.has_valid_chars(W, chars=keys):
        raise HTTPException(
            status_code=400,
            detail="Short and/or Reference contains invalid characters"
        )

    #------------------------------------------

    score, alignment, pointers, end_j, M = fitting_align(
        short = V,
        reference = W,
        delta = delta,
    )

    return  {
        "algorithm": "fitting",
        "short": V,
        "reference": W,
        "score": score,
        "optimal_j": end_j,
        "alignment": alignment,
        "pointers": utils.parse_pointers(pointers=pointers),
        "dp_matrix": M
    }

#==========================================

@app.post("/align/fitting/traceback")
async def fitting_traceback(req: traceback_req):

    V, W, delta = prepare_traceback_input(req)

    i, j = req.i, req.j

    if i != len(V) or not (0 <= j <= len(W)):
        raise HTTPException(
            status_code=400,
            detail="Fitting traceback must start from a cell in the last row"
        )

    score, _, pointers, end_j, M = fitting_align(V, W, delta)

    alignment = utils.traceback_fitting(
        V, W, M, j, pointers
    )

    return {
        "algorithm": "fitting",
        "i": i,
        "j": j,
        "score": M[i][j],
        "alignment": alignment
    }

    

#==========================================
#           LOCAL
#==========================================

@app.post("/align/local")
async def get_local(req: alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )

    #------------------------------------------

    V = req.short
    W = req.reference
    keys = None
    delta = None

    #---------------- checks --------------------------

    if req.sigma is None:
        keys = utils.keys
    else:
        keys = req.sigma

    print(keys)

    if req.scoring is None:
        delta = get_default_scoring(list_of_chars=keys)
    else:
        delta = req.scoring

    if not utils.has_valid_chars(V, chars=keys) or not utils.has_valid_chars(W, chars=keys):
        raise HTTPException(
            status_code=400,
            detail="Short and/or Reference contains invalid characters"
        )

    #------------------------------------------

    score, alignment, pointers, init_positions, M = local_align(
        v = V,
        w = W,
        delta = delta,
    )

    return  {
        "algorithm": "local",
        "short": V,
        "reference": W,
        "score": score,
        "init_positions": init_positions,
        "alignments": alignment,
        "pointers": utils.parse_pointers_local(pointers=pointers),
        "dp_matrix": M
    }

#=====================================

@app.post("/align/local/traceback")
async def local_traceback(req: traceback_req):

    V, W, delta = prepare_traceback_input(req)

    i, j = req.i, req.j

    if not (0 <= i <= len(V) and 0 <= j <= len(W)):
        raise HTTPException(
            status_code=400,
            detail="Invalid traceback coordinates"
        )

    score, _, pointers, init_positions, M = local_align(V, W, delta)

    if M[i][j] == 0:
        raise HTTPException(
            status_code=400,
            detail="Cannot traceback from a zero-score cell"
        )

    alignments = utils.traceback_local_all(
        V, W, M, i, j, pointers
    )

    alignments = list(dict.fromkeys(alignments))

    return {
        "algorithm": "local",
        "i": i,
        "j": j,
        "score": M[i][j],
        "alignments": alignments
    }

#==========================================
#           GLOBAL AFFINE
#==========================================

@app.post("/align/global/affine")
async def get_global_affine(req: affine_alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )

    V, W, delta = utils.prepare_affine_input(req)

    score, alignments, matrices, pointers, end_states = global_align_affine(
        v=V,
        w=W,
        delta=delta,
        gap_open=req.gap_open,
        gap_extend=req.gap_extend
    )

    return {
        "algorithm": "global_affine",
        "short": V,
        "reference": W,
        "score": score,
        "alignments": alignments,
        "end_states": end_states,
        "pointers": pointers,
        "dp_matrices": utils.json_safe_matrices(matrices)
    }


#==========================================

@app.post("/align/global/affine/traceback")
async def global_affine_traceback(req: affine_traceback_req):

    V, W, delta = utils.prepare_affine_input(req)

    i, j, state = req.i, req.j, req.state

    utils.validate_affine_state(state)

    if not (0 <= i <= len(V) and 0 <= j <= len(W)):
        raise HTTPException(
            status_code=400,
            detail="Invalid traceback coordinates"
        )

    score, _, matrices, pointers, _ = global_align_affine(
        V, W, delta,
        req.gap_open,
        req.gap_extend
    )

    cell_score = matrices[state][i][j]

    if cell_score == float("-inf"):
        raise HTTPException(
            status_code=400,
            detail="Cannot traceback from an unreachable DP state"
        )

    alignments = utils.traceback_gap_affine_from_cell(
        V, W,
        matrices, pointers,
        i, j, state,
        mode="global"
    )

    return {
        "algorithm": "global_affine",
        "i": i,
        "j": j,
        "state": state,
        "score": cell_score,
        "alignments": alignments
    }

#==========================================
#           FITTING AFFINE
#==========================================

@app.post("/align/fitting/affine")
async def get_fitting_affine(req: affine_alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )

    V, W, delta = utils.prepare_affine_input(req)

    score, alignments, matrices, pointers, end_positions = \
        fitting_align_affine(
            v=V,
            w=W,
            delta=delta,
            gap_open=req.gap_open,
            gap_extend=req.gap_extend
        )

    optimal_j = sorted(set(
        j for i, j, state in end_positions
    ))

    return {
        "algorithm": "fitting_affine",
        "short": V,
        "reference": W,
        "score": score,
        "optimal_j": optimal_j,
        "end_positions": [
            {"i": i, "j": j, "state": state}
            for i, j, state in end_positions
        ],
        "alignments": alignments,
        "pointers": pointers,
        "dp_matrices": utils.json_safe_matrices(matrices)
    }


#==========================================

@app.post("/align/fitting/affine/traceback")
async def fitting_affine_traceback(req: affine_traceback_req):

    V, W, delta = utils.prepare_affine_input(req)

    i, j, state = req.i, req.j, req.state

    utils.validate_affine_state(state)

    if i != len(V) or not (0 <= j <= len(W)):
        raise HTTPException(
            status_code=400,
            detail="Fitting traceback must start from a cell in the last row"
        )

    score, _, matrices, pointers, _ = fitting_align_affine(
        V, W, delta,
        req.gap_open,
        req.gap_extend
    )

    cell_score = matrices[state][i][j]

    if cell_score == float("-inf"):
        raise HTTPException(
            status_code=400,
            detail="Cannot traceback from an unreachable DP state"
        )

    alignments = utils.traceback_gap_affine_from_cell(
        V, W,
        matrices, pointers,
        i, j, state,
        mode="fitting"
    )

    return {
        "algorithm": "fitting_affine",
        "i": i,
        "j": j,
        "state": state,
        "score": cell_score,
        "alignments": alignments
    }

#==========================================
#           LOCAL AFFINE
#==========================================

@app.post("/align/local/affine")
async def get_local_affine(req: affine_alignment_req | None = None):

    if req is None:
        raise HTTPException(
            status_code=400,
            detail="No body sent"
        )

    V, W, delta = utils.prepare_affine_input(req)

    score, alignments, matrices, pointers, end_positions = \
        local_align_affine(
            v=V,
            w=W,
            delta=delta,
            gap_open=req.gap_open,
            gap_extend=req.gap_extend
        )

    return {
        "algorithm": "local_affine",
        "short": V,
        "reference": W,
        "score": score,
        "end_positions": [
            {"i": i, "j": j, "state": state}
            for i, j, state in end_positions
        ],
        "alignments": alignments,
        "pointers": pointers,
        "dp_matrices": utils.json_safe_matrices(matrices)
    }


#==========================================

@app.post("/align/local/affine/traceback")
async def local_affine_traceback(req: affine_traceback_req):

    V, W, delta = utils.prepare_affine_input(req)

    i, j, state = req.i, req.j, req.state

    utils.validate_affine_state(state)

    if not (0 <= i <= len(V) and 0 <= j <= len(W)):
        raise HTTPException(
            status_code=400,
            detail="Invalid traceback coordinates"
        )

    score, _, matrices, pointers, _ = local_align_affine(
        V, W, delta,
        req.gap_open,
        req.gap_extend
    )

    cell_score = matrices[state][i][j]

    if cell_score <= 0:
        raise HTTPException(
            status_code=400,
            detail="Cannot traceback from a zero-score cell"
        )

    alignments = utils.traceback_gap_affine_from_cell(
        V, W,
        matrices, pointers,
        i, j, state,
        mode="local"
    )

    return {
        "algorithm": "local_affine",
        "i": i,
        "j": j,
        "state": state,
        "score": cell_score,
        "alignments": alignments
    }

#==========================================
#           LOCAL - FASTA
#==========================================

@app.post("/align/local/fasta")
def local_fasta_alignment(req: fasta_alignment_req):

    try:
        # Retrieve sequences
        V = read_sequence(req.read1)
        W = read_sequence(req.read2)

        # Prepare scoring
        keys = req.sigma if req.sigma is not None else utils.keys
        delta = (
            req.scoring
            if req.scoring is not None
            else utils.get_default_scoring(list_of_chars=list(keys))
        )

        # Validate sequences
        if not utils.has_valid_chars(V, chars=keys) or \
           not utils.has_valid_chars(W, chars=keys):
            raise HTTPException(
                status_code=400,
                detail="Sequences contain invalid characters"
            )

        # Perform local alignment
        score, alignments, pointers, init_positions, M = local_align(
            V, W, delta
        )

        # Plot only the optimal traceback path(s)
        fig = plot_optimal_local_traceback(
            V, W, M, pointers, init_positions
        )

        # Save image in memory
        buffer = io.BytesIO()
        fig.savefig(
            buffer,
            format="png",
            bbox_inches="tight",
            dpi=150
        )
        plt.close(fig)

        buffer.seek(0)

        # Encode image
        image_base64 = base64.b64encode(
            buffer.getvalue()
        ).decode("utf-8")

        return {
            "score": score,
            "image": image_base64
        }

    except HTTPException:
        raise

    except Exception as e:
        raise HTTPException(
            status_code=500,
            detail=str(e)
        )

#==========================================

if __name__ == "__main__":
    uvicorn.run(
        "api_endpoints:app",
        host=HOST,
        port=PORT,
        reload=True
        # workers=2,
    )