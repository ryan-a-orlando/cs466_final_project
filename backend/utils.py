from config import LEFT, UP, TOPLEFT, ORIGIN, keys

def traceback_global(v, w, pointers, init_i=None, init_j=None):
    i = len(v) if init_i is None else init_i
    j = len(w) if init_j is None else init_j

    new_v = []
    new_w = []

    while i > 0 or j > 0:
        di, dj = pointers[i][j]

        if (di, dj) == LEFT:
            new_v.append('-')
            new_w.append(w[j-1])
        elif (di, dj) == UP:
            new_v.append(v[i-1])
            new_w.append('-')
        elif (di, dj) == TOPLEFT:
            new_v.append(v[i-1])
            new_w.append(w[j-1])

        i, j = i + di, j + dj

    return ''.join(new_v[::-1]) + '\n' + ''.join(new_w[::-1])

#------------------------------------------------------

def traceback_fitting(v, w, M, init_j, pointers):
    i, j = len(v), init_j
    new_v = []
    new_w = []
    while True:
        di, dj = pointers[i][j]
        if (di,dj) == LEFT:
            new_v.append('-')
            new_w.append(w[j-1])
        elif (di,dj) == UP:
            new_v.append(v[i-1])
            new_w.append('-')
        elif (di,dj) == TOPLEFT:
            new_v.append(v[i-1])
            new_w.append(w[j-1])
        i, j = i + di, j + dj
        if (i <= 0):
            break
    return ''.join(new_v[::-1]) + '\n'+''.join(new_w[::-1])

#------------------------------------------------------

def traceback_local(v, w, M, init_i, init_j, pointers):
    i,j = init_i, init_j
    new_v = []
    new_w = []
    while True:
        di, dj = pointers[i][j]
        if (di,dj) == LEFT:
            new_v.append('-')
            new_w.append(w[j-1])
        elif (di,dj) == UP:
            new_v.append(v[i-1])
            new_w.append('-')
        elif (di,dj) == TOPLEFT:
            new_v.append(v[i-1])
            new_w.append(w[j-1])
        i, j = i + di, j + dj
        if (M[i][j] == 0):
            break
    return ''.join(new_v[::-1]) + '\n'+''.join(new_w[::-1])

#------------------------------------------------------

def traceback_local_all(v, w, M, init_i, init_j, pointers):
    """
    Returns all possible optimal local alignments
    starting from a given maximum-scoring endpoint.
    """

    results = []

    def backtrack(i, j, aligned_v, aligned_w):

        # Stop when we reach a zero-score cell
        if M[i][j] == 0:
            alignment = (
                ''.join(aligned_v[::-1])
                + '\n'
                + ''.join(aligned_w[::-1])
            )

            results.append(alignment)
            return

        for di, dj in pointers[i][j]:

            if (di, dj) == LEFT:
                backtrack(
                    i,
                    j-1,
                    aligned_v + ['-'],
                    aligned_w + [w[j-1]]
                )

            elif (di, dj) == UP:
                backtrack(
                    i-1,
                    j,
                    aligned_v + [v[i-1]],
                    aligned_w + ['-']
                )

            elif (di, dj) == TOPLEFT:
                backtrack(
                    i-1,
                    j-1,
                    aligned_v + [v[i-1]],
                    aligned_w + [w[j-1]]
                )

    backtrack(init_i, init_j, [], [])

    return results

#------------------------------------------------------

def get_default_scoring(list_of_chars: list = keys):

    if '-' not in list_of_chars:
        list_of_chars.append('-')

    delta = {}
    for i in range(len(list_of_chars)):
        delta[list_of_chars[i]] = {k : v for (k,v) in zip(list_of_chars, 
                                                          [1 if list_of_chars[i] == list_of_chars[j]  
                                                           else -1 for j in range(len(list_of_chars))])}
    return delta

#------------------------------------------------------

def has_valid_chars(s: str, chars:list = keys):
    return all(char in chars for char in s)

#------------------------------------------------------

def parse_pointers(pointers: list):
    pointer_map = {
        ORIGIN: "_O",
        LEFT: "LE",
        UP: "UP",
        TOPLEFT: "TL"
    }

    return [
        [pointer_map.get(cell, "") for cell in row]
        for row in pointers
    ]

#------------------------------------------------------

def parse_pointers_local(pointers):

    pointer_map = {
        ORIGIN: "_O",
        LEFT: "LE",
        UP: "UP",
        TOPLEFT: "TL"
    }

    return [
        [
            [pointer_map[p] for p in cell]
            for cell in row
        ]
        for row in pointers
    ]