import requests

from config import HOST, PORT, alphabets

base_url = f"http://{HOST}:{PORT}"


def test_global(short: str, reference: str, sigma: list = None, scoring: dict = None):

    payload = {
        "short": short,
        "reference": reference,
        "sigma": sigma,
        "scoring": scoring
    }

    response = requests.post(f"{base_url}/align/global", json=payload)

    print("Status:", response.status_code)

    result = response.json()

    if response.status_code != 200:
        print("Error:", result.get("detail", result.get("message", "Unknown error")))
        return

    print("Score:", result["score"])
    print("Alignment:")
    print(result["alignment"])
    print("Pointers:")
    print(result["pointers"])

#========================================================

def test_fitting(short: str, reference: str, sigma: list = None, scoring: dict = None):

    payload = {
        "short": short,
        "reference": reference,
        "sigma": sigma,
        "scoring": scoring
    }

    response = requests.post(f"{base_url}/align/fitting", json=payload)

    print("Status:", response.status_code)

    result = response.json()

    if response.status_code != 200:
        print("Error:", result.get("detail", result.get("message", "Unknown error")))
        return

    print("Score:", result["score"])
    print("Alignment:")
    print(result["alignment"])
    print("Pointers:")
    print(result["pointers"])
    print("End position:", result["optimal_j"])

#========================================================

def test_local(short: str, reference: str, sigma: list = None, scoring: dict = None):

    payload = {
        "short": short,
        "reference": reference,
        "sigma": sigma,
        "scoring": scoring
    }

    response = requests.post(f"{base_url}/align/local", json=payload)

    print("Status:", response.status_code)

    result = response.json()

    if response.status_code != 200:
        print("Error:", result.get("detail", result.get("message", "Unknown error")))
        return

    print("Score:", result["score"])
    print("Alignment:")
    print(result["alignment"])
    print("Initial positions:", result["init_positions"])
    print("Pointers:")
    print(result["pointers"])

#========================================================

# test_global(short="ACGT", reference="ACTGT", sigma=None, scoring=None)
test_fitting(short="ACGT", reference="ACTGTTTTTCGCGATTTAGCGATGCACGTTTTGTGCTA", sigma=None, scoring=None)
# test_local(short="BIOLGIA", reference="AOILGAI", sigma=alphabets, scoring=None)
# test_local(short="AAAA", reference="AAAAAA", sigma=alphabets, scoring=None)