import os
import time
import requests
from concurrent.futures import ThreadPoolExecutor, as_completed


# ============================================================
# SETTINGS
# ============================================================

OUTPUT_DIR = "BiGG"
MAX_WORKERS = 10
RETRIES = 5
TIMEOUT = 60

API_URL = "http://bigg.ucsd.edu/api/v2/models"
MODEL_URL = "http://bigg.ucsd.edu/static/models/{}.xml"

os.makedirs(OUTPUT_DIR, exist_ok=True)


# ============================================================
# GET ALL BiGG MODEL IDs
# ============================================================

print("Getting BiGG model list...")

response = requests.get(API_URL, timeout=TIMEOUT)
response.raise_for_status()

data = response.json()

models = data["results"]

print("Number of models found:", len(models))


# ============================================================
# DOWNLOAD ONE REAL SBML/XML MODEL
# ============================================================

def download_model(model):

    model_id = model["bigg_id"]

    filename = os.path.join(
        OUTPUT_DIR,
        model_id + ".xml"
    )

    # Skip existing valid files
    if os.path.exists(filename):

        if os.path.getsize(filename) > 1000:

            try:
                with open(filename, "rb") as f:
                    first_bytes = f.read(500)

                if b"<sbml" in first_bytes:
                    return model_id, "SKIPPED"

            except Exception:
                pass

    url = MODEL_URL.format(model_id)

    for attempt in range(RETRIES):

        try:

            r = requests.get(
                url,
                timeout=TIMEOUT
            )

            r.raise_for_status()

            content = r.content

            # ------------------------------------------------
            # VERIFY THAT THIS IS REALLY XML/SBML
            # ------------------------------------------------

            first_bytes = content[:1000]

            if b"<sbml" not in first_bytes:

                # Sometimes XML declaration occurs first,
                # so inspect more of the file
                if b"<sbml" not in content[:10000]:

                    # Do NOT save JSON pretending to be XML
                    if b'"metabolites"' in content[:10000]:
                        raise ValueError(
                            "Received JSON instead of SBML/XML"
                        )

                    raise ValueError(
                        "Downloaded file is not SBML/XML"
                    )

            # ------------------------------------------------
            # SAVE REAL XML
            # ------------------------------------------------

            with open(filename, "wb") as f:
                f.write(content)

            return model_id, "DOWNLOADED"

        except Exception as e:

            print(
                f"Retry {attempt + 1}/{RETRIES}: "
                f"{model_id} -> {e}"
            )

            if attempt < RETRIES - 1:
                time.sleep(2 ** attempt)

            else:
                return model_id, f"FAILED: {e}"


# ============================================================
# DOWNLOAD EVERYTHING
# ============================================================

total = len(models)

downloaded = 0
skipped = 0
failed = []

print("\nStarting SBML/XML downloads...\n")

with ThreadPoolExecutor(
    max_workers=MAX_WORKERS
) as executor:

    futures = {
        executor.submit(download_model, model):
        model["bigg_id"]

        for model in models
    }

    for number, future in enumerate(
        as_completed(futures),
        start=1
    ):

        model_id, result = future.result()

        if result == "DOWNLOADED":

            downloaded += 1

            print(
                f"[{number}/{total}] "
                f"{model_id}.xml -> DOWNLOADED"
            )

        elif result == "SKIPPED":

            skipped += 1

            print(
                f"[{number}/{total}] "
                f"{model_id}.xml -> ALREADY EXISTS"
            )

        else:

            failed.append(
                f"{model_id}\t{result}"
            )

            print(
                f"[{number}/{total}] "
                f"{model_id}.xml -> {result}"
            )


# ============================================================
# SAVE FAILURES
# ============================================================

failed_file = os.path.join(
    OUTPUT_DIR,
    "FAILED_MODELS.txt"
)

with open(
    failed_file,
    "w",
    encoding="utf-8"
) as f:

    for line in failed:
        f.write(line + "\n")


# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" + "=" * 60)
print("BiGG SBML/XML DOWNLOAD COMPLETE")
print("=" * 60)

print("Total models:     ", total)
print("Downloaded:       ", downloaded)
print("Already present:  ", skipped)
print("Failed:           ", len(failed))

print("\nOutput directory:")
print(os.path.abspath(OUTPUT_DIR))

print("\nFailure log:")
print(os.path.abspath(failed_file))