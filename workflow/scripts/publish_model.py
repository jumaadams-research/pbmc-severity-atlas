"""Publish the trained reference model.

Hugging Face Hub:  HF_TOKEN=... python workflow/scripts/publish_model.py hf <user>/<repo> [results/reference_model]
Zenodo bundle:     python workflow/scripts/publish_model.py zenodo  [results/reference_model]
                   -> results/reference_model.tar.gz + .zenodo.json; upload both at zenodo.org/deposit
                      (or connect the GitHub repo to Zenodo and cut a release to get a DOI).
"""
import json
import os
import sys
import tarfile
from pathlib import Path


def to_hf(repo_id: str, model_dir: Path) -> None:
    from huggingface_hub import HfApi
    api = HfApi(token=os.environ["HF_TOKEN"])
    api.create_repo(repo_id, exist_ok=True, repo_type="model")
    api.upload_folder(folder_path=str(model_dir), repo_id=repo_id, repo_type="model",
                      commit_message="Upload scANVI reference model")
    print(f"https://huggingface.co/{repo_id}")


def to_zenodo(model_dir: Path) -> None:
    tar = model_dir.with_suffix(".tar.gz")
    with tarfile.open(tar, "w:gz") as t:
        t.add(model_dir, arcname=model_dir.name)
    meta = {"title": "PBMC severity atlas: scANVI reference model", "upload_type": "software",
            "description": (model_dir / "README.md").read_text()[:5000], "license": "cc-by-4.0",
            "creators": [{"name": "Awiti, Juma Adams", "orcid": "0009-0001-4548-2758"}],
            "keywords": ["single-cell", "scANVI", "scArches", "PBMC", "reference atlas"]}
    (model_dir.parent / ".zenodo.json").write_text(json.dumps(meta, indent=2))
    print(f"Wrote {tar} and {model_dir.parent / '.zenodo.json'}")


if __name__ == "__main__":
    target = sys.argv[1]
    if target == "hf":
        to_hf(sys.argv[2], Path(sys.argv[3] if len(sys.argv) > 3 else "results/reference_model"))
    else:
        to_zenodo(Path(sys.argv[2] if len(sys.argv) > 2 else "results/reference_model"))
