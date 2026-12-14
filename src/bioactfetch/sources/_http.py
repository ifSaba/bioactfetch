"""Shared HTTP helper: retries, a polite delay, and optional saving of raw responses.

Author: Saba Iftkhar. Created 2026-12-11.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import requests

USER_AGENT = "bioactfetch/0.1 (+https://github.com)"


def get_json(url: str, params: dict | None = None, retries: int = 3, delay: float = 0.25,
             timeout: float = 60.0):
    last = None
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=timeout,
                             headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            if r.status_code in (429, 500, 502, 503, 504):
                last = requests.HTTPError(f"{r.status_code} from {r.url}")
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            time.sleep(delay)
            return r.json()
        except requests.ConnectionError as e:
            last = e
            time.sleep(2 ** attempt)
    raise RuntimeError(
        f"could not reach {url} after {retries} attempts ({type(last).__name__}: "
        f"{last}). Check the connection and any proxy, or work offline with "
        "--fixtures. `bioactfetch doctor --online` tests this host on its own.")


def save(directory: Path | None, name: str, payload) -> None:
    if directory is None:
        return
    directory.mkdir(parents=True, exist_ok=True)
    (directory / name).write_text(json.dumps(payload, indent=1))


def load(directory: Path, name: str):
    f = directory / name
    if not f.exists():
        raise FileNotFoundError(f"no fixture {f}")
    return json.loads(f.read_text())
