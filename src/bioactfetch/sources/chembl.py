"""ChEMBL REST adapter (https://www.ebi.ac.uk/chembl/api/data).

Author: Saba Iftkhar. Created 2026-12-11.

Live mode pages through /activity until page_meta.next is empty, so nothing is
truncated unless max_records is set. Fixture mode replays files written by
save_raw: activity__<TARGET>.json, assay__<TARGET>.json and
target_search__<QUERY>.json.

ChEMBL activity records do not carry the assay confidence score, so it is
fetched from /assay in batches. If a fixture directory has no assay file the
confidence_score column is left empty, and --min-confidence refuses to run
rather than pass every record.
"""

from __future__ import annotations

from pathlib import Path

from . import _http

BASE = "https://www.ebi.ac.uk/chembl/api/data"

_ACTIVITY_FIELDS = [
    "activity_id", "molecule_chembl_id", "target_chembl_id", "target_pref_name",
    "target_organism", "standard_type", "standard_relation", "standard_value",
    "standard_units", "pchembl_value", "assay_chembl_id", "assay_description",
    "assay_type", "document_chembl_id", "document_journal", "document_year", "data_validity_comment",
    "potential_duplicate", "canonical_smiles",
]


class ChemblClient:
    def __init__(self, fixtures: str | Path | None = None, save_raw: str | Path | None = None,
                 page_size: int = 1000):
        self.fixtures = Path(fixtures) if fixtures else None
        self.save_raw = Path(save_raw) if save_raw else None
        self.page_size = page_size

    # -- release ---------------------------------------------------------
    def release(self) -> str:
        if self.fixtures:
            return "fixture replay"
        try:
            st = _http.get_json(f"{BASE}/status.json")
            return str(st.get("chembl_db_version", "unknown"))
        except RuntimeError:
            return "unknown"

    # -- targets ---------------------------------------------------------
    def search_targets(self, query: str, kind: str = "protein_name") -> list[dict]:
        """Search by ChEMBL ID, UniProt accession, gene symbol or free text.

        The endpoint differs by kind: an accession is an exact filter on the
        target component, while a gene symbol or a name goes through the search
        endpoint, which is fuzzy and returns the matches ranked by ChEMBL.
        """
        name = f"target_search__{query}.json"
        if self.fixtures:
            payload = _http.load(self.fixtures, name)
        elif kind == "chembl_target_id":
            payload = self._targets_endpoint({"target_chembl_id": query.upper(),
                                              "limit": 20}, name)
        elif kind == "uniprot_accession":
            payload = self._targets_endpoint(
                {"target_components__accession": query.upper(), "limit": 20}, name)
        else:
            payload = _http.get_json(f"{BASE}/target/search.json", {"q": query, "limit": 50})
            _http.save(self.save_raw, name, payload)
        out = []
        for t in payload.get("targets", []):
            accs = [c.get("accession") for c in t.get("target_components", []) if c.get("accession")]
            out.append({
                "target_chembl_id": t.get("target_chembl_id"),
                "target_type": t.get("target_type"),
                "organism": t.get("organism"),
                "pref_name": t.get("pref_name"),
                "accessions": ",".join(accs),
            })
        return out

    def _targets_endpoint(self, params: dict, name: str) -> dict:
        payload = _http.get_json(f"{BASE}/target.json", params)
        _http.save(self.save_raw, name, payload)
        return payload

    def activity_count(self, target_chembl_id: str) -> int | None:
        """How many activity records ChEMBL holds for a target.

        Asks for one row and reads page_meta.total_count. Offline this counts
        the fixture, which is a slice rather than the database, so the number
        is the fixture's and is labelled as such by the caller.
        """
        if self.fixtures:
            try:
                payload = _http.load(self.fixtures, f"activity__{target_chembl_id}.json")
            except FileNotFoundError:
                return None
            return payload.get("page_meta", {}).get("total_count",
                                                    len(payload.get("activities", [])))
        try:
            payload = _http.get_json(f"{BASE}/activity.json",
                                     {"target_chembl_id": target_chembl_id, "limit": 1})
        except RuntimeError:
            return None
        return payload.get("page_meta", {}).get("total_count")

    def documents(self, document_ids: list[str]) -> dict[str, dict]:
        """Title, DOI, PubMed ID and journal for a set of ChEMBL document IDs.

        Fetched in batches from /document. Fields are read with .get, so a
        release that renames one leaves that column blank instead of failing
        the run: the document ID itself is what the dataset depends on.
        """
        name = "document.json"
        if self.fixtures:
            try:
                docs = _http.load(self.fixtures, name).get("documents", [])
            except FileNotFoundError:
                return {}
        else:
            docs = []
            for i in range(0, len(document_ids), 50):
                chunk = [d for d in document_ids[i:i + 50] if d]
                if not chunk:
                    continue
                payload = _http.get_json(f"{BASE}/document.json", {
                    "document_chembl_id__in": ",".join(chunk), "limit": 100})
                docs.extend(payload.get("documents", []))
            _http.save(self.save_raw, name, {"documents": docs})
        return {d.get("document_chembl_id"): d for d in docs if d.get("document_chembl_id")}

    # -- activities ------------------------------------------------------
    def _activities(self, target: str, types: list[str] | None, max_records: int | None):
        name = f"activity__{target}.json"
        if self.fixtures:
            return _http.load(self.fixtures, name).get("activities", [])
        params = {"target_chembl_id": target, "limit": self.page_size, "offset": 0,
                  "only": ",".join(_ACTIVITY_FIELDS)}
        if types:
            params["standard_type__in"] = ",".join(types)
        rows: list[dict] = []
        while True:
            payload = _http.get_json(f"{BASE}/activity.json", params)
            batch = payload.get("activities", [])
            rows.extend(batch)
            if max_records and len(rows) >= max_records:
                rows = rows[:max_records]
                break
            if not batch or not payload.get("page_meta", {}).get("next"):
                break
            params["offset"] += len(batch)
        _http.save(self.save_raw, name, {"activities": rows, "page_meta": {"total_count": len(rows)}})
        return rows

    def _confidence(self, target: str, assay_ids: list[str]) -> dict[str, int] | None:
        name = f"assay__{target}.json"
        if self.fixtures:
            try:
                assays = _http.load(self.fixtures, name).get("assays", [])
            except FileNotFoundError:
                return None
        else:
            assays = []
            for i in range(0, len(assay_ids), 200):
                chunk = assay_ids[i:i + 200]
                payload = _http.get_json(f"{BASE}/assay.json", {
                    "assay_chembl_id__in": ",".join(chunk), "limit": 1000,
                    "only": "assay_chembl_id,confidence_score"})
                assays.extend(payload.get("assays", []))
            _http.save(self.save_raw, name, {"assays": assays})
        return {a["assay_chembl_id"]: a.get("confidence_score") for a in assays}

    def fetch(self, target: str, types: list[str] | None = None,
              max_records: int | None = None) -> list[dict]:
        rows = self._activities(target, types, max_records)
        conf = self._confidence(target, sorted({r["assay_chembl_id"] for r in rows if r.get("assay_chembl_id")}))
        out = []
        for r in rows:
            out.append({
                "source": "ChEMBL",
                "activity_id": r.get("activity_id"),
                "molecule_id": r.get("molecule_chembl_id"),
                "target_id": r.get("target_chembl_id"),
                "target_name": r.get("target_pref_name"),
                "organism": r.get("target_organism"),
                "activity_type": r.get("standard_type"),
                "relation_raw": r.get("standard_relation"),
                "value": r.get("standard_value"),
                "units": r.get("standard_units"),
                "pchembl_value": r.get("pchembl_value"),
                "assay_id": r.get("assay_chembl_id"),
                "assay_type": r.get("assay_type"),
                "assay_description": r.get("assay_description"),
                "confidence_score": None if conf is None else conf.get(r.get("assay_chembl_id")),
                "document_id": r.get("document_chembl_id"),
                "journal": r.get("document_journal"),
                "year": r.get("document_year"),
                "data_validity_comment": r.get("data_validity_comment"),
                "potential_duplicate": r.get("potential_duplicate"),
                "smiles": r.get("canonical_smiles"),
            })
        return out
