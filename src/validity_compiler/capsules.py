#!/usr/bin/env python3
"""Module 2/6: Versioned Bio-Capsule Registry & Persistence Manager.

Each compiled Bio-Capsule stores:
  - capsule_id & version
  - structural_regime (independent_2group | paired_block | estimable_covariate | collapse_then_de)
  - applicability_contract (exact structural preconditions + confirmed semantic role requirements)
  - execution_template (locked R template path + SHA-256 + parameterized formula/collapse rules)
  - semantic_role_bindings (verified column-name -> role rules with study-evidence provenance)
  - verification_receipt (internal contract + metamorphic + historical regression pass evidence)
  - capacity cap K_max = 4 (explicitly tagged as capacity_limit, NEVER scientific unidentifiability)
"""

from __future__ import annotations

import copy
import hashlib
import json
import pathlib
from typing import Any

DEFAULT_K_MAX = 4


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class CapsuleRegistry:
    """Manages versioned, applicability-bound Bio-Capsules with explicit reset/persistence policies."""

    def __init__(self, registry_dir: pathlib.Path, k_max: int = DEFAULT_K_MAX):
        self.registry_dir = pathlib.Path(registry_dir)
        self.registry_dir.mkdir(parents=True, exist_ok=True)
        self.k_max = k_max
        self.state_file = self.registry_dir / "registry_state.json"
        self.state: dict[str, Any] = self._load_or_init()

    def _load_or_init(self) -> dict[str, Any]:
        if self.state_file.exists():
            return json.loads(self.state_file.read_text(encoding="utf-8"))
        return {
            "schema": "bioseeki-capsule-registry/1",
            "k_max": self.k_max,
            "capsules": [],
            "semantic_mappings": [],  # Verified column-role bindings scoped by context signature
            "history_tasks": [],      # Internal verified history tasks for regression replay (NO hidden referee labels)
        }

    def save(self) -> None:
        self.state_file.write_text(json.dumps(self.state, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    def snapshot_copy(self) -> dict[str, Any]:
        return copy.deepcopy(self.state)

    def restore_snapshot(self, snap: dict[str, Any], persist: bool = True) -> None:
        self.state = copy.deepcopy(snap)
        if persist:
            self.save()

    @property
    def capsules(self) -> list[dict[str, Any]]:
        return self.state["capsules"]

    @property
    def history_tasks(self) -> list[dict[str, Any]]:
        return self.state["history_tasks"]

    def can_admit_new_capsule(self) -> tuple[bool, str]:
        if len(self.capsules) >= self.k_max:
            return False, f"capacity_limit_reached(k_max={self.k_max})"
        return True, "ok"

    def admit_capsule(self, capsule: dict[str, Any], persist: bool = True) -> dict[str, Any]:
        ok, reason = self.can_admit_new_capsule()
        if not ok:
            raise RuntimeError(reason)
        if not capsule.get("verification_receipt", {}).get("all_passed", False):
            raise ValueError("Refusing to admit unverified Bio-Capsule")
        self.state["capsules"].append(capsule)
        if persist:
            self.save()
        return capsule

    def record_history_task(self, task_entry: dict[str, Any], persist: bool = True) -> None:
        # Deduplicate by case_id
        self.state["history_tasks"] = [
            t for t in self.state["history_tasks"] if t.get("case_id") != task_entry.get("case_id")
        ]
        self.state["history_tasks"].append(task_entry)
        if persist:
            self.save()

    def register_semantic_mapping(self, mapping: dict[str, Any], persist: bool = True) -> None:
        # Store verified column-to-role mapping ONLY when backed by explicit context evidence
        if not mapping.get("evidence_quote"):
            raise ValueError("Semantic role mapping requires explicit evidence quote")
        self.state["semantic_mappings"].append(mapping)
        if persist:
            self.save()

    def find_matching_capsule(self, regime: str) -> dict[str, Any] | None:
        for cap in self.capsules:
            if cap.get("structural_regime") == regime and cap.get("status") == "active":
                return cap
        return None
