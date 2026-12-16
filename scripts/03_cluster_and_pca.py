#!/usr/bin/env python3
"""Stage 3 Step 3: Pocket PCA projection and per-model conformational clustering.

Performs:
  1. Unified PCA on rigid-core-aligned extended pocket (Pocket 5.0A U Loop2 U Loop3)
     backbone (N, CA, C, O) coordinates across all valid conformations + 1HKA & 3IP0 controls.
  2. Per-model clustering (alternating K-Medoids or average-linkage Hierarchical) on the
     symmetry-aware, core-aligned Pocket Motif heavy-atom RMSD matrix to identify
     dominant conformational clusters, populations (%), and exact cluster medoids.

Outputs:
  - results/clustering/pca_projection.csv
  - results/clustering/pca_variance.json
  - results/clustering/cluster_assignments.csv
  - results/clustering/cluster_summary.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import cdist, squareform
from sklearn.decomposition import PCA

from utils.utils_structure import (
    BACKBONE_ATOMS,
    align_by_residues,
    filter_protein_heavy,
    get_extended_pocket_residues,
    get_pocket_motif_residues,
    get_rigid_core_residues,
    load_config,
    load_structure_pdb,
    match_common_atoms,
    resolve_path,
    save_json,
    sidechain_permutations,
)


def pocket_distances(coords: np.ndarray, pocket: Any) -> np.ndarray:
    """Compute pairwise RMSDs in the common 3IP0 frame, with equivalent atom swaps."""
    n_frames = len(coords)
    xyz = coords.reshape(n_frames, len(pocket), 3)
    squared = cdist(coords, coords, metric="sqeuclidean")
    for orig, swap in sidechain_permutations(pocket):
        a = xyz[:, orig].reshape(n_frames, -1)
        b = xyz[:, swap].reshape(n_frames, -1)
        improvement = cdist(a, a, metric="sqeuclidean") - cdist(a, b, metric="sqeuclidean")
        squared -= np.maximum(improvement, 0)
    return np.sqrt(np.maximum(squared, 0) / len(pocket))


def kmedoids(
    dist_matrix: np.ndarray,
    n_clusters: int,
    seed: int = 42,
    n_init: int = 8,
    max_iter: int = 100,
) -> tuple[np.ndarray, np.ndarray]:
    """Alternate assignment and within-cluster medoid updates.

    Returns (labels, medoid_indices) from the lowest-cost initialization.
    """
    n = dist_matrix.shape[0]
    k = max(1, min(int(n_clusters), n))
    if k == 1:
        medoid = int(np.argmin(dist_matrix.sum(axis=1)))
        return np.zeros(n, dtype=int), np.array([medoid], dtype=int)
    if k == n:
        return np.arange(n, dtype=int), np.arange(n, dtype=int)

    rng = np.random.default_rng(seed)
    best_cost = float("inf")
    best_medoids = np.arange(k, dtype=int)
    best_labels = np.zeros(n, dtype=int)

    for trial in range(n_init):
        if trial == 0:
            # Deterministic farthest-first initialization starting from global medoid
            first = int(np.argmin(dist_matrix.sum(axis=1)))
            medoids = [first]
            while len(medoids) < k:
                min_d = np.min(dist_matrix[:, medoids], axis=1)
                min_d[medoids] = -1.0
                medoids.append(int(np.argmax(min_d)))
            medoids_arr = np.array(medoids, dtype=int)
        else:
            medoids_arr = rng.choice(n, size=k, replace=False)

        for _ in range(max_iter):
            labels = np.argmin(dist_matrix[:, medoids_arr], axis=1)
            new_medoids = medoids_arr.copy()
            for ci in range(k):
                members = np.where(labels == ci)[0]
                if len(members) == 0:
                    continue
                sub = dist_matrix[np.ix_(members, members)]
                new_medoids[ci] = members[int(np.argmin(sub.sum(axis=1)))]
            if np.array_equal(new_medoids, medoids_arr):
                break
            medoids_arr = new_medoids

        labels = np.argmin(dist_matrix[:, medoids_arr], axis=1)
        cost = float(np.sum(dist_matrix[np.arange(n), medoids_arr[labels]]))
        if cost < best_cost:
            best_cost = cost
            best_medoids = medoids_arr.copy()
            best_labels = labels.copy()

    return best_labels, best_medoids


def hierarchical_medoids(
    dist_matrix: np.ndarray,
    n_clusters: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Average-linkage hierarchical clustering returning (labels, medoid_indices)."""
    n = dist_matrix.shape[0]
    k = max(1, min(int(n_clusters), n))
    if k == 1:
        medoid = int(np.argmin(dist_matrix.sum(axis=1)))
        return np.zeros(n, dtype=int), np.array([medoid], dtype=int)
    if k == n:
        return np.arange(n, dtype=int), np.arange(n, dtype=int)

    condensed = squareform(dist_matrix, checks=False)
    Z = linkage(condensed, method="average")
    raw_labels = fcluster(Z, t=k, criterion="maxclust") - 1
    uniq = sorted(np.unique(raw_labels))
    remap = {old: idx for idx, old in enumerate(uniq)}
    labels = np.array([remap[x] for x in raw_labels], dtype=int)

    medoids = []
    for ci in range(len(uniq)):
        members = np.where(labels == ci)[0]
        sub = dist_matrix[np.ix_(members, members)]
        medoids.append(int(members[int(np.argmin(sub.sum(axis=1)))]))
    return labels, np.array(medoids, dtype=int)


def run_clustering_and_pca(
    cfg: dict[str, Any],
    validation_csv: Path | None = None,
    rmsd_csv: Path | None = None,
    output_dir: Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = cfg["paths"]
    an_cfg = cfg["analysis"]
    chain_id = cfg["project"]["chain_id"]

    val_path = validation_csv if validation_csv else resolve_path(cfg, paths["tables_dir"]) / "validation_report.csv"
    rmsd_path = rmsd_csv if rmsd_csv else resolve_path(cfg, paths["tables_dir"]) / "rmsd_metrics.csv"
    out_dir = output_dir if output_dir else resolve_path(cfg, paths["clustering_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    val_df = pd.read_csv(val_path)
    valid_df = val_df[val_df["is_valid"] == True].copy().reset_index(drop=True)  # noqa: E712
    rmsd_df = pd.read_csv(rmsd_path) if rmsd_path.exists() else pd.DataFrame()

    apo_ref = filter_protein_heavy(
        load_structure_pdb(resolve_path(cfg, paths["apo_clean_pdb"]), altloc="occupancy"),
        chain_id=chain_id,
        canonical_sort=True,
    )
    holo_ref = filter_protein_heavy(
        load_structure_pdb(resolve_path(cfg, paths["holo_clean_pdb"]), altloc="occupancy"),
        chain_id=chain_id,
        canonical_sort=True,
    )

    core_res = get_rigid_core_residues(cfg)
    pocket_res = get_pocket_motif_residues(cfg)
    pocket_ext_res = get_extended_pocket_residues(cfg)

    def extract_aligned_features(prot_arr: Any) -> tuple[np.ndarray, np.ndarray]:
        aligned, _, _ = align_by_residues(holo_ref, prot_arr, align_res_ids=core_res, atom_names=("CA",))
        ref_m, mob_m = match_common_atoms(holo_ref, aligned)
        pca_mask = np.isin(ref_m.res_id, pocket_ext_res) & np.isin(ref_m.atom_name, BACKBONE_ATOMS)
        pkt_heavy_mask = np.isin(ref_m.res_id, pocket_res)
        return (
            mob_m[pca_mask].coord.astype(np.float64).reshape(-1),
            mob_m[pkt_heavy_mask].coord.astype(np.float64).reshape(-1),
        )

    # Extract controls
    ctrl_meta: list[dict[str, str]] = []
    ctrl_pca_vecs: list[np.ndarray] = []
    for ctrl_id, ctrl_arr in [("1HKA_apo_control", apo_ref), ("3IP0_holo_control", holo_ref)]:
        pvec, _ = extract_aligned_features(ctrl_arr)
        ctrl_meta.append({"model_id": "control", "frame_id": ctrl_id})
        ctrl_pca_vecs.append(pvec)

    # Extract all valid model frames
    frame_meta: list[dict[str, str]] = []
    frame_pca_vecs: list[np.ndarray] = []
    frame_pkt_vecs: list[np.ndarray] = []

    for _, row in valid_df.iterrows():
        prot = filter_protein_heavy(
            load_structure_pdb(resolve_path(cfg, row["pdb_path"]), altloc="occupancy"),
            chain_id=chain_id,
            canonical_sort=True,
        )
        pvec, pktvec = extract_aligned_features(prot)
        frame_meta.append({"model_id": str(row["model_id"]), "frame_id": str(row["frame_id"])})
        frame_pca_vecs.append(pvec)
        frame_pkt_vecs.append(pktvec)

    # 1. Unified PCA
    req_k = int(an_cfg.get("pca_n_components", 5))
    all_pca_meta = ctrl_meta + frame_meta
    X_ctrl = np.vstack(ctrl_pca_vecs)
    X_all = np.vstack([X_ctrl] + frame_pca_vecs)
    X_models = X_all[len(X_ctrl):]
    # With no variation among model frames, only the control-to-control axis is defined.
    fit_models = len(X_models) >= 2 and np.any(X_models != X_models[0])
    X_fit = X_models if fit_models else X_ctrl
    n_comp = min(req_k, len(X_fit) - 1, X_fit.shape[1])
    pca = PCA(n_components=n_comp, random_state=int(an_cfg.get("random_seed", 42)))
    pca.fit(X_fit)
    X_all_proj = pca.transform(X_all)
    explained = [round(float(x), 6) for x in pca.explained_variance_ratio_]

    pca_rows: list[dict[str, Any]] = []
    for i, meta in enumerate(all_pca_meta):
        rec: dict[str, Any] = dict(meta)
        for c in range(n_comp):
            rec[f"pc{c + 1}"] = round(float(X_all_proj[i, c]), 4)
        pca_rows.append(rec)
    pca_df = pd.DataFrame(pca_rows)
    pca_df.to_csv(out_dir / "pca_projection.csv", index=False)
    save_json(
        {
            "n_components": n_comp,
            "feature_description": "Rigid-core aligned backbone (N,CA,C,O) coordinates of extended pocket (Pocket 5.0A U Loop2 U Loop3)",
            "n_features": int(X_ctrl.shape[1]),
            "fit_source": "models" if fit_models else "controls_only",
            "n_fit_frames": len(X_fit),
            "explained_variance_ratio": explained,
            "cumulative_variance_ratio": [round(float(x), 6) for x in np.cumsum(explained)],
        },
        out_dir / "pca_variance.json",
    )

    # 2. Per-model clustering on pairwise core-aligned Pocket Motif heavy-atom RMSD
    method = str(an_cfg.get("clustering_method", "kmedoids")).lower()
    k_default = int(an_cfg.get("n_clusters_default", 5))
    seed = int(an_cfg.get("random_seed", 42))

    # Build quick lookup from rmsd_df for summary stats
    rmsd_lookup: dict[tuple[str, str], dict[str, Any]] = {}
    if not rmsd_df.empty:
        for _, r in rmsd_df.iterrows():
            rmsd_lookup[(str(r["model_id"]), str(r["frame_id"]))] = r.to_dict()

    assign_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []

    if frame_meta:
        meta_df = pd.DataFrame(frame_meta)
        X_pkt_all = np.vstack(frame_pkt_vecs)
        pocket = holo_ref[np.isin(holo_ref.res_id, pocket_res)]

        for model_id in [m["id"] for m in cfg["models"]]:
            idxs = meta_df.index[meta_df["model_id"] == model_id].to_numpy()
            if len(idxs) == 0:
                continue
            X_sub = X_pkt_all[idxs]
            dist_mat = pocket_distances(X_sub, pocket)
            k = min(k_default, len(idxs))
            if method == "hierarchical":
                raw_labels, raw_medoids = hierarchical_medoids(dist_mat, n_clusters=k)
            else:
                raw_labels, raw_medoids = kmedoids(dist_mat, n_clusters=k, seed=seed)

            # Re-rank clusters by population descending (rank 1 = largest cluster)
            uniq_clusters = sorted(
                np.unique(raw_labels),
                key=lambda ci: (-int(np.sum(raw_labels == ci)), int(ci)),
            )
            rank_map = {old_c: new_rank for new_rank, old_c in enumerate(uniq_clusters, start=1)}

            for old_c in uniq_clusters:
                c_rank = rank_map[old_c]
                members_local = np.where(raw_labels == old_c)[0]
                medoid_local = int(raw_medoids[old_c])
                medoid_global = int(idxs[medoid_local])
                medoid_fid = frame_meta[medoid_global]["frame_id"]
                c_size = int(len(members_local))
                c_frac = c_size / float(len(idxs))

                # Distance of each member to cluster medoid
                for m_loc in members_local:
                    m_glob = int(idxs[m_loc])
                    fid = frame_meta[m_glob]["frame_id"]
                    assign_rows.append(
                        {
                            "model_id": model_id,
                            "frame_id": fid,
                            "cluster_rank": c_rank,
                            "cluster_size": c_size,
                            "cluster_fraction": round(c_frac, 4),
                            "is_medoid": bool(m_loc == medoid_local),
                            "dist_to_medoid_pocket_rmsd": round(float(dist_mat[m_loc, medoid_local]), 4),
                        }
                    )

                member_rmsd_holo = [
                    rmsd_lookup[(model_id, frame_meta[int(idxs[m_loc])]["frame_id"])]["pocket_heavy_rmsd_3ip0"]
                    for m_loc in members_local
                    if (model_id, frame_meta[int(idxs[m_loc])]["frame_id"]) in rmsd_lookup
                ]
                member_rmsd_apo = [
                    rmsd_lookup[(model_id, frame_meta[int(idxs[m_loc])]["frame_id"])]["pocket_heavy_rmsd_1hka"]
                    for m_loc in members_local
                    if (model_id, frame_meta[int(idxs[m_loc])]["frame_id"]) in rmsd_lookup
                ]
                medoid_info = rmsd_lookup.get((model_id, medoid_fid), {})
                summary_rows.append(
                    {
                        "model_id": model_id,
                        "cluster_rank": c_rank,
                        "cluster_size": c_size,
                        "cluster_fraction": round(c_frac, 4),
                        "medoid_frame_id": medoid_fid,
                        "medoid_pocket_rmsd_1hka": medoid_info.get("pocket_heavy_rmsd_1hka", float("nan")),
                        "medoid_pocket_rmsd_3ip0": medoid_info.get("pocket_heavy_rmsd_3ip0", float("nan")),
                        "mean_pocket_rmsd_1hka": round(float(np.mean(member_rmsd_apo)), 4) if member_rmsd_apo else float("nan"),
                        "mean_pocket_rmsd_3ip0": round(float(np.mean(member_rmsd_holo)), 4) if member_rmsd_holo else float("nan"),
                        "min_pocket_rmsd_3ip0": round(float(np.min(member_rmsd_holo)), 4) if member_rmsd_holo else float("nan"),
                    }
                )

    assign_cols = [
        "model_id",
        "frame_id",
        "cluster_rank",
        "cluster_size",
        "cluster_fraction",
        "is_medoid",
        "dist_to_medoid_pocket_rmsd",
    ]
    summary_cols = [
        "model_id",
        "cluster_rank",
        "cluster_size",
        "cluster_fraction",
        "medoid_frame_id",
        "medoid_pocket_rmsd_1hka",
        "medoid_pocket_rmsd_3ip0",
        "mean_pocket_rmsd_1hka",
        "mean_pocket_rmsd_3ip0",
        "min_pocket_rmsd_3ip0",
    ]
    assign_df = pd.DataFrame(assign_rows, columns=assign_cols)
    summary_df = pd.DataFrame(summary_rows, columns=summary_cols)
    assign_df.to_csv(out_dir / "cluster_assignments.csv", index=False)
    summary_df.to_csv(out_dir / "cluster_summary.csv", index=False)
    print(f"[ok] Saved PCA ({len(pca_df)} rows) and clustering ({len(summary_df)} clusters) -> {out_dir}")
    return pca_df, assign_df, summary_df


def main() -> None:
    parser = argparse.ArgumentParser(description="Run pocket PCA and per-model clustering.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--validation-csv", type=str, default=None, help="Path to validation_report.csv")
    parser.add_argument("--rmsd-csv", type=str, default=None, help="Path to rmsd_metrics.csv")
    parser.add_argument("--output-dir", type=str, default=None, help="Override clustering output dir")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_clustering_and_pca(
        cfg=cfg,
        validation_csv=Path(args.validation_csv) if args.validation_csv else None,
        rmsd_csv=Path(args.rmsd_csv) if args.rmsd_csv else None,
        output_dir=Path(args.output_dir) if args.output_dir else None,
    )


if __name__ == "__main__":
    main()
