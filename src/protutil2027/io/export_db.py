"""Database (SQLite) and web JSON bundle exporters for transcript portals."""

from __future__ import annotations

import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Mapping

from ..config import PipelineConfig
from ..models.events import BoundaryMode, SpliceEvent
from ..models.gene import Gene
from ..splicing.as_pipeline import extract_as_events
from ..web.payload import DEFAULT_GENE_ALIASES, build_gene_visualizer_payload

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS datasets (
    dataset_id INTEGER PRIMARY KEY AUTOINCREMENT,
    name TEXT NOT NULL,
    control_label TEXT NOT NULL,
    test_label TEXT NOT NULL,
    stringent_cutoff REAL NOT NULL,
    created_at TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS genes (
    gene_name TEXT PRIMARY KEY,
    gene_id TEXT NOT NULL,
    all_names_json TEXT NOT NULL,
    chrom TEXT NOT NULL,
    strand TEXT NOT NULL,
    transcript_count INTEGER NOT NULL,
    protein_count INTEGER NOT NULL,
    domain_count INTEGER NOT NULL,
    pst_promoter REAL NOT NULL,
    pst_splicing REAL NOT NULL,
    pst_termination REAL NOT NULL,
    event_weight_sum REAL NOT NULL,
    pst_promoter_t REAL NOT NULL,
    pst_splicing_t REAL NOT NULL,
    pst_termination_t REAL NOT NULL,
    event_weight_sum_t REAL NOT NULL,
    visualizer_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS gene_aliases (
    alias_lower TEXT NOT NULL,
    alias_display TEXT NOT NULL,
    gene_name TEXT NOT NULL,
    PRIMARY KEY (alias_lower, gene_name),
    FOREIGN KEY (gene_name) REFERENCES genes(gene_name)
);

CREATE TABLE IF NOT EXISTS transcripts (
    transcript_id TEXT PRIMARY KEY,
    gene_id TEXT NOT NULL,
    gene_name TEXT NOT NULL,
    protein_id TEXT NOT NULL,
    chrom TEXT NOT NULL,
    strand TEXT NOT NULL,
    exons_json TEXT NOT NULL,
    cds_exons_json TEXT NOT NULL,
    cds_rel_start INTEGER NOT NULL,
    cds_rel_end INTEGER NOT NULL,
    control_exp REAL NOT NULL,
    test_exp REAL NOT NULL,
    log2fc REAL NOT NULL,
    weight REAL NOT NULL,
    di REAL NOT NULL,
    cage_id TEXT NOT NULL,
    term_id TEXT NOT NULL,
    domains_json TEXT NOT NULL,
    FOREIGN KEY (gene_name) REFERENCES genes(gene_name)
);

CREATE TABLE IF NOT EXISTS pairwise_metrics (
    gene_name TEXT NOT NULL,
    gene_id TEXT NOT NULL,
    t_i_id TEXT NOT NULL,
    t_j_id TEXT NOT NULL,
    mode TEXT NOT NULL,
    weight_ij REAL NOT NULL,
    alt_tss INTEGER NOT NULL,
    alt_tts INTEGER NOT NULL,
    alt_as INTEGER NOT NULL,
    as_type_code INTEGER NOT NULL,
    PRIMARY KEY (gene_name, t_i_id, t_j_id, mode),
    FOREIGN KEY (gene_name) REFERENCES genes(gene_name)
);

CREATE TABLE IF NOT EXISTS as_events (
    event_id INTEGER PRIMARY KEY AUTOINCREMENT,
    gene_id TEXT NOT NULL,
    gene_name TEXT NOT NULL,
    t_gonia_id TEXT NOT NULL,
    t_cyte_id TEXT NOT NULL,
    event_type TEXT NOT NULL,
    strand_sign INTEGER NOT NULL,
    coord_1 INTEGER,
    coord_2 INTEGER,
    coord_3 INTEGER,
    label_1 TEXT NOT NULL,
    label_2 TEXT NOT NULL,
    switch_weight REAL NOT NULL,
    FOREIGN KEY (gene_name) REFERENCES genes(gene_name)
);

CREATE INDEX IF NOT EXISTS idx_genes_id ON genes(gene_id);
CREATE INDEX IF NOT EXISTS idx_alias_lower ON gene_aliases(alias_lower);
CREATE INDEX IF NOT EXISTS idx_tx_gene ON transcripts(gene_name);
CREATE INDEX IF NOT EXISTS idx_as_gene ON as_events(gene_name);
CREATE INDEX IF NOT EXISTS idx_as_type ON as_events(event_type);
"""


def _collect_aliases(name: str, gene: Gene) -> tuple[str, ...]:
    extra: list[str] = []
    seen = {name.lower()}
    for candidate in (*gene.gene_names, *DEFAULT_GENE_ALIASES.get(name, ())):
        c = candidate.strip()
        if c and c.lower() not in seen:
            seen.add(c.lower())
            extra.append(c)
    return tuple(extra)


def export_sqlite(
    genes: Mapping[str, Gene],
    db_path: str | Path,
    dataset_name: str = "default",
    control_label: str = "Control",
    test_label: str = "Test",
    config: PipelineConfig | None = None,
    events_by_type: Mapping[str, list[SpliceEvent]] | None = None,
) -> Path:
    """
    Export Gene objects, transcript coordinates, protein domains, pairwise metrics,
    AS events, and precomputed visualizer JSON payloads into SQLite.
    """
    cfg = config or PipelineConfig()
    out_path = Path(db_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.exists():
        out_path.unlink()

    all_events = (
        events_by_type
        if events_by_type is not None
        else extract_as_events(genes, config=cfg)
    )

    conn = sqlite3.connect(out_path)
    try:
        conn.executescript(SCHEMA_SQL)
        conn.execute(
            "INSERT INTO datasets (name, control_label, test_label, stringent_cutoff, created_at) "
            "VALUES (?, ?, ?, ?, ?)",
            (
                dataset_name,
                control_label,
                test_label,
                cfg.stringent_cutoff,
                datetime.now(timezone.utc).isoformat(),
            ),
        )

        for name, gene in genes.items():
            if not gene.transcripts:
                continue
            first_tx = gene.transcripts[0]
            res_cds = gene.analyze(BoundaryMode.CDS)
            res_tx = gene.analyze(BoundaryMode.TRANSCRIPT)
            aliases = _collect_aliases(name, gene)
            payload = build_gene_visualizer_payload(gene, aliases=aliases, mode=BoundaryMode.CDS)

            conn.execute(
                "INSERT OR REPLACE INTO genes VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    name,
                    gene.gene_id,
                    json.dumps([name, *aliases]),
                    first_tx.chrom,
                    first_tx.strand.value,
                    len(gene),
                    payload["protein_count"],
                    len(payload["domain_catalog"]),
                    res_cds.pst_scores[0],
                    res_cds.pst_scores[1],
                    res_cds.pst_scores[2],
                    res_cds.event_pair_weight_sum,
                    res_tx.pst_scores[0],
                    res_tx.pst_scores[1],
                    res_tx.pst_scores[2],
                    res_tx.event_pair_weight_sum,
                    json.dumps(payload),
                ),
            )

            for term in (name, gene.gene_id, *aliases):
                conn.execute(
                    "INSERT OR IGNORE INTO gene_aliases VALUES (?, ?, ?)",
                    (term.lower(), term, name),
                )

            for tx in gene.transcripts:
                dom_list = [
                    {
                        "domain_id": d.domain_id,
                        "name": d.name,
                        "source": d.source,
                        "description": d.description,
                        "aa_start": d.aa_start,
                        "aa_end": d.aa_end,
                    }
                    for d in tx.domains
                ]
                conn.execute(
                    "INSERT OR REPLACE INTO transcripts VALUES "
                    "(?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    (
                        tx.transcript_id,
                        gene.gene_id,
                        name,
                        tx.protein_id,
                        tx.chrom,
                        tx.strand.value,
                        json.dumps([e.to_tuple() for e in tx.exons]),
                        json.dumps([e.to_tuple() for e in tx.cds_exons]),
                        tx.cds_rel[0],
                        tx.cds_rel[1],
                        tx.control_exp,
                        tx.test_exp,
                        tx.log2fc,
                        tx.weight,
                        tx.di,
                        tx.cage_id,
                        tx.term_id,
                        json.dumps(dom_list),
                    ),
                )

            txs = gene.transcripts
            for mode, res in ((BoundaryMode.CDS, res_cds), (BoundaryMode.TRANSCRIPT, res_tx)):
                for i in range(len(txs)):
                    for j in range(i + 1, len(txs)):
                        conn.execute(
                            "INSERT OR REPLACE INTO pairwise_metrics VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                            (
                                name,
                                gene.gene_id,
                                txs[i].transcript_id,
                                txs[j].transcript_id,
                                mode.value,
                                float(res.weight_mat[i, j]),
                                int(res.tss_mat[i, j]),
                                int(res.tts_mat[i, j]),
                                int(res.as_mat[i, j]),
                                int(res.as_type_mat[i, j]),
                            ),
                        )

        for events in all_events.values():
            for ev in events:
                c1 = ev.coords[0] if len(ev.coords) > 0 else None
                c2 = ev.coords[1] if len(ev.coords) > 1 else None
                c3 = ev.coords[2] if len(ev.coords) > 2 else None
                conn.execute(
                    "INSERT INTO as_events "
                    "(gene_id, gene_name, t_gonia_id, t_cyte_id, event_type, strand_sign, "
                    "coord_1, coord_2, coord_3, label_1, label_2, switch_weight) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    (
                        ev.gene_id,
                        ev.gene_name,
                        ev.t_gonia_id,
                        ev.t_cyte_id,
                        ev.event_type,
                        ev.strand_sign,
                        c1,
                        c2,
                        c3,
                        ev.labels[0],
                        ev.labels[1],
                        ev.weight,
                    ),
                )

        conn.commit()
    finally:
        conn.close()

    return out_path


def export_json_bundle(
    genes: Mapping[str, Gene],
    output_dir: str | Path,
    events_by_type: Mapping[str, list[SpliceEvent]] | None = None,
    auth_user: str | None = None,
    auth_password: str | None = None,
) -> Path:
    """
    Export a static-site-ready JSON bundle (`index.json` + `genes/<gene_name>.json`)
    including full protein-grouped visualizer payloads and protein domains.
    """
    out = Path(output_dir)
    genes_dir = out / "genes"
    genes_dir.mkdir(parents=True, exist_ok=True)

    all_events = events_by_type if events_by_type is not None else extract_as_events(genes)
    events_by_gene: dict[str, list[dict[str, object]]] = {}
    for events in all_events.values():
        for ev in events:
            events_by_gene.setdefault(ev.gene_name, []).append(
                {
                    "event_type": ev.event_type,
                    "t_gonia_id": ev.t_gonia_id,
                    "t_cyte_id": ev.t_cyte_id,
                    "strand_sign": ev.strand_sign,
                    "coords": list(ev.coords),
                    "labels": list(ev.labels),
                    "weight": ev.weight,
                }
            )

    index_entries: list[dict[str, object]] = []
    for name, gene in genes.items():
        if not gene.transcripts:
            continue
        aliases = _collect_aliases(name, gene)
        payload = build_gene_visualizer_payload(gene, aliases=aliases, mode=BoundaryMode.CDS)
        res_tx = gene.analyze(BoundaryMode.TRANSCRIPT)

        safe_name = name.replace("/", "_")
        summary = {
            "gene_id": gene.gene_id,
            "gene_name": name,
            "file_key": safe_name,
            "aliases": list(aliases),
            "chrom": payload["chrom"],
            "strand": payload["strand"],
            "transcript_count": payload["transcript_count"],
            "protein_count": payload["protein_count"],
            "domain_count": len(payload["domain_catalog"]),
            "pst_cds": payload["pst_scores"],
            "pst_transcript": {
                "promoter": round(res_tx.pst_scores[0], 4),
                "splicing": round(res_tx.pst_scores[1], 4),
                "termination": round(res_tx.pst_scores[2], 4),
            },
            "as_event_count": len(events_by_gene.get(name, [])),
        }
        index_entries.append(summary)

        full_payload = {
            **payload,
            "as_events": events_by_gene.get(name, []),
        }
        with (genes_dir / f"{safe_name}.json").open("w", encoding="utf-8") as fh:
            json.dump(full_payload, fh)

    with (out / "index.json").open("w", encoding="utf-8") as fh:
        json.dump(index_entries, fh)

    from ..web.html_renderer import compute_auth_token, render_web_app_html

    auth_hash = (
        compute_auth_token(auth_user, auth_password)
        if auth_user and auth_password
        else None
    )
    with (out / "index.html").open("w", encoding="utf-8") as fh:
        fh.write(render_web_app_html(api_mode="static", auth_token_hash=auth_hash))

    return out
