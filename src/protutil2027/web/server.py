"""Flask web server backing the ProtUtil2027_Web transcript & domain browser."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from flask import Flask, Response, abort, jsonify, request
from flask_cors import CORS

from .html_renderer import render_web_app_html


def create_app(db_path: str | Path) -> Flask:
    """Create a Flask app serving genes, search, and visualizer payloads from `protiso.db`."""
    resolved_db = Path(db_path)
    if not resolved_db.exists():
        raise FileNotFoundError(f"SQLite database not found: {resolved_db}")

    app = Flask(__name__)
    CORS(app)

    def _connect() -> sqlite3.Connection:
        conn = sqlite3.connect(resolved_db)
        conn.row_factory = sqlite3.Row
        return conn

    @app.get("/")
    def index_page() -> Response:
        return Response(render_web_app_html(api_mode="api"), mimetype="text/html")

    @app.get("/api/index")
    def api_index() -> Response:
        with _connect() as conn:
            rows = conn.execute(
                "SELECT gene_name, gene_id, all_names_json, chrom, strand, "
                "transcript_count, protein_count, domain_count, "
                "pst_promoter, pst_splicing, pst_termination "
                "FROM genes ORDER BY gene_name"
            ).fetchall()
        entries = []
        for r in rows:
            all_names = json.loads(r["all_names_json"])
            aliases = [n for n in all_names if n.lower() != r["gene_name"].lower()]
            entries.append(
                {
                    "gene_name": r["gene_name"],
                    "gene_id": r["gene_id"],
                    "aliases": aliases,
                    "chrom": r["chrom"],
                    "strand": r["strand"],
                    "transcript_count": r["transcript_count"],
                    "protein_count": r["protein_count"],
                    "domain_count": r["domain_count"],
                    "pst_cds": {
                        "promoter": round(r["pst_promoter"], 4),
                        "splicing": round(r["pst_splicing"], 4),
                        "termination": round(r["pst_termination"], 4),
                    },
                }
            )
        return jsonify(entries)

    @app.get("/api/search")
    def api_search() -> Response:
        q = request.args.get("q", "").strip().lower()
        limit = min(50, max(1, int(request.args.get("limit", 15))))
        if not q:
            return jsonify([])
        with _connect() as conn:
            rows = conn.execute(
                "SELECT DISTINCT g.gene_name, g.gene_id, g.all_names_json, g.chrom, g.strand, "
                "g.transcript_count, g.protein_count "
                "FROM gene_aliases a JOIN genes g ON a.gene_name = g.gene_name "
                "WHERE a.alias_lower LIKE ? "
                "ORDER BY CASE WHEN a.alias_lower = ? THEN 0 "
                "WHEN a.alias_lower LIKE ? THEN 1 ELSE 2 END, g.gene_name "
                "LIMIT ?",
                (f"%{q}%", q, f"{q}%", limit),
            ).fetchall()
        results = []
        for r in rows:
            all_names = json.loads(r["all_names_json"])
            aliases = [n for n in all_names if n.lower() != r["gene_name"].lower()]
            results.append(
                {
                    "gene_name": r["gene_name"],
                    "gene_id": r["gene_id"],
                    "aliases": aliases,
                    "chrom": r["chrom"],
                    "strand": r["strand"],
                    "transcript_count": r["transcript_count"],
                    "protein_count": r["protein_count"],
                }
            )
        return jsonify(results)

    @app.get("/api/gene/<path:name>")
    def api_gene(name: str) -> Response:
        with _connect() as conn:
            row = conn.execute(
                "SELECT visualizer_json FROM genes WHERE gene_name = ?",
                (name,),
            ).fetchone()
            if row is None:
                row = conn.execute(
                    "SELECT g.visualizer_json FROM gene_aliases a "
                    "JOIN genes g ON a.gene_name = g.gene_name "
                    "WHERE a.alias_lower = ? LIMIT 1",
                    (name.strip().lower(),),
                ).fetchone()
        if row is None:
            abort(404, description=f"Gene {name!r} not found")
        return Response(row["visualizer_json"], mimetype="application/json")

    return app
