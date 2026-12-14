# ProteinIsoform2027

Interactive **protein isoform-switching (PST) browser**, **domain architecture visualizer**, and **alternative splicing analysis** toolkit (`protutil2027`) built from `tappAS` annotations, DEA tables, and CAGE/3P-seq cluster mappings.

## Repository Layout

- `docs/`: Static interactive GitHub Pages website (`index.html`, `index.json`, `genes/*.json`, `.nojekyll`) covering all 1,833 genes with client-side gene/alias search, transcript isoform switching, protein abundance bar plots, domain hatch patterns, and interactive genomic/CDS Window Range Selectors.
- `src/protutil2027/`:
  - `models`: `Transcript`, `Exon`, `Strand`, `PSTResult`, `SpliceEvent`, and `Gene` containers storing true genomic coordinates + strand.
  - `io`: `transcript_id`-keyed GFF3/DEA/CAGE parsers plus `export_sqlite` and `export_json_bundle`.
  - `scoring`: Pairwise weighting ($\theta_{i,j}$) and PST category scoring (`BoundaryMode.CDS` / `BoundaryMode.TRANSCRIPT`).
  - `splicing`: Intron-set subtype classifiers and bitarray splice-index event extraction.
  - `web`: Interactive HTML5/SVG visualizer renderer, payload builder, and optional local Flask server (`protiso serve`).
  - `viz`: Matplotlib/SVG/TIFF schematics, heatmaps, barycentric scatter, and event comparison plots.
  - `cli`: Unified `protiso` CLI.
- `tests/`: Unit, parity, splicing, visualizer, and Flask API tests.

## Hosting on GitHub Pages

The `docs/` directory is already built as a self-contained static site (~26 MB across 1,835 files, max 172 KB per file):

1. Create an empty repository named `ProteinIsoform2027` on GitHub.
2. Push this local repository:
   ```bash
   git remote add origin https://github.com/<YOUR_USERNAME>/ProteinIsoform2027.git
   git push -u origin main
   ```
3. In GitHub, open **Settings → Pages**:
   - **Source:** Deploy from a branch
   - **Branch:** `main` and folder `/docs`
   - Click **Save**.

GitHub Pages will publish the interactive database at `https://<YOUR_USERNAME>.github.io/ProteinIsoform2027/`.

## Local Installation & Development

```bash
pip install -e ".[dev]"
```

Optional hierarchical clustering heatmaps (`seaborn` + `scipy`):

```bash
pip install -e ".[cluster]"
```

### Regenerate the Static Site or Run Locally

```bash
# Export SQLite DB + static GitHub Pages bundle into docs/
protiso export-db \
  -t path/to/isoforms_domains.gff3 \
  -e path/to/tappAS_DEA_Transcripts.tsv \
  -g path/to/geneList.txt \
  -c path/to/clusterIDs.txt \
  -o protiso.db \
  --json-dir docs

# Optional local Flask server (uses protiso.db)
protiso serve --db protiso.db --host 127.0.0.1 --port 5050
```

## Testing

```bash
pytest -v
```
