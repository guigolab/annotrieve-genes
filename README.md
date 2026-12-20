# annotrieve-genes

Search [Annotrieve](https://genome.crg.es/annotrieve) annotations by **gene name** (symbol / synonym), find where those genes are, download their sequences, and drill into genes and xrefs inside one annotation.

**Base URL:** `https://genome.crg.es/annotrieve-genes/api/v1`

The service was called annotrieve-xrefs; its former base URL `/annotrieve-xrefs/api/v1` is no longer served.

This service is a sidecar to Annotrieve. Annotrieve owns the main annotation catalogue; this API owns **name → annotation** presence search and per-annotation gene/xref drill-in. It is not a replacement for NCBI Gene or Ensembl.

Typical flow (happy path):

1. **Discover names (optional)** — `GET /names?prefix=…` (prefix suggestions with categories)
2. **Search by gene names** — `GET|POST /hits?names=…` (symbol∪alias; a trailing `*` makes a prefix term)
3. **Drill in** — `GET /annotations/{id}/genes?names=…` (or `?prefix=…`, a stem of at least 3 characters matching symbol∪alias) and `…/xrefs`
4. **Or browse xrefs** — `…/namespaces` → `…/namespaces/{ns}/accessions?q=…` → `…/genes?curies=ns:acc`
5. **Where the genes are** — `GET|POST /loci` (one row per gene as json, tsv or ndjson); one gene: `GET /genes/{annotation_id}:{local_id}` and its `/xrefs` and `/transcripts`
6. **Sequences** — `POST /downloads` (queued FASTA), after `POST /transcripts` if you want to choose transcripts

---



## Pagination

Paged list endpoints use `limit`, `offset`, and exact `total`:

```json
{ "total": 814, "limit": 100, "offset": 0, "results": [ … ] }
```

- Default `limit` is **100**; maximum is **200**.
- Maximum `offset` is **10_000**.

`/hits` returns the full hit set (compact `fields` + `rows`; no offset paging). The last field of each row, `is_reference_genome`, is `true` when the annotation's assembly is NCBI's reference genome of its species (`refseq_category` = "reference genome" in Annotrieve), `false` when not, and `null` when the published index was built before the field existed (read a missing value as "not reference"). `shape=records` has the same key and the TSV the same last column.

Failed responses: `{"detail": {"code": "...", "message": "..."}}`. Validation failures are **422** with `code=validation_error`. An unexpected server error is **500** `internal_error` (the cause is in the server log, not in the answer); a failed read of the index on the network drive is **503** `index_unavailable` with `Retry-After`.

Production rate limits: **3 req/s per IP** (burst 9), **50 req/s** for all clients together (burst 100; over it **429**). Saturated `/hits` concurrency returns **503** with `Retry-After: 1`. Saturated `/names` concurrency (`NAMES_MAX_INFLIGHT`, 4 per worker) returns **503** `names_busy` with `Retry-After: 2`.

---



## Namespaces

`/hits` and `/annotations/{id}/genes?names=…` match **symbol ∪ alias** (casefolded; `TP53` → `tp53`).

Inside one annotation, browse any harvested namespace (Tier A and chip namespaces) via `/namespaces` → `/namespaces/{ns}/accessions`, then resolve with `/genes?curies=ns:accession`. Per-gene chips remain at `…/genes/{local_id}/xrefs`.

---



## API reference

Paths below are relative to the base URL.

### `GET /names`

**Prefix discovery** for the gene-name sheet. Returns distinct symbol∪alias accessions under a prefix, with annotation counts in the current taxon scope and a server-assigned `category`.


| Parameter        | Notes                                                                                                                   |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------- |
| `prefix`         | Required. Casefolded stem, no `*`. At least **3** characters (`422 prefix_too_short`). `*` → `422 invalid_prefix`.     |
| `include_taxids` | Optional CSV; keep annotations whose lineage includes any listed taxid. Cap **50** (`422 too_many_taxids`).             |
| `exclude_taxids` | Optional; drop annotations whose lineage includes any listed taxid. Cap **50**.                                         |


`sources` (Ensembl, GenBank, RefSeq; comma-separated) counts only those annotations. To size a large `/loci` export before running it, use `dry_run` on `/loci` (`n_loci_upper_bound`: gene rows of the names inside your scope, `null` when counting them would read more than 200,000 rows; JSON pages carry the same number). `tsv` and `ndjson` exports come with a `Content-Disposition` file name, and the tsv header lists the sources and the number of annotation ids used, plus the name-match caveat (the ndjson export starts with the same facts as one `{"header": …}` line, and ends with `{"end": …}`). The count behind `n_loci_upper_bound` is kept per query, so the pages of one JSON listing read the rows once. More than **5,000** distinct names → `422 prefix_too_broad`. Paged with `limit` (default 500, at most 1,000) and `offset`: `total` counts every name, `next_offset` is the next page or `null`. Results ordered by `n_annotations` desc, then `name`. Categories (first-match-wins): `pseudogene`, `numbered`, `homeolog`, `predicted`, `exact`, `other`.

```http
GET /names?prefix=seleno&include_taxids=7742
```

```json
{
  "prefix": "seleno",
  "include_taxids": [7742],
  "exclude_taxids": [],
  "total": 37,
  "results": [
    {"name": "selenop", "category": "exact", "n_annotations": 8123}
  ]
}
```

### `GET` / `POST /hits`

**Gene-name presence search** (primary API). Names are matched against **symbol ∪ alias** (casefolded). A term ending in `*` (`seleno*`, same rule on `/hits`, `/loci` and the `query` of `POST /downloads`) is a **prefix term**: the server expands it against the name dictionary (at least 3 characters; at most 5,000 names per term and 5,000 per request in total, else `422 prefix_too_broad`; a response lists only the first 200 names of a prefix in `terms[].names` (`n_names` is the count, `truncated` says it was cut; `GET /names` pages the rest); alias-only names are included only with `alias=include`) and echoes the expansion in `terms` (`kind`, `names`, `n_names`). A term matches if any of its names does, and `min_matched` counts terms. POST accepts `terms`: strings or objects `{q, exclude, categories, split}` (options for prefix terms only; `split` turns each expanded name into its own term; `categories` as in `GET /names`). `*` elsewhere → `422 invalid_prefix`.


| Parameter        | Notes                                                                                                                   |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------- |
| `names`          | Required. CSV (GET) or JSON list (POST). Cap GET **200** / POST **200**. Casefolded duplicates count once.             |
| `include_taxids` | Optional CSV/list; keep annotations whose lineage includes any listed taxid. Cap **50** taxids (`422 too_many_taxids`). |
| `exclude_taxids` | Optional; drop annotations whose lineage includes any listed taxid. Cap **50**.                                         |


```http
GET /hits?names=SELENOP,SEPP1,TP53&include_taxids=7742
POST /hits
{"names": ["SELENOP", "SEPP1", "TP53"], "include_taxids": [9606]}
```

```json
{
  "terms": [
    {"input": "SELENOP", "name": "selenop", "namespaces": ["symbol"], "n_hits": 1},
    {"input": "TP53", "name": "tp53", "namespaces": ["symbol"], "n_hits": 1}
  ],
  "sources": {"1": {"label": "Ensembl"}, "2": {"label": "GenBank"}, "3": {"label": "RefSeq"}},
  "include_taxids": [7742],
  "exclude_taxids": [],
  "total": 2,
  "fields": ["annotation_id", "taxid", "source", "matched", "release_date", "assembly_name"],
  "rows": [
    ["ann-human", 9606, 3, [0, 1], "2024-01-02T00:00:00", "GRCh38.p14"]
  ]
}
```

`matched` lists **term indices** into `terms`. `namespaces` / `n_hits` on each term reflect postings **after** tax filters. The response is the full hit set (no pagination); clients derive taxon sets from row `taxid`s. Prefer GET with a canonical query string so nginx can cache identical sets.

### `GET /annotations/{annotation_id}/namespaces`

Namespaces present on one annotation’s shard (Tier A and chip namespaces), with distinct accession counts. `annotation_id` is path-only (not repeated in the JSON).

### `GET /annotations/{annotation_id}/namespaces/{namespace}/accessions`

Browse / prefix-search accessions under one namespace on this shard. Path `{namespace}` accepts a stored namespace, a public short prefix (`swiss-prot` → `uniprot/swiss-prot`), or a slash form (`uniprot/swiss-prot` or `uniprot%2Fswiss-prot`). For `symbol` / `alias`, `q` is casefolded to match stored accessions. **404** `namespace_not_found` when the namespace is absent on the shard.


| Parameter         | Notes                                                                                          |
| ----------------- | ---------------------------------------------------------------------------------------------- |
| `q`               | Optional accession **prefix**. Omit to browse all. Non-empty must be ≥ **3** characters (`422`). |
| `limit`, `offset` | Pagination; response includes exact `total`                                                    |


Each result: `{accession, display, gene_count}` (`display` nullable; representative via `MAX(display)` when several loci share an accession).

```http
GET /annotations/ann-human/namespaces/refseq_transcript/accessions?q=XM_&limit=50
```

```json
{
  "total": 1,
  "limit": 50,
  "offset": 0,
  "results": [
    {
      "accession": "XM_015139305.2",
      "display": "XM_015139305.2",
      "gene_count": 1
    }
  ]
}
```

### `GET /annotations/{annotation_id}/genes`

Browse / filter genes inside one annotation. Use **`names`** (exact symbol∪alias; wildcards rejected) when drilling in from `/hits`, or **`curies`** (`ns:accession` exact keys for any shard namespace) after picking from `/namespaces/{ns}/accessions`. `names` and `curies` are mutually exclusive (`422 names_and_curies`). Taxid filters stay on `/hits` only. `annotation_id` is path-only (not repeated in the JSON).


| Parameter         | Notes                                                                                            |
| ----------------- | ------------------------------------------------------------------------------------------------ |
| `names`           | Optional CSV exact gene names (cap **200**). Omit to browse all genes. Mutually exclusive with `curies`. |
| `curies`          | Optional CSV CURIEs (cap **20**). Exact accessions only. Mutually exclusive with `names`.         |
| `match`           | `any` (default) or `all` — union vs intersection over **input names or CURIEs**                   |
| `limit`, `offset` | Pagination; response includes exact `total`                                                      |


When `names` is set, each gene includes `matches`: `{input, name, ns}`. When `curies` is set: `{input, ns, accession}`. Omitted when browsing without a filter.

```http
GET /annotations/ann-human/genes?names=SELENOP,TP53&match=any&limit=50
GET /annotations/ann-human/genes?curies=refseq_transcript:XM_015139305.2
```

```json
{
  "total": 1,
  "limit": 50,
  "offset": 0,
  "results": [
    {
      "local_id": 10,
      "primary_name": "SELENOP",
      "matches": [
        {"input": "SELENOP", "name": "selenop", "ns": "symbol"}
      ]
    }
  ]
}
```



### `GET /annotations/{annotation_id}/genes/{local_id}`

One gene card (coordinates, name, prose). No `annotation_id` field (path-scoped).

### `GET /annotations/{annotation_id}/genes/{local_id}/xrefs`

Paginated xref chips for one gene (`limit` / `offset` / `total`). `annotation_id` and `local_id` are path-only (not repeated in the JSON).

### `POST /distributions` and `GET /distributions/{taxid}/points` (gene length by clade)

How long a gene is in each annotation, grouped by clade. Length is the gene span, `end - start + 1`.
An annotation counts once per name: if several genes match (copies), its value is their mean length
and `copies` tells how many. Genes that only carry the name as an alias are used only when the
annotation has no symbol gene, and never with `alias=off`. Both routes answer in the compact-table
form of `/hits` (`fields` names the position of each value in a row).

**`POST /distributions`** summarises. Body: `names` (or `terms`; `tp5*` prefix terms expand as in
`/loci`), `columns` (up to 50 of `{id, taxids: [...]}`, each column holds the annotations under any
of its taxids, columns may overlap, none means one column `all`), and the usual `include_taxids`,
`exclude_taxids`, `alias`, `annotation_ids`, `sources`. `dry_run: true` returns the counts only.

```json
{"names": ["brca1"], "columns": [{"id": "mammals", "taxids": [40674]}, {"id": "birds", "taxids": [8782]}]}
```

The reply has `names` (what the terms expanded to), `columns` (with `n_annotations`, the denominator),
`bins` (the fixed log-size buckets: 40 from 100 bp to 10 Mb), and `rows`. A row is one cell:
`[name, column, n_with_gene, n_multi_copy, mean, min, p25, median, p75, max, hist, p5, p95]`, where
`name` and `column` are positions in `names` and `columns`, the statistics are exact and `hist` holds
40 counts. `p5` and `p95` are the whiskers of a box plot that a few mis-annotated genes do not
stretch; read positions from `fields`, as new values may be appended. Cells without the gene are left out. Because every cell uses the same buckets, a client can
add histograms to merge clades.

**`GET /distributions/{taxid}/points?name=brca1`** gives the dots of one clade: one row per
annotation under `taxid` that has the gene, `[annotation_id, taxid, length, copies, via]`
(`via` 0 = symbol gene, 1 = alias only). One exact name per call (a prefix or a list is a 422);
organism, assembly and source are not repeated, join them on `annotation_id` from `/hits`. About
50 bytes a row, so one name over all annotations stays well under 1 MB. It is cached by data
version like `/hits`.

A request that would read more than `DISTRIBUTIONS_MAX_LOCI` gene rows (default 5,000,000) is
refused with 413; use `dry_run` to see the size first. Measured on synthetic data, 200 names in 30
columns (1,000,000 gene rows) took about 1.3 s and 30 MB of RAM, and a 1.2 MB reply.

### `/downloads` (FASTA, queued)

Ask for up to **1,000** CDS, transcript or protein sequences. The work runs in **one queue for the whole service** (one download at a time, because of the NCBI request budget), so a request never waits on the connection. The body is described below.

**Body** (also accepted by `POST /transcripts`). Exactly one source of genes (`query`, `loci`, `items` or `ids`):

```json
{"query": {"names": ["tp53"], "include_taxids": [40674], "alias": "suggest"}, "action": "cds", "transcript": "longest"}
```
```json
{"loci": ["2fcd45eb...:1043", {"locus_ref": "a1b2...:77", "transcript_id": "ENST00000269305"}], "action": "protein"}
```
```json
{"ids": {"2fcd45eb...": ["gene-TP53", "LOC100506", "NM_000546.6"], "a1b2c3d4...": ["WBGene00000001"]}, "action": "cds"}
```

| Field | Meaning |
| --- | --- |
| `query` | same fields as `/loci` |
| `loci` | `locus_ref` strings (`annotation_id:local_id`), or objects with a pinned `transcript_id` (skips the rule) |
| `ids` | your own IDs, grouped by annotation: `{annotation_id: [id, ...]}`, so an annotation ID is written once however many IDs it has (at most 5,000 IDs in all). An ID is the GFF gene `ID` as it is in the file (`gene-TP53`), a locus tag, or a gene, transcript or protein accession (`geneid`, `ensembl`, `refseq_transcript`, `protein_id`, ...); IDs with the RefSeq/Ensembl feature prefix (`rna-NM_1`, `transcript:ENST1`) work too. They are looked up in each annotation's gene shard, so **the gene needs no name** and need not be in the loci index. A transcript accession also picks that transcript (like a pinned `transcript_id`); other IDs use the `transcript` rule. An ID that names no gene gives `id_not_found`, one that names several genes of the annotation `id_ambiguous` (use its `locus_ref` instead), an annotation not in the index `annotation_not_found`, one without a gene shard `gene_shard_unavailable` (503); each is a row in the report and, with `on_error=fail` (the default), ends the request. Gene symbols and aliases are not IDs: use `query` for them |
| `action` | `cds`, `transcript`, `protein` or `genomic` (required). `genomic` is the whole gene, from its start to its end as in `/loci`, introns included, one record per gene, in the gene's strand (a minus-strand gene is fetched from NCBI as its reverse complement, `efetch strand=2`, and no `gffread` run is involved); it has no transcript choice (`transcript` is ignored, and the report says `transcript_rule: gene`). `buffer_bp` (flank) works with `transcript` and `genomic`; `include_exon_coords` does not apply to `genomic` |
| `transcript` | for `cds`, `transcript` and `protein` (ignored for `genomic`): preset (`longest` default, `longest_spliced`, `longest_cds`, `shortest_cds`, `most_exons`, `fewest_exons`, `all`) or a rule `{"rank_by": ["coding:desc", "cds_len:desc"], "require": ["coding", "tag:basic", "biotype:protein_coding"], "keep": 1}`. Rank keys: `coding`, `cds_len`, `spliced_len`, `span`, `n_exons`, `utr_len`, each `:asc` or `:desc`. Ties go to the lowest transcript id, so a request is reproducible. |
| `buffer_bp` | extra flank on each side, 0 to 10,000, only with `action=transcript` or `genomic` (for `genomic` the whole gene plus the flank, cut where the sequence ends) |
| `include_exon_coords` | bool: exon coordinates in the FASTA header of `cds`, `transcript` and `protein` records (no effect for `genomic`) |
| `on_error` | `skip` (default for `query`) or `fail` (default for `loci` and `ids`); skipped genes are listed in the report |
| `max_genes` | cap for a `query`; over the cap the request is refused, never silently cut |

`POST /transcripts` (and `GET /genes/{locus_ref}/transcripts` for one gene) lists every candidate transcript with its metrics and the one the rule selects, plus a `loci` list ready to post here. For `genomic` no transcript is chosen: each gene has an empty `transcripts` list and its `loci` entry has `transcript_id: null` (a gene that would be skipped is left out of `loci`).

| Step | Request | Answer |
| --- | --- | --- |
| Check the size first | `POST /downloads?dry_run=true` | `200`: gene count, base-pair bound, limits. Nothing is queued and no quota is used. `note` says when the sequences were not counted (more than 1,000 genes and one gene can give several sequences). |
| Ask | `POST /downloads` | `202` with `Location` and the status. An equal request returns the download that exists (`200` when finished) and costs no quota. |
| Follow | `GET /downloads/{id}` | `state` (`queued`, `running`, `done`, `failed`), `queue_position`, `progress`, `links`; `Retry-After` while waiting |
| Fetch | `GET /downloads/{id}/fasta` | gzip-compressed FASTA (`application/gzip`); `409 download_not_ready` before `done` |
| Skipped genes | `GET /downloads/{id}/report` | tab-separated outcome per gene, after a header of `# ` lines (see below) |
| Cancel or delete | `DELETE /downloads/{id}` | `204`; only the client that asked |
| Your quota | `GET /downloads/quota` | `limit`, `used`, `remaining`, `resets_at`, `active` |
| Is NCBI answering? | `GET /ncbi/status` | `status` (`ok`, `degraded`, `down`, `unknown`), `reason`, `checked_at`, `since`, `retry_after_s`, `affects` |

Limits per client IP: 10 new downloads per rolling 24 hours (`429 daily_quota_exceeded`, with `Retry-After`) and 2 waiting or running at once (`429 too_many_active_downloads`). Files are removed 10 minutes after the first complete download, 2 hours after `done` if never fetched, 1 hour after a failure. The store holds at most 100 downloads and the queue 50 (`503 downloads_queue_full` / `downloads_capacity`). FASTA deflines: `>{symbol}|{organism}|{taxid}|{assembly}|{annotation_id}|{transcript_id} {seqid}:{start}-{end}({strand})` (`taxid` is the NCBI taxon ID of the annotation, `NA` when it has none; spaces and `|` inside a field become `_`).

The report starts with `# ` comment lines that say how the download was made, then the column row and one row per gene (read it with `comment="#"` in pandas or `comment.char = "#"` in R; skip the lines starting with `#` otherwise). The FASTA itself has no comment lines, so every tool reads it. The header holds the download id, the index `data_version` and `catalogue_date`, the action, `transcript_rule`, `flank_bp`, `exon_coords`, `on_error` and `max_genes`, where the genes came from (`query.*` fields, `ids` or `loci`; long lists show their first 20 entries), the counts (`genes`, `sequences`, `skipped_genes` with the reasons), the `fasta_record` layout and the whole request as `request_json` (up to 4,000 characters), so the same download can be asked for again. Names and taxon IDs are shown as the API normalised them (names casefolded and sorted). It never holds the NCBI key or the client's address.

**Ops / env** (see `.env.example`; never put the NCBI key in compose):

- `ANNOTATIONS_DIR` — mount of Annotrieve’s annotation files (prod: `/data/annotations`).
- `PRESENCE_DIR` — directory with the `current` symlink to `v<version>/presence.sqlite` (built by `serve_build build`). Required: `/names`, `/hits` and `/loci` read it, and they support `alias=off|suggest|include` (default `suggest`: symbol hits are matches, alias-only annotations are listed as `alias_only`, `n_alias_extra` per term/name). `/loci` and `/distributions` also need `loci.sqlite` in the same version directory; related settings: `DISTRIBUTIONS_MAX_LOCI` (5,000,000 gene rows a `/distributions` request may read), `ANNOTRIEVE_API_BASE` (for `gff_url`), `LOCI_MAX_ROWS`, `LOCI_CACHE_KIB`, `LOCI_MAX_INFLIGHT`. `/downloads` also needs `ANNOTATIONS_DIR` (GFF files), `gffread` and, for `loci` lists, `loci_ref.sqlite` in the version directory (`serve_build loci-ref`); settings: `SEQUENCES_MAX_GENES` (5000) and `SEQUENCES_MAX_SEQUENCES` (5000): the most one download holds (over it: `413 too_many_genes` or `413 too_many_sequences`, before queueing; the sequence count of a request that can give several sequences per gene is only done up to `SEQUENCES_PRECOUNT_MAX_GENES` (1000) genes and for `SEQUENCES_PRECOUNT_BUDGET_S` (40 s), so the request stays short. A count that runs out of time queues the download anyway, and the dry run answers `n_sequences: null` with a `note`. The runner refuses a job that goes over the limit), `SEQUENCES_DEADLINE_S` (3600: longest a download may run), `SEQUENCES_PLAN_MAX_GENES` (200), `SEQUENCES_PLAN_MAX_INFLIGHT` (3 GFF-reading requests at once per worker: `/transcripts` and the sequence count of `POST /downloads`; over it `503 plan_busy` with `Retry-After`), `SEQUENCES_PLAN_INDEX_WAIT_S` (20: `/transcripts` waits at most this long per gene for one of the open indexes it shares with the running downloads, then `503 plan_busy`), `SEQUENCES_BATCH_GENES` (50) and `SEQUENCES_BATCH_BP` (8,000,000: a batch ends at whichever comes first), `SEQUENCES_RESOLVE_WORKERS` (3) and `SEQUENCES_GFFREAD_WORKERS` (4: open GFF indexes and gffread children shared by all running downloads; worst case in RAM about 3 x 256 MB of GFF indexes + 4 x 128 MB of gffread, 1.3 GB; the NCBI fetch of the next batch overlaps gffread of the current one, and genes of one annotation share a gffread call), `DOWNLOADS_SERVER_SLOTS` (3) and `DOWNLOADS_KEY_SLOTS` (3: downloads running at once on the service's NCBI key and on users' own keys; 0 key slots switches own keys off), `DOWNLOADS_KEY_IP_MAX_ACTIVE` (3 waiting or running with an own key per client IP, besides `SEQUENCES_IP_MAX_ACTIVE`), `DOWNLOADS_START_BELOW_MEM_PCT` (75: the runner starts no further download while others run and the container uses more than this percent of its memory limit, cache the kernel can drop not counted; the download stays queued, and the only running download is never held; 0 = off; no effect without a container limit), `DOWNLOADS_KEY_DIR` (default `/dev/shm/annotrieve-keys`: where users' keys are held, in RAM, until their download ends), `NCBI_WORKERS` (32) and `NCBI_USER_KEY_WORKERS` (8: fetch threads of one download), `SEQUENCES_RESULTS_DIR` (downloads, quota ledger and scratch, shared by all workers; in compose the host folder `/data/annotrieve-xrefs/sequences` mounted at `/data/results`, which must be writable by uid 1000), `DOWNLOADS_PER_DAY` (10 new downloads per client IP per rolling 24 h; equal requests are free; 0 disables), `SEQUENCES_IP_MAX_ACTIVE` (2 waiting or running per client IP), `DOWNLOADS_MAX_QUEUED` (50), `SEQUENCES_MAX_RESULTS` (100 stored; nothing is removed to make room, new downloads get 503), `DOWNLOAD_KEEP_AFTER_FETCH_S` (600), `DOWNLOAD_KEEP_UNFETCHED_S` (7200), `DOWNLOAD_KEEP_FAILED_S` (3600), `DOWNLOADS_LOCK_FILE` (the lock of the one runner process, local disk: `/tmp/annotrieve-downloads.lock`), `DOWNLOADS_FREE_MAX_GENES` (50: a download of at most this many genes and sequences does not use the daily quota; it still counts toward the active limit, the nginx rate limit and the fair queue; 0 = all downloads use it; `/downloads/quota` reports it as `free_max_genes`), `DOWNLOADS_FAIR_WINDOW_S` (3600: the runner takes next the queued download of the client that used the least runner time in this window, oldest first among equals; 0 = plain first come, first served; nginx also limits `POST /downloads` to 1 request/s per client, burst 5), `DOWNLOADS_POLL_S` (2; a worker that stops puts its running download back in the queue, and one that dies leaves it for the next runner to queue again at once; after 3 such deaths it is `download_lost`; a download whose status cannot be written, e.g. a full disk, is held back with a growing delay and removed after 5 tries), the client IP is the first `X-Forwarded-For` entry, as in Annotrieve (the nginx template must keep passing that header; the same address is written to the nginx log field `ip`); `NCBI_STATUS_TTL_S` (30: how old the answer of `GET /ncbi/status` may be; the first caller after that sends NCBI one 1 bp `efetch` (6 s timeout, no retry) and stores the answer in `<SEQUENCES_RESULTS_DIR>/.ncbi-status`, shared by all workers, so there is no scheduled job; 2 failed probes in a row = `down`, a 429 = `degraded`, 1 good probe = `ok`; 10 failed windows in a row from at least 3 accessions mark `degraded` at once and force a probe; while `down`, `POST /downloads` of a new download answers `503 ncbi_unavailable` with `Retry-After`, an equal request still gets the stored or queued download, and searches and dry runs are not affected; `/downloads/quota` carries the same status as `ncbi`; 0 = never check, status `unknown`); `NCBI_RATE_STATE_FILE` (all API processes share one NCBI budget for the service's key, `NCBI_RATE_PER_S` or by default 2.5 req/s, 9 with `NCBI_API_KEY`, through a lock file; each user key has its own budget of `NCBI_USER_KEY_RATE_PER_S`, 9; default `<SEQUENCES_RESULTS_DIR>/.ncbi-rate`; a 429 from NCBI slows every process; if the file cannot be opened each process limits itself to rate / `NCBI_PROCESSES`, set that to the gunicorn worker count); `PUBLIC_BASE_URL` (public scheme, host and path prefix, e.g. `https://genome.crg.es/annotrieve-genes/api/v1`) so `Location` and the links are correct behind the proxy.
- `ANNOTATIONS_GFF_PATH_PREFIX` — optional harvest `--files-root` to rebase `annotation.gff_path`.
- `NCBI_API_KEY` — optional; with key ~9 req/s, without ~2.5 req/s, shared by all processes. If NCBI raises the key's limit set `NCBI_RATE_PER_S` a little under it (27 for 30). To see what the key allows now, run `set -a; . ./.env; set +a; python3 tools/check_ncbi_rate.py` on the server when no download is running: it steps from 6 up to 35 requests/s, 5 s each, stops at the first refusal and suggests the value (it never prints the key).

### Downloads with the caller's own NCBI key

`POST /downloads` accepts the header `X-NCBI-API-Key`. Such a download waits in a second queue with its own slots, spends that key's budget, does not use the daily quota, and one runs per key at a time. The key is checked with one NCBI request before the download is accepted (`422 invalid_ncbi_api_key`), is sent to NCBI only in POST bodies, never reaches request files, reports or logs, and is held only in RAM until the download ends. After a container restart such downloads fail with `ncbi_key_lost` and must be asked for again.

`tools/measure_parallel_downloads.py` measures speed and peak memory of six downloads at once (stand-in NCBI, real GFF files). On local files, 6 downloads of 600 genes each took 55 s together and 232 s one after the other at 27 req/s; container peak under 260 MiB (without the API workers and the search index in /dev/shm). One download alone reaches about 20 of the 27 req/s.
- `NCBI_WORKERS` — fetch thread-pool size of one download (does not set the rate; 32 lets one download alone use 27 req/s even when NCBI answers in about a second). The downloads running on the service's key split `NCBI_RATE_PER_S` equally: one gets it all, two get half each, three a third each.
- `SEQUENCES_FETCH_BATCHES` (default 3) — batches a download keeps ahead of the one being written: the GFFs of the next batches are read and their NCBI windows are queued on the download's `NCBI_WORKERS` threads as soon as they are resolved, so NCBI is never left waiting at a batch edge and the request rate is the limit. Output is written in request order whatever order the windows arrive in. 1 = only the next batch. A download holds this + 1 batches of fetched sequence in memory.
- `NCBI_EMAIL`, `NCBI_TOOL`.

---



### `GET /coverage?taxids=…`

How much of each clade a name search can reach: per taxid (at most 500), `n_annotations` and `n_organisms` in the index under that clade, and `n_annotations_with_names` / `n_organisms_with_names`, those whose GFF carries at least one gene name. A clade where the second pair is 0 cannot be searched by name at all, so "not found" there says nothing. Builds made before the `named` table existed answer `available: false` with no results.

### `GET /health`

Readiness of the published index: `status`, `data_version`, `index` (`ram` or `disk`), `lookup`, `loci`. When the build recorded them, `corpus` gives `n_annotations` and `n_annotations_with_names` (annotations whose GFF carries at least one gene name), so a client can say how much of the corpus a name search can reach, `built_at` gives when the index was built (UTC) and `catalogue_date` when the Annotrieve report it mirrors was read. Once the [daily sync](#daily-sync-with-annotrieve) has run, `sync` gives its `started_at`, `finished_at`, `outcome` (`published`, `unchanged` or `failed`), `failed_step` and `data_version`, `n_warnings` when the run left warnings (their text is in `sync_status.json` only), and `large_drop` (`removed`, `previous`) while a drop of more than 10% of the catalogue is being mirrored; a failed sync does not change `status`, since the published index still serves. `503` with `status: unavailable` when nothing is published.

## Deploying an update

On the server (`/home/vmadmin/annotrieve-xrefs`), at a quiet time and not around 07:00 Madrid, when the sync runs.
Downloads that are running go back to the queue; one on a user's own NCBI key fails with `ncbi_key_lost`.

```bash
git pull --ff-only origin main
docker tag annotrieve-genes:latest annotrieve-genes:before-update      # to roll back
docker compose up -d --build                                           # api, nginx and sync: nginx has its config baked into its image
docker compose up -d --force-recreate annotrieve-genes-nginx           # empties nginx's response cache (see below)
docker compose ps                                                      # the API must say healthy
curl -s https://genome.crg.es/annotrieve-genes/api/v1/health
curl -s https://genome.crg.es/annotrieve-genes/api/v1/downloads/quota  # limit, requests_per_s, slots
```

- Settings that differ per host live in `.env` (not in git): `NCBI_API_KEY`, `NCBI_RATE_PER_S` (about 27
  for a 30 req/s key), `DOWNLOADS_PER_DAY` (0 = no daily limit), `GENE_CORPUS_UID/GID`.
  A change in `.env` needs `docker compose up -d annotrieve-genes-api` (a restart is not enough).
- nginx caches successful GET answers for 24 hours, and the cache lives in the nginx container, so it survives
  an API deploy: without the `--force-recreate` step, clients keep getting the old answers (and the old
  `/openapi.json`) for up to a day. Recreating the container empties it (a second or two without nginx).
- `docker compose up -d --build` recreates the sync container too: do it outside the sync window and
  when no sync is running (`docker exec annotrieve-genes-sync python -m gene_corpus.lock --check` exits 0).
  A plain `docker compose restart annotrieve-genes-nginx` keeps the old nginx config: it only finds a new API container.
- Roll back: `docker tag annotrieve-genes:before-update annotrieve-genes:latest`, then
  `docker compose up -d --no-build annotrieve-genes-api` (and `git checkout` the old commit if the compose file changed).
- Client address: the API and the nginx log both use the first `X-Forwarded-For` entry, as Annotrieve does;
  after a deploy, the `ip` field of `/data/annotrieve-xrefs/logs/api.log` must show visitors, not the proxy.
- Memory: the API container is capped at 4.5 GB. The runner starts no further download while the container
  uses more than `DOWNLOADS_START_BELOW_MEM_PCT` (75) percent of it. Watch `docker stats annotrieve-genes-api`
  during the first big download. `tools/stress_downloads.py` starts real downloads and samples the container.

## Building the served files

The API reads files built from the per-annotation shards (`<work-dir>/per_gff/<annotation_id>/genes.sqlite`). Run from the repository root:

```bash
# 1. shards: annotation report -> one genes.sqlite per annotation
PYTHONPATH=. python -m gene_corpus.harvest --gff-mode local --files-root /data/files --work-dir /data/gene_corpus

# 2. served files, published as <work-dir>/serve/current -> v<data_version>/
PYTHONPATH=. python -m gene_corpus.serve_build catalogue --work-dir /data/gene_corpus   # annotation metadata -> manifest
PYTHONPATH=. python -m gene_corpus.serve_build sidecars  --work-dir /data/gene_corpus   # one sorted sidecar per shard
PYTHONPATH=. python -m gene_corpus.serve_build build     --work-dir /data/gene_corpus   # presence.sqlite
PYTHONPATH=. python -m gene_corpus.serve_build loci      --work-dir /data/gene_corpus   # loci.sqlite
PYTHONPATH=. python -m gene_corpus.serve_build loci-ref  --work-dir /data/gene_corpus   # loci_ref.sqlite
```

Annotrieve's report wins for each annotation's taxid, organism, assembly, release date, lineage and, with `catalogue --files-root`, its GFF path (`<files-root>/<bgzip_path>`); the shard's own value is kept only where the report leaves a field empty.

`data_version` fingerprints the build's inputs: every column of every annotation row in the build (including GFF path and shard and sidecar fingerprints), its lineage and the files' schema version (`SCHEMA_VERSION` in `gene_corpus/sql/serve_presence.py`). It is known before building, a metadata-only change (a moved file, a corrected taxid) is a new version, and a schema change publishes as a new `v<data_version>/` even when the data did not change. `loci` and `loci-ref` carry the presence build's `data_version` and the API refuses a mismatch: after `build`, always run both again.

To publish only when all three files are ready, stage instead: `build --no-publish` writes `v<data_version>/presence.sqlite` and leaves `current` alone, `loci --version-dir <dir>` builds `loci.sqlite` and `loci_ref.sqlite` into it, and `publish --version-dir <dir>` checks that the three are full builds with one `data_version` before switching `current`.

`serve_build status` shows the manifest counts and `serve_build missing` lists catalogue annotations without a shard. The commands that write the work area (`serve_build catalogue`, `sidecars`, `build`, `loci`, `loci-ref`, `publish`, and `harvest`) take the sync's lock (`gene_corpus/lock.py`). While a sync runs they exit 75 with "a sync is running (lock …); try again later". Add `--wait` to queue behind it instead. Run them in the sync container (`docker compose exec annotrieve-genes-sync …`) so they see its lock. `tools/free_disk.py --apply` refuses the same way, or waits with `--wait`, and holds the lock from its first deletion to its last, so a sync cannot start under it (the scheduled one waits). It runs on the host, so the sync container takes the lock for it and keeps it until it ends (`docker exec -i annotrieve-genes-sync python -m gene_corpus.lock --hold`). It also removes `serve/tmp` entries older than an hour. Every command streams its input and keeps memory small (see `CLAUDE.md`); older `v<data_version>` directories stay in place until you remove them (`tools/free_disk.py`).

### Daily sync with Annotrieve

`gene_corpus.sync` keeps the index a mirror of what Annotrieve's production site serves. Annotrieve is the authority: an annotation it drops leaves the index at the next sync, however many it dropped at once, and there is no waiting period. If Annotrieve dropped something by mistake, fix or rerun it there and the next sync follows.

The `annotrieve-genes-sync` service in `docker-compose.yml` runs the sync every day at 07:00 Europe/Madrid. That is after Annotrieve's weekly import (Saturday 00:00), its record and file updates (Sunday 03:00 and 04:00), and its monthly prune of annotations whose source is gone (a Monday at 05:00), so a change in Annotrieve shows here within a day. A day with no change in Annotrieve does little: the report is read, nothing new is harvested, and the published version stays (`unchanged`). It uses the API's image and the same paths as the API container:

| In the container | On the host | Access |
|---|---|---|
| `/data/gene_corpus` (`--work-dir`) | `/data/annotrieve/gene_corpus` | read-write (the API mounts it read-only) |
| `/data/gene_corpus/serve/tmp` (scratch) | `/data/annotrieve/gene_corpus/serve/tmp` | read-write |
| `/data/annotations` (`--files-root`) | `${ANNOTATIONS_DATA_PATH:-/data/annotrieve/files}` | read-only |

The stored GFF paths are therefore `/data/annotations/<taxid>/<assembly>/<file>`, which the API opens directly. The first sync rewrites the older `/data/annotrieve/files/...` paths.

The service runs `python -m gene_corpus.sync --daily`. That is a loop that starts one sync per day as a child process (`--at` and `--timezone` change the time; `--weekly` with `--weekday` runs it once a week instead). If the container was down at the scheduled time, it runs the missed sync as soon as it starts again. A sync that failed (Annotrieve unreachable, a redeploy, a crashed step) is tried again 6 hours after it ended, at most 3 more times before the next day's sync. That holds as well for a sync that died without writing its report (killed, or the work area unreachable): the scheduler writes a `failed` report for it (`failed_step: start`), or, if it cannot write either, remembers the attempt itself. If no sync has ever run, it waits for the next 07:00.

One run, under a lock (`--lock-file`, default `/tmp/annotrieve-xrefs-sync.lock`; a second run exits 75; the scheduled service waits for it instead, `--wait`):

1. **catalogue**: fetch the annotation report (kept as `serve/sync/report.tsv`) and load it. The report wins for metadata. Added, removed and changed annotations are counted against the previous report. Removals are mirrored however many there are. When the report lost more than 10% of the previous one (`--warn-drop`), the run says so under `warnings` and `large_drop` in its report, in `sync_status.json` and in `/health`, and publishes all the same. If that run fails later on, the drop stays reported by the following runs until one publishes it. The report also carries each assembly's `refseq_category` (the `is_reference_genome` flag of `/hits`): an Annotrieve that refuses that column (HTTP 400 or 422) is read again without it, and a report without the column keeps the flags already stored. Only a broken report is refused: Annotrieve unreachable, a stream that broke off (a chunked stream without its end, fewer bytes than its `Content-Length`, or a response that is neither chunked nor sized, whose end cannot be checked), an empty report, missing columns, or a last row cut short. Then the sync fails at this step, nothing changes, `/health` shows it, and it is tried again 6 hours later.
2. **harvest**: catalogue annotations from Ensembl, GenBank or RefSeq whose shard file is missing. That covers new ones, ones that come back, and lost shards. A failure, or an id missing from the report the harvest downloads, is logged, the run continues, and the id is tried again at the next sync.
3. **sidecars**: only the shards that need one, meaning those harvested in this run, those registered but not indexed (pending or failed, retried), and indexed ones whose sidecar file is missing or whose manifest row lacks its counts. Shards never change after harvest, so the others are not re-read. `sidecars` exits 3 when some shards failed (they stay out of the index and are listed); any other non-zero code (a crash, a worker killed for lack of memory, exit 4) fails the sync. After a manual `harvest --force`, run `sidecars` by hand.
4. **absence**: per annotation, record the day the first sync did not find it in the catalogue (`missing_since`), and count the weeks in a row without it (`missing_syncs`, for the logs; the syncs of one week count once).
5. **predict**: compute the `data_version` of the inputs. If it equals the published one, the outcome is `unchanged` and nothing is built.
6. **stage**: `build --no-publish`, `loci` and `loci-ref` into `serve/v<data_version>/`. When the catalogue goes back to an earlier sync's state, its complete `v<data_version>` (usually the rollback version) is published again without a rebuild.
7. **publish**: check that the three files agree, then switch `serve/current` once. The API picks up the change with no restart.
8. **cleanup**:
   - Delete shard files of annotations missing for 4 weeks (`--remove-after`), that is 28 days after the first sync without them. The row stays as `removed`, so the same annotation coming back is harvested again under its old ordinal.
   - After a publish, delete version directories other than the new one and the one it replaced.

An annotation that leaves the catalogue is out of the index at the next sync: name searches, loci, xrefs and downloads stop returning it that day. Only its shard files wait the 28 days, on disk and never served. If Annotrieve brings it back within them, the next sync serves it again without a new harvest; after them, it is harvested again.

A cleanup error after a publish (a version directory still held open on NFS, say), or a stop during cleanup, does not fail the sync. The outcome stays `published`, the error is listed under `warnings` in the run's report and `sync_status.json`, and what was left is deleted at the next cleanup.

Any failure (an error, `docker stop`, Ctrl-C) leaves `current` as it was, deletes the staged directory and any half-written build files, and exits 1. Each step runs in a process group of its own: a stop asks the running step to stop (SIGINT, so its own clean-up runs), waits up to 2 minutes, then kills what is left of it, pool workers included. A sync starts by emptying `serve/tmp`, where a killed step may have left scratch runs. Each run writes `serve/sync/<UTC time>.json` (the last 26 are kept) and `serve/sync_status.json`, which `/health` shows as `sync`.

The heavy steps run as child processes, one at a time, each within the memory budget. The largest peaks seen in production are `loci` at about 660 MB, harvest at about 550 MB and `loci-ref` at about 160 MB. The sync container is capped at 2 GB (`mem_limit`), the budget of any job step; the API container at 3 GB (`CLAUDE.md`).

Harvest runs every GFF in a process of its own, capped at 1.2 GB of address space (`--max-memory-mb`, 0 = no cap). The sync harvests two GFFs at a time (`--harvest-workers`, 1 or 2; default 2), which lowers each cap to 1,000 MB so both stay within the 2 GB step budget. A GFF that needs more fails alone with `MemoryError`, or with "harvest process died" if it is killed, and is tried again at the next sync. The others go on. Inside one sequence, once the open window reaches `--memory-flush-units`, harvest writes the leading genes that end before the current line. In a GFF sorted by start, no later line can attach to those genes, so the shard is identical. A GFF that is not sorted by start (all gene lines first, then their children, say) is caught when a later line names a gene already written: it is harvested again without flushing inside a sequence, so no line is lost. On a synthetic 300,000-gene single chromosome, peak RSS fell from 1.1 GB to 320 MB at the sync's window of 200,000 (the IDs of written genes and transcripts are kept, as hashes, for that check). With `--workers 2`, each process is capped at 1,000 MB, so both stay within the 2 GB step budget. A report row listed twice is harvested once. A gene line repeated in a GFF (same ID, seqid, start, end and strand) used to fail the whole GFF on the shard's UNIQUE key. Now the first one is kept, and the skipped ones are counted in the log and in the shard's meta (`n_duplicate_genes`).

Temporary files never go to the host's small local disk. Every `serve_build` and `harvest` command, and the sync with all its steps, sends SQLite's temporary files (sort spills, temp tables) and Python's to `<work-dir>/serve/tmp` on the NFS work area (`gene_corpus/scratch.py`). SQLite reads `SQLITE_TMPDIR` only when it starts, so the commands also set its `temp_store_directory`. Only the empty lock file is local (`/tmp` in the container), because flock is unreliable on NFS.

While a new version is being built, three version directories exist at once: the rollback one, the live one and the new one, about 7 GB each in production. After the publish, two remain. The first sync after an upgrade always publishes a new version, because `data_version` is computed differently.

Setup on the server:
- The container must be able to write `/data/annotrieve/gene_corpus`. Set `GENE_CORPUS_UID` and `GENE_CORPUS_GID` in `.env` to the folder's owner (`stat -c '%u %g' /data/annotrieve/gene_corpus`). The default is 1000:1000.
- Start it with `docker compose up -d --build annotrieve-genes-sync`.
- The API and the sync use one image, `annotrieve-genes:latest` (about 245 MB), built once from `api/Dockerfile`. It holds the prebuilt gffread 0.12.9 binary (pinned by checksum; 0.12.9 is the first release with `-u`, which the genomic download needs) and the Python packages without pip or pysam's compile-only sources. Nothing is compiled during the build.

Upgrading from the annotrieve-xrefs names (services, containers and image were renamed; host folders, the lock file and the compose project stay as they were; the project name is pinned in `docker-compose.yml`, so a checkout in a folder with another name still finds the same volume and containers):
- Stop the old containers before pulling, so the old and new sync never run together and Traefik never routes to two nginx: `docker compose down` (with the old compose file), then `git pull`, then `docker compose up -d --build --remove-orphans`.
- A download that was running at that moment is queued again by the new runner; finished files in `/data/annotrieve-xrefs/sequences` are kept.
- If `.env` sets `PUBLIC_BASE_URL` or `NCBI_TOOL` to the old name, update them. `docker image rm annotrieve-xrefs:latest` frees the old image.

Useful commands:
- `docker logs annotrieve-genes-sync` shows the next scheduled run and each sync's log.
- `docker compose exec annotrieve-genes-sync python -m gene_corpus.sync --work-dir /data/gene_corpus --files-root /data/annotations` runs a sync now. The lock keeps it from overlapping the scheduled one.
- `/health` shows the last sync's outcome as `sync`.

---



## Appendix: local development

```bash
cp .env.example .env   # optional NCBI_API_KEY=
export GENE_CORPUS_HOST_DIR=/path/to/gene_corpus
export ANNOTATIONS_HOST_DIR=../annotrieve/files
docker compose -f docker-compose-dev.yml up --build
```

- API: [http://localhost:5003](http://localhost:5003)
- Via nginx: [http://localhost:95/annotrieve-genes/api/v1](http://localhost:95/annotrieve-genes/api/v1)



### Tests

```bash
pip install -r requirements-dev.txt
PYTHONPATH=api:. pytest gene_corpus/tests api/tests -q
```

## API schema

The OpenAPI schema is committed as `api/openapi.json` (interactive docs at `/docs` when the service runs). After changing a route or a model, regenerate it with `python3 tools/export_openapi.py`; a test fails when the file is stale. Unknown top-level fields in a `/downloads` body are rejected with `validation_error` instead of being ignored.
