"""Runtime settings for the annotrieve-genes API."""
from __future__ import annotations

import os
from pathlib import Path


def _env_int(name: str, default: int) -> int:
    raw = os.getenv(name)
    if raw is None or not str(raw).strip():
        return default
    return int(raw)


def _env_float(name: str, default: float) -> float:
    raw = os.getenv(name)
    if raw is None or not str(raw).strip():
        return default
    return float(raw)


class Settings:
    # Corpus work-dir: per_gff/<id>/genes.sqlite and serve/ (published index versions).
    GENE_CORPUS_DIR: str = os.getenv("GENE_CORPUS_DIR", "")

    # Presence index: directory holding the ``current`` symlink to
    # ``v<data_version>/presence.sqlite``. /names and /hits read it (symbol vs
    # alias aware); without it they answer 503.
    PRESENCE_DIR: str = os.getenv("PRESENCE_DIR", "")

    # /loci: base URL of the Annotrieve API (used to build ready-made GFF slice links),
    # export row cap, per-request page cache and concurrent streams per worker.
    ANNOTRIEVE_API_BASE: str = os.getenv(
        "ANNOTRIEVE_API_BASE", "https://genome.crg.es/annotrieve/api/v0")
    # Public base of Annotrieve's file server (whole bgzipped GFFs): {base}/{taxid}/{assembly}/{file}.
    ANNOTRIEVE_FILES_BASE: str = os.getenv(
        "ANNOTRIEVE_FILES_BASE", "https://genome.crg.es/annotrieve/files")
    LOCI_MAX_ROWS: int = _env_int("LOCI_MAX_ROWS", 2_000_000)
    # /distributions: refuse a request that would read more gene rows than this (0 = no limit).
    DISTRIBUTIONS_MAX_LOCI: int = _env_int("DISTRIBUTIONS_MAX_LOCI", 5_000_000)
    LOCI_CACHE_KIB: int = _env_int("LOCI_CACHE_KIB", 16384)
    LOCI_MAX_INFLIGHT: int = _env_int("LOCI_MAX_INFLIGHT", 3)

    # Negative cache_size is KiB.
    READ_CACHE_SIZE: int = _env_int("READ_CACHE_SIZE", -2048)

    # Search index in RAM. When set, presence.sqlite is copied from the
    # (NFS) version directory into this directory, which must be on tmpfs (for example /dev/shm/...),
    # once per data version and shared by all workers. Empty = read it in place, as before.
    PRESENCE_RAM_DIR: str = os.getenv("PRESENCE_RAM_DIR", "")
    # Largest presence.sqlite (MB) that may be copied into RAM; bigger files are read in place.
    PRESENCE_RAM_MAX_MB: int = _env_int("PRESENCE_RAM_MAX_MB", 450)
    # SQLite page cache (KiB) of a connection that reads the RAM copy: pages are memory-mapped from
    # the tmpfs file, so the private cache can stay small.
    PRESENCE_RAM_CACHE_KIB: int = _env_int("PRESENCE_RAM_CACHE_KIB", 2048)
    # Seconds between checks of the published `current` link (0 = check on every request).
    PRESENCE_RECHECK_S: float = _env_float("PRESENCE_RECHECK_S", 0.0)

    # Threads that run request handlers per worker (framework default 40). Each thread keeps its own
    # read connections, so this also caps the number of open connections.
    THREADPOOL_SIZE: int = _env_int("THREADPOOL_SIZE", 12)

    # /annotations/*: concurrent requests per worker (each opens a multi-GB shard) and the longest
    # a single request may spend reading it (seconds) before it is stopped with a 503.
    ANNOTATIONS_MAX_INFLIGHT: int = _env_int("ANNOTATIONS_MAX_INFLIGHT", 3)
    ANNOTATIONS_QUERY_BUDGET_S: float = _env_float("ANNOTATIONS_QUERY_BUDGET_S", 50.0)

    # Concurrent /hits requests per worker (each can hold tens of MB while it builds its answer).
    HITS_MAX_INFLIGHT: int = _env_int("HITS_MAX_INFLIGHT", 5)
    # Concurrent /names requests per worker (a taxon or source filter reads the postings of up to 500
    # names); over it 503 names_busy with Retry-After.
    NAMES_MAX_INFLIGHT: int = _env_int("NAMES_MAX_INFLIGHT", 4)

    # On-disk annotation GFFs (same host tree as Annotrieve).
    ANNOTATIONS_DIR: str = os.getenv("ANNOTATIONS_DIR", "")
    # Optional harvest --files-root prefix to strip from annotation.gff_path.
    ANNOTATIONS_GFF_PATH_PREFIX: str = os.getenv(
        "ANNOTATIONS_GFF_PATH_PREFIX", ""
    )

    # NCBI E-utilities (key from .env only — never compose literals).
    NCBI_API_KEY: str = os.getenv("NCBI_API_KEY", "")
    NCBI_EMAIL: str = os.getenv("NCBI_EMAIL", "annotrieve-xrefs@crg.eu")
    NCBI_TOOL: str = os.getenv("NCBI_TOOL", "annotrieve-genes")
    # Fetch threads of one download. A request takes 0.5 to 1 s, so a download alone on a rate of
    # R/s needs R to R/2 threads to use all of it (27/s: up to 27). The rate limiter paces them.
    NCBI_WORKERS: int = _env_int("NCBI_WORKERS", 32)
    NCBI_USER_KEY_WORKERS: int = _env_int("NCBI_USER_KEY_WORKERS", 8)
    # Requests per second of the service's own key, for all its downloads together; the running
    # downloads split it equally (one alone gets it all, three get a third each). 0 = 9 with a
    # key, 2.5 without (NCBI's defaults, minus a margin). Raise only as far as NCBI granted.
    NCBI_RATE_PER_S: float = _env_float("NCBI_RATE_PER_S", 0.0)
    # Requests per second of a key a user brings (NCBI's default limit per key is 10).
    NCBI_USER_KEY_RATE_PER_S: float = _env_float("NCBI_USER_KEY_RATE_PER_S", 9.0)
    # All API processes on a host share ONE NCBI budget through a small lock file (default: next to
    # the sequences results; set this to put it elsewhere, for example a volume shared by replicas).
    NCBI_RATE_STATE_FILE: str = os.getenv("NCBI_RATE_STATE_FILE", "")
    # How long an answer to "is NCBI up?" is kept before the next caller of GET /ncbi/status asks NCBI
    # again (one tiny request). 0 = never ask (the status stays "unknown").
    NCBI_STATUS_TTL_S: float = _env_float("NCBI_STATUS_TTL_S", 30.0)
    # Only used when that file cannot be opened: each process then limits itself to
    # rate / NCBI_PROCESSES (set it to the number of gunicorn workers).
    NCBI_PROCESSES: int = _env_int("NCBI_PROCESSES", 1)

    # Downloads (FASTA) endpoint.
    # A download (POST /downloads) holds at most this many genes and this many sequences (a gene
    # gives one sequence unless the transcript rule keeps several).
    SEQUENCES_MAX_GENES: int = _env_int("SEQUENCES_MAX_GENES", 5000)
    SEQUENCES_MAX_SEQUENCES: int = _env_int("SEQUENCES_MAX_SEQUENCES", 5000)
    # POST /downloads counts the sequences of a request that can give several per gene before
    # queueing (local GFF reads, inside the HTTP request). Above this many genes it is skipped, so the
    # request stays short; the runner still refuses a job that goes over SEQUENCES_MAX_SEQUENCES.
    SEQUENCES_PRECOUNT_MAX_GENES: int = _env_int("SEQUENCES_PRECOUNT_MAX_GENES", 1000)
    # ... and for at most this many seconds (nginx gives /downloads 60 s): past it POST /downloads
    # queues the download anyway (the runner refuses it if it goes over SEQUENCES_MAX_SEQUENCES)
    # and a dry run answers n_sequences null with a note.
    SEQUENCES_PRECOUNT_BUDGET_S: float = _env_float("SEQUENCES_PRECOUNT_BUDGET_S", 40.0)
    SEQUENCES_PLAN_MAX_GENES: int = _env_int("SEQUENCES_PLAN_MAX_GENES", 200)
    # /transcripts waits at most this long for one of the open indexes it shares with the running
    # downloads, per gene; past it, 503 plan_busy (nginx gives a request 60 s).
    SEQUENCES_PLAN_INDEX_WAIT_S: float = _env_float("SEQUENCES_PLAN_INDEX_WAIT_S", 20.0)
    # Concurrent GFF-reading requests (/transcripts, the sequence count of POST /downloads) per
    # worker. Their open indexes come from the RESOLVE_WORKERS pool below, not on top of it.
    SEQUENCES_PLAN_MAX_INFLIGHT: int = _env_int("SEQUENCES_PLAN_MAX_INFLIGHT", 3)
    # Batches a download keeps ahead of the one being written: their GFFs are read and their NCBI
    # windows queued on the download's NCBI_WORKERS threads, so NCBI is never left waiting at a
    # batch edge and the NCBI rate is the limit. 1 = only the next batch.
    SEQUENCES_FETCH_BATCHES: int = _env_int("SEQUENCES_FETCH_BATCHES", 3)
    # A batch ends at this many genes or this many base pairs of genes, whichever comes first
    # (a download holds SEQUENCES_FETCH_BATCHES + 1 batches of fetched sequence).
    SEQUENCES_BATCH_GENES: int = _env_int("SEQUENCES_BATCH_GENES", 50)
    SEQUENCES_BATCH_BP: int = _env_int("SEQUENCES_BATCH_BP", 8_000_000)
    # Per gunicorn worker, shared by ALL running downloads and the GFF-reading requests
    # (/transcripts, the sequence count of POST /downloads): GFF resolving (one open index each,
    # up to SEQUENCES_MAX_INDEX_MB). Shared by the downloads: gffread children (up to
    # GFFREAD_MAX_DATA_MB each). Worst case in RAM, about RESOLVE_WORKERS * 256 MB per worker +
    # GFFREAD_WORKERS * 128 MB (about 1.3 GB in the worker running downloads, 0.8 GB in the other).
    SEQUENCES_RESOLVE_WORKERS: int = _env_int("SEQUENCES_RESOLVE_WORKERS", 3)
    SEQUENCES_GFFREAD_WORKERS: int = _env_int("SEQUENCES_GFFREAD_WORKERS", 4)
    # Downloads (requests, status, gzipped FASTA, quota ledger) live here, shared by all workers.
    SEQUENCES_RESULTS_DIR: str = os.getenv("SEQUENCES_RESULTS_DIR", "")
    # How long files stay: after the first complete download, if never downloaded, if failed.
    DOWNLOAD_KEEP_AFTER_FETCH_S: int = _env_int("DOWNLOAD_KEEP_AFTER_FETCH_S", 600)
    DOWNLOAD_KEEP_UNFETCHED_S: int = _env_int("DOWNLOAD_KEEP_UNFETCHED_S", 7200)
    DOWNLOAD_KEEP_FAILED_S: int = _env_int("DOWNLOAD_KEEP_FAILED_S", 3600)
    # Downloads stored at once (any state) and waiting in the queue at once; over either, a new
    # download is refused with 503. Finished ones are never removed to make room.
    SEQUENCES_MAX_RESULTS: int = _env_int("SEQUENCES_MAX_RESULTS", 100)
    DOWNLOADS_MAX_QUEUED: int = _env_int("DOWNLOADS_MAX_QUEUED", 50)
    # Per client IP: downloads waiting or running now, and new downloads in the last 24 hours
    # (like the GFF upload quota in Annotrieve). A request equal to a stored download is free.
    # 0 disables a limit.
    SEQUENCES_IP_MAX_ACTIVE: int = _env_int("SEQUENCES_IP_MAX_ACTIVE", 2)
    DOWNLOADS_PER_DAY: int = _env_int("DOWNLOADS_PER_DAY", 10)
    # A download of at most this many genes (and sequences) does not use the daily quota; it still
    # counts toward the active limit, the nginx rate limit and the fair queue. 0 = every download
    # uses the quota.
    DOWNLOADS_FREE_MAX_GENES: int = _env_int("DOWNLOADS_FREE_MAX_GENES", 50)
    # The runner picks the queued download of the client that used the least runner time in the last
    # DOWNLOADS_FAIR_WINDOW_S seconds (ties: oldest first), so one client's big downloads cannot make
    # everyone else wait behind them. 0 = plain first come, first served.
    DOWNLOADS_FAIR_WINDOW_S: int = _env_int("DOWNLOADS_FAIR_WINDOW_S", 3600)
    # Downloads that run at once: on the service's NCBI key, and on keys users bring (header
    # X-NCBI-API-Key; one running per key, not counted in the daily quota, waiting or running per
    # client up to DOWNLOADS_KEY_IP_MAX_ACTIVE, besides the SEQUENCES_IP_MAX_ACTIVE without a key).
    DOWNLOADS_SERVER_SLOTS: int = _env_int("DOWNLOADS_SERVER_SLOTS", 3)
    DOWNLOADS_KEY_SLOTS: int = _env_int("DOWNLOADS_KEY_SLOTS", 3)
    DOWNLOADS_KEY_IP_MAX_ACTIVE: int = _env_int("DOWNLOADS_KEY_IP_MAX_ACTIVE", 3)
    # The runner starts no further download while others run and the container's memory is above
    # this percent of its limit; the download stays queued. Never holds the only one. 0 = off.
    DOWNLOADS_START_BELOW_MEM_PCT: int = _env_int("DOWNLOADS_START_BELOW_MEM_PCT", 75)
    # Users' keys are held in RAM only, one file per download, until it ends. Default
    # /dev/shm/annotrieve-keys: shared by the workers, gone when the container restarts.
    DOWNLOADS_KEY_DIR: str = os.getenv("DOWNLOADS_KEY_DIR", "")
    # One runner for the whole container: it holds this lock and works the slots above.
    DOWNLOADS_LOCK_FILE: str = os.getenv("DOWNLOADS_LOCK_FILE", "")
    DOWNLOADS_POLL_S: float = _env_float("DOWNLOADS_POLL_S", 2.0)
    # Public base of this API (scheme, host and path prefix) used in links, because the app sits
    # behind a path-rewriting proxy and cannot see its public URL.
    PUBLIC_BASE_URL: str = os.getenv("PUBLIC_BASE_URL", "")
    # Skip genes of annotations whose GFF index (.csi) is bigger than this many MiB on disk:
    # opening it needs about as much memory again (0 = no limit).
    SEQUENCES_MAX_INDEX_MB: float = _env_float("SEQUENCES_MAX_INDEX_MB", 256.0)
    SEQUENCES_MAX_WINDOW_BP: int = _env_int("SEQUENCES_MAX_WINDOW_BP", 5_000_000)
    # A gene spanning more than this is skipped (window_too_large) before its GFF lines are read.
    # Larger than the window: a long gene can still give a short transcript.
    SEQUENCES_MAX_GENE_SPAN_BP: int = _env_int("SEQUENCES_MAX_GENE_SPAN_BP", 20_000_000)
    SEQUENCES_COALESCE_GAP_BP: int = _env_int("SEQUENCES_COALESCE_GAP_BP", 10_000)
    SEQUENCES_CACHE_MB: int = _env_int("SEQUENCES_CACHE_MB", 32)
    SEQUENCES_DEADLINE_S: float = _env_float("SEQUENCES_DEADLINE_S", 3600.0)
    # Data-size limit (MB) of each gffread child; it is also the first process the kernel kills when
    # the container runs out of memory. 0 = no limit.
    GFFREAD_MAX_DATA_MB: int = _env_int("GFFREAD_MAX_DATA_MB", 128)
    # Browsers and the nginx cache may reuse an answer this long; after that they ask again with the
    # data-version ETag and get a cheap 304 while the data has not changed. 0 = no Cache-Control.
    HTTP_CACHE_MAX_AGE_S: int = _env_int("HTTP_CACHE_MAX_AGE_S", 300)
    GFFREAD_BIN: str = os.getenv("GFFREAD_BIN", "gffread")
    GFFREAD_TIMEOUT_S: float = _env_float("GFFREAD_TIMEOUT_S", 120.0)


settings = Settings()


def gene_corpus_dir() -> Path | None:
    raw = (settings.GENE_CORPUS_DIR or "").strip()
    if not raw:
        return None
    return Path(raw)


def annotations_dir() -> Path | None:
    raw = (settings.ANNOTATIONS_DIR or "").strip()
    if not raw:
        return None
    return Path(raw)


def presence_dir() -> Path | None:
    raw = (settings.PRESENCE_DIR or "").strip()
    return Path(raw) if raw else None


def presence_ram_dir() -> Path | None:
    raw = (settings.PRESENCE_RAM_DIR or "").strip()
    return Path(raw) if raw else None
