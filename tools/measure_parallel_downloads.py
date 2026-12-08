"""Speed and peak memory of several FASTA downloads running at once, on real GFF files.

NCBI is replaced by a stand-in that answers after ``--latency`` seconds, so nothing leaves the
machine; gffread and the GFF files are real. Run it in a container with the API's memory limit:

    docker run --rm --memory=2g --memory-swap=2g -v $PWD:/repo:ro \
        -v /data/annotrieve/files:/data/annotations:ro -e PYTHONPATH=/repo/api:/repo \
        -e ANNOTATIONS_DIR=/data/annotations annotrieve-genes:latest \
        python /repo/tools/measure_parallel_downloads.py

Two kinds of download: "one" takes many genes of one large annotation (limited by NCBI), "many"
takes a few genes of many annotations, largest indexes first (limited by reading GFF files). The
peak is the whole container's (cgroup), which includes the gffread children and the page cache.
"""
import argparse
import random
import re
import resource
import tempfile
import threading
import time
from pathlib import Path
from urllib.parse import parse_qsl

import httpx
import pysam

import settings
from helpers.ncbi_eutils import NcbiEutilsClient
from services.seq_export import run_export
from services.seq_genes import Gene
from services.seq_request import parse_request

_ASM = re.compile(r"GC[AF]_\d+\.\d+")


def annotations(root: Path):
    """(taxid, accession, gff) of the files with a seqid table, largest index first."""
    found = []
    for csi in root.glob("*/GC*/*.gff.gz.csi"):
        folder = csi.parent
        if (folder / "chromosomes.json").is_file() or (folder / "chr_aliases.tsv").is_file():
            found.append((csi.stat().st_size, int(folder.parent.name), folder.name, csi.with_suffix("")))
    return [f[1:] for f in sorted(found, reverse=True)]


def genes_of(ord_: int, taxid: int, accession: str, gff: Path, n: int, every: int):
    out, seen = [], 0
    with pysam.TabixFile(str(gff), index=str(gff) + ".csi") as tbx:
        for contig in tbx.contigs:
            for line in tbx.fetch(contig):
                c = line.split("\t")
                if len(c) < 9 or c[2] != "gene":
                    continue
                m = re.search(r"(?:^|;)ID=([^;]+)", c[8])
                if not m:
                    continue
                seen += 1
                if seen % every:
                    continue
                out.append(Gene(ord=ord_, annotation_id=f"a{ord_}", local_id=len(out), organism="x",
                                accession=accession, taxid=taxid, gff_path=str(gff), seqid=c[0],
                                start=int(c[3]), end=int(c[4]), strand=c[6], symbol=m.group(1),
                                gene_id=m.group(1)))
                if len(out) >= n:
                    return out
    return out


class StandIn:
    def __init__(self, latency: float) -> None:
        self.latency, self.requests, self.lock = latency, {}, threading.Lock()

    def __call__(self, request: httpx.Request) -> httpx.Response:
        p = dict(parse_qsl(request.content.decode()))
        time.sleep(self.latency * random.uniform(0.7, 1.5))
        n = int(p["seq_stop"]) - int(p["seq_start"]) + 1
        with self.lock:
            key = p.get("api_key", "")
            self.requests[key] = self.requests.get(key, 0) + 1
        return httpx.Response(200, text=">x\n" + "ACGTTGCA" * (n // 8) + "A" * (n % 8) + "\n")


def cgroup_peak() -> str:
    try:
        return f"{int(Path('/sys/fs/cgroup/memory.peak').read_text()) / 1048576:.0f} MiB"
    except OSError:
        return "unknown (no cgroup v2)"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", default="one,many,one,many,one,many",
                    help="first --server-jobs spend the service's budget, the rest a key each")
    ap.add_argument("--server-jobs", type=int, default=3)
    ap.add_argument("--genes", type=int, default=600)
    ap.add_argument("--rate", type=float, default=27.0)
    ap.add_argument("--latency", type=float, default=0.5)
    ap.add_argument("--serial", action="store_true", help="one download after the other, to compare")
    args = ap.parse_args()
    s = settings.settings
    s.NCBI_API_KEY, s.NCBI_RATE_PER_S = "", args.rate
    anns = annotations(Path(s.ANNOTATIONS_DIR))
    print(f"{len(anns)} annotations with a seqid table", flush=True)
    kinds = args.jobs.split(",")
    work = Path(tempfile.mkdtemp(prefix="measure-"))
    stand_in = StandIn(args.latency)
    base = NcbiEutilsClient(rate_per_sec=args.rate, cache_mb=s.SEQUENCES_CACHE_MB,
                            transport=httpx.MockTransport(stand_in), state_file=work / "rate")
    jobs = []
    for j, kind in enumerate(kinds):
        if kind == "one":
            taxid, acc, gff = anns[j]
            genes = genes_of(j, taxid, acc, gff, args.genes, every=7)
        else:
            genes = []
            for k, (taxid, acc, gff) in enumerate(anns[: args.genes // 5]):
                genes += genes_of(1000 * (j + 1) + k, taxid, acc, gff, 5, every=11 + j)
        jobs.append((kind, [(g.locus_ref, g, "") for g in genes]))
    print(f"prepared; peak so far {cgroup_peak()}", flush=True)
    try:
        Path("/sys/fs/cgroup/memory.peak").write_text("0")
    except OSError:
        pass
    req = parse_request({"action": "cds", "query": {"names": ["x"]}})
    results = {}

    def run(j: int) -> None:
        kind, items = jobs[j]
        own = j >= args.server_jobs
        client = base.with_key(f"{j:036d}") if own else base
        if own:                                              # the stand-in is local: 9/s per key
            from helpers.ncbi_eutils import SharedRateLimiter
            client._bucket = SharedRateLimiter(s.NCBI_USER_KEY_RATE_PER_S, work / f"rate-{j}")
        t = time.monotonic()
        try:
            r = run_export(req, items, out_dir=work / f"job{j}", total=len(items), client=client,
                           fetch_threads=s.NCBI_USER_KEY_WORKERS if own else s.NCBI_WORKERS)
            note = f"genes={r.n_genes} seqs={r.n_sequences} skipped={r.n_skipped} {r.reasons}"
        except Exception as exc:                             # noqa: BLE001
            note = f"FAILED {exc!r}"
        results[j] = (kind, "own key" if own else "service key", time.monotonic() - t, note,
                      stand_in.requests.get(f"{j:036d}") if own else None)

    t0 = time.monotonic()
    threads = [threading.Thread(target=run, args=(j,)) for j in range(len(jobs))]
    for t in threads:
        t.start()
        if args.serial:
            t.join()
    for t in threads:
        t.join()
    wall = time.monotonic() - t0
    for j in sorted(results):
        kind, who, secs, note, n = results[j]
        extra = f" requests={n} ({n / secs:.1f}/s)" if n else ""
        print(f"job {j} {kind:4s} {who:11s} {secs:6.1f} s{extra}  {note}")
    shared = stand_in.requests.get("", 0)
    print(f"all {len(jobs)} jobs: {wall:.1f} s; service key {shared} requests ({shared / wall:.1f}/s over the run)")
    print(f"container peak {cgroup_peak()}; python peak RSS "
          f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MiB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
