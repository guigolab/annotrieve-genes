#!/usr/bin/env python3
"""Stress test for annotrieve-genes downloads, run on the server host (stdlib only).

  stress_downloads.py dry  NAMES            count genes/sequences of a name list (no download)
  stress_downloads.py run  N NAMES [MAXG]   start N downloads at once, each from its own fake address
                                  (X-Forwarded-For), sample the API container every second, and
                                  print a summary. Cancels everything if the host runs short of RAM.
NAMES is a comma list. The API is reached on its docker address, not through Traefik.
Environment: TAXIDS=8782,7898 (include_taxids), ACTION=cds|transcript|protein|genomic, VARY=1 (a different
request per download: equal requests are served from the stored result), OUT=file for the sampled rows.
"""
import json, os, subprocess, sys, threading, time, urllib.error, urllib.request

CONT = "annotrieve-genes-api"
ABORT_AVAIL_MB = 1200          # host MemAvailable below this: cancel everything
MAX_WAIT_S = 1800


def sh(*a):
    return subprocess.check_output(a, text=True).strip()


IP = sh("docker", "inspect", "-f", "{{range .NetworkSettings.Networks}}{{.IPAddress}} {{end}}", CONT).split()[0]
CID = sh("docker", "inspect", "-f", "{{.Id}}", CONT)
BASE = f"http://{IP}:5000"
CG = next(p for p in (f"/sys/fs/cgroup/system.slice/docker-{CID}.scope", f"/sys/fs/cgroup/docker/{CID}")
          if os.path.isdir(p))


def call(method, path, body=None, xff=None, timeout=90):
    r = urllib.request.Request(BASE + path, method=method,
                               data=None if body is None else json.dumps(body).encode())
    r.add_header("Content-Type", "application/json")
    if xff:
        r.add_header("X-Forwarded-For", xff)
    try:
        with urllib.request.urlopen(r, timeout=timeout) as f:
            raw = f.read()
            return f.status, (json.loads(raw) if raw[:1] in b"{[" else raw)
    except urllib.error.HTTPError as e:
        raw = e.read()
        try:
            return e.code, json.loads(raw)
        except Exception:
            return e.code, raw[:200]


def rd(path, default=0):
    try:
        return int(open(path).read().split()[0])
    except Exception:
        return default


def stat(path):
    out = {}
    try:
        for l in open(path):
            k, _, v = l.partition(" ")
            out[k] = int(v)
    except Exception:
        pass
    return out


def meminfo():
    d = {}
    for l in open("/proc/meminfo"):
        k, _, v = l.partition(":")
        d[k] = int(v.split()[0]) // 1024
    return d


def procs():
    """RSS in MiB of the container's processes, by kind."""
    rss = {"gunicorn": [], "gffread": 0, "gffread_n": 0, "other": 0}
    try:
        pids = open(f"{CG}/cgroup.procs").read().split()
    except Exception:
        return rss
    for pid in pids:
        try:
            st = open(f"/proc/{pid}/status").read()
            name = st.split("Name:")[1].split()[0]
            kb = int(st.split("VmRSS:")[1].split()[0])
        except Exception:
            continue
        mb = kb / 1024
        if name == "gffread":
            rss["gffread"] += mb
            rss["gffread_n"] += 1
        elif name in ("gunicorn", "python", "python3"):
            rss["gunicorn"].append(mb)
        else:
            rss["other"] += mb
    return rss


class Sampler(threading.Thread):
    def __init__(self):
        super().__init__(daemon=True)
        self.stop = threading.Event()
        self.rows = []
        self.abort = threading.Event()
        self.t0 = time.time()
        self.cpu0 = stat(f"{CG}/cpu.stat").get("usage_usec", 0)
        self.swap0 = meminfo()["SwapTotal"] - meminfo()["SwapFree"]

    def run(self):
        while not self.stop.is_set():
            ms, mi, cs = stat(f"{CG}/memory.stat"), meminfo(), stat(f"{CG}/cpu.stat")
            cur = rd(f"{CG}/memory.current")
            p = procs()
            row = {
                "t": time.time() - self.t0,
                "ws": (cur - ms.get("inactive_file", 0)) / 2**20,       # what the runner's check counts
                "cur": cur / 2**20, "peak": rd(f"{CG}/memory.peak") / 2**20,
                "anon": ms.get("anon", 0) / 2**20, "shmem": ms.get("shmem", 0) / 2**20,
                "limit": rd(f"{CG}/memory.max") / 2**20,
                "gunicorn_max": max(p["gunicorn"] or [0]), "gunicorn_sum": sum(p["gunicorn"]),
                "gffread_mb": p["gffread"], "gffread_n": p["gffread_n"],
                "host_avail": mi["MemAvailable"], "swap_used": mi["SwapTotal"] - mi["SwapFree"],
                "cpu_s": (cs.get("usage_usec", 0) - self.cpu0) / 1e6,
                "oom_kill": stat(f"{CG}/memory.events").get("oom_kill", 0),
                "nthreads": rd(f"{CG}/pids.current"),
            }
            self.rows.append(row)
            if row["host_avail"] < ABORT_AVAIL_MB:
                self.abort.set()
            self.stop.wait(1.0)


def summary(rows, t_from=0.0, t_to=1e12):
    r = [x for x in rows if t_from <= x["t"] <= t_to] or rows
    mx = lambda k: max(x[k] for x in r)
    mn = lambda k: min(x[k] for x in r)
    dur = r[-1]["t"] - r[0]["t"] or 1
    return {
        "samples": len(r), "seconds": round(dur),
        "container working set MiB (max)": round(mx("ws")), "container memory.current MiB (max)": round(mx("cur")),
        "container memory.peak MiB": round(mx("peak")), "limit MiB": round(r[-1]["limit"]),
        "anon MiB (max)": round(mx("anon")), "/dev/shm MiB (max)": round(mx("shmem")),
        "biggest gunicorn worker RSS MiB": round(mx("gunicorn_max")), "gunicorn workers RSS sum MiB (max)": round(mx("gunicorn_sum")),
        "gffread children (max at once)": mx("gffread_n"), "gffread RSS MiB (max)": round(mx("gffread_mb")),
        "container threads (max)": mx("nthreads"),
        "cpu cores used (avg)": round((r[-1]["cpu_s"] - r[0]["cpu_s"]) / dur, 2),
        "host MemAvailable MiB (min)": mn("host_avail"), "swap used MiB (max)": mx("swap_used"),
        "oom kills": mx("oom_kill"),
    }


VARIANTS = [("cds", "longest_cds"), ("transcript", "longest"), ("protein", "longest"),
            ("transcript", "longest_cds"), ("protein", "longest_cds")]   # equal requests are served from the stored result


def body_for(names, maxg, i=None):
    q = {"names": names, "alias": "include"}
    if os.environ.get("TAXIDS"):
        q["include_taxids"] = [int(x) for x in os.environ["TAXIDS"].split(",")]
    action, rule = os.environ.get("ACTION", "cds"), "longest"
    if i is not None and os.environ.get("VARY"):
        action, rule = VARIANTS[i % len(VARIANTS)]
    return {"action": action, "query": q, "transcript": rule, "on_error": "skip", "max_genes": maxg}


def dry(names, maxg=100000):
    s, j = call("POST", "/downloads?dry_run=true", body_for(names, maxg), xff="198.51.100.1")
    return s, j


def main():
    mode = sys.argv[1]
    if mode == "dry":
        names = sys.argv[2].split(",")
        s, j = dry(names)
        keep = ("n_genes", "n_sequences", "n_annotations", "estimate_seconds", "est_seconds", "eta_s", "plan_slot",
                "budget", "bp_upper_bound", "error", "detail")
        print(s, {k: j.get(k) for k in ("n_genes", "n_genes_at_least", "over_limit", "est_bp_upper_bound", "complete")} if isinstance(j, dict) else j)
        if s != 200:
            print(j)
        return
    n, names = int(sys.argv[2]), sys.argv[3].split(",")
    maxg = int(sys.argv[4]) if len(sys.argv) > 4 else 5000
    smp = Sampler(); smp.start(); time.sleep(3)
    base = smp.rows[-1] if smp.rows else {}
    print(f"api {BASE} cgroup {CG}\nbefore: working set {base.get('ws',0):.0f} MiB, host available {base.get('host_avail',0)} MiB, swap used {base.get('swap_used',0)} MiB", flush=True)
    jobs = []
    t_submit = time.time() - smp.t0
    for i in range(n):
        ip = f"198.51.100.{20 + i}"
        s, j = call("POST", "/downloads", body_for(names, maxg, i), xff=ip)
        print(f"POST #{i+1} from fake {ip}: HTTP {s}", {k: j.get(k) for k in ("id", "state", "n_genes", "queue_position") if isinstance(j, dict)} if isinstance(j, dict) else j, flush=True)
        if s in (200, 202) and isinstance(j, dict) and j.get("id"):
            jobs.append({"i": i + 1, "ip": ip, "id": j["id"], "seen": {}, "state": j.get("state"), "last": j})
    if not jobs:
        smp.stop.set(); return
    t_start = time.time()
    deadline = t_start + MAX_WAIT_S
    last_print = 0
    while time.time() < deadline:
        live = False
        for jb in jobs:
            s, j = call("GET", f"/downloads/{jb['id']}", xff=jb["ip"])
            if s == 200 and isinstance(j, dict):
                jb["last"] = j
                st = j.get("state")
                jb["seen"].setdefault(st, round(time.time() - t_start, 1))
                if st not in ("done", "failed", "cancelled", "expired"):
                    live = True
        if smp.abort.is_set():
            print("!! host MemAvailable below limit: cancelling all downloads", flush=True)
            for jb in jobs:
                call("DELETE", f"/downloads/{jb['id']}", xff=jb["ip"])
            break
        if time.time() - last_print > 15 and smp.rows:
            r = smp.rows[-1]; last_print = time.time()
            print(f"t={r['t']:6.0f}s ws={r['ws']:5.0f} cur={r['cur']:5.0f} anon={r['anon']:5.0f} shm={r['shmem']:4.0f} "
                  f"gunicorn_max={r['gunicorn_max']:5.0f} gffread={r['gffread_n']}x{r['gffread_mb']:4.0f} threads={r['nthreads']:3d} "
                  f"hostavail={r['host_avail']} swap={r['swap_used']} states={[jb['last'].get('state') for jb in jobs]}", flush=True)
        if not live:
            break
        time.sleep(2)
    t_end = time.time() - t_start
    time.sleep(3)
    smp.stop.set(); time.sleep(1.2)
    print("\n=== per download ===")
    for jb in jobs:
        j = {k: v for k, v in jb["last"].items() if k not in ("owner", "key_id", "links", "request")}
        print(f"#{jb['i']} {jb['id']} fake ip {jb['ip']}: first seen per state (s since submit) {jb['seen']}")
        print("   final:", json.dumps(j)[:700])
    print(f"\n=== container during the test (submit at t={t_submit:.0f}s, all finished after {t_end:.0f}s) ===")
    for k, v in summary(smp.rows, t_submit).items():
        print(f"  {k}: {v}")
    print("\n=== memory trace (every 20 s: working set, anon, shm, gunicorn max, gffread n, host avail) ===")
    for r in smp.rows[::20]:
        print(f"  t={r['t']:5.0f} ws={r['ws']:5.0f} anon={r['anon']:5.0f} shm={r['shmem']:4.0f} gun={r['gunicorn_max']:4.0f} gff={r['gffread_n']} avail={r['host_avail']}")
    json.dump(smp.rows, open(os.environ.get("OUT", "/tmp/stress_rows.json"), "w"))


main()
