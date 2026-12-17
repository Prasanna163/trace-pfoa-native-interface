"""Feed for the live dashboard (15_simulations/progress.html). Reads the run folders and nvidia-smi only.

Usage: python 36_progress.py          rewrite progress_data.js every 3 s until all runs finish
       python 36_progress.py --once   write it once and print the run table
"""
import json
import os
import re
import subprocess
import sys
import time
from collections import deque
from datetime import datetime, timedelta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JOBS = [("C36", "36 PFOA on each face"), ("C16", "16 PFOA on each face"),  # order of 27_queue_coverage.sh
        ("C36_salt", "36 per face, added NaCl"), ("C04", "4 PFOA on each face"), ("C00", "pure water"),
        ("C04_Ca", "4 per face, Ca2+ counter-ions"), ("C36_Ca", "36 per face, Ca2+ counter-ions"),  # 38_calcium_queue.sh
        ("C36_3dc", "36 per face, slab correction"), ("C00_3dc", "pure water, slab correction"),  # 40_3dc_queue.sh
        ("M2_trag_3dc", "one PFOA, slab correction", 10.0)]
TOTAL_NS, EVERY, PREP = 20.0, 3, timedelta(minutes=5)  # default run length; PREP: minimisation + 200 ps NVT
STALL = 600  # seconds without a file change before a run is flagged
STEP = re.compile(r"^ +Step +Time\s*\n +\d+ +([\d.]+)", re.M)
STAMP = r" mdrun on rank 0 (.+)"


def when(text):
    return datetime.strptime(text.strip(), "%a %b %d %H:%M:%S %Y")


def energies(block):
    """First 'Energies' table of one log step as {name: value}; GROMACS uses 15-character columns."""
    out, lines = {}, block.split("Energies (kJ/mol)", 1)
    if len(lines) < 2:
        return out
    rows = lines[1].split("\n")[1:]
    for head, vals in zip(rows[::2], rows[1::2]):
        if not head.strip():
            break
        names = [head[i:i + 15].strip() for i in range(0, len(head.rstrip()), 15)]
        try:
            out.update(zip(names, map(float, vals.split())))
        except ValueError:  # table only half written
            break
    return out


def parse_log(text, saved):
    """Return (ns reached, ns/day since the last start or None, finish time or None, [[ns, T, Epot]])."""
    marks = list(STEP.finditer(text))
    ns = float(marks[-1].group(1)) / 1000 if marks else 0.0
    samples = {}
    for m, nxt in zip(marks, marks[1:] + [None]):
        e = energies(text[m.end():nxt.start() if nxt else len(text)])
        if "Temperature" in e and "Potential" in e:
            t = float(m.group(1)) / 1000
            samples[t] = [t, e["Temperature"], e["Potential"]]
    samples = [samples[k] for k in sorted(samples)]
    done = re.search("Finished" + STAMP, text)
    if done:
        perf = re.findall(r"^Performance: +([\d.]+)", text, re.M)
        return ns, float(perf[-1]) if perf else None, when(done.group(1)), samples
    starts = list(re.finditer("Started" + STAMP, text))
    if not starts:
        return ns, None, None, samples
    since = STEP.findall(text[starts[-1].end():])
    days = (saved - when(starts[-1].group(1))).total_seconds() / 86400
    gained = ns - float(since[0]) / 1000 if since else 0.0
    return ns, gained / days if gained > 0.2 and days > 0 else None, None, samples


_t = ("Started mdrun on rank 0 Sun Nov 29 00:00:00 2026\n   Step   Time\n      0    0.00000\n"
      "           Step           Time\n        5000000    10000.00000\n\n   Energies (kJ/mol)\n"
      "      Potential    Temperature\n   -1.50000e+05    2.98000e+02\n\n")
assert parse_log(_t, datetime(2026, 11, 29, 2, 24)) == (10.0, 100.0, None, [[10.0, 298.0, -150000.0]])
assert parse_log("", datetime(2026, 1, 1)) == (0.0, None, None, [])

_cache = {}


def read_log(path):
    stat = os.stat(path)
    key = (stat.st_mtime, stat.st_size)
    if _cache.get(path, (None,))[0] != key:
        with open(path, errors="replace") as f:
            _cache[path] = (key, parse_log(f.read(), datetime.fromtimestamp(stat.st_mtime)))
    return stat.st_mtime, _cache[path][1]


def status():
    now, rate, free, rows = datetime.now(), None, None, []
    for job, what, *length in JOBS:
        tot = length[0] if length else TOTAL_NS
        d = os.path.join(ROOT, "runs", job)
        path = lambda n: os.path.join(d, n)
        ns, state, end, saved, samples = 0.0, "queued", None, None, []
        if os.path.exists(path("prod.log")):
            saved, (ns, r, finished, samples) = read_log(path("prod.log"))
            rate = r or rate
            if os.path.exists(path("prod.gro")):
                state, ns, end, free = "done", tot, finished, finished
            else:
                state = "running"
                if rate:
                    end = free = datetime.fromtimestamp(saved) + timedelta(days=(tot - ns) / rate)
        elif os.path.exists(path("em.log")) or os.path.exists(path("em.tpr")):
            state = "preparing"
            if rate:
                end = free = now + PREP + timedelta(days=tot / rate)
        elif rate and free:
            end = free = max(free, now) + PREP + timedelta(days=tot / rate)
        if state in ("running", "preparing"):
            newest = max(os.path.getmtime(path(n)) for n in os.listdir(d))
            if time.time() - newest > STALL:
                state, end, free, rate = "not updating", None, None, None
        rows.append(dict(job=job, what=what, state=state, ns=ns, total=tot,
                         rate=rate if state in ("running", "done") else None,
                         end=int(end.timestamp() * 1000) if end else None,
                         saved=int(saved * 1000) if saved else None, samples=samples))
    return rows


def gpu():
    try:
        q = "temperature.gpu,utilization.gpu,power.draw,memory.used,clocks.sm"
        line = subprocess.run(["nvidia-smi", f"--query-gpu={q}", "--format=csv,noheader,nounits"],
                              capture_output=True, text=True, timeout=5, check=True).stdout.splitlines()[0]
    except (OSError, subprocess.SubprocessError, IndexError):
        return None
    vals = []
    for v in line.split(","):
        try:
            vals.append(float(v))
        except ValueError:  # "[N/A]" on some laptop GPUs
            vals.append(None)
    return [int(time.time() * 1000)] + vals


history = deque(maxlen=200)  # 10 minutes at one reading per 3 s
out = os.path.join(ROOT, "progress_data.js")
while True:
    try:
        rows = status()
        reading = gpu()
        if reading:
            history.append(reading)
        focus = next((r for r in rows if r["state"] in ("running", "preparing", "not updating")), None) \
            or next((r for r in reversed(rows) if r["state"] == "done"), rows[0])
        data = dict(now=int(time.time() * 1000), total=TOTAL_NS, gpu=list(history), focus=focus["job"],
                    samples=focus["samples"], jobs=[{k: v for k, v in r.items() if k != "samples"} for r in rows])
        with open(out + ".tmp", "w", encoding="utf-8") as f:
            f.write("pfasUpdate(" + json.dumps(data, allow_nan=False) + ")")
        os.replace(out + ".tmp", out)
        if all(r["state"] == "done" for r in rows) or "--once" in sys.argv:
            for r in rows:
                end = datetime.fromtimestamp(r["end"] / 1000).strftime("%d %b %H:%M") if r["end"] else ""
                print(r["job"], r["state"], f"{r['ns']:.1f} ns", end)
            print(f"{len(data['samples'])} log samples for {data['focus']}; GPU {reading}")
            break
    except (OSError, ValueError) as e:  # a file mid-write or locked: try again next cycle
        if "--once" in sys.argv:
            raise
        print("skipped one update:", e, flush=True)
    time.sleep(EVERY)
