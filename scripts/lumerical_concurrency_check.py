"""Lumerical concurrency / license-seat / retention check (BEEF issue #35).

1. N independent straight-strip sections (lengths spread over --lengths) solved one by one with
   all --cores threads, then with ``lumerical_jobs.run_concurrent`` at each --concurrency k
   (threads = cores // k): wall time and max |T - T_serial|.
2. Seats: while each phase runs, ``lmutil lmstat`` is polled (--lmutil; the server comes from
   ANSYSLMD_LICENSE_FILE) and this host's lum_fdtd_gui / lum_fdtd_solve checkouts are counted;
   plus single engines at --seat-threads to get solve seats vs. threads.
3. Lumerical's job manager: ``addjob`` + ``runjobs`` on two saved projects (in a subprocess with
   a timeout): does it run them on this machine?
4. A failed checkout: the engine and a session against an unreachable license server
   (127.0.0.1): error or wait?
5. Retention: keep_fsp + export_data on one run; the exported arrays.

    python scripts/lumerical_concurrency_check.py --cores 24 --concurrency 2 4 8 \\
        --lmutil $ANSYS/licensingclient/linx64/lmutil --out conc
"""
import argparse
import json
import os
import re
import socket
import subprocess
import sys
import threading
import time
from functools import partial
from pathlib import Path

import numpy as np

HOST = socket.gethostname().split(".")[0]


class SeatSampler:
    """Polls lmstat for this host's checkouts of each feature; keeps the peak per phase."""

    def __init__(self, lmutil, features=("lum_fdtd_gui", "lum_fdtd_solve"), every=2.0):
        self.lmutil, self.features, self.every = lmutil, features, every
        self.server = os.environ.get("ANSYSLMD_LICENSE_FILE") or os.environ.get("LM_LICENSE_FILE")
        self.peak, self.phase, self._stop = {}, None, threading.Event()
        if lmutil and self.server:
            threading.Thread(target=self._loop, daemon=True).start()

    def sample(self):
        out = {}
        for feat in self.features:
            try:
                txt = subprocess.run([self.lmutil, "lmstat", "-c", self.server, "-f", feat],
                                     capture_output=True, text=True, timeout=30).stdout
            except Exception:                                   # noqa: BLE001
                continue
            n = 0
            for line in txt.splitlines():
                if HOST in line and "start" in line:
                    m = re.search(r"(\d+) licenses", line)
                    n += int(m.group(1)) if m else 1
            out[feat] = n
        return out

    def _loop(self):
        while not self._stop.is_set():
            if self.phase is None:
                time.sleep(0.5)
                continue
            s = self.sample()
            if self.phase is not None:
                pk = self.peak.setdefault(self.phase, {})
                for k, v in s.items():
                    pk[k] = max(pk.get(k, 0), v)
            time.sleep(self.every)

    def start(self, phase):
        self.phase = phase
        time.sleep(self.every)

    def stop(self):
        time.sleep(2 * self.every)        # let the last poll land
        self.phase = None
        return self.peak.get


def sections(lengths, n):
    from beef.geometry.uniform import UniformCrossSection
    return [UniformCrossSection([(0.0, 0.5)], length=L, waveguide_height=0.16)
            for L in np.linspace(lengths[0], lengths[1], n)]


def solver(**kw):
    from beef import LumericalFDTDSolver
    return LumericalFDTDSolver(res=ARGS.res, sim_width=2.0, sim_height=1.5, run_mode="engine", **kw)


def call(s, g):
    return partial(s.solve_section, g, WL, -g.length / 2, g.length / 2, 1, 1, 0.5, 0.5)


def probe_runjobs(folder):
    """Subprocess body: two fresh projects through addjob / runjobs."""
    from beef.solvers.lumerical_solver import lumerical_env
    lumapi = lumerical_env()
    f = lumapi.FDTD(hide=True)
    paths = sorted(Path(folder).glob("*.fsp"))[:2]
    out = {}
    try:
        jobs = []
        for i, p in enumerate(paths):
            f.load(str(p))
            f.switchtolayout()                        # drop the results
            q = str(Path(folder) / f"job{i}.fsp")
            f.save(q)
            jobs.append(q)
        for q in jobs:
            f.addjob(q)
        t0 = time.time()
        f.runjobs()
        out["runjobs_s"] = round(time.time() - t0, 1)
        for q in jobs:
            f.load(q)
            out[Path(q).name] = bool(f.havedata("norm_dft"))
    except Exception as e:                            # noqa: BLE001
        out["error"] = repr(e)[-500:]
    finally:
        f.close()
    print("RUNJOBS " + json.dumps(out), flush=True)


def probe_session_bad_license():
    from beef.solvers.lumerical_solver import lumerical_env
    t0 = time.time()
    try:
        lumapi = lumerical_env()
        f = lumapi.FDTD(hide=True)
        f.close()
        res = {"opened": True}
    except Exception as e:                            # noqa: BLE001
        res = {"opened": False, "error": repr(e)[-400:]}
    res["s"] = round(time.time() - t0, 1)
    print("SESSION " + json.dumps(res), flush=True)


def sub(args, env=None, timeout=300):
    t0 = time.time()
    try:
        p = subprocess.run([sys.executable, __file__, *args], capture_output=True, text=True,
                           timeout=timeout, env=env)
        return p.stdout + p.stderr, round(time.time() - t0, 1), p.returncode
    except subprocess.TimeoutExpired as e:
        return f"TIMEOUT {e.stdout or ''}", round(time.time() - t0, 1), None


def main():
    global ARGS, WL
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--n", type=int, default=8)
    p.add_argument("--cores", type=int, default=os.cpu_count())
    p.add_argument("--concurrency", type=int, nargs="+", default=[2, 4, 8])
    p.add_argument("--seat-threads", type=int, nargs="*", default=[1, 4, 5, 8, 16, 24])
    p.add_argument("--res", type=float, default=25)
    p.add_argument("--lengths", type=float, nargs=2, default=[3.0, 6.0])
    p.add_argument("--lmutil", default=None)
    p.add_argument("--phases", nargs="+", default=["concurrency", "seats", "jobmanager", "license", "export"],
                   choices=["concurrency", "seats", "mpi", "jobmanager", "license", "export"])
    p.add_argument("--mpi-np", type=int, nargs="*", default=[4, 8, 16])
    p.add_argument("--mpi-launcher", default="mpirun", help="as LumericalFDTDSolver.mpi_launcher")
    p.add_argument("--out", type=Path, default=Path("lumerical_concurrency_check"))
    p.add_argument("--probe", choices=["runjobs", "session"], help=argparse.SUPPRESS)
    p.add_argument("--folder", help=argparse.SUPPRESS)
    ARGS = a = p.parse_args()
    WL = np.linspace(1.50, 1.60, 5)
    if a.probe == "runjobs":
        return probe_runjobs(a.folder)
    if a.probe == "session":
        return probe_session_bad_license()
    from beef.solvers.lumerical_jobs import run_concurrent
    from beef.solvers.lumerical_solver import find_engine

    a.out.mkdir(parents=True, exist_ok=True)
    report = {"host": HOST, "cores": a.cores, "n": a.n, "res": a.res}

    def save():
        (a.out / "concurrency_check.json").write_text(json.dumps(report, indent=1, default=str) + "\n")

    seats = SeatSampler(a.lmutil)
    geos = sections(a.lengths, a.n)

    # 1. serial vs concurrent
    ref = None
    if "concurrency" in a.phases:
        seats.start("serial")
        t0 = time.time()
        s = solver(threads=a.cores, keep_fsp=str(a.out / "serial_fsp"), keep_fsp_subdirs=True)
        ref = [call(s, g)() for g in geos]
        report["serial"] = dict(wall_s=round(time.time() - t0, 1), seats=seats.stop()("serial"),
                                T=[np.abs(T[:, 0, 0]).round(6).tolist() for T in ref])
        print(json.dumps({k: v for k, v in report["serial"].items() if k != "T"}), flush=True)
        save()
        report["concurrent"] = []
        for k in a.concurrency:
            th = max(1, a.cores // k)
            seats.start(f"k{k}")
            t0 = time.time()
            s = solver(threads=th)
            out = run_concurrent([call(s, g) for g in geos], max_concurrent=k)
            row = dict(max_concurrent=k, threads=th, wall_s=round(time.time() - t0, 1),
                       max_abs_dT=float(max(np.max(np.abs(o - r)) for o, r in zip(out, ref))),
                       seats=seats.stop()(f"k{k}"))
            report["concurrent"].append(row)
            print(json.dumps(row), flush=True)
            save()
    elif {"jobmanager", "license", "export"} & set(a.phases):     # projects / reference for 3-5
        s = solver(threads=a.cores, keep_fsp=str(a.out / "serial_fsp"), keep_fsp_subdirs=True)
        ref = [call(s, g)() for g in geos[:2]]

    # 2. solve seats vs engine threads (one engine at a time)
    report["seats_vs_threads"] = []
    for th in a.seat_threads if (a.lmutil and "seats" in a.phases) else []:
        seats.start(f"t{th}")
        t0 = time.time()
        call(solver(threads=th), geos[-1])()
        row = dict(threads=th, wall_s=round(time.time() - t0, 1), seats=seats.stop()(f"t{th}"))
        report["seats_vs_threads"].append(row)
        print(json.dumps(row), flush=True)
        save()

    # 2b. solve seats of one MPI engine run
    report["seats_vs_mpi"] = []
    for n in a.mpi_np if (a.lmutil and "mpi" in a.phases) else []:
        seats.start(f"mpi{n}")
        t0 = time.time()
        try:
            call(solver(threads=1, mpi_processes=n, mpi_launcher=a.mpi_launcher), geos[-1])()
            row = dict(mpi_processes=n, wall_s=round(time.time() - t0, 1), seats=seats.stop()(f"mpi{n}"))
        except Exception as e:                                  # noqa: BLE001
            seats.stop()
            row = dict(mpi_processes=n, error=repr(e)[-600:])
        report["seats_vs_mpi"].append(row)
        print(json.dumps(row), flush=True)
        save()

    # 3. Lumerical's job manager on two of the serial projects
    fsps = sorted((a.out / "serial_fsp").rglob("section_exc1.fsp"))[:2]
    if "jobmanager" in a.phases:
        jm = a.out / "jobmanager"
        jm.mkdir(exist_ok=True)
        for i, q in enumerate(fsps):
            (jm / f"src{i}.fsp").write_bytes(q.read_bytes())
        text, wall, rc = sub(["--probe", "runjobs", "--folder", str(jm)], timeout=600)
        m = re.search(r"RUNJOBS (.*)", text)
        report["runjobs"] = dict(wall_s=wall, returncode=rc, result=json.loads(m.group(1)) if m else text[-1500:])
        print(json.dumps(report["runjobs"]), flush=True)
        save()

    # 4. a failed checkout: unreachable license server
    if "license" in a.phases:
        bad = {**os.environ, "ANSYSLMD_LICENSE_FILE": "1055@127.0.0.1", "LM_LICENSE_FILE": "1055@127.0.0.1"}
        t0 = time.time()
        try:
            pr = subprocess.run([find_engine(), "-t", "1", str(fsps[0])], capture_output=True, text=True,
                                timeout=600, env=bad)
            res = dict(returncode=pr.returncode, tail=(pr.stdout + pr.stderr)[-1200:])
        except subprocess.TimeoutExpired:
            res = dict(returncode=None, tail="TIMEOUT (engine waited 600 s)")
        report["engine_bad_license"] = dict(wall_s=round(time.time() - t0, 1), **res)
        print(json.dumps(report["engine_bad_license"]), flush=True)
        text, wall, rc = sub(["--probe", "session"], env=bad, timeout=600)
        m = re.search(r"SESSION (.*)", text)
        report["session_bad_license"] = dict(wall_s=wall, returncode=rc,
                                             result=json.loads(m.group(1)) if m else text[-1500:])
        print(json.dumps(report["session_bad_license"]), flush=True)
        save()

    # 5. retention: kept project + exported monitor data
    if "export" in a.phases:
        keep = a.out / "kept"
        s = solver(threads=a.cores, keep_fsp=str(keep), export_data=("ports", "fields", "index"))
        T = call(s, geos[0])()
        npz = sorted(keep.glob("*.npz"))
        data = np.load(npz[0]) if npz else {}
        report["export"] = dict(files=sorted(p.name for p in keep.iterdir()),
                                arrays={k: list(data[k].shape) for k in data},
                                same_T=float(np.max(np.abs(T - ref[0]))))
        print(json.dumps(report["export"]), flush=True)
        save()

if __name__ == "__main__":
    main()
