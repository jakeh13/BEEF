"""Write a JSON record of the machine and software behind one benchmark run.

Used for the computational-cost table (reviewer comment 1): every timed job
writes one of these next to its outputs, so the table can state the node type,
CPU/GPU model, cores and ranks, and the solver versions each number came from.

    python scripts/run_metadata.py OUT.json [--label "pre-final code"]
        [--commit SHA] [--lumerical-version VER] [--extra key=value ...]

Reads only public facts: SLURM job variables, /proc/cpuinfo or lscpu,
nvidia-smi, package versions. It never reads license settings or
credentials. The git commit comes from --commit, else ``git rev-parse`` on
this checkout, else a ``COMMIT`` file next to the repo root (for a snapshot
copied without .git).
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import socket
import subprocess
import sys
import time

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_SLURM_VARS = (
    "SLURM_JOB_ID", "SLURM_ARRAY_JOB_ID", "SLURM_ARRAY_TASK_ID", "SLURM_JOB_NAME",
    "SLURM_JOB_PARTITION", "SLURM_JOB_ACCOUNT", "SLURM_JOB_QOS", "SLURM_JOB_NODELIST",
    "SLURM_JOB_NUM_NODES", "SLURM_NTASKS", "SLURM_NTASKS_PER_NODE", "SLURM_CPUS_ON_NODE",
    "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_CPU", "SLURM_MEM_PER_NODE", "SLURM_JOB_GPUS",
    "SLURM_GPUS_ON_NODE",
)


def _run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=30).stdout.strip()
    except Exception:  # noqa: BLE001
        return ""


def _cpu_model() -> str:
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return _run(["sysctl", "-n", "machdep.cpu.brand_string"]) or platform.processor()


def _mem_total_gb():
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemTotal"):
                    return round(int(line.split()[1]) / 1024 ** 2, 1)
    except OSError:
        pass
    return None


def _gpus():
    out = _run(["nvidia-smi", "--query-gpu=name,memory.total,driver_version",
                "--format=csv,noheader"])
    return [line.strip() for line in out.splitlines() if line.strip()]


def _version(module: str):
    try:
        from importlib.metadata import version
        for dist in {"meep": ("meep", "pymeep"), "meow": ("meow-sim", "meow")}.get(module, (module,)):
            try:
                return version(dist)
            except Exception:  # noqa: BLE001
                continue
    except Exception:  # noqa: BLE001
        pass
    try:
        mod = __import__(module)
        return getattr(mod, "__version__", None)
    except Exception:  # noqa: BLE001
        return None


def _commit(explicit):
    if explicit:
        return explicit
    sha = _run(["git", "-C", _REPO, "rev-parse", "HEAD"])
    if sha:
        return sha
    try:
        with open(os.path.join(_REPO, "COMMIT")) as f:
            return f.read().strip()
    except OSError:
        return None


def collect(label, commit=None, lumerical_version=None, extra=None):
    lscpu = _run(["lscpu"])
    record = {
        "label": label,
        "written_unix": time.time(),
        "written_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "host": socket.gethostname(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "cpu_model": _cpu_model(),
        "logical_cpus_on_host": os.cpu_count(),
        "mem_total_gb_on_host": _mem_total_gb(),
        "lscpu": {k.strip(): v.strip() for k, v in
                  (line.split(":", 1) for line in lscpu.splitlines() if ":" in line)
                  if k.strip() in ("Model name", "Socket(s)", "Core(s) per socket",
                                   "Thread(s) per core", "CPU max MHz", "L3 cache",
                                   "NUMA node(s)")},
        "gpus": _gpus(),
        "slurm": {v: os.environ[v] for v in _SLURM_VARS if v in os.environ},
        "versions": {
            "beef": _version("beef"),
            "meep": _version("meep"),
            "meow": _version("meow"),
            "numpy": _version("numpy"),
            "mpi4py": _version("mpi4py"),
            "lumerical": lumerical_version,
        },
        "git_commit": _commit(commit),
    }
    if extra:
        record["extra"] = extra
    return record


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out")
    ap.add_argument("--label", default="pre-final code")
    ap.add_argument("--commit")
    ap.add_argument("--lumerical-version")
    ap.add_argument("--extra", nargs="*", default=[], metavar="KEY=VALUE")
    args = ap.parse_args(argv)
    extra = dict(kv.split("=", 1) for kv in args.extra)
    record = collect(args.label, args.commit, args.lumerical_version, extra)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(record, f, indent=2, sort_keys=True)
    print(f"run metadata -> {args.out}")


if __name__ == "__main__":
    main()
