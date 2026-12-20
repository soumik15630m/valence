"""L4: the xTB adapter. One module, one external program, one parse.

A thin adapter over the pinned `xtb` command-line program, which is its
documented stable interface. Nothing else in Valence shells out, and nothing
else should: if this module is the only place an external process is started,
then timeouts, scratch files and version drift are all one module's problem.

Three things it refuses to do.

It does not guess. Every number is read from a line that must be present; a
missing line raises rather than defaulting, because a default energy is a
fabricated measurement.

It does not accept a half-finished run. xtb exits zero in cases where the SCF
or the geometry optimisation did not converge, so the markers are checked
rather than the exit code alone.

It does not share state between runs. xtb writes `xtbrestart` and other scratch
files into the working directory and will read them back, so each call gets a
fresh temporary directory. Two runs of the same input in the same directory are
not independent, and that is exactly the kind of non-determinism that is
invisible until it matters.
"""

from __future__ import annotations

import functools
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

#: The pinned upstream version. Checked at the boundary on every run: an
#: energy from a different xTB is a different measurement, and a dependency
#: being widely used is not a reason to trust it unverified.
PINNED_VERSION = "6.7.1"

BINARY = "xtb"
METHOD = "gfn2"

#: xtb parallelises with OpenMP, and a reduction over a different number of
#: threads sums in a different order. One thread buys bit-identical repeats on
#: one machine, which is worth more here than the wall time it costs.
THREADS = 1

DEFAULT_TIMEOUT_SECONDS = 180.0

#: Hartree to kJ/mol and kcal/mol, CODATA 2018.
HARTREE_KJ_PER_MOL = 2625.4996394799
HARTREE_KCAL_PER_MOL = 627.5094740631

_FINAL_ENERGY = re.compile(r"\|\s*TOTAL ENERGY\s+(-?\d+\.\d+)\s*Eh\s*\|")
_FINAL_GAP = re.compile(r"\|\s*HOMO-LUMO GAP\s+(-?\d+\.\d+)\s*eV\s*\|")
_VERSION = re.compile(r"xtb version\s+(\d+\.\d+\.\d+)")

_NORMAL_TERMINATION = "normal termination of xtb"
_OPT_CONVERGED = "GEOMETRY OPTIMIZATION CONVERGED"
_OPT_FAILED = "FAILED TO CONVERGE GEOMETRY OPTIMIZATION"
_SCF_FAILED = "SCF not converged"


class XtbUnavailable(RuntimeError):
    """The pinned program is not installed, or is the wrong version."""


class XtbFailure(RuntimeError):
    """The program ran and did not produce a result that may be trusted."""


@dataclass(frozen=True)
class XtbRun:
    """One completed xTB calculation."""

    total_energy_hartree: float
    homo_lumo_gap_ev: float
    geometry_optimised: bool
    settings: dict[str, Any]

    @property
    def total_energy_kj_per_mol(self) -> float:
        return self.total_energy_hartree * HARTREE_KJ_PER_MOL


def installed_version() -> str:
    """The version string of the `xtb` on PATH, or raise."""
    if shutil.which(BINARY) is None:
        raise XtbUnavailable(f"{BINARY} is not on PATH")
    try:
        completed = subprocess.run(  # noqa: S603 - fixed argv, no shell
            [BINARY, "--version"],
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise XtbUnavailable(f"{BINARY} --version did not complete: {exc}") from exc
    found = _VERSION.search(completed.stdout + completed.stderr)
    if not found:
        raise XtbUnavailable(f"{BINARY} --version printed no recognisable version")
    return found.group(1)


#: Dihydrogen at roughly its equilibrium bond length. Small enough that asking
#: costs nothing, and a real calculation, so the probe exercises the same run
#: and parse a caller gets rather than a cheaper imitation of them.
_PROBE_XYZ = "2\nvalence xtb probe\nH 0.000000 0.000000 0.000000\nH 0.000000 0.000000 0.740000\n"

_PROBE_TIMEOUT_SECONDS = 60.0


@functools.cache
def _produces_a_number() -> bool:
    """Whether this build can finish a calculation, not just report a version.

    Reporting the pinned version is not the same as being the pinned build.
    Debian's `xtb 6.7.1-3` answers `--version` normally and then dies on a
    malformed Fortran format descriptor as soon as it prints a property block,
    so a version check alone admits an xtb that cannot produce any number.
    Cached because the answer is a property of the installation.
    """
    try:
        run(_PROBE_XYZ, optimise=True, timeout=_PROBE_TIMEOUT_SECONDS)
    except (XtbUnavailable, XtbFailure):
        return False
    return True


def available() -> bool:
    """Whether the pinned program is usable. Never raises, so a caller can ask.

    Usable means a number comes back. A caller that only learns the version
    matched would treat a broken build as a working one and report its failure
    as a result about the molecule.
    """
    try:
        if installed_version() != PINNED_VERSION:
            return False
    except XtbUnavailable:
        return False
    return _produces_a_number()


def require() -> str:
    version = installed_version()
    if version != PINNED_VERSION:
        raise XtbUnavailable(
            f"{BINARY} {version} is installed and {PINNED_VERSION} is pinned; an "
            "energy from another version is another measurement"
        )
    return version


def parse(output: str, *, optimise: bool) -> tuple[float, float]:
    """Final total energy and HOMO-LUMO gap, or raise.

    Reads the closing property block rather than the first summary: with
    `--opt` the input geometry's own summary is printed first, and taking it
    would silently report the unoptimised energy.
    """
    if _OPT_FAILED in output:
        raise XtbFailure("the geometry optimisation did not converge")
    if _SCF_FAILED in output:
        raise XtbFailure("the SCF did not converge")
    if _NORMAL_TERMINATION not in output:
        raise XtbFailure("xtb did not report normal termination")
    if optimise and _OPT_CONVERGED not in output:
        raise XtbFailure("an optimisation was requested and no convergence was reported")

    energies = _FINAL_ENERGY.findall(output)
    gaps = _FINAL_GAP.findall(output)
    if not energies:
        raise XtbFailure("no final total energy in the xtb output")
    if not gaps:
        raise XtbFailure("no final HOMO-LUMO gap in the xtb output")
    return float(energies[-1]), float(gaps[-1])


def run(
    xyz: str,
    *,
    charge: int = 0,
    unpaired_electrons: int = 0,
    optimise: bool = True,
    timeout: float = DEFAULT_TIMEOUT_SECONDS,
) -> XtbRun:
    """One GFN2-xTB calculation in a directory of its own."""
    version = require()
    argv = [
        BINARY,
        "input.xyz",
        "--gfn",
        "2",
        "--chrg",
        str(charge),
        "--uhf",
        str(unpaired_electrons),
        "--opt" if optimise else "--sp",
    ]
    with tempfile.TemporaryDirectory(prefix="valence-xtb-") as scratch:
        directory = Path(scratch)
        (directory / "input.xyz").write_text(xyz, encoding="ascii")
        try:
            completed = subprocess.run(  # noqa: S603 - fixed argv, no shell
                argv,
                cwd=directory,
                capture_output=True,
                text=True,
                timeout=timeout,
                check=False,
                env={
                    "PATH": "/usr/local/bin:/usr/bin:/bin",
                    "OMP_NUM_THREADS": str(THREADS),
                    "MKL_NUM_THREADS": str(THREADS),
                    "OMP_STACKSIZE": "1G",
                },
            )
        except subprocess.TimeoutExpired as exc:
            raise XtbFailure(f"xtb exceeded the {timeout}s budget") from exc
        except OSError as exc:
            raise XtbFailure(f"xtb could not be started: {exc}") from exc

        output = completed.stdout + completed.stderr
        if completed.returncode != 0:
            raise XtbFailure(f"xtb exited {completed.returncode}: {output.strip()[-400:]}")
        energy, gap = parse(output, optimise=optimise)

    return XtbRun(
        total_energy_hartree=energy,
        homo_lumo_gap_ev=gap,
        geometry_optimised=optimise,
        settings={
            "program": BINARY,
            "version": version,
            "method": METHOD,
            "charge": charge,
            "unpaired_electrons": unpaired_electrons,
            "geometry_optimised": optimise,
            "threads": THREADS,
            "timeout_seconds": timeout,
            "solvation": "none, gas phase",
            "temperature_correction": "none; this is an electronic energy, not a free energy",
        },
    )
