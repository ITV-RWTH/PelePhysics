"""Compare a generated mechanism with Cantera.

The generated header is compiled with stub AMReX headers into a small shared
library. Its rates of progress (comp_qfqr) and net production rates
(productionRate) are compared with Cantera's at random states.
"""

import ctypes
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import ceptr.constants as cc

# mechanism.H needs only these parts of AMReX
STUB_GPU = """#pragma once
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>
#define AMREX_GPU_HOST_DEVICE
#define AMREX_FORCE_INLINE inline
#define AMREX_GPU_CONSTANT
namespace amrex {
template <class T>
using Vector = std::vector<T>;
inline void Abort(const char* /*msg*/ = "") { std::abort(); }
} // namespace amrex
"""
STUB_REAL = """#pragma once
namespace amrex {
using Real = double;
} // namespace amrex
"""
DRIVER = """#include "mechanism.H"
extern "C" void ceptr_qfqr(double* qf, double* qr, const double* sc, double T)
{
  comp_qfqr(qf, qr, sc, nullptr, T, 1.0 / T, std::log(T));
}
extern "C" void ceptr_wdot(double* wdot, const double* sc, double T)
{
  productionRate(wdot, sc, T);
}
"""


@dataclass
class CheckResult:
    """Outcome of the comparison with Cantera."""

    passed: bool
    skipped: str = ""
    reactions: list = field(default_factory=list)
    species: list = field(default_factory=list)

    def report(self, rtol, n_worst=5):
        """Return a short text report."""
        if self.skipped:
            return f"Cantera check skipped: {self.skipped}"
        status = "passed" if self.passed else "FAILED"
        lines = [f"Cantera check {status} (rtol {rtol:g})"]
        if self.passed:
            return lines[0]
        lines.append("  worst reactions (max relative error of qf, qr):")
        lines += [f"    {i:5d}  {eq}: {e:.2e}" for i, eq, e in self.reactions[:n_worst]]
        lines.append("  worst species (max relative error of wdot):")
        lines += [f"    {s}: {e:.2e}" for s, e in self.species[:n_worst]]
        return "\n".join(lines)


def compiler():
    """Return the C++ compiler to use, or None."""
    cxx = os.environ.get("CXX", "c++")
    return shutil.which(cxx)


def build_library(header, workdir, cxx):
    """Compile the header with stub AMReX headers into a shared library."""
    inc = Path(workdir) / "include"
    inc.mkdir()
    (inc / "AMReX_Gpu.H").write_text(STUB_GPU)
    (inc / "AMReX_REAL.H").write_text(STUB_REAL)
    shutil.copy(header, inc / "mechanism.H")
    driver = Path(workdir) / "driver.cpp"
    driver.write_text(DRIVER)
    lib = Path(workdir) / "libmechanism.so"
    cmd = [cxx, "-std=c++17", "-O0", "-shared", "-fPIC", f"-I{inc}"]
    subprocess.run(cmd + [str(driver), "-o", str(lib)], check=True)
    return ctypes.CDLL(str(lib))


def sample_states(mechanism, n_states, rng, pressure=None):
    """Yield (T, P, X) at random: log-uniform mole fractions and pressure."""
    t_min = max(300.0, mechanism.min_temp)
    t_max = min(2500.0, mechanism.max_temp)
    for _ in range(n_states):
        x = 10.0 ** rng.uniform(-8.0, 0.0, mechanism.n_species)
        p = pressure if pressure else cc.Patm_pa * 10.0 ** rng.uniform(-1.0, 1.0)
        yield rng.uniform(t_min, t_max), p, x / x.sum()


def relative_errors(err, scale):
    """Return err / scale, with 0 where both are 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(scale > 0.0, err / scale, np.where(err > 0.0, np.inf, 0.0))
    return rel


def check_mechanism(conv, pressure=None, n_states=20, rtol=1e-6, seed=0, cxx=None):
    """Compare the generated mechanism of a converter with Cantera.

    The rates of progress of every reaction and the net production rate of
    every species are compared at n_states random states. The error is the
    maximum over the states, relative to the largest magnitude over the states
    of that quantity (forward rate, reverse rate or net production rate).
    With PLOG reactions, all states are at the PLOG pressure.
    """
    if conv.interface is not None:
        return CheckResult(True, "heterogeneous mechanisms are not supported")
    if conv.species_info.n_qssa_species > 0:
        return CheckResult(True, "QSS mechanisms are not supported")
    if conv.mechanism.n_reactions == 0:
        return CheckResult(True, "no reactions")
    cxx = cxx or compiler()
    if cxx is None:
        return CheckResult(True, "no C++ compiler found (set CXX)")

    gas = conv.mechanism
    species = conv.species_info.nonqssa_species_list
    ct_species = [gas.species_index(s) for s in species]
    idxmap = conv.reaction_info.idxmap
    ct_reactions = np.zeros(len(idxmap), dtype=int)
    for orig, idx in idxmap.items():
        ct_reactions[idx] = orig
    n_r, n_s = len(ct_reactions), len(species)

    rng = np.random.default_rng(seed)
    qf, qr, wdot = np.zeros(n_r), np.zeros(n_r), np.zeros(n_s)
    f_err, f_scale = np.zeros(n_r), np.zeros(n_r)
    r_err, r_scale = np.zeros(n_r), np.zeros(n_r)
    s_err, s_scale = np.zeros(n_s), np.zeros(n_s)
    dbl = ctypes.POINTER(ctypes.c_double)
    state = gas.state
    with tempfile.TemporaryDirectory() as tmp:
        lib = build_library(conv.hdrname, tmp, cxx)
        for temp, pres, x in sample_states(gas, n_states, rng, pressure):
            gas.TPX = temp, pres, x
            # CEPTR works in mol/m3, Cantera in kmol/m3
            sc = np.ascontiguousarray(gas.concentrations[ct_species] * 1e3)
            lib.ceptr_qfqr(
                qf.ctypes.data_as(dbl),
                qr.ctypes.data_as(dbl),
                sc.ctypes.data_as(dbl),
                ctypes.c_double(temp),
            )
            lib.ceptr_wdot(
                wdot.ctypes.data_as(dbl), sc.ctypes.data_as(dbl), ctypes.c_double(temp)
            )
            ref_f = gas.forward_rates_of_progress[ct_reactions] * 1e3
            ref_r = gas.reverse_rates_of_progress[ct_reactions] * 1e3
            ref_w = gas.net_production_rates[ct_species] * 1e3
            f_err = np.maximum(f_err, abs(qf - ref_f))
            f_scale = np.fmax(f_scale, abs(ref_f))
            r_err = np.maximum(r_err, abs(qr - ref_r))
            r_scale = np.fmax(r_scale, abs(ref_r))
            s_err = np.maximum(s_err, abs(wdot - ref_w))
            s_scale = np.fmax(s_scale, abs(ref_w))
    gas.state = state

    r_rel = np.fmax(relative_errors(f_err, f_scale), relative_errors(r_err, r_scale))
    s_rel = relative_errors(s_err, s_scale)
    # np.maximum keeps NaN rates, and NaN <= rtol is False: they fail
    passed = bool(np.all(r_rel <= rtol) and np.all(s_rel <= rtol))
    order_r = np.argsort(-np.nan_to_num(r_rel, nan=np.inf))
    order_s = np.argsort(-np.nan_to_num(s_rel, nan=np.inf))
    return CheckResult(
        passed,
        reactions=[
            (int(ct_reactions[i]), gas.reaction(ct_reactions[i]).equation, r_rel[i])
            for i in order_r
        ],
        species=[(species[k], s_rel[k]) for k in order_s],
    )
