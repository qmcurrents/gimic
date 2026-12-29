#!/usr/bin/env python3
from datetime import datetime
import numpy as np
import math
import contextlib
import warnings
import shutil
import copy
import time
import sys
import os
import re

OCC_TOL = 1e-4
VV_TOL = 1e-6

DD_BANNER = (
    "\n"
    " ****************************************************************\n"
    " ***                                                          ***\n"
    " ***             GIMIC-Density Decomposition                  ***\n"
    " ***                                                          ***\n"
    " ****************************************************************\n"
    f" {datetime.now():%a %b %d %H:%M:%S %Y}\n"
    "\n"
)

cart_nbf_per_l = {'s': 1, 'p': 3, 'd': 6, 'f': 10, 'g': 15, 'h': 21}
l_label = {0: 's', 1: 'p', 2: 'd', 3: 'f', 4: 'g', 5: 'h'}


# Cartesian components (powers of x, y, z) of a shell in the order of XDENS
CART_COMPONENTS = {
    0: ["000"],
    1: ["100", "010", "001"],
    2: ["200", "020", "002", "110", "101", "011"],
    3: ["300", "030", "003", "210", "201", "120", "021", "102", "012", "111"],
    4: ["400", "040", "004", "310", "301", "130", "031", "103", "013",
        "220", "202", "022", "211", "121", "112"],
    5: ["500", "050", "005", "410", "401", "140", "041", "104", "014",
        "320", "302", "230", "032", "203", "023", "311", "131", "113",
        "221", "212", "122"],
}
CART_COMPONENTS = {l: [tuple(int(ch) for ch in c) for c in comps]
                   for l, comps in CART_COMPONENTS.items()}

# Spherical functions of a shell in the order of Turbomole's mos file:
# (m, 'c' for the cosine or 's' for the sine combination, sign relative to
# the real solid harmonic). Determined by comparing mos files with the
# Cartesian coefficients of tm2aomix (s to g) and with XDENS (h),
# Turbomole 8.0.1.
TM_SPHERICAL = {
    0: [(0, 'c', 1)],
    1: [(1, 'c', 1), (1, 's', 1), (0, 'c', 1)],
    2: [(0, 'c', 1), (1, 'c', 1), (1, 's', 1), (2, 's', 1), (2, 'c', 1)],
    3: [(0, 'c', 1), (1, 'c', 1), (1, 's', 1), (2, 's', 1), (2, 'c', 1),
        (3, 'c', 1), (3, 's', -1)],
    4: [(0, 'c', 1), (1, 'c', 1), (1, 's', 1), (2, 's', 1), (2, 'c', -1),
        (3, 'c', 1), (3, 's', -1), (4, 's', 1), (4, 'c', 1)],
    5: [(0, 'c', 1), (1, 'c', 1), (1, 's', 1), (2, 's', 1), (2, 'c', 1),
        (3, 'c', 1), (3, 's', 1), (4, 's', 1), (4, 'c', 1), (5, 'c', 1), (5, 's', 1)],
}


def _double_factorial(n):
    return 1 if n <= 0 else n * _double_factorial(n - 2)


def _poly_mul(p, q):
    """Product of two polynomials in x, y, z stored as {(a, b, c): coefficient}."""
    r = {}
    for (a, b, c), v in p.items():
        for (d, e, f), w in q.items():
            key = (a + d, b + e, c + f)
            r[key] = r.get(key, 0) + v * w
    return r


def _poly_add(p, q, factor=1):
    r = dict(p)
    for key, v in q.items():
        r[key] = r.get(key, 0) + factor * v
    return r


def solid_harmonic(l, m, part):
    """
    Real solid harmonic r^l Y_lm without normalisation, as a polynomial
    {(a, b, c): coefficient} in x^a y^b z^c. part is 'c' for the cosine
    (real) or 's' for the sine (imaginary) part of (x + iy)^m.
    """
    x, y, one = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 0): 1}
    re_part, im_part = one, {}
    for _ in range(m):
        re_part, im_part = (_poly_add(_poly_mul(re_part, x), _poly_mul(im_part, y), -1),
                            _poly_add(_poly_mul(re_part, y), _poly_mul(im_part, x)))
    r2 = {(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1}
    zpart, r2k = {}, one
    for k in range((l - m) // 2 + 1):
        coef = ((-1) ** k * math.comb(l, k) * math.comb(2 * l - 2 * k, l)
                * math.factorial(l - 2 * k) // math.factorial(l - 2 * k - m))
        zpart = _poly_add(zpart, _poly_mul(r2k, {(0, 0, l - 2 * k - m): 1}), coef)
        r2k = _poly_mul(r2k, r2)
    poly = _poly_mul(re_part if part == 'c' else im_part, zpart)
    return {key: v for key, v in poly.items() if v != 0}


def spherical_to_cartesian(l):
    """
    Turbomole's spherical functions of a shell with angular momentum l
    (columns, order of the mos file) in the Cartesian functions of XDENS
    (rows). All Cartesian functions of a shell carry the same normalisation
    factor there, so that the overlap of x^a y^b z^c and x^d y^e z^f is
    (a+d-1)!! (b+e-1)!! (c+f-1)!!, and the spherical functions are
    normalised.
    """
    comps = CART_COMPONENTS[l]
    metric = np.zeros((len(comps), len(comps)))
    for i, p in enumerate(comps):
        for j, q in enumerate(comps):
            powers = [a + b for a, b in zip(p, q)]
            if all(n % 2 == 0 for n in powers):
                metric[i, j] = np.prod([_double_factorial(n - 1) for n in powers])
    table = np.zeros((len(comps), 2 * l + 1))
    for j, (m, part, sign) in enumerate(TM_SPHERICAL[l]):
        for key, v in solid_harmonic(l, m, part).items():
            table[comps.index(key), j] = v
        table[:, j] *= sign / np.sqrt(table[:, j] @ metric @ table[:, j])
    return table


def read_mos(fname):
    """
    Reads a Turbomole mos file of a calculation without point-group symmetry.
    Returns the irrep labels, the orbital energies and the coefficients in
    spherical functions, one orbital per column.
    """
    with open(fname) as f:
        lines = f.read().splitlines()
    fmt = re.search(r'format\(\s*(\d+)[dDeE](\d+)\.\d+\s*\)', lines[0])
    if not fmt:
        raise ValueError("no format(...) in the first line")
    width = int(fmt.group(2))
    header = re.compile(r'^\s*\d+\s+(\S+)\s+eigenvalue=(\S+)\s+nsaos=(\d+)')
    irreps, energies, nsaos, coeffs = [], [], [], []
    for line in lines[1:]:
        if line.startswith('#'):
            continue
        if line.startswith('$'):
            break
        m = header.match(line)
        if m:
            irreps.append(m.group(1))
            energies.append(float(m.group(2).replace('D', 'E').replace('d', 'e')))
            nsaos.append(int(m.group(3)))
            coeffs.append([])
        else:
            line = line.rstrip()
            coeffs[-1].extend(float(line[i:i + width].replace('D', 'E').replace('d', 'e'))
                              for i in range(0, len(line), width))
    if not coeffs:
        raise ValueError("no orbitals found")
    if any(len(c) != n for c, n in zip(coeffs, nsaos)):
        raise ValueError("an orbital does not have nsaos coefficients")
    return irreps, energies, np.array(coeffs).T


def sort_shells_by_l(nshells_per_atom):
    """
    Order of the Cartesian basis functions sorted first by l, then by atom.

    Parameters:
        nshells_per_atom (list of list of int): for every atom, the number of
            contracted functions of each l (s, p, d, ...), as read_MOL returns it.
    """
    shell_per_atom = np.array([cart_nbf_per_l[l_label[l]]
                               for nshell in nshells_per_atom
                               for l, n_contracted in enumerate(nshell)
                               for _ in range(n_contracted)
                               for _ in range(cart_nbf_per_l[l_label[l]])])
    atom_per_shell = np.array([number
                               for number, nshell in enumerate(nshells_per_atom, start=1)
                               for l, n_contracted in enumerate(nshell)
                               for _ in range(n_contracted)
                               for _ in range(cart_nbf_per_l[l_label[l]])])
    idces1 = np.argsort(atom_per_shell, kind="mergesort")
    shell_per_atom = shell_per_atom[idces1]
    idces2 = np.argsort(shell_per_atom, kind="mergesort")
    final_idx = idces1[idces2]
    return final_idx


def index_str(str, word, number=0):
    for i in range(number, len(str)):
        if word in str[i]:
            return i


def read_MOL(fname):
    """
    Reads MOL file and returns, for every atom, the number of contracted
    functions of each l (s, p, d, ...).
    """
    atom_list = []
    n = 0

    try:
        with open(fname) as f:
            lines = f.readlines()[5:]

        while n < len(lines):
            line = lines[n].split()
            # a MOL file written by turbo2gimic.py has blank lines between the atoms
            if line and line[-1].isdigit():
                # Read number of contracted GTO per shell
                nshell = list(map(int, line[3:]))
                n += 1

                dublicat_number = int(lines[n][3:5])
                if dublicat_number != 1:
                    print(f"dublicat_number != 1 n: {n}")
                n += 1
                for o in nshell:
                    for _ in range(o):
                        ngauss = int(lines[n].split()[0])
                        n += ngauss + 1

                atom_list.append(nshell)
            else:
                n += 1
    except FileNotFoundError:
        sys.stderr.write(f"File with basis info {fname} not found.\n")
        sys.exit(1)
    except Exception as e:
        sys.stderr.write(f"Failed to read line n={n} from {fname}: {e}\n")
        sys.exit(1)

    return atom_list


class Turbomole:

    def __init__(self, workdir, aomix_fname='aomix.in', xdens_fname='XDENS', mol_fname='MOL'):
        self.workdir = workdir
        self.xdens_fname = xdens_fname
        self.aomix_fname = aomix_fname
        self.mol_fname = mol_fname
        if self.aomix_fname is not None:
            if self.is_mos_file():
                self.read_mos()
            else:
                self.read_AOMix()
        norm = self.C.T @ self.S @ self.C
        if not (np.isclose(np.trace(norm), self.n_sao, atol=1e-8)):
            warnings.warn(f"Tr(C.T @ S @ C) = {np.trace(norm)} is not fulfilled with accuracy 1e-8 "
                          f"for matrices from {self.aomix_fname}")
        self.read_density()

    def is_mos_file(self):
        """True if the mofile is a Turbomole mos file and not a file of tm2aomix."""
        try:
            with open(self.aomix_fname) as f:
                first = f.readline()
        except FileNotFoundError:
            sys.stderr.write(f"Missing file with MO coefficients: {self.aomix_fname}.\n")
            sys.exit(1)
        if first.startswith(('$uhfmo', '$natural')):
            sys.stderr.write(f"DensityDecomposition: {self.aomix_fname} does not hold closed-shell "
                             "SCF orbitals ($scfmo).\n")
            sys.exit(1)
        return first.startswith('$scfmo')

    def read_mos(self):
        """
        Orbitals from Turbomole's mos file. The file has the coefficients in
        spherical functions; they are transformed to the Cartesian functions
        of XDENS with fixed tables, so that no overlap matrix is needed.
        Sets C (same order of the Cartesian functions as read_AOMix gives)
        and S such that C.T @ S is a left inverse of C, which is all the
        decomposition uses S for.
        """
        try:
            self.irrep_list, self.energy_list, c_sph = read_mos(self.aomix_fname)
        except Exception as e:
            sys.stderr.write(f"Failed to read {self.aomix_fname}: {e}.\n")
            sys.exit(1)
        atoms = read_MOL(self.mol_fname)
        max_l = max(len(nshell) for nshell in atoms) - 1
        if max_l > max(TM_SPHERICAL):
            sys.stderr.write("DensityDecomposition: basis functions beyond h are not supported.\n")
            sys.exit(1)
        blocks = [spherical_to_cartesian(l)
                  for nshell in atoms for l, n_contracted in enumerate(nshell)
                  for _ in range(n_contracted)]
        n_cao = sum(b.shape[0] for b in blocks)
        n_sph = sum(b.shape[1] for b in blocks)
        if set(self.irrep_list) != {'a'} or c_sph.shape[0] != n_sph:
            sys.stderr.write(f"DensityDecomposition: the orbitals of {self.aomix_fname} are not "
                             f"given in the {n_sph} spherical basis functions of {self.mol_fname}. "
                             "A mos file can be used only if the calculation was done without "
                             "point-group symmetry (c1); otherwise use the file of tm2aomix.\n")
            sys.exit(1)
        tmat = np.zeros((n_cao, n_sph))
        row = col = 0
        for b in blocks:
            tmat[row:row + b.shape[0], col:col + b.shape[1]] = b
            row += b.shape[0]
            col += b.shape[1]
        self.C = tmat @ c_sph
        self.n_cao = n_cao
        self.n_sao = self.C.shape[1]
        left_inverse = np.linalg.pinv(c_sph) @ np.linalg.pinv(tmat)
        self.S = left_inverse.T @ left_inverse

    def read_AOMix(self):
        mos = []
        irrep_list = []
        energy_list = []
        mo_names = []
        n = 0
        try:
            with open(self.aomix_fname) as f:
                lines = f.readlines()

                n = index_str(lines, "[MO]") + 1
                while all(s not in lines[n] for s in ['[', ']']):
                    irrep_list.append(lines[n].split()[1])
                    energy_list.append(float(lines[n + 1].split()[1]))
                    n += 4
                    temp = []
                    while all(s not in lines[n] for s in ['[', ']', 'Sym=']):
                        temp.append(float(lines[n].split()[5]))
                        if len(mos) == 0:
                            mo_names.append(lines[n].split()[4])
                        n += 1
                    mos.append(temp)
                self.C = np.array(mos).T
                self.n_cao = self.C.shape[0]
                self.n_sao = self.C.shape[1]

                n = index_str(lines, "overlap matrix", n)

                self.S = np.zeros((self.n_cao, self.n_cao))
                for i in range(self.n_cao):
                    for j in range(i + 1):
                        n += 1
                        self.S[i, j] = float(lines[n].split()[6])
                        self.S[j, i] = float(lines[n].split()[6])

            self.irrep_list = irrep_list
            self.energy_list = energy_list
            R = np.eye(self.n_cao)

            # R is written out for s, p, d, f and g functions only
            unknown = sorted({m for m in mo_names if m[:1] not in "spdfg"})
            if unknown:
                sys.stderr.write("DensityDecomposition: basis functions beyond g are not supported "
                                 f"with a file of tm2aomix (labels in {self.aomix_fname}: "
                                 f"{', '.join(unknown[:5])}). Use Turbomole's mos file of a "
                                 "calculation without point-group symmetry instead.\n")
                sys.exit(1)

            # R - renormalization matrix to connect C and S with densities from XDENS
            for i, m in enumerate(mo_names):
                if m in ["dx2", "dy2", "dz2"]:
                    R[i, i] *= 2 / np.sqrt(12)

                elif m in ["fx3", "fy3", "fz3"]:
                    R[i, i] *= 2 / np.sqrt(60)

                elif m == "fy2x":
                    R[i, i] = 0.0
                    R[i + 2, i] = 2 / np.sqrt(12)

                elif m == "fx2y":
                    R[i, i] = 0.0
                    R[i - 1, i] = 2 / np.sqrt(12)

                elif m == "fx2z":
                    R[i, i] = 0.0
                    R[i - 1, i] = 2 / np.sqrt(12)

                elif m == "fz2x":
                    R[i, i] = 0.0
                    R[i + 1, i] = 2 / np.sqrt(12)

                elif m == "fz2y":
                    R[i, i] = 0.0
                    R[i + 1, i] = 2 / np.sqrt(12)

                elif m == "fy2z":
                    R[i, i] = 0.0
                    R[i - 2, i] = 2 / np.sqrt(12)

                elif m in ["gx4", "gy4", "gz4"]:
                    R[i, i] *= 8 / np.sqrt(6720)
                elif m in ["gx2yz", "gy2xz", "gz2xy"]:
                    R[i, i] *= 2 / np.sqrt(12)
                elif m in ["gx3y", "gy3x", "gx3z", "gy3z", "gz3x", "gz3y"]:
                    R[i, i] *= 1 / np.sqrt(15)
                elif m in ["gx2y2", "gx2z2", "gy2z2"]:
                    R[i, i] *= 1 / 3

            self.C = R.dot(self.C)
            self.S = np.linalg.inv(R).T.dot(self.S).dot(np.linalg.inv(R))

        except FileNotFoundError:
            sys.stderr.write(f"Missing file with MO CAO coefficients: {self.aomix_fname}.\n")
            sys.exit(1)
        except Exception as e:
            sys.stderr.write(f"Failed to read line n={n} from {self.aomix_fname}: {e}.\n")
            sys.exit(1)


    def read_density(self):
        """
        Get the density matrix
        TM 7.6 ['CAODENS', 'XCAODENS"]
        TM 7.8 ['XDENS']
        """
        try:
            D = np.loadtxt(self.xdens_fname)
            if self.n_cao is None:
                self.n_cao = int(np.sqrt(len(D) / 4))

            self.densities = D.reshape(4, self.n_cao, self.n_cao)
            self.densities = np.array([D.T for D in self.densities])

        except FileNotFoundError:
            sys.stderr.write(f"File XDENS {self.xdens_fname} is not found.\n")
            sys.exit(1)
        except Exception as e:
            sys.stderr.write(f"Failed to read {self.xdens_fname}: {e}.\n")
            sys.exit(1)


def decompose_and_writeXDENSes(workdir, mo_groups_dict, n_occ, n_sao, dD_MO, tmat, C,
                              dirname='XDENSes', basis_fname='MOL'):
    """
    Decompose density matrices and write XDENS files per group.

    workdir: base output directory
    mo_groups_dict: {group_name: list of orbital indices order from 0}
    n_occ: number of occupied orbitals
    n_sao: number of basis functions
    dD_MO: list of 3 perturbation density matrices (Dx, Dy, Dz) in MO basis
    tmat: reordering matrix
    C: MO coefficients
    """
    base_dir = os.path.join(workdir, dirname)
    os.makedirs(base_dir, exist_ok=True)

    for group_name, mo_indices in mo_groups_dict.items():
        print(f" Decomposing and writing XDENS for group: {group_name}", flush=True)
        start_time = time.perf_counter()

        # Build density matrices in MO
        D = np.zeros((4, n_sao, n_sao))
        for orb in mo_indices:
            D[0, orb, orb] = 2.0
            for d in range(1, 4):
                DD = np.zeros((n_sao, n_sao))
                DD[orb, :] = dD_MO[d - 1][orb, :]
                DD[:, orb] = dD_MO[d - 1][:, orb]
                DD[:n_occ, :n_occ] /= 2
                D[d] += DD

        # Transform to AO and orthogonal AO basis
        D_AO = [C @ mat @ C.T for mat in D]
        D_AO_ortho = [tmat @ mat @ tmat.T for mat in D_AO]

        # Prepare output directory
        group_dir = os.path.join(base_dir, group_name)
        os.makedirs(group_dir, exist_ok=True)

        # Copy MOL file
        try:
            shutil.copy(os.path.join(workdir, basis_fname), os.path.join(group_dir, "MOL"))
        except Exception as e:
            sys.stderr.write(f"[ERROR] Failed to copy MOL to {group_dir}: {e}\n")
            sys.exit(1)

        # Write XDENS file
        try:
            with open(os.path.join(group_dir, "XDENS"), 'w') as f:
                for mat in D_AO_ortho:
                    for e in mat.T.flatten():
                        f.write(f"{e:0.14E}\n")
                    f.write('\n')
        except Exception as e:
            sys.stderr.write(f"[ERROR] Failed to write XDENS for group '{group_name}': {e}\n")
            sys.exit(1)

        # Log time
        elapsed = time.perf_counter() - start_time
        h, rem = divmod(elapsed, 3600)
        m, s = divmod(rem, 60)
        print(f" Finished {group_name} in {int(h):02}:{int(m):02}:{int(s):02}", flush=True)


def parse_groups_from_inkeys(dd_sect, tm):
    """
    Parse dd_sect.getkw('groups') and return dict of groups
    """
    raw = dd_sect.getkw('groups')
    groups = {}
    rng = re.compile(r'(\d+)\s*-\s*(\d+)')
    for line in raw:
        try:
            line = line.split("#")[0]
            if not line.strip():
                continue

            if line == 'all':
                for i in tm.occ_mo_list:
                    name = f"{i + 1}_" + tm.irrep_list[i]
                    if tm.irrep_list[i] in groups.keys():
                        name += '_1'
                    groups[name] = np.asarray([i], int)
            else:
                key, rhs = line.split('=', 1)
                name = key.strip()
                rhs = rhs.strip().strip('[]')
                orbs = []
                for tok in rhs.split(','):
                    tok = tok.strip()
                    m = rng.fullmatch(tok)
                    if m:
                        a, b = map(int, m.groups())
                        orbs.extend(range(a, b + 1))
                    else:
                        orbs.append(int(tok))
                # Make count of MO from 0
                groups[name] = np.asarray(orbs, int) - 1
        except:
            sys.stderr.write(f"Failed to read from input line: {line}.\n")
            sys.exit(1)
    return groups


def resolve_paths(dd_sect, args, inkeys):
    """Return absolute paths for XDENS, AOMIX, MOL"""
    workdir = os.path.dirname(os.path.abspath(args.infile))
    basis_fname = inkeys.getkw("basis")[0]
    aomix = os.path.join(workdir, dd_sect.getkw('mofile')[0])
    xdens = os.path.join(workdir, inkeys.getkw("xdens")[0])
    mol = os.path.join(workdir, basis_fname)
    return workdir, aomix, xdens, mol, basis_fname


def sanity(tm, groups):
    print(" Sanity check.", flush=True)

    # Check normalization
    norm = tm.C.T @ tm.S @ tm.C
    print(f" Tr(C.T S C) = {np.trace(norm): 7.5e}, n_sao = {tm.n_sao}.", flush=True)
    if not np.isclose(np.trace(norm), tm.n_sao, atol=1e-8):
        print("       Tr(C.T S C) differs from n_sao by >1e-8 ")

    # The decomposition assumes a closed-shell density of doubly occupied
    # orbitals: unperturbed density diagonal in the orbitals of the mofile,
    # perturbed densities without a virtual-virtual block. Anything else
    # (orbitals of a different calculation, a correlated or open-shell
    # density, a wrong normalisation of the basis functions) would give
    # contributions that look reasonable and do not add up to the total.
    d0 = tm.densities[0]
    off_diagonal = np.abs(d0 - np.diag(np.diag(d0))).max()
    if off_diagonal > OCC_TOL:
        sys.stderr.write(" The unperturbed density of XDENS is not diagonal in the orbitals of the "
                         f"mofile (largest off-diagonal element {off_diagonal:.2e}). XDENS and the "
                         "mofile must come from the same closed-shell SCF calculation.\n")
        sys.exit(1)
    virt = np.setdiff1d(np.arange(tm.n_sao), tm.occ_mo_list)
    if virt.size > 0:
        vv = max(np.abs(d[np.ix_(virt, virt)]).max() for d in tm.densities[1:])
        scale = max(np.abs(d).max() for d in tm.densities[1:])
        if vv > VV_TOL * max(scale, 1.0):
            sys.stderr.write(" The perturbed densities of XDENS have a block between unoccupied "
                             f"orbitals (largest element {vv:.2e}), which an SCF density of doubly "
                             "occupied orbitals does not have. Orbital contributions are defined "
                             "for closed-shell Hartree-Fock and Kohn-Sham densities only.\n")
            sys.exit(1)

    # Check if virtual orbitals are occupied by user input
    fail_flag = False
    for gdir, v in groups.items():
        if not all(i in tm.occ_mo_list for i in v):
            sys.stderr.write(f"Group '{gdir}' contains not occupied orbitals: {v + 1}.\n")
            fail_flag = True
    if fail_flag:
        sys.exit(1)

    # Check if smearing is used in calculation
    correct_occupation = np.zeros(tm.n_sao)
    for i in tm.occ_mo_list:
        correct_occupation[i] = 2.0
    error = np.diag(tm.densities[0]) - correct_occupation
    bad_indices = np.where(np.abs(error) > OCC_TOL)[0]

    if bad_indices.size > 0:
        print("[WARN] Fractional MO occupations detected (possible Fermi smearing):", flush=True)
        for i in bad_indices:
            print(f"MO {i + 1}: occ={tm.densities[0][i, i]:.6f}, error = {error[i]:.6f}", flush=True)


def cdens_calculation(workdir, groups, args, inkeys):
    """Optionally run cdens calculation for each <group>."""

    base = os.path.join(workdir, "XDENSes")
    cwd = os.getcwd()  # Save current working directory

    for g in groups:
        print(f" Running cdens in: {g}")
        gdir = os.path.join(base, g)
        os.chdir(gdir)  # Change to group directory

        # Make a local copy of inkeys and override filenames
        local_log_path = os.path.join(gdir, "gimic.out")
        local_inkeys = copy.deepcopy(inkeys)
        local_inkeys.setkw('xdens', 'XDENS')
        local_inkeys.setkw('basis', 'MOL')

        if inkeys.getkw('backend')[0] == 'fgimic':
            from fgimic.gimic import GimicDriver
        else:
            from pygimic.pygimic import GimicDriver

        driver = GimicDriver(args, local_inkeys)

        try:
            with open(local_log_path, "w") as log_fh, \
                 contextlib.redirect_stdout(log_fh), \
                 contextlib.redirect_stderr(log_fh):
                # Redirect stdout and stderr to log file
                log_fd = log_fh.fileno()
                save_out, save_err = os.dup(1), os.dup(2)
                os.dup2(log_fd, 1)
                os.dup2(log_fd, 2)
                try:
                    driver.run()
                finally:
                    # Restore original stdout and stderr
                    os.dup2(save_out, 1)
                    os.dup2(save_err, 2)
                    os.close(save_out)
                    os.close(save_err)

        except:
            sys.stderr.write(f"Failed to run gimic in {gdir}")
        finally:
            os.chdir(cwd)  # Always return to the original directory

def parse_index_list(lst):
    """
    Converts a list like [1, "2-4", 7] into [1, 2, 3, 4, 7]
    Assumes 1-based indexing.
    """
    result = []
    for item in lst:
        if isinstance(item, int):
            result.append(item)
        elif isinstance(item, str) and "-" in item:
            start, end = map(int, item.split("-"))
            result.extend(range(start, end + 1))
        else:
            raise ValueError(f"Invalid group entry: {item}")
    return np.array(result)

# main entry for gimic
def run(dd_sect, args, inkeys):
    """
    Decompose the density into user-defined MO groups and, if requested,
    run a cdens calculation for every group.
    """
    print(DD_BANNER, end="")

    # 1. Parse user input
    workdir, aomix, xdens, mol, basis_fname = resolve_paths(dd_sect, args, inkeys)
    # print(f" Workdir: {workdir}", flush=True)
    # print(f" Input files:\n  AOMIX: {aomix}\n  XDENS: {xdens}\n  MOL: {mol}", flush=True)

    do_cdens = (dd_sect.getkw('cdens_calc')[0].lower() in ('1', 'yes', 'true', 'on')
                and inkeys.getkw('calc')[0] == 'cdens')
    if do_cdens:
        print(f" cdens calculations enabled for each group.", flush=True)
    else:
        print(f" cdens calculations for each group disabled.", flush=True)

    if str(inkeys.getkw('openshell')[0]).lower() in ('1', 'yes', 'true', 'on'):
        sys.stderr.write("DensityDecomposition: open-shell densities (openshell=true) are not "
                         "supported.\n")
        sys.exit(1)

    # 2. Read Turbomole files
    tm = Turbomole(workdir, aomix, xdens, mol)
    atom_list = read_MOL(mol)

    # 3. Form matrix to make reorder
    l_order = sort_shells_by_l(atom_list)
    tmat = np.eye(tm.n_cao)[l_order, :]

    tm.densities = np.array([tm.C.T @ tm.S @ (tmat.T @ D @ tmat) @ tm.S @ tm.C
                             for D in tm.densities])
    tm.occ_mo_list = np.where(np.abs(np.diag(tm.densities[0]) - 2.0) < OCC_TOL)[0]
    tm.nocc = len(tm.occ_mo_list)

    # 4. Get groups of orbitals
    groups = parse_groups_from_inkeys(dd_sect, tm)
    if not groups:
        sys.stderr.write("DensityDecomposition: no groups specified.")
        return
    print(" Groups:", flush=True)
    for g, orbs in groups.items():
        print(f"  {g:<15} = {orbs}", flush=True)

    # 5. Sanity
    sanity(tm, groups)

    # 6. Prepare and write XDENSes
    decompose_and_writeXDENSes(workdir, groups, tm.nocc, tm.n_sao, tm.densities[1:], tmat, tm.C,
                               basis_fname=basis_fname)
    # 7. optional cdens runs
    if do_cdens:
        # Run the user file gimic.inp in each group directory, changing only 'basis' and 'xdens'.
        cdens_calculation(workdir, groups, args, inkeys)
    print("Density decomposition finished.", flush=True)

if __name__ == "__main__":
    import yaml

    workdir = os.getcwd()
    aomix_fname = "aomix.in"
    if len(sys.argv) > 1:
        aomix_fname = sys.argv[1]

    # 1. read Turbomole data
    tm = Turbomole(workdir, aomix_fname)
    atoms = read_MOL('MOL')

    # 2. Build transformation
    l_order = sort_shells_by_l(atoms)
    tmat = np.eye(tm.n_cao)[l_order, :]
    tm.densities = np.array([tm.C.T @ tm.S @ (tmat.T @ D @ tmat) @ tm.S @ tm.C
                             for D in tm.densities])
    tm.occ_mo_list = np.where(np.abs(np.diag(tm.densities[0]) - 2.0) < OCC_TOL)[0]
    tm.nocc = len(tm.occ_mo_list)

    # 3. read groups.yaml
    grp_path = os.path.join(workdir, "groups.yaml")
    if os.path.isfile(grp_path):
        try:
            with open("groups.yaml") as f:
                groups = yaml.safe_load(f)

                if isinstance(groups, dict):
                    groups = {
                        k: parse_index_list(v) - 1 for k, v in groups.items()
                    }
        except:
            print("Failed to read groups.yaml.")
            sys.exit(1)
    else:
        print("groups.yaml not found, using all occupied orbitals.")
        groups = {f"{i+1}_{tm.irrep_list[i]}": np.array([i]) for i in tm.occ_mo_list}

    # 4. sanity-check
    sanity(tm, groups)

    # 6. Prepare and write XDENSes
    decompose_and_writeXDENSes(workdir, groups, tm.nocc, tm.n_sao, tm.densities[1:], tmat, tm.C,
                               basis_fname=os.path.join(workdir, 'MOL'))