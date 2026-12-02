#!/usr/bin/env python3
"""Tests of the stag4dns support: rsconv h2s (HiCHAN -> stag4dns) and rsspec on stag4dns files (numpy).

    python3 tests/test_stag4dns.py [bin_dir]      (bin_dir with rsconv and rsspec; default: the repository)

  * h2s: a HiCHAN file with an analytic field (a few Fourier modes, smooth y-profiles) is converted (also to a
    finer x-z grid); the stag4dns values are compared with the Fourier series evaluated directly at the staggered
    points: u, w, s at the cell centres x = (i-1/2) dx / x-faces i dx, ... (6-point y-interpolation: error
    decreasing at 6th order with ny), v at the grid points (exact to round-off), p = 0, the header
  * rsspec on a stag4dns file: variance, Ex, Ez and E2 at a cell centre against numpy from the stored physical
    field (u; v interpolated to the centre as rsspec does), --sym, --y; mixing with HiCHAN files is refused
"""
import os, subprocess, sys, tempfile
import numpy as np

B = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
ok = True


def check(name, err, tol):
    global ok
    good = err < tol
    ok &= good
    print(f"  {name:70s} {err:9.2e} (< {tol:.0e}) {'ok' if good else 'WRONG'}")


def run(prog, *args, fail=False):
    r = subprocess.run([os.path.join(B, prog), *map(str, args)], capture_output=True, text=True)
    if bool(r.returncode) != fail:
        print(r.stdout, r.stderr)
        raise SystemExit(prog + (" did not fail" if fail else " failed"))
    return r.stdout + r.stderr


def ypoints(ny, alpha):
    xi = np.arange(ny) / (ny - 1)
    y = np.tanh(alpha * (xi - 0.5)) / np.tanh(0.5 * alpha)
    y[0], y[-1] = -1, 1
    return y


def ycentres(ny, alpha):
    xi = (np.arange(1, ny) - 0.5) / (ny - 1)
    return np.tanh(alpha * (xi - 0.5)) / np.tanh(0.5 * alpha)


# analytic field: modes (i, m, amplitude, y-profile function); profiles vanish at the walls for the velocities
MODES = [(0, 0, 1.0, lambda y: 1 - y**2),
         (1, 0, 0.3 + 0.2j, lambda y: (1 - y**2) * np.cos(2 * y)),
         (2, 1, 0.1 - 0.25j, lambda y: (1 - y**2) * np.sin(3 * y + 0.4)),
         (0, 2, 0.15 + 0.05j, lambda y: (1 - y**2) * (1 + y)),
         (3, -2, 0.05j, lambda y: (1 - y**2)**2 * np.exp(y))]


def coeffs(nkx, nz, y, comp):
    c = np.zeros((len(y), nz, nkx), dtype=complex)
    for (i, m, a, f) in MODES:
        a = a * (1 + 0.3 * comp)
        c[:, m % nz, i] += a * f(y)
        if i == 0 and m != 0:
            c[:, (-m) % nz, 0] += np.conj(a) * f(y)   # Hermitian at kx = 0
    return c


def series(x, z, y, lx, lz, comp):
    """the real field at the points x (nx), y (ny), z (nz) -> array (nz, ny, nx)"""
    kx1, kz1 = 2 * np.pi / lx, 2 * np.pi / lz
    out = np.zeros((len(z), len(y), len(x)))
    for (i, m, a, f) in MODES:
        a = a * (1 + 0.3 * comp)
        ph = np.exp(1j * (kx1 * i * x[None, None, :] + kz1 * m * z[:, None, None]))
        term = a * f(y)[None, :, None] * ph
        out += (2 * term.real) if (i > 0 or m != 0) else term.real
    return out


def write_hichan(prefix, nx, ny, nz, lx, lz, alpha, nscal=1):
    y = ypoints(ny, alpha)
    with open(prefix + ".bin", "wb") as f:
        for comp in range(3 + nscal):
            f.write(np.ascontiguousarray(coeffs(nx // 2, nz, y, comp)).tobytes())
    with open(prefix + ".hdr", "w") as f:
        f.write("# nx ny nz nscal lx lz time istep dt grid_type grid_alpha fd_order\n")
        f.write(f" {nx} {ny} {nz} {nscal}\n {lx!r} {lz!r}\n 12.5 300 0.002\n tanh {alpha!r} 6\n")


def read_s4(prefix):
    lines = open(prefix + ".hdr").read().split("\n")
    v = lines[1].split()
    nx, ny, nz, ns = map(int, v[:4])
    a = np.fromfile(prefix + ".bin", dtype=np.float64).reshape(4 + ns, nz, ny - 1, nx)   # Fortran (nx, nc, nz)
    return a, dict(nx=nx, ny=ny, nz=nz, ns=ns, lx=float(v[4]), lz=float(v[5]), time=float(v[6]), step=int(v[7]),
                   dt=float(v[8]), grid=v[9], alpha=float(v[10]))


with tempfile.TemporaryDirectory() as tmp:
    lx, lz, alpha = 2 * np.pi, np.pi, 2.5
    print("rsconv h2s: HiCHAN -> stag4dns")
    errs = {}
    for ny in (33, 65, 129):
        h = os.path.join(tmp, f"hc{ny}")
        write_hichan(h, 12, ny, 10, lx, lz, alpha)
        for (nxo, nzo) in ((12, 10), (24, 16)):
            s = os.path.join(tmp, f"s4_{ny}_{nxo}")
            run("rsconv", "h2s", h, s, "--nx", nxo, "--nz", nzo)
            a, hd = read_s4(s)
            dx, dz = lx / nxo, lz / nzo
            xf, xc = dx * np.arange(1, nxo + 1), dx * (np.arange(nxo) + 0.5)
            zf, zc = dz * np.arange(1, nzo + 1), dz * (np.arange(nzo) + 0.5)
            yc, yp = ycentres(ny, alpha), ypoints(ny, alpha)
            ref = [series(xf, zc, yc, lx, lz, 0), series(xc, zc, yp[1:], lx, lz, 1),
                   series(xc, zf, yc, lx, lz, 2), None, series(xc, zc, yc, lx, lz, 3)]
            e = [abs(a[q] - ref[q]).max() for q in (0, 1, 2, 4)]
            errs[(ny, nxo)] = e
            if ny == 65 and nxo == 24:
                check("header: nx ny nz nscal time step dt grid", float(
                    (hd['nx'], hd['ny'], hd['nz'], hd['ns'], hd['time'], hd['step'], hd['dt'], hd['grid'], hd['alpha'])
                    != (24, 65, 16, 1, 12.5, 300, 0.002, 'tanh', alpha)), 0.5)
                check("p = 0", abs(a[3]).max(), 1e-300)
            check(f"ny = {ny:3d}, {nxo} x {nzo} points: v at the y-faces (exact: phases, zero padding)", e[1], 1e-13)
        for nxo in (12, 24):
            print(f"  ny = {ny:3d}, nx x nz = {nxo:2d} x {10 if nxo == 12 else 16}: max error u {errs[(ny, nxo)][0]:.2e}, "
                  f"w {errs[(ny, nxo)][2]:.2e}, s1 {errs[(ny, nxo)][3]:.2e} (y-interpolation)")
    for q, nm in ((0, "u"), (2, "w"), (3, "s1")):
        o1 = np.log2(errs[(33, 24)][q] / errs[(65, 24)][q])
        o2 = np.log2(errs[(65, 24)][q] / errs[(129, 24)][q])
        check(f"{nm}: order of the y-interpolation 33->65->129 (>= 5.5): 6 - min order", 6 - min(o1, o2), 0.5)
    out = run("rsconv", "info", os.path.join(tmp, "s4_65_24"))
    check("rsconv info recognises the stag4dns file", float("stag4dns restart" not in out), 0.5)
    run("rsconv", "h2s", os.path.join(tmp, "hc65"), os.path.join(tmp, "s4_65_24"), fail=True)   # exists, no -f
    check("refuses to overwrite without -f", 0.0, 1)

    print("rsspec on a stag4dns file")
    a, hd = read_s4(os.path.join(tmp, "s4_65_24"))
    nx, nz, nc = hd['nx'], hd['nz'], hd['ny'] - 1
    od = os.path.join(tmp, "spec")
    for j in (3, 20):
        run("rsspec", "--j", j, "--out", od, os.path.join(tmp, "s4_65_24"))
        sx = np.loadtxt(os.path.join(od, f"spec_x_j{j:04d}.dat"))
        sz = np.loadtxt(os.path.join(od, f"spec_z_j{j:04d}.dat"))
        s2 = np.loadtxt(os.path.join(od, f"spec_2d_j{j:04d}.dat"))
        c = j + 1
        vf = lambda fc: a[1][:, fc - 1, :] if 1 <= fc <= nc - 1 else np.zeros((nz, nx))
        vc = 9 / 16 * (vf(c - 1) + vf(c)) - 1 / 16 * (vf(c - 2) + vf(c + 1)) if 1 < c < nc else 0.5 * (vf(c - 1) + vf(c))
        dkx, dkz = 2 * np.pi / lx, 2 * np.pi / lz
        for q, f in ((0, a[0][:, j, :]), (1, vc), (3, a[4][:, j, :])):
            col = 2 + q if q < 3 else 2 + 3
            fp = f - f.mean()
            C = np.fft.fft2(fp) / (nx * nz)              # [m, i]
            ex = np.zeros(nx // 2)
            ez = np.zeros(nz // 2 + 1)
            for m in range(nz):
                mm = min(m, nz - m)
                for i in range(nx // 2):
                    e = (1 if i == 0 else 2) * abs(C[m, i])**2
                    ex[i] += e; ez[mm] += e
            check(f"j = {j:2d}, field {('u', 'v', 'w', 's1')[q]}: Ex (rel.)", abs(sx[:, col] * dkx - ex).max() / ex.max(), 1e-7)
            check(f"j = {j:2d}, field {('u', 'v', 'w', 's1')[q]}: Ez (rel.)", abs(sz[:, col] * dkz - ez).max() / ez.max(), 1e-7)
            check(f"j = {j:2d}, field {('u', 'v', 'w', 's1')[q]}: variance = sum E2 dkx dkz (rel.)",
                  abs((s2[:, 4 + (q if q < 3 else 3)] * dkx * dkz).sum() - (ex.sum())) / ex.sum(), 1e-7)
    run("rsspec", "--y", "-0.9,0", "--sym", "--out", od, os.path.join(tmp, "s4_65_24"))
    sm = np.loadtxt(os.path.join(od, "summary.dat"))
    check("--y/--sym: positions are cell centres (|y - centre|)", min(abs(sm[0, 1] - ycentres(65, alpha)).min(), 1), 1e-7)
    run("rsspec", "--j", 3, "--out", od, os.path.join(tmp, "s4_65_24"), os.path.join(tmp, "hc65"), fail=True)
    check("mixing stag4dns and HiCHAN files is refused", 0.0, 1)

print("all tests passed" if ok else "SOME TESTS FAILED")
sys.exit(0 if ok else 1)
