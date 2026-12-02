// rsconv: conversion of restart files between HiCHAN and FDCHAN, and between FDCHAN precisions.
//
//   rsconv info <file>
//   rsconv h2f  <hichan_restart> <fdchan_out.bin> [options]   HiCHAN  -> FDCHAN
//   rsconv f2h  <fdchan_in.bin>  <hichan_restart> [options]   FDCHAN  -> HiCHAN
//   rsconv f2f  <fdchan_in.bin>  <fdchan_out.bin> [options]   FDCHAN  -> FDCHAN (precision, resolution)
//   rsconv h2h  <hichan_restart> <hichan_restart> [options]   HiCHAN  -> HiCHAN (resolution)
//   rsconv h2s  <hichan_restart> <stag4dns_restart> [options] HiCHAN  -> stag4dns
//
// File formats (see README.md):
//   HiCHAN: <name>.hdr (text: nx ny nz nscal / lx lz / time istep dt / grid_type grid_alpha fd_order) and
//           <name>.bin: u, v, w, s_1..s_nscal, each a complex(8) array (nx/2, nz, ny) in Fortran order, i.e. kx
//           fastest, then the kz modes in FFT order (0..nz/2-1, Nyquist (zero), -nz/2+1..-1), then y.
//   FDCHAN: 40-byte header (int nx, ny, nz, sizeof(real); double lx, lz, time), then u, v, w, s_1..s_n, each a
//           complex array (ny, nz, nx/2) in C order (kx fastest, then the physical z-points, then y), in single or
//           double precision. The number of scalars follows from the file size.
// Both codes use f(x, z) = sum over the coefficients f^ exp(i (kx x + kz z)) with kx >= 0 (the conjugate of kx > 0
// implied), so a coefficient is the amplitude of its mode; the z-points of FDCHAN are z_k = k lz / nz. The y-grid
// (ny points from y = -1 to 1) is the same in both and is not changed by the conversion.
//
//   stag4dns: <name>.hdr (text) and <name>.bin: the physical fields u, v, w, p, s_1..s_n, each a real(8) array
//           (nx, ny-1, nz) in Fortran order on the staggered grid (ny-1 cells between the ny grid points;
//           u at the x-faces x = i dx (i = 1..nx), v at the y-faces (grid points) 1..ny-1, w at the z-faces,
//           p and s at the cell centres x = (i-1/2) dx, z = (k-1/2) dz, y = the cell centres).
//
// The fields are converted one y-plane at a time (memory: a few planes), with threads over the kx-lines.
#include "rsio.hpp"

#include <array>
#include <map>

struct Stats {
  double tot = 0, nyq = 0, cut = 0, imag0 = 0;  // energies: all, Nyquist (dropped), truncated; |Im| of kx = 0 in z
};

class Converter {
 public:
  Converter(const Desc& in, const Desc& out, int nthreads) : in_(in), out_(out), nth_(nthreads) {
    if (in.ny != out.ny) fail("ny cannot be changed");
    if (in_.fmt == "fdchan") fin_.reset(new FFT(in.nz));
    if (out_.fmt == "fdchan") fout_.reset(new FFT(out.nz));
    const size_t ws = std::max(fin_ ? fin_->work_size() : 0, fout_ ? fout_->work_size() : 0);
    work_.assign(size_t(nth_), std::vector<cd>(ws + size_t(std::max(in.nz, out.nz))));
  }
  // direct copy (FDCHAN to FDCHAN at the same nx, nz: only the precision changes, no transforms)
  bool direct() const { return in_.fmt == out_.fmt && in_.nx == out_.nx && in_.nz == out_.nz; }

  // in: raw plane of the input file; out: raw plane of the output file
  void plane(const std::vector<char>& rin, std::vector<char>& rout, Stats& st) {
    if (direct()) {
      const long long n = (long long)in_.nkx() * in_.nz * 2;
      for (long long k = 0; k < n; ++k) put(rout, out_.prec, k, get(rin, in_.prec, k));
      return;
    }
    const int nki = in_.nkx(), nko = out_.nkx(), nzi = in_.nz, nzo = out_.nz;
    std::vector<cd> S(size_t(nki) * nzi), T(size_t(nko) * nzo, cd(0, 0));
    // 1. input -> spectral S
    if (in_.fmt == "hichan") {
      for (long long k = 0; k < (long long)nki * nzi; ++k) S[size_t(k)] = cd(get(rin, 8, 2 * k), get(rin, 8, 2 * k + 1));
    } else {
      parallel_for(nki, nth_, [&](int i, int t) {
        cd* line = work_[size_t(t)].data();
        cd* w = line + nzi;
        for (int k = 0; k < nzi; ++k) {
          const long long e = 2 * ((long long)k * nki + i);
          line[k] = cd(get(rin, in_.prec, e), get(rin, in_.prec, e + 1));
        }
        fin_->exec(line, -1, w);
        for (int m = 0; m < nzi; ++m) S[size_t(m) * nki + i] = line[m] / double(nzi);
      });
    }
    // 2. resize: kx < min(nkx); |m| <= (min(nz) - 1) / 2 (the Nyquist mode of an even nz is not kept)
    const int nkm = std::min(nki, nko), mmax = (std::min(nzi, nzo) - 1) / 2;
    for (int mi = 0; mi < nzi; ++mi) {
      const int m = signed_mode(mi, nzi);
      const bool nyq = (nzi % 2 == 0 && mi == nzi / 2);
      for (int i = 0; i < nki; ++i) {
        const cd a = S[size_t(mi) * nki + i];
        const double e = std::norm(a) * (i == 0 ? 1.0 : 2.0);
        st.tot += e;
        if (nyq) { st.nyq += e; continue; }
        if (i >= nkm || std::abs(m) > mmax) { st.cut += e; continue; }
        const int mo = m >= 0 ? m : m + nzo;
        T[size_t(mo) * nko + i] = a;
      }
    }
    // 3. spectral T -> output
    if (out_.fmt == "hichan") {
      for (long long k = 0; k < (long long)nko * nzo; ++k) {
        put(rout, 8, 2 * k, T[size_t(k)].real());
        put(rout, 8, 2 * k + 1, T[size_t(k)].imag());
      }
    } else {
      std::vector<double> im0(size_t(nth_), 0.0);
      parallel_for(nko, nth_, [&](int i, int t) {
        cd* line = work_[size_t(t)].data();
        cd* w = line + nzo;
        for (int m = 0; m < nzo; ++m) line[m] = T[size_t(m) * nko + i];
        fout_->exec(line, +1, w);
        for (int k = 0; k < nzo; ++k) {
          cd a = line[k];
          if (i == 0) {  // real for kx = 0 (exactly, as FDCHAN keeps it)
            im0[size_t(t)] = std::max(im0[size_t(t)], std::abs(a.imag()));
            a = cd(a.real(), 0);
          }
          const long long e = 2 * ((long long)k * nko + i);
          put(rout, out_.prec, e, a.real());
          put(rout, out_.prec, e + 1, a.imag());
        }
      });
      for (double x : im0) st.imag0 = std::max(st.imag0, x);
    }
  }

 private:
  Desc in_, out_;
  int nth_;
  std::unique_ptr<FFT> fin_, fout_;
  std::vector<std::vector<cd>> work_;
  static double get(const std::vector<char>& r, int prec, long long k) {
    if (prec == 8) { double x; std::memcpy(&x, r.data() + k * 8, 8); return x; }
    float x; std::memcpy(&x, r.data() + k * 4, 4); return double(x);
  }
  static void put(std::vector<char>& r, int prec, long long k, double v) {
    if (prec == 8) { std::memcpy(r.data() + k * 8, &v, 8); return; }
    const float x = float(v);
    std::memcpy(r.data() + k * 4, &x, 4);
  }
};

// ------------------------------------------------------------------------------------------- HiCHAN -> stag4dns
// The Fourier series of HiCHAN are evaluated at the staggered points of stag4dns: in x and z exactly (phase
// shift for the faces/centres, zero padding or truncation for another nx, nz; the Nyquist modes are not kept);
// in y u, w and the scalars are interpolated from the grid points to the cell centres with 6-point Lagrange
// stencils (6th order; one-sided at the walls), v is taken at the grid points 1..ny-1 (the y-faces). p = 0
// (stag4dns projects a restarted field that is not divergence-free with its operators).
struct H2S {
  const Desc& in;
  int nxo, nzo, nth;
  std::unique_ptr<FFT> fx, fz;
  std::vector<std::vector<cd>> work;
  double tot = 0, cut = 0;
  H2S(const Desc& i, int nx, int nz, int nt) : in(i), nxo(nx), nzo(nz), nth(nt) {
    fx.reset(new FFT(nxo));
    fz.reset(new FFT(nzo));
    work.assign(size_t(nth), std::vector<cd>(std::max(fx->work_size(), fz->work_size()) + size_t(std::max(nxo, nzo))));
  }
  // spectral plane S[mi * nkx + i] -> physical plane f[k * nxo + m] at x = m dx + sx, z = k dz + sz
  void physical(const std::vector<cd>& S, double sx, double sz, std::vector<double>& f) {
    const int nki = in.nkx(), nzi = in.nz;
    const int nk = std::min(nki, nxo / 2);           // kx modes kept (no kx Nyquist of the output)
    const int mmax = (std::min(nzi, nzo) - 1) / 2;   // |kz| modes kept
    const double kx1 = 2 * M_PI / in.lx, kz1 = 2 * M_PI / in.lz;
    for (int mi = 0; mi < nzi; ++mi)
      for (int i = 0; i < nki; ++i) {
        const double e = std::norm(S[size_t(mi) * nki + i]) * (i ? 2.0 : 1.0);
        tot += e;
        if (i >= nk || std::abs(signed_mode(mi, nzi)) > mmax) cut += e;
      }
    std::vector<cd> G(size_t(nk) * nzo);
    parallel_for(nk, nth, [&](int i, int t) {
      cd* line = work[size_t(t)].data();
      cd* w = line + nzo;
      std::fill(line, line + nzo, cd(0, 0));
      for (int mi = 0; mi < nzi; ++mi) {
        const int m = signed_mode(mi, nzi);
        if (std::abs(m) > mmax || (nzi % 2 == 0 && mi == nzi / 2)) continue;
        line[m >= 0 ? m : m + nzo] = S[size_t(mi) * nki + i] * std::polar(1.0, kz1 * m * sz);
      }
      fz->exec(line, +1, w);
      for (int k = 0; k < nzo; ++k) G[size_t(k) * nk + i] = line[k];
    });
    f.assign(size_t(nxo) * nzo, 0.0);
    parallel_for(nzo, nth, [&](int k, int t) {
      cd* line = work[size_t(t)].data();
      cd* w = line + nxo;
      std::fill(line, line + nxo, cd(0, 0));
      for (int i = 0; i < nk; ++i) line[i] = (i ? 2.0 : 1.0) * G[size_t(k) * nk + i] * std::polar(1.0, kx1 * i * sx);
      fx->exec(line, +1, w);
      for (int m = 0; m < nxo; ++m) f[size_t(k) * nxo + m] = line[m].real();
    });
  }
};

static int run_h2s(const Desc& in, const std::string& fout, int nxo, int nzo, int nscal, double time, long step,
                   double dt, std::string gtype, double alpha, const std::string& yfile, bool force, int nth) {
  if (nxo % 2 || nzo % 2 || nxo < 4 || nzo < 4) fail("stag4dns needs even nx, nz >= 4 (--nx, --nz)");
  const int ny = in.ny, nc = ny - 1, ns = nscal >= 0 ? nscal : in.nf - 3;
  if (ns > in.nf - 3) fail("--nscal: the input has only " + std::to_string(in.nf - 3) + " scalar(s)");
  if (gtype.empty()) { gtype = in.grid_type; alpha = in.grid_alpha; }
  if (!yfile.empty()) gtype = "file";
  if (gtype == "file" && yfile.empty()) fail("grid_type 'file': give the grid file of the run with --yfile");
  if (gtype != "tanh" && gtype != "uniform" && gtype != "file")
    fail("the y-grid of the HiCHAN file is '" + gtype + "': give --grid TYPE ALPHA (tanh/uniform) or --yfile");
  const std::vector<double> yp = grid_points(ny, gtype, alpha, yfile);
  const std::vector<double> yc = stag4dns_centres(ny, gtype, alpha, yfile);
  // 6-point Lagrange weights from the grid points to every centre
  std::vector<std::array<int, 6>> idx(static_cast<size_t>(nc));
  std::vector<std::array<double, 6>> wgt(static_cast<size_t>(nc));
  for (int c = 0; c < nc; ++c) {
    int j0 = c - 2;                                  // centre c lies between points c and c+1
    j0 = std::max(0, std::min(ny - 6, j0));
    std::vector<double> x(6);
    for (int q = 0; q < 6; ++q) x[size_t(q)] = yp[size_t(j0 + q)];
    const std::vector<double> w = fd_weights(yc[size_t(c)], x, 0);
    for (int q = 0; q < 6; ++q) { idx[size_t(c)][size_t(q)] = j0 + q; wgt[size_t(c)][size_t(q)] = w[size_t(q)]; }
  }
  Desc out;
  out.fmt = "stag4dns"; out.bin = strip(fout) + ".bin"; out.hdr = strip(fout) + ".hdr";
  out.nx = nxo; out.ny = ny; out.nz = nzo; out.nf = 3 + ns; out.lx = in.lx; out.lz = in.lz;
  out.time = std::isnan(time) ? in.time : time; out.step = step >= 0 ? step : in.step; out.dt = dt > 0 ? dt : in.dt;
  out.grid_type = gtype; out.grid_alpha = alpha;
  if (out.bin == in.bin) fail("the output must be a different file than the input");
  if (!force) {
    std::FILE* t = std::fopen(out.bin.c_str(), "rb");
    if (t) { std::fclose(t); fail(out.bin + " exists (use -f to overwrite)"); }
  }
  print_desc(in, "input ");
  std::printf("output: stag4dns restart (%s)\n  nx = %d, ny = %d points (%d cells), nz = %d (grid points), %d scalar(s), "
              "grid %s alpha = %g, time = %.10g\n", out.bin.c_str(), nxo, ny, nc, nzo, ns, gtype.c_str(), alpha, out.time);
  if (nxo < in.nx || nzo < in.nz)
    std::printf("  note: fewer grid points than HiCHAN modes; a 4th-order FD grid usually needs more (about 1.5x)\n");
  std::fflush(stdout);

  std::FILE* fi = std::fopen(in.bin.c_str(), "rb");
  if (!fi) fail("cannot open " + in.bin);
  const std::string tmp = out.bin + ".tmp";
  const int fd = ::open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (fd < 0) fail("cannot write " + tmp);
  const long long fb = out.s4_field_bytes();
  if (::ftruncate(fd, off_t(fb * (4 + ns)))) fail("cannot size " + tmp + " (disk full?)");  // p stays zero
  auto put_plane = [&](int fo, int row, const std::vector<double>& f) {     // field fo, y-row (0-based)
    for (int k = 0; k < nzo; ++k) {
      const long long off = fb * fo + 8LL * nxo * ((long long)k * nc + row);
      const char* p = reinterpret_cast<const char*>(f.data() + size_t(k) * nxo);
      size_t left = size_t(nxo) * 8;
      long long o = off;
      while (left) {
        const ssize_t n = ::pwrite(fd, p, left, off_t(o));
        if (n <= 0) fail("write error in " + tmp + " (disk full?)");
        left -= size_t(n); p += n; o += n;
      }
    }
  };
  // plane cache (the 6 points needed by a centre)
  std::map<int, std::vector<cd>> cache;
  int cache_field = -1;
  auto plane = [&](int field, int j) -> const std::vector<cd>& {
    if (field != cache_field) { cache.clear(); cache_field = field; }
    auto it = cache.find(j);
    if (it != cache.end()) return it->second;
    while (cache.size() >= 8) cache.erase(cache.begin());
    std::vector<cd>& S = cache[j];
    S.resize(size_t(in.nkx()) * in.nz);
    if (fseeko(fi, off_t(in.offset() + in.field_bytes() * field + in.plane_bytes() * j), SEEK_SET) ||
        std::fread(S.data(), 1, size_t(in.plane_bytes()), fi) != size_t(in.plane_bytes()))
      fail("read error in " + in.bin);
    return S;
  };
  H2S H(in, nxo, nzo, nth);
  const double dxo = in.lx / nxo, dzo = in.lz / nzo;
  std::vector<double> f;
  std::vector<cd> T(size_t(in.nkx()) * in.nz);
  // stag4dns field order: u, v, w, p, s_n;  HiCHAN: u, v, w, s_n
  const char* nm[3] = {"u", "v", "w"};
  for (int q = 0; q < 3 + ns; ++q) {
    const int fo = q < 3 ? q : q + 1;
    const double sx = (q == 0) ? dxo : 0.5 * dxo, sz = (q == 2) ? dzo : 0.5 * dzo;
    H.tot = H.cut = 0;
    for (int r = 0; r < nc; ++r) {
      if (q == 1) {
        H.physical(plane(q, r + 1), sx, sz, f);       // v at the grid point r+1 (y-face r+1)
      } else {
        std::fill(T.begin(), T.end(), cd(0, 0));
        for (int a = 0; a < 6; ++a) {
          const std::vector<cd>& S = plane(q, idx[size_t(r)][size_t(a)]);
          const double w = wgt[size_t(r)][size_t(a)];
          for (size_t e = 0; e < T.size(); ++e) T[e] += w * S[e];
        }
        H.physical(T, sx, sz, f);
      }
      put_plane(fo, r, f);
    }
    const std::string name = q < 3 ? nm[q] : "s" + std::to_string(q - 2);
    std::printf("  %-3s energy fraction of truncated modes %.2e\n", name.c_str(), H.cut / std::max(H.tot, 1e-300));
    std::fflush(stdout);
  }
  std::fclose(fi);
  if (::close(fd)) fail("write error in " + tmp);
  if (std::rename(tmp.c_str(), out.bin.c_str())) fail("cannot rename " + tmp + " to " + out.bin);
  std::FILE* h = std::fopen(out.hdr.c_str(), "w");
  if (!h) fail("cannot write " + out.hdr);
  std::fprintf(h, "# stag4dns restart: nx ny nz nscal lx lz time istep dt grid_type grid_alpha (from HiCHAN by rsconv h2s)\n");
  std::fprintf(h, " %d %d %d %d %.17E %.17E %.17E %ld %.17E %s %.17E\n", nxo, ny, nzo, ns, out.lx, out.lz, out.time,
               out.step, out.dt, gtype.c_str(), alpha);
  std::fclose(h);
  std::printf("written %s and %s (p = 0)\n", out.bin.c_str(), out.hdr.c_str());
  std::printf("stag4dns input: &grid nx = %d, ny = %d, nz = %d, lx = %.16g, lz = %.16g, grid_type = '%s'", nxo, ny, nzo,
              out.lx, out.lz, gtype.c_str());
  if (gtype == "tanh") std::printf(", grid_alpha = %.10g", alpha);
  if (gtype == "file") std::printf(", grid_file = '%s'", yfile.c_str());
  std::printf(" /\n                &init init_type = 'restart', restart_file = '%s' /   &scalars nscal = %d\n",
              strip(fout).c_str(), ns);
  return 0;
}

// ------------------------------------------------------------------------------------------- main
static void usage() {
  std::puts(
      "usage:\n"
      "  rsconv info <file>                               print the header of a HiCHAN or FDCHAN restart file\n"
      "  rsconv h2f <hichan_restart> <fdchan_out.bin> [options]   HiCHAN -> FDCHAN\n"
      "  rsconv f2h <fdchan_in.bin> <hichan_restart> [options]    FDCHAN -> HiCHAN\n"
      "  rsconv f2f <fdchan_in.bin> <fdchan_out.bin> [options]    FDCHAN -> FDCHAN (precision, nx, nz)\n"
      "  rsconv h2h <hichan_restart> <hichan_restart> [options]   HiCHAN -> HiCHAN (nx, nz)\n"
      "  rsconv h2s <hichan_restart> <stag4dns_restart> [options] HiCHAN -> stag4dns (physical, staggered)\n"
      "HiCHAN restart names may be given with or without .bin/.hdr (e.g. data/restart).\n"
      "options:\n"
      "  --nx N        x-modes of the output (nx/2 kx modes; h2s: x grid points; default: as the input)\n"
      "  --nz N        z of the output: FDCHAN/stag4dns z-points or HiCHAN Fourier modes (default: as the input)\n"
      "  --yfile FILE  h2s: y-grid file of a grid_type = 'file' run (ny values)\n"
      "  --single      FDCHAN output in single precision (default: the precision of an FDCHAN input, else double)\n"
      "  --double      FDCHAN output in double precision\n"
      "  --nscal N     keep only the first N scalars (default: all)\n"
      "  --step N      HiCHAN output: time-step number in the header (default: 0)\n"
      "  --dt DT       HiCHAN output: time step in the header (default: 1e-4)\n"
      "  --time T      time in the output header (default: as the input)\n"
      "  --grid TYPE ALPHA ORDER   HiCHAN output: grid_type, grid_alpha, fd_order written to the header (for\n"
      "                information only; HiCHAN does not read them). Default: tanh 0 0, or as a HiCHAN input.\n"
      "                h2s: the y-grid of the run (ORDER ignored); default: from the HiCHAN header\n"
      "  --threads N   threads (default: all cores)\n"
      "  -f            overwrite the output file");
}

int main(int argc, char** argv) {
  if (argc < 3) { usage(); return 1; }
  const std::string cmd = argv[1];
  if (cmd == "info") {
    for (int a = 2; a < argc; ++a) {
      const std::string f = argv[a];
      print_desc(read_any(f), "file");
    }
    return 0;
  }
  if (cmd != "h2f" && cmd != "f2h" && cmd != "f2f" && cmd != "h2h" && cmd != "h2s") { usage(); return 1; }
  if (argc < 4) { usage(); return 1; }
  const std::string fin = argv[2], fout = argv[3];
  int nx = 0, nz = 0, nscal = -1, nth = int(std::max(1u, std::thread::hardware_concurrency())), prec = 0;
  long step = 0;
  double dt = 1e-4, time = NAN, alpha = NAN;
  std::string gtype, yfile;
  int order = -1;
  bool force = false, step_set = false, dt_set = false;
  for (int a = 4; a < argc; ++a) {
    const std::string o = argv[a];
    auto val = [&](const char* what) -> std::string {
      if (a + 1 >= argc) fail(std::string("missing value for ") + what);
      return argv[++a];
    };
    if (o == "--nx") nx = std::atoi(val("--nx").c_str());
    else if (o == "--nz") nz = std::atoi(val("--nz").c_str());
    else if (o == "--nscal") nscal = std::atoi(val("--nscal").c_str());
    else if (o == "--single") prec = 4;
    else if (o == "--double") prec = 8;
    else if (o == "--step") { step = std::atol(val("--step").c_str()); step_set = true; }
    else if (o == "--dt") { dt = std::atof(val("--dt").c_str()); dt_set = true; }
    else if (o == "--yfile") yfile = val("--yfile");
    else if (o == "--time") time = std::atof(val("--time").c_str());
    else if (o == "--threads") nth = std::max(1, std::atoi(val("--threads").c_str()));
    else if (o == "--grid") {
      gtype = val("--grid");
      alpha = std::atof(val("--grid").c_str());
      order = std::atoi(val("--grid").c_str());
    } else if (o == "-f") force = true;
    else fail("unknown option " + o);
  }
  if (cmd == "h2s") {
    const Desc in = read_hichan(fin);
    return run_h2s(in, fout, nx ? nx : in.nx, nz ? nz : in.nz, nscal, time, step_set ? step : -1, dt_set ? dt : 0,
                   gtype, alpha, yfile, force, nth);
  }
  const bool hin = (cmd[0] == 'h'), hout = (cmd[2] == 'h');
  const Desc in = hin ? read_hichan(fin) : read_fdchan(fin);
  Desc out = in;
  out.fmt = hout ? "hichan" : "fdchan";
  if (hout) { out.bin = strip(fout) + ".bin"; out.hdr = strip(fout) + ".hdr"; }
  else { out.bin = fout; out.hdr.clear(); }
  if (nx) {
    if (nx % 2 || nx < 2) fail("--nx must be even");
    out.nx = nx;
  }
  if (nz) out.nz = nz;
  if (nscal >= 0) {
    if (nscal > in.nf - 3) fail("--nscal: the input has only " + std::to_string(in.nf - 3) + " scalar(s)");
    out.nf = 3 + nscal;
  }
  out.prec = hout ? 8 : (prec ? prec : (hin ? 8 : in.prec));
  if (hout && prec == 4) fail("HiCHAN restart files are double precision (--single is for FDCHAN output)");
  if (!std::isnan(time)) out.time = time;
  if (hout) {
    if (!hin) { out.step = step; out.dt = dt; out.grid_type = "tanh"; out.grid_alpha = 0; out.fd_order = 0; }
    else {
      for (int a = 4; a < argc; ++a)
        if (std::string(argv[a]) == "--step") out.step = step;
        else if (std::string(argv[a]) == "--dt") out.dt = dt;
    }
    if (!gtype.empty()) { out.grid_type = gtype; out.grid_alpha = alpha; out.fd_order = order; }
  }
  if (out.bin == in.bin) fail("the output must be a different file than the input");
  if (!force) {
    std::FILE* t = std::fopen(out.bin.c_str(), "rb");
    if (t) { std::fclose(t); fail(out.bin + " exists (use -f to overwrite)"); }
  }
  print_desc(in, "input ");
  std::printf("output: %s restart (%s)\n", hout ? "HiCHAN" : "FDCHAN", out.bin.c_str());
  std::printf("  nx = %d, ny = %d, nz = %d (%s), %d scalar(s), %s precision, time = %.10g\n", out.nx, out.ny, out.nz,
              hout ? "Fourier modes" : "z-points", out.nf - 3, out.prec == 8 ? "double" : "single", out.time);
  if (!hin && !hout && in.nz == out.nz && in.nx == out.nx)
    std::printf("  (same nx and nz: the values are copied, only the precision changes)\n");
  std::fflush(stdout);

  Converter C(in, out, nth);
  std::FILE* fi = std::fopen(in.bin.c_str(), "rb");
  if (!fi) fail("cannot open " + in.bin);
  const std::string tmp = out.bin + ".tmp";
  std::FILE* fo = std::fopen(tmp.c_str(), "wb");
  if (!fo) fail("cannot write " + tmp);
  if (!hout) {
    const int h[4] = {out.nx, out.ny, out.nz, out.prec};
    const double x[3] = {out.lx, out.lz, out.time};
    std::fwrite(h, sizeof(int), 4, fo);
    std::fwrite(x, sizeof(double), 3, fo);
  }
  std::vector<char> rin(size_t(in.plane_bytes())), rout(size_t(out.plane_bytes()));
  static const char* fname[3] = {"u", "v", "w"};
  for (int f = 0; f < out.nf; ++f) {
    Stats st;
    if (fseeko(fi, off_t(in.offset() + in.field_bytes() * f), SEEK_SET)) fail("seek in " + in.bin);
    for (int j = 0; j < in.ny; ++j) {
      if (std::fread(rin.data(), 1, rin.size(), fi) != rin.size()) fail("read error in " + in.bin);
      C.plane(rin, rout, st);
      if (std::fwrite(rout.data(), 1, rout.size(), fo) != rout.size()) fail("write error in " + tmp + " (disk full?)");
    }
    const std::string nm = f < 3 ? fname[f] : "s" + std::to_string(f - 2);
    if (C.direct()) std::printf("  %-3s copied\n", nm.c_str());
    else {
      const double t = std::max(st.tot, 1e-300);
      std::printf("  %-3s energy fraction dropped: Nyquist kz %.2e, truncated modes %.2e", nm.c_str(), st.nyq / t, st.cut / t);
      if (!hout) std::printf("; max |Im| at kx = 0 (set to 0) %.1e", st.imag0);
      std::printf("\n");
    }
    std::fflush(stdout);
  }
  std::fclose(fi);
  if (std::fclose(fo)) fail("write error in " + tmp);
  if (std::rename(tmp.c_str(), out.bin.c_str())) fail("cannot rename " + tmp + " to " + out.bin);
  if (hout) {
    std::FILE* h = std::fopen(out.hdr.c_str(), "w");
    if (!h) fail("cannot write " + out.hdr);
    std::fprintf(h, "# nx ny nz nscal lx lz time istep dt grid_type grid_alpha fd_order\n");
    std::fprintf(h, " %d %d %d %d\n", out.nx, out.ny, out.nz, out.nf - 3);
    std::fprintf(h, " %.17E %.17E\n", out.lx, out.lz);
    std::fprintf(h, " %.17E %ld %.17E\n", out.time, out.step, out.dt);
    std::fprintf(h, " %s %.17E %d\n", out.grid_type.c_str(), out.grid_alpha, out.fd_order);
    std::fclose(h);
    std::printf("written %s and %s\n", out.bin.c_str(), out.hdr.c_str());
  } else {
    std::printf("written %s\n", out.bin.c_str());
  }
  return 0;
}
