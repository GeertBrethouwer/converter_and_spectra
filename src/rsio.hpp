// rsio.hpp: reading HiCHAN, FDCHAN and stag4dns restart files (headers, planes) and an FFT of any length; used by
// rsconv (conversion) and rsspec (spectra). File formats: see README.md.
#pragma once
#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <fcntl.h>
#include <unistd.h>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using cd = std::complex<double>;

[[noreturn]] inline void fail(const std::string& m) {
  std::fprintf(stderr, "rsconv: %s\n", m.c_str());
  std::exit(1);
}

// ------------------------------------------------------------------------------------------- FFT (any length)
// Mixed-radix Cooley-Tukey (any factors, a direct DFT per factor) for lengths whose prime factors are <= 64, else
// Bluestein's algorithm with a power-of-two FFT. exec(x, sign): x_k <- sum_j x_j exp(sign 2 pi i j k / n),
// unnormalised.
class FFT {
 public:
  explicit FFT(int n) : n_(n) {
    int m = n;
    for (int p = 2; p * p <= m; ++p)
      while (m % p == 0) { fac_.push_back(p); m /= p; }
    if (m > 1) fac_.push_back(m);
    blue_ = !fac_.empty() && *std::max_element(fac_.begin(), fac_.end()) > 64;
    if (!blue_) {
      w_.resize(size_t(n));
      for (int k = 0; k < n; ++k) w_[size_t(k)] = std::polar(1.0, -2 * M_PI * k / n);
    } else {
      M_ = 1;
      while (M_ < 2 * n - 1) M_ *= 2;
      sub_.reset(new FFT(M_));
      chirp_.resize(size_t(n));
      for (int k = 0; k < n; ++k) {
        const long long kk = (long long)k * k % (2LL * n);  // exact phase for large k
        chirp_[size_t(k)] = std::polar(1.0, -M_PI * double(kk) / n);
      }
      bf_.assign(size_t(M_), cd(0, 0));
      bf_[0] = std::conj(chirp_[0]);
      for (int k = 1; k < n; ++k) bf_[size_t(k)] = bf_[size_t(M_ - k)] = std::conj(chirp_[size_t(k)]);
      sub_->exec(bf_.data(), -1);
    }
  }
  int size() const { return n_; }
  // work must hold at least work_size() values
  size_t work_size() const { return blue_ ? size_t(M_) + sub_->work_size() : size_t(n_); }
  void exec(cd* x, int sign, cd* work) const {
    if (n_ == 1) return;
    if (blue_) { bluestein(x, sign, work); return; }
    std::copy(x, x + n_, work);
    rec(x, work, n_, 1, 0, sign);
  }
  void exec(cd* x, int sign) const {
    std::vector<cd> w(work_size());
    exec(x, sign, w.data());
  }

 private:
  int n_, M_ = 0;
  bool blue_ = false;
  std::vector<int> fac_;
  std::vector<cd> w_, chirp_, bf_;
  std::unique_ptr<FFT> sub_;

  cd tw(long long t, int sign) const {  // exp(sign 2 pi i t / n)
    const cd z = w_[size_t(t % n_)];
    return sign < 0 ? z : std::conj(z);
  }
  // out[0..n) = DFT of in[0], in[s], ..., in[(n-1) s] (n divides n_)
  void rec(cd* out, const cd* in, int n, int s, int fi, int sign) const {
    if (n == 1) { out[0] = in[0]; return; }
    const int p = fac_[size_t(fi)], m = n / p;
    for (int r = 0; r < p; ++r) rec(out + size_t(r) * m, in + size_t(r) * s, m, s * p, fi + 1, sign);
    const int st = n_ / n;  // W_n^t = W_N^(t st)
    cd t[64];
    std::vector<cd> big;
    cd* tp = t;
    if (p > 64) { big.resize(size_t(p)); tp = big.data(); }
    for (int k = 0; k < m; ++k) {
      for (int r = 0; r < p; ++r) tp[r] = out[size_t(r) * m + k] * tw((long long)r * k * st, sign);
      for (int q = 0; q < p; ++q) {
        cd a = tp[0];
        for (int r = 1; r < p; ++r) a += tp[r] * tw((long long)r * q % p * (n_ / p), sign);
        out[size_t(q) * m + k] = a;
      }
    }
  }
  void bluestein(cd* x, int sign, cd* work) const {
    cd* a = work;
    cd* sw = work + M_;
    auto ch = [&](int k) { return sign < 0 ? chirp_[size_t(k)] : std::conj(chirp_[size_t(k)]); };
    std::fill(a, a + M_, cd(0, 0));
    for (int k = 0; k < n_; ++k) a[k] = x[k] * ch(k);
    sub_->exec(a, -1, sw);
    // the transform of conj(chirp) is bf_ for sign = -1; for sign = +1 use the conjugate chirp: its transform is
    // the reversed conjugate of bf_
    for (int k = 0; k < M_; ++k) a[k] *= (sign < 0) ? bf_[size_t(k)] : std::conj(bf_[size_t((M_ - k) % M_)]);
    sub_->exec(a, +1, sw);
    for (int k = 0; k < n_; ++k) x[k] = a[k] * ch(k) / double(M_);
  }
};

// ------------------------------------------------------------------------------------------- file descriptions
struct Desc {
  std::string fmt;          // "hichan", "fdchan" or "stag4dns"
  std::string bin, hdr;     // data file, HiCHAN header file
  int nx = 0, ny = 0, nz = 0, nf = 0, prec = 8;  // nf: number of fields (3 + nscal); prec: bytes per real
  double lx = 0, lz = 0, time = 0, dt = 0;
  long step = 0;
  std::string grid_type = "unknown";
  double grid_alpha = 0;
  int fd_order = 0;
  int nkx() const { return nx / 2; }
  long long plane_bytes() const { return (long long)nkx() * nz * 2 * prec; }
  long long field_bytes() const { return plane_bytes() * ny; }
  long long offset() const { return fmt == "fdchan" ? 40 : 0; }
  // stag4dns: physical real64 fields (nx, ny-1, nz) in Fortran order: u, v, w, p, s_1..s_n (nf = 3 + n counts
  // u, v, w and the scalars; the pressure is stored after w); ny = points incl. the walls = cells + 1
  int ncell() const { return ny - 1; }
  long long s4_field_bytes() const { return 8LL * nx * ncell() * nz; }
};

inline long long file_size(const std::string& f) {
  std::FILE* p = std::fopen(f.c_str(), "rb");
  if (!p) fail("cannot open " + f);
  std::fseek(p, 0, SEEK_END);
  const long long s = (long long)ftello(p);
  std::fclose(p);
  return s;
}

inline std::string strip(const std::string& name) {  // HiCHAN restart name without .bin / .hdr
  for (const char* e : {".bin", ".hdr"})
    if (name.size() > 4 && name.compare(name.size() - 4, 4, e) == 0) return name.substr(0, name.size() - 4);
  return name;
}

inline Desc read_hichan(const std::string& name) {
  Desc d;
  d.fmt = "hichan";
  const std::string b = strip(name);
  d.bin = b + ".bin"; d.hdr = b + ".hdr";
  std::ifstream h(d.hdr);
  if (!h) fail("cannot open the HiCHAN header " + d.hdr);
  std::string line;
  std::getline(h, line);  // comment
  int ns = 0;
  if (!(h >> d.nx >> d.ny >> d.nz >> ns >> d.lx >> d.lz >> d.time >> d.step >> d.dt)) fail("cannot read " + d.hdr);
  if (!(h >> d.grid_type >> d.grid_alpha >> d.fd_order)) { d.grid_type = "unknown"; }
  d.nf = 3 + ns;
  d.prec = 8;
  const long long need = d.field_bytes() * d.nf, have = file_size(d.bin);
  if (have < need)
    fail(d.bin + " is too short: " + std::to_string(have) + " bytes, the header needs " + std::to_string(need));
  return d;
}

inline Desc read_fdchan(const std::string& name) {
  Desc d;
  d.fmt = "fdchan";
  d.bin = name;
  std::FILE* f = std::fopen(name.c_str(), "rb");
  if (!f) fail("cannot open " + name);
  int h[4];
  double x[3];
  if (std::fread(h, sizeof(int), 4, f) != 4 || std::fread(x, sizeof(double), 3, f) != 3) fail("cannot read the header of " + name);
  std::fclose(f);
  d.nx = h[0]; d.ny = h[1]; d.nz = h[2]; d.prec = h[3];
  d.lx = x[0]; d.lz = x[1]; d.time = x[2];
  if ((d.prec != 4 && d.prec != 8) || d.nx <= 0 || d.ny <= 0 || d.nz <= 0 || d.nx % 2)
    fail(name + " does not look like an FDCHAN restart file (header " + std::to_string(h[0]) + " " +
         std::to_string(h[1]) + " " + std::to_string(h[2]) + " " + std::to_string(h[3]) + ")");
  const long long data = file_size(name) - 40;
  if (data % d.field_bytes()) fail(name + ": the size is not a whole number of fields");
  d.nf = int(data / d.field_bytes());
  if (d.nf < 3) fail(name + ": fewer than 3 fields");
  return d;
}

// first line of the .hdr file (empty if there is none)
inline std::string hdr_first_line(const std::string& name) {
  std::ifstream h(strip(name) + ".hdr");
  std::string line;
  if (h) std::getline(h, line);
  return h ? line : std::string();
}

inline bool is_stag4dns(const std::string& name) {
  return hdr_first_line(name).find("stag4dns") != std::string::npos;
}

inline bool is_hichan(const std::string& name) {
  std::ifstream h(strip(name) + ".hdr");
  return bool(h) && !is_stag4dns(name);
}

// stag4dns restart: <name>.hdr (text: a comment line '# stag4dns restart: ...', then
// nx ny nz nscal lx lz time istep dt grid_type grid_alpha) and <name>.bin (physical fields, see Desc)
inline Desc read_stag4dns(const std::string& name) {
  Desc d;
  d.fmt = "stag4dns";
  const std::string b = strip(name);
  d.bin = b + ".bin"; d.hdr = b + ".hdr";
  std::ifstream h(d.hdr);
  if (!h) fail("cannot open the stag4dns header " + d.hdr);
  std::string line;
  std::getline(h, line);
  int ns = 0;
  if (!(h >> d.nx >> d.ny >> d.nz >> ns >> d.lx >> d.lz >> d.time >> d.step >> d.dt)) fail("cannot read " + d.hdr);
  if (!(h >> d.grid_type >> d.grid_alpha)) d.grid_type = "unknown";
  d.nf = 3 + ns;
  d.prec = 8;
  const long long need = d.s4_field_bytes() * (4 + ns), have = file_size(d.bin);
  if (have < need)
    fail(d.bin + " is too short: " + std::to_string(have) + " bytes, the header needs " + std::to_string(need));
  return d;
}

// any of the three formats
inline Desc read_any(const std::string& name) {
  if (is_stag4dns(name)) return read_stag4dns(name);
  if (is_hichan(name)) return read_hichan(name);
  return read_fdchan(name);
}

// ------------------------------------------------------------------------------------------- y-grids
// Fornberg (1988) weights c[k * (m+1) + d] for derivative order d = 0..m at z from the nodes x[0..n)
inline std::vector<double> fd_weights(double z, const std::vector<double>& x, int m) {
  const int n = int(x.size());
  std::vector<double> c(size_t(n) * (m + 1), 0.0);
  auto C = [&](int i, int d) -> double& { return c[size_t(i) * (m + 1) + d]; };
  double c1 = 1, c4 = x[0] - z;
  C(0, 0) = 1;
  for (int i = 1; i < n; ++i) {
    const int mn = std::min(i, m);
    double c2 = 1, c5 = c4;
    c4 = x[size_t(i)] - z;
    for (int j = 0; j < i; ++j) {
      const double c3 = x[size_t(i)] - x[size_t(j)];
      c2 *= c3;
      if (j == i - 1) {
        for (int k = mn; k >= 1; --k) C(i, k) = c1 * (k * C(i - 1, k - 1) - c5 * C(i - 1, k)) / c2;
        C(i, 0) = -c1 * c5 * C(i - 1, 0) / c2;
      }
      for (int k = mn; k >= 1; --k) C(j, k) = (c4 * C(j, k) - k * C(j, k - 1)) / c3;
      C(j, 0) = c4 * C(j, 0) / c3;
    }
    c1 = c2;
  }
  return c;
}

// the ny grid points (y[0] = -1, y[ny-1] = 1) of HiCHAN, FDCHAN and stag4dns (faces of the staggered grid)
inline std::vector<double> grid_points(int ny, const std::string& type, double alpha, const std::string& file) {
  std::vector<double> y(static_cast<size_t>(ny));
  if (!file.empty()) {
    std::ifstream f(file);
    if (!f) fail("cannot open the y-grid file " + file);
    for (int j = 0; j < ny; ++j)
      if (!(f >> y[size_t(j)])) fail("the y-grid file " + file + " has fewer than ny = " + std::to_string(ny) + " values");
  } else {
    for (int j = 0; j < ny; ++j) {
      const double xi = double(j) / (ny - 1);
      if (type == "tanh") y[size_t(j)] = std::tanh(alpha * (xi - 0.5)) / std::tanh(0.5 * alpha);
      else if (type == "uniform") y[size_t(j)] = -1 + 2 * xi;
      else if (type == "cosine") y[size_t(j)] = -std::cos(M_PI * xi);
      else fail("unknown grid type '" + type + "' (tanh, uniform, cosine; or a y-grid file)");
    }
  }
  y[0] = -1;
  y[size_t(ny - 1)] = 1;
  return y;
}

// the ny-1 cell centres of stag4dns for these grid points, exactly as stag4dns computes them: the mapping at
// eta = c - 1/2 (analytic for 'tanh'/'uniform'; for a grid from a file a 6-point Fornberg stencil on the
// points in index space, with polynomially extrapolated points outside the walls)
inline std::vector<double> stag4dns_centres(int ny, const std::string& type, double alpha, const std::string& file) {
  const int nc = ny - 1;
  std::vector<double> yc(static_cast<size_t>(nc));
  if (file.empty() && (type == "tanh" || type == "uniform")) {
    for (int c = 1; c <= nc; ++c) {
      const double xi = (c - 0.5) / nc;
      yc[size_t(c - 1)] = type == "tanh" ? std::tanh(alpha * (xi - 0.5)) / std::tanh(0.5 * alpha) : -1 + 2 * xi;
    }
    return yc;
  }
  const std::vector<double> yp = grid_points(ny, type, alpha, file);
  std::vector<double> ye(size_t(nc + 13));  // ye[j + 6], j = -6 .. nc+6
  for (int j = 0; j <= nc; ++j) ye[size_t(j + 6)] = yp[size_t(j)];
  auto feval = [&](double eta, int j0, int j1) {  // polynomial through points j0..j1 (index space) at eta
    std::vector<double> x;
    for (int q = j0; q <= j1; ++q) x.push_back(q);
    const std::vector<double> w = fd_weights(eta, x, 1);
    double s = 0;
    for (int q = j0; q <= j1; ++q) s += w[size_t(q - j0) * 2] * ye[size_t(q + 6)];
    return s;
  };
  for (int j = 1; j <= 6; ++j) {
    ye[size_t(-j + 6)] = feval(-j, 0, 5);
    ye[size_t(nc + j + 6)] = feval(nc + j, nc - 5, nc);
  }
  for (int c = 1; c <= nc; ++c) {
    const double eta = c - 0.5;
    int j0 = int(std::lround(eta)) - 3;
    j0 = std::max(-6, std::min(nc + 1, j0));
    yc[size_t(c - 1)] = feval(eta, j0, j0 + 5);
  }
  return yc;
}

inline void print_desc(const Desc& d, const char* what) {
  if (d.fmt == "stag4dns") {
    std::printf("%s: stag4dns restart (%s)\n", what, d.bin.c_str());
    std::printf("  nx = %d, ny = %d points (%d cells), nz = %d (grid points), %d scalar(s), double precision\n", d.nx,
                d.ny, d.ncell(), d.nz, d.nf - 3);
    std::printf("  lx = %.10g, lz = %.10g, time = %.10g, step = %ld, dt = %.6g, grid %s alpha = %g\n", d.lx, d.lz,
                d.time, d.step, d.dt, d.grid_type.c_str(), d.grid_alpha);
    std::printf("  %.2f GB\n", double(d.s4_field_bytes()) * (d.nf + 1) / 1e9);
    return;
  }
  std::printf("%s: %s restart (%s)\n", what, d.fmt == "hichan" ? "HiCHAN" : "FDCHAN", d.bin.c_str());
  std::printf("  nx = %d (%d kx modes), ny = %d, nz = %d (%s), %d scalar(s), %s precision\n", d.nx, d.nkx(), d.ny, d.nz,
              d.fmt == "hichan" ? "Fourier modes" : "z-points", d.nf - 3, d.prec == 8 ? "double" : "single");
  std::printf("  lx = %.10g, lz = %.10g, time = %.10g", d.lx, d.lz, d.time);
  if (d.fmt == "hichan")
    std::printf(", step = %ld, dt = %.6g, grid %s alpha = %g, fd_order %d", d.step, d.dt, d.grid_type.c_str(),
                d.grid_alpha, d.fd_order);
  std::printf("\n  %.2f GB\n", double(d.field_bytes()) * d.nf / 1e9);
}

// ------------------------------------------------------------------------------------------- planes
// A plane in spectral form: S[mi * nkx + i], mi the kz index in FFT order (0..nz-1), i the kx index.
inline int signed_mode(int mi, int n) { return mi <= n / 2 ? mi : mi - n; }

inline void parallel_for(int n, int nthreads, const std::function<void(int, int)>& f) {  // f(item, thread)
  if (nthreads <= 1 || n < 2) {
    for (int i = 0; i < n; ++i) f(i, 0);
    return;
  }
  std::atomic<int> next(0);
  std::vector<std::thread> th;
  for (int t = 0; t < nthreads; ++t)
    th.emplace_back([&, t]() {
      for (int i; (i = next.fetch_add(1)) < n;) f(i, t);
    });
  for (auto& x : th) x.join();
}

