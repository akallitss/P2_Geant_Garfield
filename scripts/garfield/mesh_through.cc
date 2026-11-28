// mesh_through.cc -- mesh scan (2026-11-28): what a change of mesh does besides
// the transparency. For one COMSOL mesh cell (scripts/comsol/) and one gas:
//
//  1. electrons: <n> electrons uniform in (x, y), started 150 um above the
//     mesh (as in mesh_transparency.cc), tracked microscopically (null-
//     collision steps, interface crossings) all the way to the pads. Only the
//     primary is followed (AvalancheMicroscopic::DriftElectron), so there is
//     no multiplication: the end point is a sample of where one electron of
//     the avalanche lands, the time is the transit time start -> pad.
//  2. ions: from each electron's end point the field line is followed upwards
//     (RK4 on E, 0.25 um steps, no ion diffusion: thermal, ~2 um over the gap)
//     until it ends on the mesh or 100 um above it. Share that passes = ion
//     backflow. Assumptions: ions are born where avalanche electrons land
//     (true to < 1 %: with ln G ~ 8 over 150 um, 99.9 % of the ions are born
//     in the lower 120 um, where the field lines are straight), and the
//     transverse spread of the avalanche is that of a single electron.
//  3. field: the largest |E| in the gas around the wires (1 um grid in x, y,
//     0.5 um in z over one cell), a relative measure of the surface field for
//     the discharge question, and the spread of Ez 5 um above the pads.
//
// Output: <out>_through.txt (one line per electron) and the summary lines
//   THROUGH gas=... cell=... n=... pass=... wire=... attached_above=...
//           t_mean=... t_rms=... t_q10=... t_q50=... t_q90=... [ns]
//           ibf=... +- ... ibf_n=... xy_rms=... [um]
//   FIELD cell=... emax=... e999=... ez_pad_mean=... ez_pad_rms=... [V/cm]
//
//   mesh_through <cell dir> <gas>.gas <out> [n] [seed] [flags]
// flags: nofield = skip part 3.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

namespace {
struct Mix { std::vector<std::pair<std::string, double>> parts; };
// as in mesh_transparency.cc
const std::map<std::string, Mix> kMixtures = {
  {"ArIso",        {{{"ar", 95.}, {"ic4h10", 5.}}}},
  {"ArIso9010",    {{{"ar", 90.}, {"ic4h10", 10.}}}},
  {"NeIso",        {{{"ne", 95.}, {"ic4h10", 5.}}}},
  {"NeIso8515",    {{{"ne", 85.}, {"ic4h10", 15.}}}},
  {"ArCO2Iso9352", {{{"ar", 93.}, {"co2", 5.}, {"ic4h10", 2.}}}},
  {"ArCF4Iso",     {{{"ar", 88.}, {"cf4", 10.}, {"ic4h10", 2.}}}},
};

std::string Basename(const std::string& p) {
  std::string b = p.substr(p.find_last_of('/') + 1);
  return b.substr(0, b.find('.'));
}

double Quantile(std::vector<double>& v, double q) {
  if (v.empty()) return 0.;
  std::sort(v.begin(), v.end());
  const double pos = q * (v.size() - 1);
  const size_t i = size_t(pos);
  const double f = pos - i;
  return i + 1 < v.size() ? v[i] * (1 - f) + v[i + 1] * f : v[i];
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 4) {
    std::cerr << "usage: " << argv[0] << " <cell dir> <gas>.gas <out> [n] [seed] [flags]\n";
    return 1;
  }
  const std::string dir = argv[1], gasfile = argv[2], out = argv[3];
  const int n = argc > 4 ? std::atoi(argv[4]) : 2000;
  const int seed = argc > 5 ? std::atoi(argv[5]) : 1;
  const std::string fl = argc > 6 ? argv[6] : "";

  MediumMagboltz gas;
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  const std::string name = Basename(gasfile);
  auto it = kMixtures.find(name);
  if (it == kMixtures.end()) {
    std::cerr << "mesh_through: unknown gas " << name << "\n";
    return 1;
  }
  {
    const auto& p = it->second.parts;
    auto g = [&](size_t i) { return i < p.size() ? p[i].first : std::string(""); };
    auto f = [&](size_t i) { return i < p.size() ? p[i].second : 0.; };
    gas.SetComposition(g(0), f(0), g(1), f(1), g(2), f(2));
  }
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise(true);

  const std::string mpl = out + "_dielectrics.dat";
  {
    std::ofstream f(mpl);
    f << "2\n1 4\n11\n";
    for (int d = 1; d <= 11; ++d) f << d << " " << (d <= 3 ? 0 : 1) << "\n";
  }
  ComponentComsol fm;
  if (!fm.Initialise(dir + "/mesh.mphtxt", mpl, dir + "/potential.txt", "mm")) return 1;
  fm.EnablePeriodicityX();
  fm.EnablePeriodicityY();
  fm.EnableInterfaceCrossings(true);  // after the periodicities (patched build)
  fm.SetGas(&gas);

  double cx0, cy0, cz0, cx1, cy1, cz1;
  fm.GetElementaryCell(cx0, cy0, cz0, cx1, cy1, cz1);
  const double half = 0.5 * (cx1 - cx0), xc = 0.5 * half;
  auto inGas = [&](double x, double y, double z) {
    Medium* med = fm.GetMedium(x, y, z);
    return med != nullptr && med->IsDriftable();
  };
  double zlo = -1., zhi = -1.;
  for (double z = 0.; z <= 0.05; z += 0.00002) {
    if (!inGas(xc, xc, z)) {
      if (zlo < 0.) zlo = z;
      zhi = z;
    }
  }
  if (zlo < 0.) {
    std::cerr << "mesh_through: no mesh found\n";
    return 1;
  }
  const double meshBottom = zlo - 0.0005, meshTop = zhi + 0.0005;
  const double z0 = meshTop + 0.015;
  const double zPad = 0.0002;  // electrons end 2 um above the pads
  std::printf("cell half %.2f um, mesh %.1f - %.1f um, start %.1f um\n",
              half * 1e4, zlo * 1e4, zhi * 1e4, z0 * 1e4);

  // E at a point; false outside the gas
  auto field = [&](double x, double y, double z, double& ex, double& ey, double& ez) {
    double v;
    Medium* med = nullptr;
    int st = 0;
    fm.ElectricField(x, y, z, ex, ey, ez, v, med, st);
    return st == 0 && med != nullptr && med->IsDriftable();
  };
  // unit vector along E (the way a positive ion moves)
  auto dirE = [&](double x, double y, double z, double d[3]) {
    double ex, ey, ez;
    if (!field(x, y, z, ex, ey, ez)) return false;
    const double e = std::sqrt(ex * ex + ey * ey + ez * ez);
    if (e <= 0.) return false;
    d[0] = ex / e; d[1] = ey / e; d[2] = ez / e;
    return true;
  };
  // 1 = reaches zStop (backflow), 0 = ends on the mesh, -1 = lost (steps)
  auto ionLine = [&](double& x, double& y, double& z, double zStop) {
    const double h = 2.5e-5;
    for (int k = 0; k < 40000; ++k) {
      double k1[3], k2[3], k3[3], k4[3];
      if (!dirE(x, y, z, k1)) return 0;
      if (!dirE(x + 0.5 * h * k1[0], y + 0.5 * h * k1[1], z + 0.5 * h * k1[2], k2)) return 0;
      if (!dirE(x + 0.5 * h * k2[0], y + 0.5 * h * k2[1], z + 0.5 * h * k2[2], k3)) return 0;
      if (!dirE(x + h * k3[0], y + h * k3[1], z + h * k3[2], k4)) return 0;
      x += h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.;
      y += h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.;
      z += h * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6.;
      if (z > zStop) return 1;
      if (z < 0.) return -1;
    }
    return -1;
  };

  Random::SetEngine(RandomEngineRoot(seed));
  Sensor sensor;
  sensor.AddComponent(&fm);
  sensor.SetArea(-10., -10., zPad, 10., 10., z0 + 0.1);
  AvalancheMicroscopic aval(&sensor);
  aval.EnableNullCollisionSteps(true);

  std::ofstream f(out + "_through.txt");
  f << "# x0 y0 [um] | electron: status x1 y1 z1 [um] t1 [ns] pass | ion: end(1 drift, 0 mesh, -1 lost) x y z [um]\n";
  int pass = 0, wire = 0, attAbove = 0, other = 0, nIon = 0, back = 0, ionLost = 0;
  std::vector<double> times;
  double sxy2 = 0.;
  for (int i = 0; i < n; ++i) {
    const double x = -half + 2 * half * RndmUniform();
    const double y = -half + 2 * half * RndmUniform();
    aval.DriftElectron(x, y, z0, 0., 0.1);
    double a0, b0, c0, t0, e0, x1, y1, z1, t1, e1;
    int st = 0;
    aval.GetElectronEndpoint(0, a0, b0, c0, t0, e0, x1, y1, z1, t1, e1, st);
    const int pm = z1 < meshBottom ? 1 : 0;
    int ie = -2;
    double xi = x1, yi = y1, zi = 0.0010;
    if (pm) {
      ++pass;
      // reached the pads (not attached on the way down): time and spread
      if (z1 < 0.0010) {
        times.push_back(t1);
        sxy2 += (x1 - x) * (x1 - x) + (y1 - y) * (y1 - y);
      }
      ie = ionLine(xi, yi, zi, meshTop + 0.01);
      if (ie >= 0) { ++nIon; back += ie; } else ++ionLost;
    } else if (st == -7) ++attAbove;
    else if (st == -5) ++wire;
    else ++other;
    f << x * 1e4 << " " << y * 1e4 << " " << st << " " << x1 * 1e4 << " "
      << y1 * 1e4 << " " << z1 * 1e4 << " " << t1 << " " << pm << " " << ie
      << " " << xi * 1e4 << " " << yi * 1e4 << " " << zi * 1e4 << "\n";
    if ((i + 1) % 200 == 0)
      std::printf("%d/%d  pass %.4f  ibf %.4f\n", i + 1, n, double(pass) / (i + 1),
                  nIon ? double(back) / nIon : 0.);
  }
  double tm = 0., t2 = 0.;
  for (double t : times) { tm += t; t2 += t * t; }
  const size_t nt = times.size();
  if (nt) { tm /= nt; t2 = std::sqrt(std::max(0., t2 / nt - tm * tm)); }
  const double ibf = nIon ? double(back) / nIon : 0.;
  const double q10 = Quantile(times, 0.10), q50 = Quantile(times, 0.50),
               q90 = Quantile(times, 0.90);
  std::printf("THROUGH gas=%s cell=%s n=%d pass=%.4f wire=%.4f attached_above=%.4f "
              "other=%.4f n_pad=%zu t_mean=%.4f t_rms=%.4f t_q10=%.4f t_q50=%.4f "
              "t_q90=%.4f ibf=%.5f +- %.5f ibf_n=%d ion_lost=%d xy_rms=%.2f seed=%d\n",
              name.c_str(), dir.c_str(), n, double(pass) / n, double(wire) / n,
              double(attAbove) / n, double(other) / n, nt, tm, t2, q10, q50, q90, ibf,
              nIon ? std::sqrt(ibf * (1 - ibf) / nIon) : 0., nIon, ionLost,
              nt ? std::sqrt(0.5 * sxy2 / nt) * 1e4 : 0., seed);

  if (fl.find("nofield") != std::string::npos) return 0;
  // 3. field around the wires and at the pads
  std::vector<double> es;
  double emax = 0.;
  const double s = 1.e-4;
  for (double z = zlo - 0.0015; z <= zhi + 0.0015; z += 0.5 * s)
    for (double x = -half + 0.5 * s; x < half; x += s)
      for (double y = -half + 0.5 * s; y < half; y += s) {
        double ex, ey, ez;
        if (!field(x, y, z, ex, ey, ez)) continue;
        const double e = std::sqrt(ex * ex + ey * ey + ez * ez);
        es.push_back(e);
        emax = std::max(emax, e);
      }
  const double e999 = Quantile(es, 0.999), e99 = Quantile(es, 0.99);
  double sm = 0., s2 = 0.;
  int np = 0;
  for (double x = -half + 0.5 * s; x < half; x += s)
    for (double y = -half + 0.5 * s; y < half; y += s) {
      double ex, ey, ez;
      if (!field(x, y, 0.0005, ex, ey, ez)) continue;
      sm += ez; s2 += ez * ez; ++np;
    }
  if (np) { sm /= np; s2 = std::sqrt(std::max(0., s2 / np - sm * sm)); }
  std::printf("FIELD cell=%s emax=%.0f e999=%.0f e99=%.0f ez_pad_mean=%.0f "
              "ez_pad_rms=%.1f n_grid=%zu\n", dir.c_str(), emax, e999, e99, sm, s2,
              es.size());
  return 0;
}
