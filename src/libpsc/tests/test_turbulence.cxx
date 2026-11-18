#include <gtest/gtest.h>

#include "psc_fields_c.h"
#include "../psc_turbulence/alfven_turbulence.hxx"
#include "../psc_turbulence/noise_turbulence.hxx"
#include "../psc_turbulence/turbulence_io.hxx"

#include <memory>

using namespace psc::turbulence;

using Dim = dim_yz;
using MfieldsState = MfieldsStateDouble;

const TurbulenceParams default_params{0.01, 1.0, 5};

std::unique_ptr<Grid_t> setupGrid(Int3 n_patches = {1, 1, 1})
{
  double dx = 0.1;
  Int3 gdims{1, 32, 16};
  auto domain =
    Grid_t::Domain{gdims, Double3(gdims) * dx, {0, 0, 0}, n_patches};

  auto bc =
    psc::grid::BC{{BND_FLD_PERIODIC, BND_FLD_PERIODIC, BND_FLD_PERIODIC},
                  {BND_FLD_PERIODIC, BND_FLD_PERIODIC, BND_FLD_PERIODIC},
                  {BND_PRT_PERIODIC, BND_PRT_PERIODIC, BND_PRT_PERIODIC},
                  {BND_PRT_PERIODIC, BND_PRT_PERIODIC, BND_PRT_PERIODIC}};

  auto kinds = Grid_t::Kinds{};
  auto norm_params = Grid_t::NormalizationParams::dimensionless();
  Grid_t::Normalization norm{norm_params};

  int n_ghosts = 2;
  Int3 ibn = n_ghosts * Dim::get_noninvariant_mask();

  return std::unique_ptr<Grid_t>(
    new Grid_t{domain, bc, kinds, norm, 0.05, -1, ibn});
}

// H over the whole domain, indexed [m][global cell], gathered from all patches
std::vector<std::vector<double>> gather_h(MfieldsState& mflds)
{
  const auto& grid = mflds.grid();
  Int3 gdims = grid.domain.gdims;
  std::vector<std::vector<double>> h(3, std::vector<double>(gdims.prod()));
  for (int p = 0; p < mflds.n_patches(); p++) {
    auto f = make_Fields3d<dim_xyz>(mflds[p]);
    Int3 off = grid.patches[p].off;
    grid.Foreach_3d(0, 0, [&](int jx, int jy, int jz) {
      Int3 j_global = Int3{jx, jy, jz} + off;
      int idx = flatten_index(j_global, gdims);
      for (int m = 0; m < 3; m++) {
        h[m][idx] = f(HX + m, jx, jy, jz);
      }
    });
  }
  return h;
}

double max_abs_h(MfieldsState& mflds)
{
  double max = 0.0;
  for (auto& h_m : gather_h(mflds)) {
    for (double v : h_m) {
      max = std::max(max, std::abs(v));
    }
  }
  return max;
}

// max |H_a - H_b| over the domain's cells; the grids may be decomposed
// differently
double max_diff_h(MfieldsState& a, MfieldsState& b)
{
  auto h_a = gather_h(a);
  auto h_b = gather_h(b);
  double max_diff = 0.0;
  for (int m = 0; m < 3; m++) {
    for (int i = 0; i < h_a[m].size(); i++) {
      max_diff = std::max(max_diff, std::abs(h_a[m][i] - h_b[m][i]));
    }
  }
  return max_diff;
}

template <typename T>
struct TurbulenceTest : ::testing::Test
{
  using Generator = T;

  void generate(MfieldsState& mflds, TurbulenceParams params = default_params)
  {
    Generator{params}.generate(mflds);
  }
};

template <typename MfieldsState>
struct EvenlySpacedNoiseTurbulence : NoiseTurbulence<MfieldsState>
{
  EvenlySpacedNoiseTurbulence(TurbulenceParams params)
    : NoiseTurbulence<MfieldsState>{params}
  {
    this->levels_per_octave = 0.0;
  }
};

template <typename MfieldsState>
struct LogSpacedNoiseTurbulence : NoiseTurbulence<MfieldsState>
{
  LogSpacedNoiseTurbulence(TurbulenceParams params)
    : NoiseTurbulence<MfieldsState>{params}
  {
    this->levels_per_octave = 4.0;
  }
};

using Generators = ::testing::Types<AlfvenTurbulence<MfieldsState>,
                                    EvenlySpacedNoiseTurbulence<MfieldsState>,
                                    LogSpacedNoiseTurbulence<MfieldsState>>;
TYPED_TEST_SUITE(TurbulenceTest, Generators);

TYPED_TEST(TurbulenceTest, MeanB2MatchesTarget)
{
  auto grid = setupGrid();
  MfieldsState mflds{*grid};
  this->generate(mflds);

  EXPECT_NEAR(get_mean_b2(mflds), default_params.db2, 1e-12);
}

TYPED_TEST(TurbulenceTest, IsPerturbationInEveryComponent)
{
  auto grid = setupGrid();
  MfieldsState mflds{*grid};
  this->generate(mflds);

  // in yz, HX comes from AY, AZ and HY, HZ from AX, so all should be nonzero
  auto h = gather_h(mflds);
  for (int m = 0; m < 3; m++) {
    double max = 0.0;
    for (double v : h[m]) {
      max = std::max(max, std::abs(v));
    }
    EXPECT_GT(max, 1e-3 * std::sqrt(default_params.db2)) << "m = " << m;
  }
}

TYPED_TEST(TurbulenceTest, DivergenceFree)
{
  auto grid = setupGrid();
  MfieldsState mflds{*grid};
  this->generate(mflds);

  auto dx = grid->domain.dx;
  auto f = make_Fields3d<dim_xyz>(mflds[0]);
  double max_div = 0.0;
  // x is invariant
  grid->Foreach_3d(0, 0, [&](int jx, int jy, int jz) {
    double div = (f(HY, jx, jy + 1, jz) - f(HY, jx, jy, jz)) / dx[1] +
                 (f(HZ, jx, jy, jz + 1) - f(HZ, jx, jy, jz)) / dx[2];
    max_div = std::max(max_div, std::abs(div));
  });

  double b_over_dx = max_abs_h(mflds) / dx[1];
  EXPECT_LT(max_div, 1e-12 * b_over_dx);
}

TYPED_TEST(TurbulenceTest, Periodic)
{
  auto grid = setupGrid();
  MfieldsState mflds{*grid};
  this->generate(mflds);

  // the ghosts H is set in must match the interior a period away
  Int3 ldims = grid->ldims;
  auto f = make_Fields3d<dim_xyz>(mflds[0]);
  double max_diff = 0.0;
  for (int m = HX; m <= HZ; m++) {
    for (int jz = 0; jz < ldims[2]; jz++) {
      max_diff = std::max(
        max_diff, std::abs(f(m, 0, -1, jz) - f(m, 0, ldims[1] - 1, jz)));
      max_diff =
        std::max(max_diff, std::abs(f(m, 0, ldims[1], jz) - f(m, 0, 0, jz)));
    }
    for (int jy = 0; jy < ldims[1]; jy++) {
      max_diff = std::max(
        max_diff, std::abs(f(m, 0, jy, -1) - f(m, 0, jy, ldims[2] - 1)));
      max_diff =
        std::max(max_diff, std::abs(f(m, 0, jy, ldims[2]) - f(m, 0, jy, 0)));
    }
  }

  EXPECT_LT(max_diff, 1e-10 * max_abs_h(mflds));
}

TYPED_TEST(TurbulenceTest, IndependentOfDecomposition)
{
  auto grid_1 = setupGrid({1, 1, 1});
  MfieldsState mflds_1{*grid_1};
  this->generate(mflds_1);

  auto grid_4 = setupGrid({1, 2, 2});
  MfieldsState mflds_4{*grid_4};
  this->generate(mflds_4);
  ASSERT_EQ(mflds_4.n_patches(), 4);

  EXPECT_LT(max_diff_h(mflds_1, mflds_4), 1e-12 * max_abs_h(mflds_1));
}

TYPED_TEST(TurbulenceTest, DeterminedBySeed)
{
  auto grid = setupGrid();
  TurbulenceParams params = default_params;

  MfieldsState mflds_a{*grid};
  this->generate(mflds_a, params);
  MfieldsState mflds_b{*grid};
  this->generate(mflds_b, params);
  params.seed += 1;
  MfieldsState mflds_c{*grid};
  this->generate(mflds_c, params);

  EXPECT_EQ(gather_h(mflds_a), gather_h(mflds_b));
  EXPECT_NE(gather_h(mflds_a), gather_h(mflds_c));
}

TYPED_TEST(TurbulenceTest, ScalesWithDb2)
{
  auto grid = setupGrid();
  TurbulenceParams params = default_params;

  MfieldsState mflds_a{*grid};
  this->generate(mflds_a, params);
  params.db2 *= 4.0;
  MfieldsState mflds_b{*grid};
  this->generate(mflds_b, params);

  // same shape, twice the amplitude
  auto h_a = gather_h(mflds_a);
  auto h_b = gather_h(mflds_b);
  double max_diff = 0.0;
  for (int m = 0; m < 3; m++) {
    for (int i = 0; i < h_a[m].size(); i++) {
      max_diff = std::max(max_diff, std::abs(2.0 * h_a[m][i] - h_b[m][i]));
    }
  }
  EXPECT_LT(max_diff, 1e-12 * max_abs_h(mflds_b));
}

// a shorter correlation length puts relatively more power at high k, which
// shows up as a larger mean |curl B|^2 / |B|^2
TYPED_TEST(TurbulenceTest, ShorterCorrelationLengthIsRougher)
{
  auto grid = setupGrid();
  auto dx = grid->domain.dx;

  auto roughness = [&](double correlation_length) {
    TurbulenceParams params = default_params;
    params.correlation_length = correlation_length;
    MfieldsState mflds{*grid};
    this->generate(mflds, params);

    auto f = make_Fields3d<dim_xyz>(mflds[0]);
    double sum = 0.0;
    grid->Foreach_3d(0, 0, [&](int jx, int jy, int jz) {
      // d_y HZ - d_z HY, the x component of curl B, on x edges
      double curl_x = (f(HZ, jx, jy, jz) - f(HZ, jx, jy - 1, jz)) / dx[1] -
                      (f(HY, jx, jy, jz) - f(HY, jx, jy, jz - 1)) / dx[2];
      sum += sqr(curl_x);
    });
    return sum / grid->domain.gdims.prod() / get_mean_b2(mflds);
  };

  EXPECT_GT(roughness(0.1), 1.5 * roughness(3.0));
}

TEST(LevelWavenumbersTest, EvenlySpacedAreTheIntegers)
{
  auto xs = psc::turbulence::detail::get_level_wavenumbers(5.0, 0.0);
  EXPECT_EQ(xs, (std::vector<double>{1, 2, 3, 4, 5}));
  // tolerates roundoff in x_max
  EXPECT_EQ(
    psc::turbulence::detail::get_level_wavenumbers(5.0 - 1e-14, 0.0).size(), 5);
}

TEST(LevelWavenumbersTest, LogSpacedAreIntegersThenGeometric)
{
  double levels_per_octave = 4.0;
  double ratio = std::pow(2.0, 1.0 / levels_per_octave);
  auto xs =
    psc::turbulence::detail::get_level_wavenumbers(128.0, levels_per_octave);

  // integers while the ratio would step by less than 1
  for (int i = 0; i < 6; i++) {
    EXPECT_EQ(xs[i], i + 1);
  }
  // then a constant ratio, at most the nominal one, ending at x_max
  double first_ratio = xs[6] / xs[5];
  EXPECT_LE(first_ratio, ratio);
  for (int i = 6; i < xs.size(); i++) {
    EXPECT_NEAR(xs[i] / xs[i - 1], first_ratio, 1e-12);
  }
  EXPECT_EQ(xs.back(), 128.0);
  EXPECT_LT(xs.size(), 30);
}

TEST(LevelWavenumbersTest, LogSpacedOnShortBoxIsEven)
{
  EXPECT_EQ(psc::turbulence::detail::get_level_wavenumbers(3.0, 4.0),
            psc::turbulence::detail::get_level_wavenumbers(3.0, 0.0));
}

TEST(KernelPowerSpectrumTest, SatisfiesParseval)
{
  // the phase-averaged kernel has half the window's power, and the table is
  // twice the phase-averaged |FT|^2, so both integrate to that of window^2
  using psc::turbulence::GaborKernel;
  psc::turbulence::detail::KernelPowerSpectrum<GaborKernel> power;
  for (int n_dims = 1; n_dims <= 3; n_dims++) {
    auto weight = [&](double x) { return std::pow(x, n_dims - 1); };
    double k_space = psc::turbulence::detail::integrate(
      [&](double q) { return power(q, n_dims) * weight(q); }, 0.0, power.q_max,
      1024);
    double x_space = psc::turbulence::detail::integrate(
      [&](double r) { return sqr(GaborKernel::window(r * r)) * weight(r); },
      0.0, 1.0, 1024);
    EXPECT_NEAR(k_space / x_space, 1.0, 1e-3) << "n_dims " << n_dims;
    EXPECT_EQ(power(power.q_max, n_dims), 0.0);
  }
}

TEST(LevelSpectraTest, FitMatchesTarget)
{
  // 2d, 128 x 64 cells
  Double3 length{1.0, 12.8, 6.4};
  Int3 gdims{1, 128, 64};
  double correlation_length = 5.0;
  auto xs = psc::turbulence::detail::get_level_wavenumbers(64.0, 4.0);
  std::vector<double> radii;
  for (double x : xs) {
    radii.push_back(length[1] / x);
  }
  auto spectra =
    psc::turbulence::detail::get_level_spectra<psc::turbulence::GaborKernel>(
      radii, length, gdims, correlation_length);
  EXPECT_EQ(spectra.n_fit, 64);

  for (int i = 0; i < xs.size(); i++) {
    double total = 0.0;
    for (int j = 0; j < spectra.n_shells; j++) {
      total += spectra.at(i, j);
    }
    EXPECT_NEAR(total, 1.0, 1e-12);
  }

  std::vector<double> ones(xs.size(), 1.0);
  auto weights = psc::turbulence::detail::fit_level_weights(spectra, ones);

  // relative error, after normalizing over the shells checked, in bands of
  // shells [lo, 1.6 lo), from k/dk 8 up, where modes are dense enough for
  // the levels to follow the target
  auto get_max_error = [&](const std::vector<double>& w) {
    auto get_band = [&](const std::vector<double>* w, int lo, int hi) {
      double sum = 0.0;
      for (int j = lo; j < hi; j++) {
        if (w) {
          for (int i = 0; i < w->size(); i++) {
            sum += (*w)[i] * spectra.at(i, j);
          }
        } else {
          sum += spectra.target[j];
        }
      }
      return sum;
    };
    double norm =
      get_band(&w, 8, spectra.n_fit) / get_band(nullptr, 8, spectra.n_fit);
    double max_error = 0.0;
    for (int lo = 8; lo < spectra.n_fit; lo = std::ceil(1.6 * lo)) {
      int hi = std::min(int(std::ceil(1.6 * lo)), spectra.n_fit);
      double ratio = get_band(&w, lo, hi) / get_band(nullptr, lo, hi) / norm;
      max_error = std::max(max_error, std::abs(ratio - 1.0));
    }
    return max_error;
  };
  EXPECT_LT(get_max_error(weights), 0.01);
  EXPECT_GT(get_max_error(ones), 0.1);
}

#ifdef PSC_HAVE_ADIOS2

// max |H_a - H_b| over the cells H is generated in, ghosts included
double max_diff_with_ghosts(MfieldsState& a, MfieldsState& b)
{
  const auto& grid = a.grid();
  double max_diff = 0.0;
  for (int p = 0; p < a.n_patches(); p++) {
    auto fa = make_Fields3d<dim_xyz>(a[p]);
    auto fb = make_Fields3d<dim_xyz>(b[p]);
    grid.Foreach_3d(2, 1, [&](int jx, int jy, int jz) {
      for (int m = HX; m <= HZ; m++) {
        max_diff =
          std::max(max_diff, std::abs(fa(m, jx, jy, jz) - fb(m, jx, jy, jz)));
      }
    });
  }
  return max_diff;
}

TEST(TurbulenceIOTest, ReadOnOtherDecomposition)
{
  auto grid_1 = setupGrid({1, 1, 1});
  MfieldsState mflds_1{*grid_1};
  AlfvenTurbulence<MfieldsState>{default_params}.generate(mflds_1);
  psc::turbulence::write_turbulence("test_turbulence_io.bp", mflds_1);

  auto grid_4 = setupGrid({1, 2, 2});
  MfieldsState mflds_4{*grid_4};
  AlfvenTurbulence<MfieldsState>{default_params}.generate(mflds_4);
  MfieldsState mflds_4_read{*grid_4};
  psc::turbulence::read_turbulence("test_turbulence_io.bp", mflds_4_read);

  EXPECT_EQ(gather_h(mflds_4_read), gather_h(mflds_1));
  // the ghosts, between patches and at the domain edges, come from the
  // periodic image, so match the generated ones to roundoff
  EXPECT_LT(max_diff_with_ghosts(mflds_4_read, mflds_4),
            1e-10 * max_abs_h(mflds_4));
}

#endif

// get_mean_b2 of a uniform H is |H|^2, also for grids without ghosts along
// invariant dims
double mean_b2_of_uniform_h(Int3 gdims, Int3 ibn)
{
  auto domain = Grid_t::Domain{gdims, Double3(gdims) * 0.1};
  auto norm =
    Grid_t::Normalization{Grid_t::NormalizationParams::dimensionless()};
  Grid_t grid{domain, {}, {}, norm, 0.05, -1, ibn};
  MfieldsState mflds{grid};
  // anything get_mean_b2 reads beyond H's own storage shows up
  mflds.storage().view() = 7.;
  mflds.storage().view(_all, _all, _all, HX) = 1.;
  mflds.storage().view(_all, _all, _all, HY) = 2.;
  mflds.storage().view(_all, _all, _all, HZ) = 3.;
  return get_mean_b2(mflds);
}

TEST(MeanB2Test, UniformDimY)
{
  EXPECT_NEAR(mean_b2_of_uniform_h({1, 16, 1}, {0, 2, 0}), 14., 1e-12);
}

TEST(MeanB2Test, UniformDimYZ)
{
  EXPECT_NEAR(mean_b2_of_uniform_h({1, 16, 8}, {0, 2, 2}), 14., 1e-12);
}

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  ::testing::InitGoogleTest(&argc, argv);
  int rc = RUN_ALL_TESTS();
  MPI_Finalize();
  return rc;
}
