#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <cmath>
#include <vector>

#include "synergia/collective/deposit.h"
#include "synergia/foundation/physical_constants.h"

const double mass = 100.0;
const double total_energy = 125.0;

TEST_CASE("NoParticles", "[deposit]")
{
    bool use_omp = false;
    SECTION("scatter") {}
#ifdef SYNERGIA_ENABLE_OPENMP
    SECTION("OpenMP reduce") { use_omp = true; }
#endif

    Four_momentum fm(mass, total_energy);
    Reference_particle ref(pconstants::proton_charge, fm);
    Bunch bunch(ref, 0, 0, Commxx());
    REQUIRE(bunch.get_local_num() == 0);

    Rectangular_grid_domain domain(
        {4, 5, 6}, {1e-6, 2e-6, 3e-6}, {0, 0, 1e-6}, false);
    const std::array<int, 3> dims{8, 9, 10};
    karray1d_dev rho("rho", dims[0] * dims[1] * dims[2]);
    Kokkos::deep_copy(rho, 42.0);
#ifdef SYNERGIA_ENABLE_OPENMP
    if (use_omp)
        deposit_charge_rectangular_3d_omp_reduce(rho, domain, dims, bunch);
    else
#endif
        deposit_charge_rectangular_3d_kokkos_scatter_view(
            rho, domain, dims, bunch);

    auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho);
    for (int i = 0; i < rho.extent(0); ++i)
        REQUIRE(host(i) == 0.0);
}

TEST_CASE("ZYX normalized CIC", "[deposit]")
{
    bool use_omp = false;
    SECTION("scatter") {}
#ifdef SYNERGIA_ENABLE_OPENMP
    SECTION("OpenMP reduce") { use_omp = true; }
#endif

    auto deposit = [use_omp](karray1d_dev& rho,
                             Rectangular_grid_domain& domain,
                             std::array<int, 3> const& dims,
                             Bunch const& bunch,
                             double scale,
                             bool use_default = false) {
#ifdef SYNERGIA_ENABLE_OPENMP
        if (use_omp) {
            if (use_default)
                deposit_charge_rectangular_3d_omp_reduce(
                    rho, domain, dims, bunch);
            else
                deposit_charge_rectangular_3d_omp_reduce(
                    rho, domain, dims, bunch, scale);
            return;
        }
#endif
        if (use_default)
            deposit_charge_rectangular_3d_kokkos_scatter_view(
                rho, domain, dims, bunch);
        else
            deposit_charge_rectangular_3d_kokkos_scatter_view(
                rho, domain, dims, bunch, scale);
    };

    Four_momentum fm(mass, total_energy);
    Reference_particle ref(pconstants::proton_charge, fm);
    const std::array<int, 3> grid{6, 7, 9};
    const std::array<int, 3> dims{10, 11, 13};
    const int nc = dims[0] * dims[1] * dims[2];

    for (double scale : {1.0, 0.5, 2.25}) {
        CAPTURE(use_omp, scale);
        Bunch bunch(ref, 12, 2.0e12, Commxx());
        Bunch transformed(ref, 12, 2.0e12, Commxx());
        bunch.checkout_particles();
        transformed.checkout_particles();
        auto parts = bunch.get_host_particles();
        auto masks = bunch.get_host_particle_masks();
        auto transformed_parts = transformed.get_host_particles();
        auto transformed_masks = transformed.get_host_particle_masks();
        std::vector<std::array<double, 7>> original(bunch.size());
        std::vector<int> original_masks(bunch.size());
        for (int i = 0; i < bunch.size(); ++i) {
            parts.access(i, 0) = -0.7 + 0.19 * i;
            parts.access(i, 2) = -4.0 + 0.31 * i;
            parts.access(i, 4) = -1.7 + 0.29 * i;
            for (int j : {1, 3, 5})
                parts.access(i, j) = 0.001 * (i + j);
            masks(i) = i < 12 && i % 4 != 3;
            original_masks[i] = masks(i);
            transformed_masks(i) = masks(i);
            for (int j = 0; j < 7; ++j) {
                original[i][j] = parts(i, j);
                transformed_parts.access(i, j) = parts(i, j);
            }
            transformed_parts.access(i, 4) *= scale;
        }
        bunch.checkin_particles();
        transformed.checkin_particles();

        // The destination domain supplies the density Jacobian through hz.
        Rectangular_grid_domain domain(
            grid, {8.0, 15.0, 12.0 * scale}, {1.0, -2.0, 1.25 * scale}, false);
        auto h = domain.get_cell_size();
        auto left = domain.get_left();
        double volume = h[0] * h[1] * h[2];
        double macrocharge = bunch.get_real_num() / bunch.get_total_num() *
                             bunch.get_particle_charge() * pconstants::e;
        double weight0 = macrocharge / volume;
        std::vector<double> expected(nc, 0.0);
        int deposited = 0;
        for (int i = 0; i < bunch.size(); ++i) {
            if (!original_masks[i]) continue;
            ++deposited;
            std::array<int, 3> index;
            std::array<double, 3> fraction;
            for (int axis = 0; axis < 3; ++axis) {
                double position = original[i][2 * axis];
                if (axis == 2) position *= scale;
                double location = (position - left[axis]) / h[axis] - 0.5;
                index[axis] = static_cast<int>(std::floor(location));
                fraction[axis] = location - index[axis];
                REQUIRE(index[axis] > 0);
                REQUIRE(index[axis] + 1 < grid[axis] - 1);
            }
            for (int z = 0; z < 2; ++z)
                for (int y = 0; y < 2; ++y)
                    for (int x = 0; x < 2; ++x) {
                        int cell = (index[2] + z) * dims[0] * dims[1] +
                                   (index[1] + y) * dims[0] + index[0] + x;
                        expected[cell] +=
                            (x ? fraction[0] : 1.0 - fraction[0]) *
                            (y ? fraction[1] : 1.0 - fraction[1]) *
                            (z ? fraction[2] : 1.0 - fraction[2]);
                    }
        }
        REQUIRE(deposited == 9);

        karray1d_dev rho("rho", nc);
        karray1d_dev comparison("comparison", nc);
        Kokkos::deep_copy(rho, 42.0);
        deposit(rho, domain, dims, bunch, scale);
        auto host = Kokkos::create_mirror_view(rho);
        auto check_cic = [&]() {
            Kokkos::deep_copy(host, rho);
            double sum = 0.0;
            for (int i = 0; i < nc; ++i) {
                CAPTURE(i);
                REQUIRE_THAT(host(i) / weight0,
                             Catch::Matchers::WithinAbs(expected[i], 1e-12));
                sum += host(i);
            }
            REQUIRE_THAT(sum * volume / macrocharge,
                         Catch::Matchers::WithinAbs(deposited, 1e-12));
        };
        check_cic();

        // Reusing a nonzero output must replace, not accumulate, the density.
        deposit(rho, domain, dims, bunch, scale);
        check_cic();
        deposit(comparison, domain, dims, transformed, 1.0, true);
        auto comparison_host = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), comparison);
        for (int i = 0; i < nc; ++i)
            REQUIRE_THAT(comparison_host(i) / weight0,
                         Catch::Matchers::WithinAbs(host(i) / weight0, 1e-12));
        if (scale == 1.0) {
            deposit(comparison, domain, dims, bunch, 1.0, true);
            Kokkos::deep_copy(comparison_host, comparison);
            for (int i = 0; i < nc; ++i)
                REQUIRE(comparison_host(i) == host(i));
        }

        bunch.checkout_particles();
        for (int i = 0; i < bunch.size(); ++i) {
            REQUIRE(masks(i) == original_masks[i]);
            for (int j = 0; j < 7; ++j)
                REQUIRE(parts(i, j) == original[i][j]);
            masks(i) = 0;
        }
        bunch.checkin_particles();
        deposit(rho, domain, dims, bunch, scale);
        Kokkos::deep_copy(host, rho);
        for (int i = 0; i < nc; ++i)
            REQUIRE(host(i) == 0.0);
        bunch.checkout_particles();
        for (int i = 0; i < bunch.size(); ++i)
            for (int j = 0; j < 7; ++j)
                REQUIRE(parts(i, j) == original[i][j]);
    }
}
