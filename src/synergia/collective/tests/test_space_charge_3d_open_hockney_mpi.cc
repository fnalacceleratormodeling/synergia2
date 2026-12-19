#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "catch2/matchers/catch_matchers.hpp"
#include "synergia/collective/space_charge_3d_open_hockney.h"
#include "synergia/collective/tests/rod_bunch.h"
#include "synergia/collective/space_charge_3d_kernels.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace {
    constexpr double sphere_radius = 0.01;
    constexpr double probe_radius = 2.0 * sphere_radius;
    constexpr double sphere_real_num = 1.0e8;
    constexpr double sphere_time_step = 1.0e-11;

    std::vector<std::array<double, 3>>
    sphere_coordinates()
    {
        std::vector<std::array<double, 3>> xyz;
        for (int axis = 0; axis < 3; ++axis)
            for (double sign : {1.0, -1.0}) {
                std::array<double, 3> p{0.0, 0.0, 0.0};
                p[axis] = sign * probe_radius;
                xyz.push_back(p);
            }
        // A symmetric midpoint quadrature of a uniform sphere. Every rank
        // owns this same small quadrature, not globally indexed particles.
        for (int iz = -10; iz < 10; ++iz)
            for (int iy = -10; iy < 10; ++iy)
                for (int ix = -10; ix < 10; ++ix) {
                    std::array<double, 3> p{
                        (ix + 0.5) * sphere_radius / 10.0,
                        (iy + 0.5) * sphere_radius / 10.0,
                        (iz + 0.5) * sphere_radius / 10.0};
                    if (p[0] * p[0] + p[1] * p[1] + p[2] * p[2] <
                        sphere_radius * sphere_radius)
                        xyz.push_back(p);
                }
        return xyz;
    }

    void
    populate_sphere(Bunch& bunch, std::array<double, 3> const& center)
    {
        auto xyz = sphere_coordinates();
        REQUIRE(bunch.get_local_num() == xyz.size());
        bunch.checkout_particles();
        auto parts = bunch.get_host_particles();
        double scale = bunch.get_reference_particle().get_beta() *
                       bunch.get_reference_particle().get_gamma();
        for (int i = 0; i < bunch.get_local_num(); ++i) {
            for (int j = 0; j < 6; ++j) parts(i, j) = 0.0;
            parts(i, Bunch::x) = center[0] + xyz[i][0];
            parts(i, Bunch::y) = center[1] + xyz[i][1];
            parts(i, Bunch::cdt) = (center[2] + xyz[i][2]) / scale;
        }
        bunch.checkin_particles();
    }

    std::vector<std::array<double, 8>>
    snapshot(Bunch& bunch)
    {
        bunch.checkout_particles();
        auto parts = bunch.get_host_particles();
        auto masks = bunch.get_host_particle_masks();
        std::vector<std::array<double, 8>> saved(bunch.get_local_num());
        for (int i = 0; i < bunch.get_local_num(); ++i) {
            for (int j = 0; j < 7; ++j) saved[i][j] = parts(i, j);
            saved[i][7] = masks(i);
        }
        bunch.checkin_particles();
        return saved;
    }

    void
    check_sphere(Bunch& bunch,
                 std::vector<std::array<double, 8>> const& before)
    {
        bunch.checkout_particles();
        auto parts = bunch.get_host_particles();
        auto masks = bunch.get_host_particle_masks();
        CHECK(bunch.get_real_num() == sphere_real_num);
        CHECK(bunch.get_local_num() == before.size());
        for (int i = 0; i < bunch.get_local_num(); ++i) {
            for (int j : {Bunch::x, Bunch::y, Bunch::cdt, Bunch::id})
                CHECK(parts(i, j) == before[i][j]);
            CHECK(masks(i) == before[i][7]);
        }
        auto const& ref = bunch.get_reference_particle();
        double pref = ref.get_momentum();
        double energy = ref.get_total_energy();
        // Exterior sphere field Q/(4*pi*epsilon0*r^2). The six probes
        // deposit too; exclude their charge from the analytic sphere Q.
        double source_fraction = (before.size() - 6.0) / before.size();
        double field = sphere_real_num * source_fraction * pconstants::e /
                       (4.0 * Kokkos::numbers::pi_v<double> * pconstants::epsilon0 *
                        probe_radius * probe_radius);
        double A = pconstants::c * sphere_time_step / (1.0e9 * pref);
        double transverse = A * field / ref.get_gamma();
        double longitudinal = -pref * A * ref.get_beta() * field;
        for (int axis = 0; axis < 3; ++axis) {
            double values[2];
            for (int side = 0; side < 2; ++side) {
                int i = 2 * axis + side;
                double sign = side == 0 ? 1.0 : -1.0;
                if (axis < 2) {
                    values[side] = parts(i, axis == 0 ? Bunch::xp : Bunch::yp);
                    CHECK_THAT(values[side], Catch::Matchers::WithinRel(
                                                sign * transverse, 0.02));
                    CHECK_THAT(parts(i, axis == 0 ? Bunch::yp : Bunch::xp),
                               Catch::Matchers::WithinAbs(0.0, transverse * 0.002));
                } else {
                    double p = pref * (1.0 + parts(i, Bunch::dpop));
                    values[side] = std::sqrt(p * p + bunch.get_mass() *
                                                        bunch.get_mass()) - energy;
                    CHECK_THAT(values[side], Catch::Matchers::WithinRel(
                                                sign * longitudinal, 0.02));
                    CHECK_THAT(parts(i, Bunch::xp),
                               Catch::Matchers::WithinAbs(0.0, transverse * 0.002));
                    CHECK_THAT(parts(i, Bunch::yp),
                               Catch::Matchers::WithinAbs(0.0, transverse * 0.002));
                }
            }
            CHECK_THAT(values[0], Catch::Matchers::WithinRel(-values[1], 0.002));
        }
    }
}

TEST_CASE("rest_frame_sphere_analytic", "[rest_frame]")
{
    // Check the analytic tolerance at two resolutions rather than tuning it
    // to a single mesh.
    int grid = 64;
    SECTION("64 cubed") {}
    SECTION("96 cubed") { grid = 96; }
    for (auto green : {green_fn_t::pointlike, green_fn_t::linear})
        for (double gamma : {1.1, 3.0})
            for (bool fixed : {false, true})
                for (bool shifted : {false, true}) {
                    CAPTURE(grid, green, gamma, fixed, shifted);
                    auto ref = Reference_particle(
                        charge, Four_momentum(mass, mass * gamma));
                    auto sim = Bunch_simulator::create_single_bunch_simulator(
                        ref, sphere_coordinates().size() * Commxx::world_size(),
                        sphere_real_num);
                    std::array<double, 3> center = shifted ?
                        std::array<double, 3>{0.003, -0.004, 0.006} :
                        std::array<double, 3>{0.0, 0.0, 0.0};
                    auto& bunch = sim.get_bunch();
                    populate_sphere(bunch, center);
                    auto before = snapshot(bunch);
                    auto options =
                        Space_charge_3d_open_hockney_options(grid, grid, grid);
                    options.comm_group_size = Commxx::world_size();
                    options.green_fn = green;
                    options.n_sigma = 14.0;
                    if (fixed) {
                        double scale = ref.get_beta() * ref.get_gamma();
                        options.set_fixed_domain(
                            {center[0], center[1], center[2] / scale},
                            {0.06, 0.06, 0.06 / scale});
                    }
                    auto sc = Space_charge_3d_open_hockney(options);
                    auto logger = Logger(0, LoggerV::ERROR);
                    sc.apply(sim, sphere_time_step, logger);
                    check_sphere(bunch, before);
                }
}

TEST_CASE("rest_frame_fixed_repeated_energy", "[rest_frame]")
{
    auto ref = Reference_particle(charge, Four_momentum(mass, mass * 1.1));
    auto sim = Bunch_simulator::create_single_bunch_simulator(
        ref, sphere_coordinates().size() * Commxx::world_size(), sphere_real_num);
    auto options = Space_charge_3d_open_hockney_options(64, 64, 64);
    options.comm_group_size = Commxx::world_size();
    options.set_fixed_domain({0.003, -0.004, 0.01}, {0.08, 0.08, 0.16});
    auto reused = Space_charge_3d_open_hockney(options);
    auto logger = Logger(0, LoggerV::ERROR);
    auto& bunch = sim.get_bunch();
    for (double gamma : {1.1, 3.0, 1.1}) {
        CAPTURE(gamma);
        bunch.get_reference_particle().set_total_energy(mass * gamma);
        std::array<double, 3> center{0.003, -0.004, 0.006};
        populate_sphere(bunch, center);
        auto before = snapshot(bunch);
        reused.apply(sim, sphere_time_step, logger);
        auto actual = snapshot(bunch);
        populate_sphere(bunch, center);
        auto fresh = Space_charge_3d_open_hockney(options);
        fresh.apply(sim, sphere_time_step, logger);
        auto expected = snapshot(bunch);
        for (int i = 0; i < bunch.get_local_num(); ++i)
            for (int j = 0; j < 6; ++j)
                CHECK_THAT(actual[i][j],
                           Catch::Matchers::WithinAbs(expected[i][j], 1.0e-13));
        for (int i = 0; i < bunch.get_local_num(); ++i) {
            for (int j : {Bunch::x, Bunch::y, Bunch::cdt, Bunch::id})
                CHECK(actual[i][j] == before[i][j]);
            CHECK(actual[i][7] == before[i][7]);
        }
        CHECK(bunch.get_real_num() == sphere_real_num);
    }
}

TEST_CASE("rest_frame_multiple_bunch_energies", "[rest_frame]")
{
    auto ref = Reference_particle(charge, Four_momentum(mass, mass * 1.1));
    auto xyz = sphere_coordinates();
    auto sim = Bunch_simulator::create_bunch_train_simulator(
        ref, xyz.size() * std::max(1, Commxx::world_size() / 2),
        sphere_real_num, 2, 1.0);
    std::array<double, 3> center{0.003, -0.004, 0.006};
    auto options = Space_charge_3d_open_hockney_options(64, 64, 64);
    options.comm_group_size = 1;
    options.set_fixed_domain({0.003, -0.004, 0.01}, {0.08, 0.08, 0.16});
    std::vector<std::vector<std::array<double, 8>>> before;
    std::vector<std::vector<std::array<double, 8>>> expected;
    auto logger = Logger(0, LoggerV::ERROR);
    for (int b = 0; b < sim[0].get_bunch_array_size(); ++b) {
        auto& bunch = sim[0][b];
        double gamma = bunch.get_bunch_index() == 0 ? 1.1 : 3.0;
        bunch.get_reference_particle().set_total_energy(mass * gamma);
        populate_sphere(bunch, center);
        before.push_back(snapshot(bunch));
        auto single = Bunch_simulator::create_single_bunch_simulator(
            bunch.get_reference_particle(), xyz.size() * bunch.get_comm().size(),
            sphere_real_num, bunch.get_comm());
        populate_sphere(single.get_bunch(), center);
        auto fresh = Space_charge_3d_open_hockney(options);
        fresh.apply(single, sphere_time_step, logger);
        expected.push_back(snapshot(single.get_bunch()));
    }
    auto sc = Space_charge_3d_open_hockney(options);
    sc.apply(sim, sphere_time_step, logger);
    for (int b = 0; b < sim[0].get_bunch_array_size(); ++b) {
        CAPTURE(b);
        auto actual = snapshot(sim[0][b]);
        for (int i = 0; i < actual.size(); ++i)
            for (int j = 0; j < 6; ++j)
                CHECK_THAT(actual[i][j],
                           Catch::Matchers::WithinAbs(expected[b][i][j], 1.0e-13));
        for (int i = 0; i < actual.size(); ++i) {
            for (int j : {Bunch::x, Bunch::y, Bunch::cdt, Bunch::id})
                CHECK(actual[i][j] == before[b][i][j]);
            CHECK(actual[i][7] == before[b][i][7]);
        }
        CHECK(sim[0][b].get_real_num() == sphere_real_num);
    }
}

TEST_CASE("rest_frame_stationary_reference_rejected", "[rest_frame]")
{
    auto ref = Reference_particle(charge, Four_momentum(mass, mass));
    auto sim = Bunch_simulator::create_single_bunch_simulator(
        ref, 8 * Commxx::world_size(), sphere_real_num);
    auto options = Space_charge_3d_open_hockney_options(8, 8, 8);
    options.set_fixed_domain({0.0, 0.0, 0.0}, {0.1, 0.1, 0.1});
    auto before = snapshot(sim.get_bunch());
    auto sc = Space_charge_3d_open_hockney(options);
    auto logger = Logger(0, LoggerV::ERROR);
    REQUIRE_THROWS_AS(sc.apply(sim, sphere_time_step, logger), std::runtime_error);
    CHECK(snapshot(sim.get_bunch()) == before);
}

TEST_CASE("zyx_kicker_affine_fields", "[rest_frame][kicker]")
{
    auto ref = Reference_particle(charge, Four_momentum(mass, mass * 3.0));
    auto sim = Bunch_simulator::create_single_bunch_simulator(
        ref, 3 * Commxx::world_size(), sphere_real_num);
    auto& bunch = sim.get_bunch();
    std::array<int, 3> g{7, 8, 9};
    std::array<double, 3> h{0.2, 0.3, 0.4};
    std::array<double, 3> l{-0.5, -0.7, -1.0};
    karray1d_dev ex("ex", g[0] * g[1] * g[2]);
    karray1d_dev ey("ey", ex.extent(0)), ez("ez", ex.extent(0));
    auto hx = Kokkos::create_mirror_view(ex);
    auto hy = Kokkos::create_mirror_view(ey);
    auto hz = Kokkos::create_mirror_view(ez);
    for (int iz = 0; iz < g[2]; ++iz)
        for (int iy = 0; iy < g[1]; ++iy)
            for (int ix = 0; ix < g[0]; ++ix) {
                int i = (iz * g[1] + iy) * g[0] + ix;
                double x = l[0] + (ix + 0.5) * h[0];
                double y = l[1] + (iy + 0.5) * h[1];
                double z = l[2] + (iz + 0.5) * h[2];
                hx(i) = 1.0 + x + 2.0 * y + 3.0 * z;
                hy(i) = -2.0 + 2.0 * x - y + z;
                hz(i) = 0.5 - x + y + 2.0 * z;
            }
    Kokkos::deep_copy(ex, hx);
    Kokkos::deep_copy(ey, hy);
    Kokkos::deep_copy(ez, hz);
    for (int mode = 0; mode < 5; ++mode) {
        CAPTURE(mode);
        double scale = mode < 2 ? 1.0 : (mode == 2 ? 0.5 : 2.0);
        double longitudinal = mode < 3 ? 1.0 : (mode == 3 ? 3.0 : 0.0);
        bunch.checkout_particles();
        auto parts = bunch.get_host_particles();
        auto masks = bunch.get_host_particle_masks();
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 6; ++j) parts(i, j) = 0.0;
            parts(i, Bunch::x) = i == 2 ? 20.0 : 0.13;
            parts(i, Bunch::y) = 0.21;
            parts(i, Bunch::cdt) = 0.32;
            parts(i, Bunch::xp) = 0.01;
            parts(i, Bunch::yp) = -0.02;
            parts(i, Bunch::dpop) = 0.03;
            masks(i) = i != 1;
        }
        bunch.checkin_particles();
        auto before = snapshot(bunch);
        constexpr double factor = 1.0e-4;
        auto kicker = mode == 0 ? sc3d_kernels::zyx::alg_kicker(
            bunch.get_local_particles(), bunch.get_local_particle_masks(),
            ex, ey, ez, g, h, l, factor, ref.get_momentum(), mass) :
            sc3d_kernels::zyx::alg_kicker(
            bunch.get_local_particles(), bunch.get_local_particle_masks(),
            ex, ey, ez, g, h, l, factor, ref.get_momentum(), mass,
            scale, longitudinal);
        Kokkos::parallel_for(3, kicker);
        Kokkos::fence();
        auto after = snapshot(bunch);
        double x = 0.13, y = 0.21, z = scale * 0.32;
        CHECK_THAT(after[0][Bunch::xp], Catch::Matchers::WithinAbs(
            0.01 + factor * (1.0 + x + 2.0 * y + 3.0 * z), 1.0e-14));
        CHECK_THAT(after[0][Bunch::yp], Catch::Matchers::WithinAbs(
            -0.02 + factor * (-2.0 + 2.0 * x - y + z), 1.0e-14));
        double p = ref.get_momentum() * 1.03;
        double E = std::sqrt(p * p + mass * mass) - factor * longitudinal *
                   ref.get_momentum() * (0.5 - x + y + 2.0 * z);
        CHECK_THAT(after[0][Bunch::dpop], Catch::Matchers::WithinAbs(
            std::sqrt(E * E - mass * mass) / ref.get_momentum() - 1.0, 1.0e-14));
        for (int i = 0; i < 3; ++i) {
            for (int j : {Bunch::x, Bunch::y, Bunch::cdt, Bunch::id})
                CHECK(after[i][j] == before[i][j]);
            CHECK(after[i][7] == before[i][7]);
        }
        for (int i : {1, 2})
            for (int j = 0; j < 6; ++j) CHECK(after[i][j] == before[i][j]);
    }
}

TEST_CASE("real_apply_full_lowgamma", "[Rod_bunch]")
{
    auto logger = Logger(0, LoggerV::DEBUG);
    auto simlogger = Logger(0, LoggerV::INFO_STEP);

    const int gridx = 256;
    const int gridy = 256;
    const int gridz = 64;

    const double time_fraction = 1.0;
    const double step_length = 0.1;

    // bunch
    Rod_bunch_fixture_lowgamma fixture;

    auto& bunch = fixture.bsim.get_bunch();
    auto const& ref = bunch.get_reference_particle();
    auto parts = bunch.get_host_particles();

    const double beta = ref.get_beta();
    const double gamma = ref.get_gamma();
    const double betagamma = beta * gamma;

    const double time_step = step_length / (beta * pconstants::c);
    // const double bunchlen = bunch.get_longitudinal_boundary().second;
    const double bunchlen = 0.1;

    // check out particles before print
    bunch.checkout_particles();

    // print intital coordinates
    logger << "real_apply_full_lowgamma first four particles (x y z):" << '\n';
    for (int k = 0; k < 4; ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << "last four particles (x y z):" << '\n';
    for (int k = bunch.get_local_num() - 4; k < bunch.get_local_num(); ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << '\n';

    // space charge operator options
    auto sc_ops = Space_charge_3d_open_hockney_options(gridx, gridy, gridz);
    sc_ops.comm_group_size = 1;
    sc_ops.green_fn = green_fn_t::linear;

    // set domain
    std::array<double, 3> offset = {0, 0, 0};
    std::array<double, 3> size = {
        parts(0, 0) * 4, parts(0, 0) * 4, bunchlen / beta};
    sc_ops.set_fixed_domain(offset, size);

    // space charge operator
    auto sc = Space_charge_3d_open_hockney(sc_ops);

    // apply space charge operator
    sc.apply(fixture.bsim, time_step, simlogger);

    // check out particles
    bunch.checkout_particles();

    // print
    logger << "after sc::apply : bunch.local_particles(0, 0): " << parts(0, 0)
           << '\n';

    // Rod of charge Q over length L
    // E field at radius r $$ E = \frac{1}{2 \pi \epsilon_0} \frac{Q}{L}
    // \frac{1}{r} $$ B field at radius r $$ E = \frac{\mu_0}{2 \pi } \frac{Q
    // v}{L} \frac{1}{r} $$ Net EM force on electric+magnetic on probe of charge
    // q from E-B cancellation
    // $$ F = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L} \frac{1}{r}
    // travel over distance D at velocity v
    // \frac{\Delta p}{p} = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L}
    // \frac{D}{m v^2} \frac{1}{r} convert to usual units \frac{\Delta p}{p} =
    // \frac{2 N r_p}{L \beta^2 \gamma^3} \frac{D}{r}

    double L = bunchlen;
    double N = bunch.get_real_num();

    logger << "L: " << L << '\n';
    logger << "N: " << N << '\n';
    logger << "step_length: " << step_length << '\n';
    logger << "beta: " << beta << '\n';
    logger << "gamma: " << gamma << '\n';
    logger << "betagamma: " << betagamma << '\n';
    logger << "x: " << parts(0, Bunch::x) << '\n';

    double computed_dpop =
        ((2.0 * N * pconstants::rp) / (L * betagamma * betagamma * gamma)) *
        (step_length / parts(0, Bunch::x));

    logger << "computed dpop: " << computed_dpop << '\n';
    logger << "particle dpop: " << parts(0, 1) << '\n';

    REQUIRE_THAT(parts(0, Bunch::xp),
                 Catch::Matchers::WithinRel(computed_dpop, 1.0e-3));

    int nkicks = 0;
    for (int k = 0; k < bunch.get_local_num(); ++k) {
        if ((parts(k, 1) != 0.0) || (parts(k, 3) != 0.0)) {
            ++nkicks;

            if (nkicks < 10) {
                logger << "kick: " << nkicks << ", particle " << k << ": "
                       << parts(k, 0) << ", " << parts(k, 1) << ", "
                       << parts(k, 2) << ", " << parts(k, 3) << ", "
                       << parts(k, 4) << ", " << parts(k, 5) << '\n';
            }
        }
    }
}

// test particles 30 degrees off-axis
TEST_CASE("real_apply_full_lowgamma_offaxis_offaxis", "[Rod_bunch]")
{
    auto logger = Logger(0, LoggerV::DEBUG);
    auto simlogger = Logger(0, LoggerV::INFO_STEP);

    const int gridx = 256;
    const int gridy = 256;
    const int gridz = 64;

    const double time_fraction = 1.0;
    const double step_length = 0.1;

    // bunch
    Rod_bunch_fixture_lowgamma_offaxis fixture;

    auto& bunch = fixture.bsim.get_bunch();
    auto const& ref = bunch.get_reference_particle();
    auto parts = bunch.get_host_particles();

    const double beta = ref.get_beta();
    const double gamma = ref.get_gamma();
    const double betagamma = beta * gamma;

    const double time_step = step_length / (beta * pconstants::c);
    // const double bunchlen = bunch.get_longitudinal_boundary().second;
    const double bunchlen = 0.1;

    // check out particles before print
    bunch.checkout_particles();

    // print intital coordinates
    logger << "real_apply_full_lowgamma_offaxis first four particles (x y z):" << '\n';
    for (int k = 0; k < 4; ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << "last four particles (x y z):" << '\n';
    for (int k = bunch.get_local_num() - 4; k < bunch.get_local_num(); ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << '\n';

    double probe_r = std::sqrt(parts(0, 0)*parts(0, 0) + parts(0, 2)*parts(0, 2));
    logger << "Probe radius: " << probe_r << std::endl;

    // space charge operator options
    auto sc_ops = Space_charge_3d_open_hockney_options(gridx, gridy, gridz);
    sc_ops.comm_group_size = 1;
    sc_ops.green_fn = green_fn_t::linear;

    // set domain
    std::array<double, 3> offset = {0, 0, 0};
    std::array<double, 3> size = {
        parts(0, 0) * 4, parts(0, 0) * 4, bunchlen / beta};
    sc_ops.set_fixed_domain(offset, size);

    // space charge operator
    auto sc = Space_charge_3d_open_hockney(sc_ops);

    // apply space charge operator
    sc.apply(fixture.bsim, time_step, simlogger);

    // check out particles
    bunch.checkout_particles();

    // print
    logger << "after sc::apply : bunch.local_particles(0, 0): " << parts(0, 0)
           << '\n';

    // Rod of charge Q over length L
    // E field at radius r $$ E = \frac{1}{2 \pi \epsilon_0} \frac{Q}{L}
    // \frac{1}{r} $$ B field at radius r $$ E = \frac{\mu_0}{2 \pi } \frac{Q
    // v}{L} \frac{1}{r} $$ Net EM force on electric+magnetic on probe of charge
    // q from E-B cancellation
    // $$ F = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L} \frac{1}{r}
    // travel over distance D at velocity v
    // \frac{\Delta p}{p} = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L}
    // \frac{D}{m v^2} \frac{1}{r} convert to usual units \frac{\Delta p}{p} =
    // \frac{2 N r_p}{L \beta^2 \gamma^3} \frac{D}{r}

    double L = bunchlen;
    double N = bunch.get_real_num();

    logger << "L: " << L << '\n';
    logger << "N: " << N << '\n';
    logger << "step_length: " << step_length << '\n';
    logger << "beta: " << beta << '\n';
    logger << "gamma: " << gamma << '\n';
    logger << "betagamma: " << betagamma << '\n';
    logger << "x: " << parts(0, Bunch::x) << '\n';

    double computed_dpop =
        ((2.0 * N * pconstants::rp) / (L * betagamma * betagamma * gamma)) *
        (step_length / probe_r);

    logger << "computed dpop: " << computed_dpop << '\n';
    logger << "particle dpopx: " << parts(0, 1) << '\n';
    logger << "particle dpopy: " << parts(0, 3) << '\n';

    double c30 = std::sqrt(3.0)/2; // cos 30 deg
    double s30 = 0.5; // sin 30 deg
    REQUIRE_THAT(parts(0, Bunch::xp),
                 Catch::Matchers::WithinRel(computed_dpop*c30, 1.0e-3));
    REQUIRE_THAT(parts(0, Bunch::yp),
                 Catch::Matchers::WithinRel(computed_dpop*s30, 1.0e-3));
    // Force failure
    // REQUIRE_THAT(parts(0, Bunch::yp),
    //      Catch::Matchers::WithinRel(computed_dpop*s30*1.01, 1.0e-3));

    int nkicks = 0;
    for (int k = 0; k < bunch.get_local_num(); ++k) {
        if ((parts(k, 1) != 0.0) || (parts(k, 3) != 0.0)) {
            ++nkicks;

            if (nkicks < 10) {
                logger << "kick: " << nkicks << ", particle " << k << ": "
                       << parts(k, 0) << ", " << parts(k, 1) << ", "
                       << parts(k, 2) << ", " << parts(k, 3) << ", "
                       << parts(k, 4) << ", " << parts(k, 5) << '\n';
            }
        }
    }
}

TEST_CASE("real_apply_full_highgamma", "[Rod_bunch]")
{
    auto logger = Logger(0, LoggerV::DEBUG);
    auto simlogger = Logger(0, LoggerV::INFO_STEP);

    const int gridx = 256;
    const int gridy = 256;
    const int gridz = 64;

    const double time_fraction = 1.0;
    const double step_length = 0.1;

    // bunch
    Rod_bunch_fixture_highgamma fixture;

    auto& bunch = fixture.bsim.get_bunch();
    auto const& ref = bunch.get_reference_particle();
    auto parts = bunch.get_host_particles();

    const double beta = ref.get_beta();
    const double gamma = ref.get_gamma();
    const double betagamma = beta * gamma;

    const double time_step = step_length / (beta * pconstants::c);
    // const double bunchlen = bunch.get_longitudinal_boundary().second;
    const double bunchlen = 0.1;

    // check out particles before print
    bunch.checkout_particles();

    // print intital coordinates
    logger << "real_apply_full_highamma first four particles (x y z):" << '\n';
    for (int k = 0; k < 4; ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << "last four particles (x y z):" << '\n';
    for (int k = bunch.get_local_num() - 4; k < bunch.get_local_num(); ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << '\n';

    // space charge operator options
    auto sc_ops = Space_charge_3d_open_hockney_options(gridx, gridy, gridz);
    sc_ops.comm_group_size = 1;
    sc_ops.green_fn = green_fn_t::linear;

    // set domain
    std::array<double, 3> offset = {0, 0, 0};
    std::array<double, 3> size = {
        parts(0, 0) * 4, parts(0, 0) * 4, bunchlen / beta};
    sc_ops.set_fixed_domain(offset, size);

    // space charge operator options
    auto sc = Space_charge_3d_open_hockney(sc_ops);

    // apply space charge operator
    sc.apply(fixture.bsim, time_step, simlogger);

    // check out particles
    bunch.checkout_particles();

    // print
    logger << "after sc::apply : bunch.local_particles(0, 0): " << parts(0, 0)
           << '\n';

    // Rod of charge Q over length L
    // E field at radius r $$ E = \frac{1}{2 \pi \epsilon_0} \frac{Q}{L}
    // \frac{1}{r} $$ B field at radius r $$ E = \frac{\mu_0}{2 \pi } \frac{Q
    // v}{L} \frac{1}{r} $$ Net EM force on electric+magnetic on probe of charge
    // q from E-B cancellation
    // $$ F = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L} \frac{1}{r}
    // travel over distance D at velocity v
    // \frac{\Delta p}{p} = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L}
    // \frac{D}{m v^2} \frac{1}{r} convert to usual units \frac{\Delta p}{p} =
    // \frac{2 N r_p}{L \beta^2 \gamma^3} \frac{D}{r}

    double L = bunchlen;
    double N = bunch.get_real_num();

    logger << "L: " << L << '\n';
    logger << "N: " << N << '\n';
    logger << "step_length: " << step_length << '\n';
    logger << "beta: " << beta << '\n';
    logger << "gamma: " << gamma << '\n';
    logger << "betagamma: " << betagamma << '\n';
    logger << "x: " << parts(0, Bunch::x) << '\n';

    double computed_dpop =
        ((2.0 * N * pconstants::rp) / (L * betagamma * betagamma * gamma)) *
        (step_length / parts(0, Bunch::x));

    logger << "computed dpop: " << computed_dpop << '\n';
    logger << "particle dpop: " << parts(0, 1) << '\n';

    REQUIRE_THAT(parts(0, Bunch::xp),
                 Catch::Matchers::WithinRel(computed_dpop, 1.0e-3));

    int nkicks = 0;
    for (int k = 0; k < bunch.get_local_num(); ++k) {
        if ((parts(k, 1) != 0.0) || (parts(k, 3) != 0.0)) {
            ++nkicks;

            if (nkicks < 10) {
                logger << "kick: " << nkicks << ", particle " << k << ": "
                       << parts(k, 0) << ", " << parts(k, 1) << ", "
                       << parts(k, 2) << ", " << parts(k, 3) << ", "
                       << parts(k, 4) << ", " << parts(k, 5) << '\n';
            }
        }
    }
}

TEST_CASE("real_apply_full_highgamma_offaxis", "[Rod_bunch]")
{
    auto logger = Logger(0, LoggerV::DEBUG);
    auto simlogger = Logger(0, LoggerV::INFO_STEP);

    const int gridx = 256;
    const int gridy = 256;
    const int gridz = 64;

    const double time_fraction = 1.0;
    const double step_length = 0.1;

    // bunch
    Rod_bunch_fixture_highgamma_offaxis fixture;

    auto& bunch = fixture.bsim.get_bunch();
    auto const& ref = bunch.get_reference_particle();
    auto parts = bunch.get_host_particles();

    const double beta = ref.get_beta();
    const double gamma = ref.get_gamma();
    const double betagamma = beta * gamma;

    const double time_step = step_length / (beta * pconstants::c);
    // const double bunchlen = bunch.get_longitudinal_boundary().second;
    const double bunchlen = 0.1;

    // check out particles before print
    bunch.checkout_particles();

    // print intital coordinates
    logger << "real_apply_full_highamma_offaxis first four particles (x y z):" << '\n';
    for (int k = 0; k < 4; ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << "last four particles (x y z):" << '\n';
    for (int k = bunch.get_local_num() - 4; k < bunch.get_local_num(); ++k) {
        logger << k << ": " << parts(k, 0) << ", " << parts(k, 2) << ", "
               << parts(k, 4) << '\n';
    }

    logger << '\n';

    double probe_r = std::sqrt(parts(0, 0)*parts(0, 0) + parts(0, 2)*parts(0, 2));
    logger << "Probe radius: " << probe_r << std::endl;

    // space charge operator options
    auto sc_ops = Space_charge_3d_open_hockney_options(gridx, gridy, gridz);
    sc_ops.comm_group_size = 1;
    sc_ops.green_fn = green_fn_t::linear;

    // set domain
    std::array<double, 3> offset = {0, 0, 0};
    std::array<double, 3> size = {
        parts(0, 0) * 4, parts(0, 0) * 4, bunchlen / beta};
    sc_ops.set_fixed_domain(offset, size);

    // space charge operator options
    auto sc = Space_charge_3d_open_hockney(sc_ops);

    // apply space charge operator
    sc.apply(fixture.bsim, time_step, simlogger);

    // check out particles
    bunch.checkout_particles();

    // print
    logger << "after sc::apply : bunch.local_particles(0, 0): " << parts(0, 0)
           << '\n';

    // Rod of charge Q over length L
    // E field at radius r $$ E = \frac{1}{2 \pi \epsilon_0} \frac{Q}{L}
    // \frac{1}{r} $$ B field at radius r $$ E = \frac{\mu_0}{2 \pi } \frac{Q
    // v}{L} \frac{1}{r} $$ Net EM force on electric+magnetic on probe of charge
    // q from E-B cancellation
    // $$ F = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L} \frac{1}{r}
    // travel over distance D at velocity v
    // \frac{\Delta p}{p} = \frac{1}{2 \pi \epsilon_0 \gamma^2} \frac{qQ}{L}
    // \frac{D}{m v^2} \frac{1}{r} convert to usual units \frac{\Delta p}{p} =
    // \frac{2 N r_p}{L \beta^2 \gamma^3} \frac{D}{r}

    double L = bunchlen;
    double N = bunch.get_real_num();

    logger << "L: " << L << '\n';
    logger << "N: " << N << '\n';
    logger << "step_length: " << step_length << '\n';
    logger << "beta: " << beta << '\n';
    logger << "gamma: " << gamma << '\n';
    logger << "betagamma: " << betagamma << '\n';
    logger << "x: " << parts(0, Bunch::x) << '\n';

    double computed_dpop =
        ((2.0 * N * pconstants::rp) / (L * betagamma * betagamma * gamma)) *
        (step_length / probe_r);

    logger << "computed dpop: " << computed_dpop << '\n';
    logger << "particle dpopx: " << parts(0, 1) << '\n';
    logger << "particle dpopy: " << parts(0, 3) << '\n';


    double c30 = std::sqrt(3.0)/2; // cos 30 deg
    double s30 = 0.5; // sin 30 deg
    REQUIRE_THAT(parts(0, Bunch::xp),
                 Catch::Matchers::WithinRel(computed_dpop*c30, 1.0e-3));
    REQUIRE_THAT(parts(0, Bunch::yp),
                 Catch::Matchers::WithinRel(computed_dpop*s30, 1.0e-3));

    int nkicks = 0;
    for (int k = 0; k < bunch.get_local_num(); ++k) {
        if ((parts(k, 1) != 0.0) || (parts(k, 3) != 0.0)) {
            ++nkicks;

            if (nkicks < 10) {
                logger << "kick: " << nkicks << ", particle " << k << ": "
                       << parts(k, 0) << ", " << parts(k, 1) << ", "
                       << parts(k, 2) << ", " << parts(k, 3) << ", "
                       << parts(k, 4) << ", " << parts(k, 5) << '\n';
            }
        }
    }
}
