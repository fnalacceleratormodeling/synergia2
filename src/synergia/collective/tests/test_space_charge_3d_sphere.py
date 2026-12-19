#!/usr/bin/env #!/usr/bin/env python
import sys, os
import numpy as np
import synergia
import pytest

from synergia.foundation import pconstants
c = pconstants.c
eV = pconstants.e
pi = np.pi

# radius
R = 0.001
a = 1.5

gridx = 64
gridy = 64
gridz = 64

Qbunch = 1.0e-9 # 9 nC charge
L = 1.0 # distance for test
# The point of this test is to check that the solver works
# for large Lorentz boosts.
# The forward/backward asymmetry test only works if the energy is
# significantly larger than the particle mass.
KE = 0.250

ntest = 6
npbunch = 1000000
npart = npbunch + ntest

realparticles = Qbunch/eV

me = pconstants.me
epsilon0 = pconstants.epsilon0

DBG_OUTPUT = synergia.utils.parallel_utils.LoggerV.INFO
# 'DEBUG', 'DINFO', 'ERROR', 'INFO', 'INFO_OPN', 'INFO_OPR', 'INFO_STEP', 'INFO_TURN', 'WARNING'

# Create the bunch simulator for simulation
def create_spherical_sim(refpart, npart, R, a):
    beta = refpart.get_beta()
    gamma = refpart.get_gamma()
    beta_gamma = beta*gamma

    rng = np.random.default_rng()
    u = rng.random(npbunch)
    v = rng.random(npbunch)
    w = rng.random(npbunch)

    sim = synergia.simulation.Bunch_simulator.create_single_bunch_simulator(
        refpart, npart, realparticles)
    
    bunch = sim.get_bunch(0, 0)
    bunch.checkout_particles()

    particles = bunch.get_particles_numpy()
    particles[:, 0:6] = 0.0

    r = R  * u**(1/3)
    phi = 2 * np.pi * v
    theta = np.arccos(2*w - 1)

    particles[ntest:npart, 0] = r * np.sin(theta) * np.cos(phi)
    particles[ntest:npart, 2] = r * np.sin(theta) * np.sin(phi)
    # make the bunch spherical in the rest frame
    particles[ntest:npart, 4] = r * np.cos(theta) /  beta_gamma

    particles[0, 0] = a*R
    particles[1, 0] = -a*R
    particles[2, 2] = a*R
    particles[3, 2] = -a*R
    particles[4, 4] = a*R/beta_gamma
    particles[5, 4] = -a*R/beta_gamma

    bunch.checkin_particles()

    return sim

def create_propagator(lattice, gridx, gridy, gridz):
    refpart = lattice.get_reference_particle()
    beta_gamma = refpart.get_beta() * refpart.get_gamma()
    beta = refpart.get_beta()
    sc_ops = synergia.collective.Space_charge_3d_open_hockney_options(gridx, gridy, gridz)
    sc_ops.comm_group_size = 1
    # If you want to set a fixed domain, do it like this. Make sure the domain includes
    # the test particle location.
    # sc_ops.set_fixed_domain([0, 0, 0],
    #                         [2*a*R*2, 2*a*R*2, 2*a*R*2/beta_gamma])
    stepper = synergia.simulation.Split_operator_stepper_elements(sc_ops, 1)
    propagator = synergia.simulation.Propagator(lattice, stepper)

    return propagator

def run_sim():

    refpart = synergia.foundation.Reference_particle(-1, me, me+KE)
    gamma = refpart.get_gamma()
    beta = refpart.get_beta()
    print('beta: ', beta)
    print('gamma: ', gamma)
    print('beta_gamma: ', beta*gamma)

    sim = create_spherical_sim(refpart, npart, R, a)
    bunch = sim.get_bunch(0, 0)
    bunch.checkout_particles()
    initial_tracks = bunch.get_particles_numpy()[:ntest, :6].copy()
    bunch.checkin_particles()
    pz = refpart.get_momentum()

    diag_particles = synergia.bunch.Diagnostics_particles("particles.h5")
    sim.reg_diag_per_turn(diag_particles)

    diag_bt = synergia.bunch.Diagnostics_bulk_track("tracks.h5", 6)
    sim.reg_diag_per_turn(diag_bt)
    
    lattice = synergia.lattice.Lattice("channel")
    d1 = synergia.lattice.Lattice_element("drift", "d1")
    d1.set_double_attribute("l", L)
    lattice.append(d1)
    lattice.set_reference_particle(refpart)

    propagator = create_propagator(lattice, gridx, gridy, gridz)

    # logger
    simlog = synergia.utils.parallel_utils.Logger(0, 
                                                  synergia.utils.parallel_utils.LoggerV.WARNING)
    
    # propagate
    turns = 1

    propagator.propagate(sim, simlog, turns)

    bunch.checkout_particles()
    final_tracks = bunch.get_particles_numpy()[:ntest, :6].copy()
    bunch.checkin_particles()
    return np.stack((initial_tracks, final_tracks)), refpart.get_mass(), pz

##########################################################################################

def analyze(tracks, me, pz):
    print('mass: ', me)
    print('pz: ', pz)
    print('initial particles')
    print(tracks[0, 0:6, 0:6])
    print()
    print('final particles')
    print(tracks[1, 0:6, 0:6])

    # test size of kick
    beta_gamma = pz/me
    gamma = np.sqrt(beta_gamma**2 + 1)
    beta = beta_gamma/gamma

    t_prop = L/(c*beta_gamma)
    # Electric field at the test radius

    # factor of probe is inside of charge distribution
    qfact = a**2 if a < 1.0 else 1

    E_r = 1/(4*np.pi*epsilon0) * (qfact*Qbunch/(a*R)**2) # [V/m]
    # rest frame momentum kick over proper time
    dp_restframe = E_r * eV * t_prop # [kg-m/s]
    # convert to usual units
    dp_restframe_GeVoc = 1.0e-9 * dp_restframe * c/eV
    dpop_restframe_transverse = dp_restframe_GeVoc/pz

    E_restframe = np.sqrt(me**2 + dp_restframe_GeVoc**2)
    # Lorentz transform
    plab_f = beta_gamma * E_restframe + gamma * dp_restframe_GeVoc
    plab_b = beta_gamma * E_restframe - gamma * dp_restframe_GeVoc
    dpop_lab_f = plab_f/pz - 1
    dpop_lab_b = plab_b/pz - 1

    LR_asymm = (tracks[1, 0, 1] + tracks[1, 1, 1])/(tracks[1, 0, 1] - tracks[1, 1, 1])
    UD_asymm = (tracks[1, 2, 3] + tracks[1, 3, 3])/(tracks[1, 2, 3] - tracks[1, 3, 3])
    mean_tracks_pt = (tracks[1, 0, 1] - tracks[1, 1, 1] + tracks[1, 2, 3] - tracks[1, 3, 3])/4

    FB_asymm = (tracks[1, 5, 5] + tracks[1, 4, 5 ])/(tracks[1, 5, 5] - tracks[1, 4, 5])
    
    # the restframe transverse kick is the same as the lab frame
    # transverse kick
    print('dpop_restframe_transverse: ', dpop_restframe_transverse)
    print('LR asymm: ', LR_asymm)
    print('UD asymm: ', UD_asymm)
    print('FB asymm: ', FB_asymm)

    print('mean tracks dpop: ', mean_tracks_pt)
    assert mean_tracks_pt == pytest.approx(dpop_restframe_transverse, rel=0.25)
    
    print('dpop_f: ', dpop_lab_f, 'particle: ', tracks[1, 5, 5])
    print('dpop_b: ', dpop_lab_b, 'particle: ', tracks[1, 4, 5])
    
    # assert proper symmetry
    assert abs(LR_asymm) < 0.005 # 5 sigma for 1e6 particles
    assert abs(UD_asymm) < 0.005 # 5 sigma
    assert abs(FB_asymm) < 0.02

    # negative ct is in front of the bunch so gets accelerated
    # positive ct is behind the bunch so gets decelerated
    assert dpop_lab_f == pytest.approx(tracks[1, 5, 5], rel=0.25)
    assert dpop_lab_b == pytest.approx(tracks[1, 4, 5], rel=0.25)
    
##########################################################################################

def test_space_charge_3d_sphere():
    tracks, mass, pz = run_sim()
    analyze(tracks, mass, pz)

##########################################################################################


def main():
    test_space_charge_3d_sphere()

if __name__ == "__main__":
    main()
