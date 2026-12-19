import synergia


def test_open_hockney_options_defaults():
    options = synergia.collective.Space_charge_3d_open_hockney_options(16, 24, 32)
    assert options.periodic_z is False
    assert options.z_period == 0.0
    assert options.grid_entire_period is False
    assert options.n_sigma == 8.0


def test_open_hockney_options_accessors():
    options = synergia.collective.Space_charge_3d_open_hockney_options(16, 24, 32)
    options.periodic_z = True
    options.z_period = 0.25
    options.grid_entire_period = True
    options.n_sigma = 12.0
    assert options.periodic_z is True
    assert options.z_period == 0.25
    assert options.grid_entire_period is True
    assert options.n_sigma == 12.0
    options.set_fixed_domain(offset=[0.01, -0.02, 0.03], size=[0.1, 0.2, 0.3])
    options.set_fixed_domain((0.0, 0.0, 0.0), (0.2, 0.3, 0.4))
