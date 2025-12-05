nstep       = 1000000                           # number of steps to run
dt          = 0.002                             # time-step (ps)

nstout      = 10000                             # Writing output frequency (steps)
nstdcd      = 200000                            # Writing coordinates trajectory frequency (steps)

coulomb     = PME                               # Electrostatic cut-off method
ewald_Tol   = 0.0005                            # Ewald error tolerance
vdw         = LJPME                             # vdW cut-off method
r_on        = 1.0                               # Switch-on distance (nm)
r_off       = 1.2                               # Switch-off distance (nm)

temp        = 298                               # Temperature (K)
fric_coeff  = 1                                 # Friction coefficient for Langevin dynamics

pcouple     = True                               # Turn on/off pressure coupling
p_ref       = 1.0                               # Pressure (Pref or Pxx, Pyy, Pzz; bar)
p_type      = isotropic                         # MonteCarloBarostat type
p_freq      = 100                               # Pressure coupling frequency (steps)

cons        = HBonds                            # Constraints method

rest        = True                               # Turn on/off restraints
fc_bb       = 837.0                             # Positional restraint force constant for backbone (kJ/mol/nm^2)
fc_lg       = 418.0                             # Positional restraint force constant for ligand (kJ/mol/nm^2)
