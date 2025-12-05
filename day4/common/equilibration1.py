mini_nstep  = 5000                              # Number of steps for minimization
mini_Tol    = 100.0                             # Minimization energy tolerance

gen_vel     = yes                               # Generate initial velocities
gen_temp    = 298                               # Temperature for generating initial velocities (K)

nstep       = 200000                            # number of steps to run
dt          = 0.001                             # time-step (ps)

nstout      = 2000                              # Writing output frequency (steps)
nstdcd      = 40000                             # Writing coordinates trajectory frequency (steps)

coulomb     = PME                               # Electrostatic cut-off method
ewald_Tol   = 0.0005                            # Ewald error tolerance
vdw         = LJPME                             # vdW cut-off method
r_on        = 1.0                               # Switch-on distance (nm)
r_off       = 1.2                               # Switch-off distance (nm)

temp        = 298                               # Temperature (K)
fric_coeff  = 1                                 # Friction coefficient for Langevin dynamics
pcouple     = False                             # Turn on/off pressure coupling

cons        = HBonds                            # Constraints method

rest        = True                              # Turn on/off restraints
fc_bb       = 4184                              # Positional restraint force constant for backbone (kJ/mol/nm^2)
fc_lg       = 2092                              # Positional restraint force constant for ligand (kJ/mol/nm^2)
