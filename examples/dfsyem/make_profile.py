import numpy as np
Re_tau, Ub_ut = 395.0, 17.55          # from the Poletto paper
ut = 1.0 / Ub_ut                      # u_tau in bulk units (U_b = 1)
nu = ut / Re_tau                      # = 1/6932

m  = np.loadtxt("chan395.means",     comments="#")
r  = np.loadtxt("chan395.reystress", comments="#")
kb = np.loadtxt("chan395.kbal",      comments="#")
assert np.allclose(m[:,0], r[:,0]) and np.allclose(m[:,0], kb[:,0])

d   = m[:,0]                          # distance from wall, y/delta, 0..1
U   = m[:,2] * ut                     # U+      -> U
uu, vv, ww, uv = (r[:,c] * ut**2 for c in (2, 3, 4, 5))   # R+ -> R
k   = 0.5 * (uu + vv + ww)
eps = np.abs(kb[:,2]) * ut**4 / nu    # eps+ -> eps

np.savetxt("inflow_profile.dat", np.column_stack([d, U, uu, vv, ww, uv, k, eps]),
    header="d U uu vv ww uv k eps   (bulk units: Ub=1, delta=1, nu=1/6932)")