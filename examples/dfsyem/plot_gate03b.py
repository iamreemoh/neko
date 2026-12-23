import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

s = np.loadtxt("sigma_all.dat")                       # d sx sy sz
t = np.loadtxt("inflow_profile.dat", comments="#")    # d U uu vv ww uv k eps
d_t, k_t, eps_t = t[:,0], t[:,6], t[:,7]
dx = (20*np.pi/80)/3

plt.figure(figsize=(6,4))
plt.plot(d_t, k_t**1.5/eps_t, "b-", label=r"$k^{3/2}/\varepsilon$")
plt.axhline(0.41, color="g", ls="--", label=r"$\kappa\delta$")
plt.axhline(dx, color="m", ls=":", label=r"$\max(\Delta x,\Delta y,\Delta z)$")
plt.plot(s[:,0], s[:,1:].mean(axis=1), "r.", ms=3, label=r"$\sigma_{avg}$ (Neko)")
plt.ylim(0, 0.6); plt.xlabel("wall distance d"); plt.ylabel("length scale")
plt.legend(); plt.tight_layout(); plt.savefig("gate03b_sigma.png", dpi=150)

ref = np.minimum(np.minimum(np.interp(s[:,0], d_t, k_t**1.5/eps_t), 0.41), dx)
print("points:", len(s), " max|sigma_avg - Eq.14|:", np.abs(s[:,1:].mean(axis=1) - ref).max())
print("max|sx-sy|:", np.abs(s[:,1]-s[:,2]).max(), " max|sy-sz|:", np.abs(s[:,2]-s[:,3]).max())