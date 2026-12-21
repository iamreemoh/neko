import numpy as np, matplotlib
matplotlib.use("Agg")                       # write a PNG, no window needed
import matplotlib.pyplot as plt

t = np.loadtxt("inflow_profile.dat")        # d U uu vv ww uv k eps
s = np.loadtxt("inlet_all.dat")             # y d U uu vv ww uv k eps

names = ["U", "uu", "vv", "ww", "uv", "k", "eps"]
fig, ax = plt.subplots(2, 4, figsize=(16, 7))
for j, name in enumerate(names):
    a = ax.flat[j]
    a.plot(t[:, 0], t[:, j+1], "k-", lw=1, label="table (Moser)")
    a.plot(s[:, 1], s[:, j+2], "r.", ms=3, label="inlet GLL points")
    a.set_xlabel("wall distance d"); a.set_title(name)
ax.flat[0].legend(); ax.flat[-1].axis("off")
plt.tight_layout(); plt.savefig("gate03_profiles.png", dpi=120)

# numeric check: interpolate the table at each point and compare
err = max(np.max(np.abs(np.interp(s[:, 1], t[:, 0], t[:, j+1]) - s[:, j+2]))
          for j in range(7))
print("max deviation from table:", err)
print("points:", len(s), "  d range:", s[:, 1].min(), "to", s[:, 1].max())