# data for two figures of the torus paper (run on Mac 1): an orbit of a minimal translation, and the sets
# Omega_m for an example family of matrices together with their Binet-Legendre ellipses
import numpy as np

a = np.array([np.sqrt(2) - 1, np.sqrt(3) - 1])
for n in (40, 400):
    pts = np.mod(np.arange(n)[:, None] * a[None, :], 1.0)
    np.savetxt("orbit%d.dat" % n, pts, fmt="%.5f", header="x y", comments="")


def rot(t):
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


A = 2.0


def mat(k):
    if k == 0:
        return np.eye(2)
    s = 1 + (A - 1) * abs(np.sin(0.9 * k))
    return rot(0.7 * k) @ np.diag([s, 1 / s]) @ rot(1.9 * k)


phi = np.linspace(0, 2 * np.pi, 20001)[:-1]
E = np.vstack([np.cos(phi), np.sin(phi)])
dphi = 2 * np.pi / len(phi)
for m in (1, 2, 8):
    r = 1 / np.max(np.array([np.linalg.norm(mat(k) @ E, axis=0) for k in range(-m, m + 1)]), axis=0)
    area = np.sum(r ** 2 / 2) * dphi
    second = (E * (r ** 4 / 4)) @ E.T * dphi
    ginv = 4 / area * second
    w, V = np.linalg.eigh(ginv)
    ell = V @ np.diag(np.sqrt(w)) @ E
    step = 100
    idx = list(range(0, len(phi), step)) + [0]
    np.savetxt("omega%d.dat" % m, np.c_[r * np.cos(phi), r * np.sin(phi)][idx], fmt="%.5f", header="x y", comments="")
    np.savetxt("ellipse%d.dat" % m, ell.T[idx], fmt="%.5f", header="x y", comments="")
    print(m, "area %.4f" % area, "r min %.4f max %.4f" % (r.min(), r.max()), "ball 1/A inside:", r.min() >= 1 / A - 1e-9,
          "inside unit ball:", r.max() <= 1 + 1e-9)
print("norms", max(np.linalg.norm(mat(k), 2) for k in range(-8, 9)))
