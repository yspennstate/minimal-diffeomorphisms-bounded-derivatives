import numpy as np
k = np.array([2.0, 1.0]); v = np.array([-1.0, 2.0]) / np.sqrt(5); b = 0.5; n = np.linalg.norm(k)
t = np.linspace(0, 1, 81)
out = open("shear.tex", "w")
for c in np.arange(0, 11) / 10:
    for P in (np.c_[np.full_like(t, c), t], np.c_[t, np.full_like(t, c)]):
        Q = P + b / (2 * np.pi * n) * np.sin(2 * np.pi * (P @ k))[:, None] * v
        out.write("\\draw plot coordinates {" + " ".join("(%.4f,%.4f)" % tuple(q) for q in Q) + "};\n")
out.close()
print(b / (2 * np.pi * n), k @ v)
