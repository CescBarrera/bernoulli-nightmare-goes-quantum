#!/usr/bin/env python3
"""Regenera els fitxers de dades de figures/ per a "Bernoulli's Nightmare Goes Quantum".

Requereix numpy i scipy.  Ús (des de la carpeta del projecte):
    python genera_dades.py
Escriu figures/conv.dat, figures/modes.dat, figures/modesN12.dat i figures/zpf.dat,
i comprova que l'espectre en coordenades cartesianes coincideix amb el de les angulars.

IMPORTANT: el document fa servir les còpies d'aquestes dades incrustades al preàmbul
de main.tex (entorns filecontents* que escriuen bnq_*.dat). Si es regeneren les dades,
cal copiar el contingut de cada figures/*.dat al bloc filecontents* corresponent
(i esborrar els bnq_*.dat que LaTeX hagi escrit abans, perquè no se sobreescriuen).
"""
import os
import numpy as np
from scipy.linalg import eigh
from scipy.special import j0, j1, jn_zeros

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)


def freqs_cadena(N):
    """Freqüències adimensionals w*sqrt(L/g) de la cadena de N pèndols (L=N l fixa).
    Matrius de la secció 3: M_ij = m l^2 (N-max(i,j)+1), K_ij = m g l (N-i+1) delta_ij,
    amb m = l = g = 1, i per tant L = N."""
    i = np.arange(1, N + 1)
    M = (N - np.maximum.outer(i, i) + 1).astype(float)
    K = np.diag((N - i + 1).astype(float))
    w2 = eigh(K, M, eigvals_only=True)
    return np.sqrt(w2) * np.sqrt(N)


def modes_cartesians(N):
    """Modes de la cadena en coordenades cartesianes x_i (massa m=1 a y_i = i l).
    Tensió del braç j: (N-j+1) m g.
    Normalització u^T M u = 1, escalada a sqrt(lambda L)."""
    T = (N - np.arange(1, N + 1) + 1).astype(float)  # tensions dels braços 1..N
    K = np.zeros((N, N))
    for j in range(N):  # braç j uneix la massa j-1 (o el punt fix) amb la massa j
        K[j, j] += T[j]
        if j > 0:
            K[j - 1, j - 1] += T[j]
            K[j, j - 1] -= T[j]
            K[j - 1, j] -= T[j]
    w2, U = eigh(K, np.eye(N))
    U = U * np.sqrt(N)  # sqrt(lambda L) amb lambda = m/l = 1 i L = N
    U = U * np.sign(U[-1, :])  # signe: positiu a l'extrem lliure
    return U


def comprova_espectres(Ns=(2, 3, 5, 10, 20, 50, 100, 200)):
    """Compara les freqüències de la cadena en coordenades angulars
    (M plena, K diagonal) i en coordenades cartesianes (M diagonal,
    K tridiagonal). Retorna la diferència relativa màxima."""
    pitjor = 0.0
    for N in Ns:
        w_ang = np.sort(freqs_cadena(N))
        T = (N - np.arange(1, N + 1) + 1).astype(float)
        K = np.zeros((N, N))
        for j in range(N):
            K[j, j] += T[j]
            if j > 0:
                K[j - 1, j - 1] += T[j]; K[j, j - 1] -= T[j]; K[j - 1, j] -= T[j]
        w_cart = np.sort(np.sqrt(eigh(K, np.eye(N), eigvals_only=True)) * np.sqrt(N))
        dif = np.max(np.abs(w_cart - w_ang) / w_ang)
        pitjor = max(pitjor, dif)
        print(f"  N = {N:3d}: diferència relativa màxima = {dif:.1e}")
    return pitjor


def main():
    # conv.dat
    Ns = list(range(1, 31)) + [35, 40, 50, 60, 80, 100]
    with open(os.path.join(OUT, "conv.dat"), "w") as f:
        f.write("N w1 w2 w3\n")
        for N in Ns:
            w = freqs_cadena(N)
            v = [f"{w[k]:.6f}" if k < N else "nan" for k in range(3)]
            f.write(f"{N} " + " ".join(v) + "\n")

    # modes.dat (modes continus, adimensionals: sqrt(lambda L) phi_n)
    a = jn_zeros(0, 4)
    eta = np.linspace(0, 1, 301)
    s = np.sqrt(1 - eta)
    with open(os.path.join(OUT, "modes.dat"), "w") as f:
        f.write("eta m1 m2 m3 m4\n")
        for e, ss in zip(eta, s):
            m = [j0(a[n] * ss) / abs(j1(a[n])) for n in range(4)]
            f.write(f"{e:.5f} " + " ".join(f"{x:.6f}" for x in m) + "\n")

    # modesN12.dat (cadena discreta, N = 12)
    N = 12
    U = modes_cartesians(N)
    with open(os.path.join(OUT, "modesN12.dat"), "w") as f:
        f.write("eta d1 d2 d3 d4\n0 0 0 0 0\n")
        for i in range(N):
            vals = " ".join(f"{U[i, n]:.6f}" for n in range(4))
            f.write(f"{(i + 1) / N:.5f} {vals}\n")

    # zpf.dat: S(y) amb tall N_max (eq. fluct)
    talls = [10, 100, 1000]
    a = jn_zeros(0, max(talls))
    eta = np.round(np.arange(0, 0.9701, 0.005), 5)
    s = np.sqrt(1 - eta)
    terms = j0(np.outer(s, a)) ** 2 / (a * j1(a) ** 2)  # files: eta, columnes: n
    cum = np.cumsum(terms, axis=1)
    with open(os.path.join(OUT, "zpf.dat"), "w") as f:
        f.write("eta S10 S100 S1000\n")
        for k, e in enumerate(eta):
            vals = " ".join(f"{cum[k, Nm - 1]:.6f}" for Nm in talls)
            f.write(f"{e:.5f} {vals}\n")
        # nota: a eta = 0 tots els termes s'anul·len perquè J0(alpha_n) = 0


if __name__ == "__main__":
    main()
    print("Comprovació: espectre cartesià vs angular")
    print(f"  pitjor cas: {comprova_espectres():.1e}")
