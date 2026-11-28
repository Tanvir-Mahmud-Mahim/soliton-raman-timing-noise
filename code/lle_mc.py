# Copy of lle.py with an optional single-mode resonance shift (avoided mode crossing).
"""Linearized quantum noise of a Kerr cavity soliton driven by vacuum or
squeezed-vacuum input (normalized Lugiato-Lefever equation).

Normalized LLE (time t in units of 2/kappa, fast time tau, field A):
    dA/dt = (-1 - i*Delta) A + i d^2A/dtau^2 + i|A|^2 A + S + F(t, tau)
Input noise F = sqrt(eta_x) F_x + sqrt(1 - eta_x) F_0, where eta_x = kappa_x/kappa
is the fraction of the total loss rate through the (squeezable) port x and F_0
collects all other loss channels (intrinsic loss, other ports), always vacuum.

Representation: V = [dA_n ; dA*_n] in the comb-mode (Fourier) basis, with
(dA*)_n := FT_n[dA*(tau)] = conj(dA_{-n}).  Symmetrized input covariance, in
units of the vacuum level (vacuum = identity):
    Sigma = [[ c I , M ], [ M^* , c I ]],  c = 1 + eta_x (cosh 2r - 1),
                                      M = eta_x * diag(e^{i phi_n} sinh 2r).
A degenerate OPA pumped at 2*omega_pump correlates mode n at sideband +omega
with mode -n at sideband -omega, which is exactly the M block (diagonal in n).
Uniform phi is local quadrature squeezing in the comb frame.

Timing observable: centroid tau_c = int tau |A|^2 / int |A|^2, linearized.
Spectrum: S(omega) = g^T R Sigma R^dag conj(g),  R = (i omega - J)^-1,
in units of the vacuum noise strength (white, <F F*> = 1 * delta).
"""
import numpy as np
from scipy.optimize import fsolve


MC = {"k0": None, "shift": 0.0}
def mc_shift(k):
    """Avoided-mode-crossing model: shift (units of kappa/2) of the resonance of the one grid mode nearest k0."""
    out = np.zeros_like(k)
    if MC["k0"] is not None and MC["shift"]:
        out[np.argmin(np.abs(k - MC["k0"]))] = MC["shift"]
    return out

class Soliton:
    def __init__(self, Delta=8.0, S=3.0, N=256, L=None, dR=0.0, d3=0.0):
        self.Delta, self.S, self.N, self.dR, self.d3 = Delta, S, N, dR, d3
        self.L = L if L is not None else 40.0 / np.sqrt(Delta) * 2.0
        self.tau = (np.arange(N) - N // 2) * self.L / N
        self.k = 2 * np.pi * np.fft.fftfreq(N, d=self.L / N)
        self.K2 = self.k ** 2 + mc_shift(self.k)
        self.A = self._steady()
        self.J = self._jacobian()

    # ---- steady state ---------------------------------------------------------------
    def _dtau(self, f):
        return np.fft.ifft(1j * self.k * np.fft.fft(f))

    def _rhs(self, A):
        Ak = np.fft.fft(A)
        d2 = np.fft.ifft(-(self.K2) * Ak)
        tod = self.d3 * np.fft.ifft(-1j * self.k ** 3 * Ak) if self.d3 else 0.0
        P = np.abs(A) ** 2
        raman = -1j * self.dR * self._dtau(P).real * A if self.dR else 0.0
        return (-1 - 1j * self.Delta) * A + 1j * d2 + tod + 1j * P * A + raman + self.S

    def _steady(self):
        D, S = self.Delta, self.S
        # flat background (lower branch of the cubic)
        roots = np.roots([1, -2 * D, D * D + 1, -S * S])
        Y = np.min(roots[np.abs(roots.imag) < 1e-9].real)
        A0 = S / (1 + 1j * (D - Y))
        self.A_bg = A0
        phi0 = np.arccos(np.sqrt(8 * D) / (np.pi * S))     # standard estimate
        guess = A0 + np.sqrt(2 * D) / np.cosh(np.sqrt(D) * self.tau) * np.exp(1j * phi0)
        # relax with split-step integration, then polish with fsolve
        A = guess.astype(complex)
        dt = 2e-3
        lin = np.exp((-1 - 1j * D - 1j * self.K2 - 1j * self.d3 * self.k ** 3) * dt)
        for _ in range(20000):
            P = np.abs(A) ** 2
            if self.dR:
                P = P - self.dR * self._dtau(P).real
            A = A * np.exp(1j * P * dt)
            A = np.fft.ifft(lin * np.fft.fft(A)) + self.S * dt
        self.v = 0.0
        if not (self.dR or self.d3):
            f = lambda x: np.concatenate([self._rhs(x[:self.N] + 1j * x[self.N:]).real,
                                          self._rhs(x[:self.N] + 1j * x[self.N:]).imag])
            x = fsolve(f, np.concatenate([A.real, A.imag]), xtol=1e-13)
            A = x[:self.N] + 1j * x[self.N:]
            self.residual = np.max(np.abs(self._rhs(A)))
            c = np.sum(self.tau * np.abs(A - A0) ** 2) / np.sum(np.abs(A - A0) ** 2)
            A = np.fft.ifft(np.fft.fft(A) * np.exp(1j * self.k * c))
        else:
            # Raman: the soliton drifts; solve rhs(A) + v dA/dtau = 0 in the
            # co-moving frame with the centroid pinned at tau = 0.
            c = np.sum(self.tau * np.abs(A - A0) ** 2) / np.sum(np.abs(A - A0) ** 2)
            A = np.fft.ifft(np.fft.fft(A) * np.exp(1j * self.k * c))
            N = self.N
            def f(x):
                Az = x[:N] + 1j * x[N:2 * N]
                v = x[2 * N]
                rr = self._rhs(Az) + v * self._dtau(Az)
                pin = np.sum(self.tau * np.abs(Az - A0) ** 2)
                return np.concatenate([rr.real, rr.imag, [pin]])
            x = fsolve(f, np.concatenate([A.real, A.imag, [0.0]]), xtol=1e-13)
            A = x[:N] + 1j * x[N:2 * N]
            self.v = x[2 * N]
            self.residual = np.max(np.abs(self._rhs(A) + self.v * self._dtau(A)))
        return A

    # ---- linearization ---------------------------------------------------------------
    def _jacobian(self):
        N, D, A = self.N, self.Delta, self.A
        U = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)          # unitary DFT
        D2 = U.conj().T @ np.diag(-(self.K2)) @ U             # real-space d^2
        D3 = (U.conj().T @ np.diag(-1j * self.k ** 3) @ U).real       # real-space d^3
        a = (-1 - 1j * D) * np.eye(N) + 1j * D2 + self.d3 * D3 + 2j * np.diag(np.abs(A) ** 2)
        b = 1j * np.diag(A ** 2)
        D1 = (U.conj().T @ np.diag(1j * self.k) @ U).real              # real-space d/dtau
        a = a + self.v * D1                                            # co-moving frame
        if self.dR:
            dP = D1 @ np.abs(A) ** 2
            # -i dR [ d/dtau(A* dA + A dA*) ] A - i dR (dP) dA
            a = a - 1j * self.dR * (np.diag(A) @ D1 @ np.diag(A.conj()) + np.diag(dP))
            b = b - 1j * self.dR * (np.diag(A) @ D1 @ np.diag(A))
        Jr = np.block([[a, b], [b.conj(), a.conj()]])              # acts on [dA, dA*]
        self.U = U
        W = np.block([[U, np.zeros((N, N))], [np.zeros((N, N)), U]])
        self.W = W
        return W @ Jr @ W.conj().T                                 # mode basis

    def goldstone_residual(self):
        dA = np.fft.ifft(1j * self.k * np.fft.fft(self.A))
        v = self.W @ np.concatenate([dA, dA.conj()])
        return np.linalg.norm(self.J @ v) / np.linalg.norm(v)

    def centroid_functional(self):
        """g such that d tau_c = g^T V (V in the mode basis).

        tau_c is the centroid of the soliton part |A - A_bg|^2 (the CW
        background carries no timing information; including it would weight
        background fluctuations by their distance from the pulse)."""
        A, t = self.A, self.tau
        As = A - self.A_bg
        E = np.sum(np.abs(As) ** 2)
        Ac = np.sum(t * np.abs(As) ** 2) / E
        w = (t - Ac) / E
        gr = np.concatenate([w * As.conj(), w * As])                # real space
        # V_r = W^dag V  =>  g_mode^T = g_r^T W^dag
        return gr @ self.W.conj().T

    # ---- input noise -----------------------------------------------------------------
    def sigma(self, eta_x=0.0, r=0.0, phi=0.0, eta_inj=1.0):
        """phi: scalar or array over modes (FFT order). eta_inj: transmission
        from the squeezer to the resonator port (loss mixes in vacuum)."""
        N = self.N
        ch, sh = np.cosh(2 * r), np.sinh(2 * r)
        c = 1 + eta_x * eta_inj * (ch - 1)
        ph = np.broadcast_to(np.asarray(phi, dtype=float), (N,))
        M = np.diag(eta_x * eta_inj * sh * np.exp(1j * ph))
        I = np.eye(N)
        return np.block([[c * I, M], [M.conj(), c * I]])

    def response_rows(self, omega):
        """h = g^T (i omega - J)^-1, split into the dA and dA* blocks."""
        g = self.centroid_functional()
        h = np.linalg.solve((1j * omega * np.eye(2 * self.N) - self.J).T, g)
        return h[:self.N], h[self.N:]

    def squeeze_limits(self, omega, eta_x, r, eta_inj=1.0):
        """Vacuum PSD, best uniform-angle PSD, best per-mode-angle PSD (all exact)."""
        h1, h2 = self.response_rows(omega)
        base = np.sum(np.abs(h1) ** 2 + np.abs(h2) ** 2)
        e = eta_x * eta_inj
        c = 1 + e * (np.cosh(2 * r) - 1)
        sh = e * np.sinh(2 * r)
        z = h1 * h2.conj()                       # cross term weight per mode
        uni = c * base - 2 * sh * np.abs(np.sum(z))
        per = c * base - 2 * sh * np.sum(np.abs(z))
        phi_uni = np.pi - np.angle(np.sum(z))
        return base, uni, per, phi_uni

    def timing_psd(self, omegas, sigma_fn):
        """sigma_fn(omega) -> covariance matrix (allows frequency dependence)."""
        g = self.centroid_functional()
        out = []
        I2 = np.eye(2 * self.N)
        for w in omegas:
            # row vector h = g^T R ;  solve R^T h^T = g
            h = np.linalg.solve((1j * w * I2 - self.J).T, g)
            Sg = sigma_fn(w)
            out.append(np.real(h @ Sg @ h.conj()))
        return np.array(out)


if __name__ == "__main__":
    s = Soliton()
    print(f"steady-state residual {s.residual:.2e}, Goldstone residual {s.goldstone_residual():.2e}")
    ev = np.linalg.eigvals(s.J)
    ev = ev[np.argsort(-ev.real)]
    print("leading eigenvalues:", np.round(ev[:6], 4))
