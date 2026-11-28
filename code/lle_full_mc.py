# Copy of lle_full.py using lle_mc (single-mode resonance shift).
"""Soliton with the full delayed Raman response (no shock approximation).
Kerr term: i[(1-f_R)|A|^2 + f_R (h * |A|^2)] A, convolution over fast time (causal),
h normalized to unit area, computed on the comb-mode grid as H(k) = int h(t) exp(-i k s_tau t) dt.
Steady state solved in the co-moving frame (drift v, centroid pinned), by continuation in f_R."""
import numpy as np
from scipy.optimize import fsolve
from lle_mc import Soliton
from silica_models import MODELS, t as TGRID

def Hk(name, k, s_tau):
    h = MODELS[name]; Om = np.abs(k)*s_tau
    ht = np.array([np.trapezoid(h*np.exp(1j*o*TGRID), TGRID) for o in Om])   # int h e^{+i Om t}
    return np.where(k >= 0, np.conj(ht), ht)

class SolitonFR(Soliton):
    def __init__(self, Delta, S, s_tau, model, fR, N=1024, L=20.0, steps=4):
        self.fRfull, self.model, self.s_tau = 0.0, model, s_tau
        super().__init__(Delta=Delta, S=S, N=N, L=L)          # no-Raman soliton, J without Raman
        self.H = Hk(model, self.k, s_tau)
        A, v = self.A.copy(), 0.0
        for f in np.linspace(fR/steps, fR, steps):
            self.fRfull = f
            A, v = self._solve(A, v)
        self.A, self.v = A, v
        self.residual = np.max(np.abs(self._rhs(A) + v*self._dtau(A)))
        self.J = self._jacobian()

    def _peff(self, P):
        f = self.fRfull
        if not f: return P
        return (1 - f)*P + f*np.real(np.fft.ifft(self.H*np.fft.fft(P)))

    def _rhs(self, A):
        Ak = np.fft.fft(A)
        d2 = np.fft.ifft(-(self.K2)*Ak)
        return (-1 - 1j*self.Delta)*A + 1j*d2 + 1j*self._peff(np.abs(A)**2)*A + self.S

    def _solve(self, A, v):
        N, A0 = self.N, self.A_bg
        def f(x):
            Az = x[:N] + 1j*x[N:2*N]
            rr = self._rhs(Az) + x[2*N]*self._dtau(Az)
            return np.concatenate([rr.real, rr.imag, [np.sum(self.tau*np.abs(Az - A0)**2)]])
        x = fsolve(f, np.concatenate([A.real, A.imag, [v]]), xtol=1e-13)
        return x[:N] + 1j*x[N:2*N], x[2*N]

    def _jacobian(self):
        if not hasattr(self, "H") or not self.fRfull:
            self.v = getattr(self, "v", 0.0)
            return super()._jacobian()
        N, D, A, f = self.N, self.Delta, self.A, self.fRfull
        U = np.fft.fft(np.eye(N), axis=0)/np.sqrt(N)
        D2 = U.conj().T @ np.diag(-(self.K2)) @ U
        D1 = (U.conj().T @ np.diag(1j*self.k) @ U).real
        Hm = (U.conj().T @ np.diag(self.H) @ U).real
        M = (1 - f)*np.eye(N) + f*Hm
        P = np.abs(A)**2
        a = (-1 - 1j*D)*np.eye(N) + 1j*D2 + 1j*np.diag(self._peff(P)) + 1j*np.diag(A) @ M @ np.diag(A.conj()) + self.v*D1
        b = 1j*np.diag(A) @ M @ np.diag(A)
        Jr = np.block([[a, b], [b.conj(), a.conj()]])
        self.U = U
        W = np.block([[U, np.zeros((N, N))], [np.zeros((N, N)), U]]); self.W = W
        return W @ Jr @ W.conj().T

def ratio_full(D, S, s_tau, model, fR, T=300.0, N=1024, L=20.0, omegas=(1e-3,), with_det=True):
    """Returns (vacuum w^2 S (continuum units), Raman/vacuum ratio list, soliton)."""
    import raman_noise as rn
    from silica_models import imh
    s = SolitonFR(D, S, s_tau, model, fR if with_det else 0.0, N=N, L=L)
    c = 2*rn.Fspec(s.k*s_tau, T, lambda Om: fR*imh(model, Om))
    C = (s.U.conj().T @ np.diag(c) @ s.U).real
    B = np.vstack([np.diag(1j*s.A), np.diag(-1j*s.A.conj())])
    SR = s.W @ (B @ C @ B.conj().T) @ s.W.conj().T
    vac, rat = [], []
    for w in omegas:
        h1, h2 = s.response_rows(w); h = np.concatenate([h1, h2])
        v_ = np.real(h @ h.conj()); vac.append(v_*w*w/(s.L/s.N)); rat.append(np.real(h @ SR @ h.conj())/v_)
    return np.array(vac), np.array(rat), s
