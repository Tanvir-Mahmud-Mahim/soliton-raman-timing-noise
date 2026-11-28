"""Silica Raman response models: normalized h(t) (integral 1), spectra Im h(Om).
HC: Hollenbeck & Cantrell, JOSA B 19, 2886 (2002), 13 modes (parameters as tabulated in the
    py-fmas reference manual; positions 56.25 ... 1215 cm^-1).
BW: Blow & Wood (1989), tau1 = 12.2 fs, tau2 = 32 fs.
LA: Lin & Agrawal, Opt. Lett. 31, 3086 (2006): (1-fb) h_BW + fb h_b, fb = 0.21, tau_b = 96 fs.
All are normalized to integral 1; the Raman fraction f_R multiplies them."""
import numpy as np
HC = np.array([[0.01060,1.00,1.64,4.91],[0.01884,11.40,3.66,10.40],[0.04356,36.67,5.49,16.48],
               [0.06828,67.67,5.10,15.30],[0.08721,74.00,4.25,12.75],[0.09362,4.50,0.77,2.31],
               [0.11518,6.80,1.30,3.91],[0.13029,4.60,4.87,14.60],[0.14950,4.20,1.87,5.60],
               [0.15728,4.50,2.02,6.06],[0.17518,2.70,4.71,14.13],[0.20343,3.10,2.86,8.57],
               [0.22886,3.00,5.02,15.07]])          # w (rad/fs), A, gamma (1/ps), Gamma (1/ps)
t = np.arange(0, 20000.0, 0.05)*1e-15             # 20 ps, 0.05 fs
def h_HC(t):
    h = np.zeros_like(t)
    for w, A, g, G in HC:
        h += A*np.exp(-g*1e12*t - (G*1e12)**2*t**2/4)*np.sin(w*1e15*t)
    return h
def h_BW(t, t1=12.2e-15, t2=32e-15):
    return (t1**2+t2**2)/(t1*t2**2)*np.exp(-t/t2)*np.sin(t/t1)
def h_LA(t, fb=0.21, tb=96e-15):
    return (1-fb)*h_BW(t) + fb*(2*tb - t)/tb**2*np.exp(-t/tb)
MODELS = {}
for name, f in (("HC", h_HC), ("BW", h_BW), ("LA", h_LA)):
    h = f(t); h = h/np.trapezoid(h, t)
    MODELS[name] = h
def imh(name, Om):
    """Im of h~(Om) = integral h(t) exp(i Om t) dt (direct quadrature)."""
    h = MODELS[name]; Om = np.atleast_1d(np.abs(Om))
    return np.array([np.trapezoid(h*np.sin(o*t), t) for o in Om])
def first_moment(name):
    return np.trapezoid(MODELS[name]*t, t)
if __name__ == "__main__":
    HB, KB = 1.054571817e-34, 1.380649e-23
    for name in MODELS:
        m = first_moment(name)
        print(f"{name}: <t> = {m*1e15:.2f} fs; tau_R = f_R<t> = {0.18*m*1e15:.3f} fs (f_R=0.18)")
        for nu in (0.1e12, 0.3e12, 0.5e12, 1e12, 1.5e12, 2e12, 3e12, 5e12, 13.2e12):
            Om = 2*np.pi*nu; ih = imh(name, Om)[0]
            print(f"   {nu/1e12:5.1f} THz: Im h = {ih:.4f}; Im h/(Om<t>) = {ih/(Om*m):.3f}; "
                  f"n_th*Im h*f_R = {0.18*ih/np.expm1(HB*Om/(KB*300)):.4f}")

# ---- Calibration to the measured peak Raman gain --------------------------------------
# g_R(Om) = f_R (2 w0/c) n2 Im h(Om)  (Lin & Agrawal 2006; Sanchez et al. 2018, Eq. 2).
# Measured silica peak gain g_R = 1.2e-11 cm/W = 1.2e-13 m/W at 795.5 nm with n2 = 2.6e-20 m^2/W,
# as quoted by Lin & Agrawal, Opt. Lett. 31, 3086 (2006). f_R is fixed per model so that the
# model's peak gain equals this value.
GR_PEAK, LAM_GR, N2 = 1.2e-13, 795.5e-9, 2.6e-20
_nu = np.linspace(8e12, 18e12, 401)
def peak_imh(name):
    return np.max(imh(name, 2*np.pi*_nu))
def fR_cal(name):
    w0 = 2*np.pi*2.998e8/LAM_GR
    return GR_PEAK/(2*w0/2.998e8*N2*peak_imh(name))
