import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import warnings

warnings.filterwarnings('ignore', category=RuntimeWarning)

# Увеличение размера шрифтов (~в 2 раза)
plt.rcParams.update({
    'font.size': 18,
    'axes.labelsize': 20,
    'xtick.labelsize': 18,
    'ytick.labelsize': 18,
    'legend.fontsize': 17,
})

# ============================================================
# 1. ПАРАМЕТРЫ И ФУНКЦИЯ РАСЧЁТА
# ============================================================
u_th = 0.15
tau_0 = 1.2
tau_r = 38.0
tau_r_rise = 2.0
tau_w_dec = 60.0
tau_grow = 2610.0
eta_max = 0.375
kick = 0.51
u_spike = 0.75
u_rep = 0.20
dt = 0.01
T_max = 2500.0
APD_abort_thresh = 50.0

def sigma_on(u):
    return 1.0 / (1.0 + np.exp(-(u - 0.2) / 0.03))

def sigma_off(u):
    return 1.0 / (1.0 + np.exp((u - 0.82) / 0.015))

def crossing_time(tc, dt, u_prev, u_now, target):
    if u_now == u_prev:
        return tc
    return tc - dt * (u_now - target) / (u_now - u_prev)

def simulate_pair(eps, DI):
    n = int(T_max / dt)
    u, w, r = 0.0, 0.0, 0.0

    t_act1 = t_rep1 = None
    t_act2 = t_rep2 = None
    t_stim1 = 10.0
    t_stim2 = None
    stim1_done = False
    stim2_done = False

    for step in range(n):
        tc = step * dt

        if not stim1_done and tc >= t_stim1:
            u += kick
            stim1_done = True

        if t_rep1 is not None and t_stim2 is None:
            t_stim2 = t_rep1 + DI
        if t_stim2 is not None and not stim2_done and tc >= t_stim2:
            u += kick
            stim2_done = True

        u_prev = u
        f = u * (u - u_th) * (1.0 - u)
        eta = eta_max * r * sigma_on(u) * sigma_off(u)
        du = (f - eta - w * u * u) / eps

        if u > u_spike:
            dr = (1.0 - r) / tau_r_rise
            dw = 1.0 / tau_grow
        else:
            dr = -r / tau_r
            dw = -w / tau_w_dec

        u = np.clip(u + du * dt, -0.5, 1.05)
        w = np.clip(w + dw * dt, 0.0, 0.2)
        r = np.clip(r + dr * dt, 0.0, 1.0)

        if t_act1 is None and u_prev < u_spike <= u and tc > t_stim1:
            t_act1 = crossing_time(tc, dt, u_prev, u, u_spike)
        if (t_act1 is not None and t_rep1 is None
                and u_prev >= u_rep > u and tc > t_act1 + 15.0):
            t_rep1 = crossing_time(tc, dt, u_prev, u, u_rep)
        if (t_rep1 is not None and t_act2 is None
                and u_prev < u_spike <= u and tc > t_stim2):
            t_act2 = crossing_time(tc, dt, u_prev, u, u_spike)
        if (t_act2 is not None and t_rep2 is None
                and u_prev >= u_rep > u and tc > t_act2 + 15.0):
            t_rep2 = crossing_time(tc, dt, u_prev, u, u_rep)
            break

    if t_rep1 is None or t_act2 is None or t_rep2 is None:
        return None, None

    APD2 = t_rep2 - t_act2
    if APD2 < APD_abort_thresh:
        return None, None

    tau_lat2 = (t_act2 - t_stim2) + tau_0
    return APD2, tau_lat2

# ============================================================
# 2. РАСЧЁТ И ОТРИСОВКА РИС. 2
# ============================================================
eps_list = [0.08, 0.04, 0.02, 0.01]
DI_conv = np.linspace(70.0, 400.0, 30)

APD_mat = np.full((len(eps_list), len(DI_conv)), np.nan)
LAT_mat = np.full_like(APD_mat, np.nan)

for i, eps in enumerate(eps_list):
    for j, DI in enumerate(DI_conv):
        apd, lat = simulate_pair(eps, DI)
        if apd is not None:
            APD_mat[i, j] = apd
            LAT_mat[i, j] = lat

ref_APD = APD_mat[-1]
ref_LAT = LAT_mat[-1]

r_apd, r_lat = [], []
for i, eps in enumerate(eps_list):
    mask = (~np.isnan(APD_mat[i]) & ~np.isnan(ref_APD)
            & ~np.isnan(LAT_mat[i]) & ~np.isnan(ref_LAT))
    apd_err = (APD_mat[i, mask] - ref_APD[mask]) / ref_APD[mask] * 100.0
    lat_err = (LAT_mat[i, mask] - ref_LAT[mask]) / ref_LAT[mask] * 100.0
    r_apd.append(float(np.sqrt(np.mean(apd_err**2))))
    r_lat.append(float(np.sqrt(np.mean(lat_err**2))))

r_apd = np.array(r_apd)
r_lat = np.array(r_lat)
plot_mask = np.isfinite(r_apd) & np.isfinite(r_lat) & (r_apd > 0) & (r_lat > 0)

fig_conv, ax_conv = plt.subplots(figsize=(6.8, 5.2))
eps_p = np.array(eps_list)[plot_mask]

ax_conv.loglog(eps_p, r_apd[plot_mask], 'ko-', lw=2.2, ms=9,
               label='RMSE $APD$, %')
ax_conv.loglog(eps_p, r_lat[plot_mask], 'ks--', lw=2.2, ms=9,
               label='RMSE $\\tau_{\\mathrm{lat}}$, %')

ax_conv.set_xticks([0.02, 0.04, 0.08])
ax_conv.get_xaxis().set_major_formatter(ScalarFormatter())
ax_conv.get_xaxis().set_minor_formatter(plt.NullFormatter())
ax_conv.set_xlim(0.017, 0.095)

ax_conv.set_xlabel('$\\varepsilon$')
ax_conv.set_ylabel('Относительная ошибка, %')
ax_conv.grid(True, which='both', ls=':', alpha=0.6)
ax_conv.legend(frameon=True, loc='upper left')

plt.tight_layout()
fig_conv.savefig('fig_2_convergence.png', dpi=300)
plt.show()
