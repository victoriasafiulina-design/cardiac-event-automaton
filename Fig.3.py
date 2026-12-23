import numpy as np
import matplotlib.pyplot as plt
import warnings

warnings.filterwarnings('ignore', category=RuntimeWarning)

# Увеличение размера шрифтов (~в 2 раза, в едином стиле с Рис. 2, 4, 5)
plt.rcParams.update({
    'font.size': 15,
    'axes.titlesize': 16,
    'axes.labelsize': 16,
    'xtick.labelsize': 14,
    'ytick.labelsize': 14,
    'legend.fontsize': 12.5,
})

# ============================================================
# 1. МОДЕЛЬНАЯ ТАБЛИЦА APD(DI), tau_lat(DI) (eps = 0.04, tau_w_dec = 60.0)
# ============================================================
u_th, tau_0 = 0.15, 1.2
tau_r, tau_r_rise = 38.0, 2.0
tau_w_dec, tau_grow = 60.0, 2610.0
eta_max, kick = 0.375, 0.51
u_spike, u_rep = 0.75, 0.20
dt, T_max = 0.01, 2500.0
APD_abort = 50.0

def sigma_on(u):
    return 1.0 / (1.0 + np.exp(-(u - 0.2) / 0.03))

def sigma_off(u):
    return 1.0 / (1.0 + np.exp((u - 0.82) / 0.015))

def crossing(tc, dt, up, un, tgt):
    return tc if un == up else tc - dt * (un - tgt) / (un - up)

def simulate_pair(eps, DI):
    n = int(T_max / dt)
    u = w = r = 0.0
    t_a1 = t_r1 = t_a2 = t_r2 = None
    ts1, ts2 = 10.0, None
    s1 = s2 = False

    for step in range(n):
        tc = step * dt
        if not s1 and tc >= ts1:
            u += kick
            s1 = True
        if t_r1 is not None and ts2 is None:
            ts2 = t_r1 + DI
        if ts2 is not None and not s2 and tc >= ts2:
            u += kick
            s2 = True

        up = u
        f = u * (u - u_th) * (1.0 - u)
        eta = eta_max * r * sigma_on(u) * sigma_off(u)
        du = (f - eta - w * u * u) / eps

        if u > u_spike:
            dr, dw = (1.0 - r) / tau_r_rise, 1.0 / tau_grow
        else:
            dr, dw = -r / tau_r, -w / tau_w_dec

        u = np.clip(u + du * dt, -0.5, 1.05)
        w = np.clip(w + dw * dt, 0.0, 0.2)
        r = np.clip(r + dr * dt, 0.0, 1.0)

        if t_a1 is None and up < u_spike <= u and tc > ts1:
            t_a1 = crossing(tc, dt, up, u, u_spike)
        if t_a1 is not None and t_r1 is None and up >= u_rep > u and tc > t_a1 + 15:
            t_r1 = crossing(tc, dt, up, u, u_rep)
        if t_r1 is not None and t_a2 is None and up < u_spike <= u and tc > ts2:
            t_a2 = crossing(tc, dt, up, u, u_spike)
        if t_a2 is not None and t_r2 is None and up >= u_rep > u and tc > t_a2 + 15:
            t_r2 = crossing(tc, dt, up, u, u_rep)
            break

    if None in (t_r1, t_a2, t_r2):
        return None, None
    APD2 = t_r2 - t_a2
    if APD2 < APD_abort:
        return None, None
    return APD2, (t_a2 - ts2) + tau_0

EPS = 0.04
DI_tab = np.arange(50.0, 400.1, 5.0)
APD_tab = np.full_like(DI_tab, np.nan)
LAT_tab = np.full_like(DI_tab, np.nan)
for i, di in enumerate(DI_tab):
    a, l = simulate_pair(EPS, di)
    if a is not None:
        APD_tab[i], LAT_tab[i] = a, l

v = ~np.isnan(APD_tab)
DI_v, APD_v, LAT_v = DI_tab[v], APD_tab[v], LAT_tab[v]

# ============================================================
# 2. ЭКСПЕРИМЕНТАЛЬНЫЕ ДАННЫЕ
# ============================================================
# 2.1. Árpádffy-Lovas et al. (2020) [8] — желудочковый миокард человека
APD_ss_hum, A_hum, tau_hum = 242.0, 205.0, 63.9
def apd_human_short(di):
    return APD_ss_hum - A_hum * np.exp(-di / tau_hum)

# 2.2. Elharrar & Surawicz (1983) [9] — желудочковые волокна собаки
P_500 = 217.3
A1_dog, T1_dog = 0.38, 97.0
A2_dog, T2_dog = 0.12, 1463.0
def apd_dog(di):
    return P_500 * (1.0 - A1_dog * np.exp(-di / T1_dog) - A2_dog * np.exp(-di / T2_dog))

DI_pts = np.array([65, 80, 100, 120, 150, 200, 250, 300, 400], dtype=float)
APD_mod_pts = np.interp(DI_pts, DI_v, APD_v)
DI_fine = np.linspace(65.0, 400.0, 300)

# ============================================================
# 3. ОБЪЕДИНЁННЫЙ РИСУНОК 3 (а, б, в)
# ============================================================
fig, ax = plt.subplots(1, 3, figsize=(18.5, 5.4), dpi=300)

# Панель а) Латентный период tau_lat(DI) модели при eps = 0.04
ax[0].plot(DI_v, LAT_v, 'ks-', lw=1.8, ms=4.5,
           label='Модель $\\tau_{\\mathrm{lat},*}(DI)$')
ax[0].set_xlabel('$DI$, мс')
ax[0].set_ylabel('$\\tau_{\\mathrm{lat}}$, мс')
ax[0].set_title('а) Латентный период ($\\varepsilon = 0{,}04$)', pad=10)
ax[0].set_xlim(50, 415)
ax[0].grid(True, ls=':', alpha=0.6)
ax[0].legend(frameon=True, loc='upper right')

# Панель б) APD*(DI) модели и эксперимент человека [8]
ax[1].plot(DI_fine, apd_human_short(DI_fine), 'k--', lw=2.0,
           label='Эксперимент [8] (человек)')
ax[1].plot(DI_v, APD_v, 'k-', lw=1.6, alpha=0.7)
ax[1].plot(DI_pts, APD_mod_pts, 'ko', mfc='white', mec='black', mew=1.8, ms=7,
           label='Модель $APD_*(DI)$, $\\varepsilon=0{,}04$')
ax[1].set_xlabel('$DI$, мс')
ax[1].set_ylabel('$APD$, мс')
ax[1].set_title('б) Миокард человека ($APD_{90} < 250$ мс) [8]', pad=10)
ax[1].set_xlim(50, 415)
ax[1].set_ylim(145, 255)
ax[1].grid(True, ls=':', alpha=0.6)
ax[1].legend(frameon=True, loc='lower right')

# Панель в) APD*(DI) модели и эксперимент собаки [9]
ax[2].plot(DI_fine, apd_dog(DI_fine), 'k--', lw=2.0,
           label='Эксперимент [9] (собака)')
ax[2].plot(DI_v, APD_v, 'k-', lw=1.6, alpha=0.7)
ax[2].plot(DI_pts, APD_mod_pts, 'ko', mfc='white', mec='black', mew=1.8, ms=7,
           label='Модель $APD_*(DI)$, $\\varepsilon=0{,}04$')
ax[2].set_xlabel('$DI$, мс')
ax[2].set_ylabel('$APD$, мс')
ax[2].set_title('в) Волокна собаки ($BCL = 500$ мс) [9]', pad=10)
ax[2].set_xlim(50, 415)
ax[2].set_ylim(145, 255)
ax[2].grid(True, ls=':', alpha=0.6)
ax[2].legend(frameon=True, loc='lower right')

plt.tight_layout(pad=1.8)
plt.savefig('fig_3_restitution_validation.png', dpi=300, bbox_inches='tight')
plt.show()
