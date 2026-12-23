import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import heapq

# Увеличение размера шрифтов (~в 2 раза)
plt.rcParams.update({
    'font.size': 15,
    'axes.titlesize': 16,
    'axes.labelsize': 16,
    'xtick.labelsize': 14,
    'ytick.labelsize': 14,
})

# ============================================================
# 1. ПАРАМЕТРЫ (tau_w_dec = 60.0)
# ============================================================
u_th, tau_0 = 0.15, 1.2
tau_r, tau_r_rise = 38.0, 2.0
tau_w_dec, tau_grow = 60.0, 2610.0
eta_max, kick = 0.375, 0.51
u_spike, u_rep = 0.75, 0.20
dt, T_max = 0.01, 2500.0
APD_abort = 50.0

def sigma_on(u):  return 1.0 / (1.0 + np.exp(-(u - 0.2) / 0.03))
def sigma_off(u): return 1.0 / (1.0 + np.exp((u - 0.82) / 0.015))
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
            u += kick; s1 = True
        if t_r1 is not None and ts2 is None:
            ts2 = t_r1 + DI
        if ts2 is not None and not s2 and tc >= ts2:
            u += kick; s2 = True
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
            t_r2 = crossing(tc, dt, up, u, u_rep); break
    if None in (t_r1, t_a2, t_r2):
        return None, None
    APD2 = t_r2 - t_a2
    if APD2 < APD_abort:
        return None, None
    return APD2, (t_a2 - ts2) + tau_0

# ============================================================
# 2. ТАБЛИЦА APD(DI), tau_lat(DI) при eps = 0.04
# ============================================================
EPS = 0.04
DI_tab = np.arange(50.0, 500.1, 5.0)
APD_tab = np.full_like(DI_tab, np.nan)
LAT_tab = np.full_like(DI_tab, np.nan)
for i, di in enumerate(DI_tab):
    a, l = simulate_pair(EPS, di)
    if a is not None:
        APD_tab[i], LAT_tab[i] = a, l
v = ~np.isnan(APD_tab)
DI_v, APD_v, LAT_v = DI_tab[v], APD_tab[v], LAT_tab[v]

def lookup(di):
    if di < DI_v[0]:       return None, None
    if di > DI_v[-1]:      return APD_v[-1], LAT_v[-1]
    idx = np.searchsorted(DI_v, di)
    if idx >= len(DI_v):   return APD_v[-1], LAT_v[-1]
    return APD_v[idx], LAT_v[idx]

# ============================================================
# 3. 1D-ВОЛОКНО (25 клеток, 25 стимулов)
# ============================================================
def sim_1d(BCL, n_beats=25, n_cells=25, cond_delay=1.4):
    t_rep = np.full(n_cells, -1e9)
    events = [(k * BCL, 0, k) for k in range(n_beats)]
    heapq.heapify(events)
    distal, blocked = [], []
    while events:
        tc, x, bid = heapq.heappop(events)
        di = tc - t_rep[x]
        apd, lat = lookup(di)
        if apd is None:
            blocked.append((tc, x, bid)); continue
        t_act = tc + lat
        t_rep[x] = t_act + apd
        if x == n_cells - 1:
            distal.append((t_act, apd, bid))
        elif x + 1 < n_cells:
            heapq.heappush(events, (t_act + cond_delay, x + 1, bid))
    return distal, blocked

# ============================================================
# 4. ЕДИНЫЙ ЧЕТЫРЁХПАНЕЛЬНЫЙ РИСУНОК 4 (а–г)
# ============================================================
BCL_11  = 500
BCL_ALT = 330
BCL_BLK = 305
N_BEATS = 25

fig = plt.figure(figsize=(14.5, 8.2), dpi=300)
gs = gridspec.GridSpec(3, 2, width_ratios=[1.45, 1.0], wspace=0.26, hspace=0.52)

panel_specs = [
    (BCL_11,  f"а) Проведение 1:1 ($BCL = {BCL_11}$ мс)"),
    (BCL_ALT, f"б) Альтернанс ($BCL = {BCL_ALT}$ мс)"),
    (BCL_BLK, f"в) Блокада 2:1 ($BCL = {BCL_BLK}$ мс)"),
]

for i, (BCL, title) in enumerate(panel_specs):
    ax_tr = fig.add_subplot(gs[i, 0])
    dist, blk = sim_1d(BCL, n_beats=N_BEATS)
    tmax = N_BEATS * BCL + 300
    tg = np.linspace(0, tmax, 10000)
    u = np.zeros_like(tg)
    for ta, apd, _ in dist:
        u[(tg >= ta) & (tg <= ta + apd)] = 1.0
    ax_tr.plot(tg, u, 'k-', lw=1.4)
    for tb, xb, _ in blk:
        ax_tr.plot(tb, 0.5, 'kx', ms=9, mew=2.0)
    ax_tr.set_ylim(-0.15, 1.25)
    ax_tr.set_yticks([0, 1])
    ax_tr.set_ylabel('$u$')
    ax_tr.set_title(title, pad=8)
    ax_tr.grid(True, axis='x', ls=':', alpha=0.5)
    if i == 2:
        ax_tr.set_xlabel('Время, мс')

# Панель г) APD по ударам при альтернансе
ax_alt = fig.add_subplot(gs[:, 1])
dist_alt, _ = sim_1d(BCL_ALT, n_beats=N_BEATS)
apds_alt = np.array([a for _, a, _ in dist_alt])

ax_alt.plot(range(1, len(apds_alt) + 1), apds_alt, 'ko-', ms=6.5, lw=1.8)
ax_alt.axvline(8, color='gray', ls='--', lw=1.6)
ax_alt.set_xticks([1, 5, 10, 15, 20, 25])
ax_alt.set_xlabel('Номер стимула')
ax_alt.set_ylabel('$APD$, мс')
ax_alt.set_title(f'г) $APD$ при альтернансе ($BCL = {BCL_ALT}$ мс)', pad=10)
ax_alt.grid(True, ls=':', alpha=0.6)

plt.savefig('fig_4_1d_fiber.png', dpi=300, bbox_inches='tight')
plt.show()
