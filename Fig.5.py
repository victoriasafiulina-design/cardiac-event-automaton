import numpy as np
import matplotlib.pyplot as plt
import heapq
import matplotlib.patheffects as pe
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle

# Увеличение размера шрифтов (~в 2 раза)
plt.rcParams.update({
    'font.size': 15,
    'axes.titlesize': 16,
    'axes.labelsize': 15,
    'xtick.labelsize': 13,
    'ytick.labelsize': 13,
})

# ============================================================
# 1. ТАБЛИЦА APD(DI), tau_lat(DI) (eps=0.04, tau_w_dec=60)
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
DI_MIN0 = DI_v[0]

def lookup(di):
    if di < DI_v[0]:       return None, None
    if di > DI_v[-1]:      return APD_v[-1], LAT_v[-1]
    idx = np.searchsorted(DI_v, di)
    if idx >= len(DI_v):   return APD_v[-1], LAT_v[-1]
    return APD_v[idx], LAT_v[idx]

# ============================================================
# 2. 2D-СИМУЛЯТОР
# ============================================================
def simulate_2d(N, t_end, stimuli, snapshots,
                cond_delay=1.4,
                obstacle_mask=None,
                apd_scale_func=None,
                block_after=None,
                track_blocked_at_left=False):
    t_rep = np.full((N, N), -1e9)
    t_act = np.full((N, N), -1e9)
    apd_last = np.zeros((N, N))
    events = []
    for (ts, xs, ys) in stimuli:
        heapq.heappush(events, (ts, xs, ys))
    snaps = sorted(snapshots)
    snap_idx = 0
    result = {}
    blocked_left = []
    def save_snapshot(t_snap):
        result[t_snap] = (t_rep.copy(), t_act.copy(), apd_last.copy())
    while events and events[0][0] <= t_end:
        tc, x, y = heapq.heappop(events)
        while snap_idx < len(snaps) and tc > snaps[snap_idx]:
            save_snapshot(snaps[snap_idx]); snap_idx += 1
        if block_after is not None and tc > block_after:
            continue
        if obstacle_mask is not None and obstacle_mask[y, x]:
            continue
        di = tc - t_rep[y, x]
        if di < DI_MIN0:
            if track_blocked_at_left and x == 0:
                blocked_left.append((tc, y))
            continue
        apd, lat = lookup(di)
        if apd is None:
            if track_blocked_at_left and x == 0:
                blocked_left.append((tc, y))
            continue
        if apd_scale_func is not None:
            apd *= apd_scale_func(tc, x, y)
        t_act_now = tc + lat
        t_rep[y, x] = t_act_now + apd
        t_act[y, x] = t_act_now
        apd_last[y, x] = apd
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nx, ny = x + dx, y + dy
            if 0 <= nx < N and 0 <= ny < N:
                if obstacle_mask is not None and obstacle_mask[ny, nx]:
                    continue
                heapq.heappush(events, (t_act_now + cond_delay, nx, ny))
    while snap_idx < len(snaps):
        save_snapshot(snaps[snap_idx]); snap_idx += 1
    return result, blocked_left

def state_from_snapshot(t, t_rep, t_act, apd_last, front_dur=25.0):
    state = np.zeros_like(t_rep, dtype=int)
    active = (t >= t_act) & (t < t_rep)
    front = active & (t <= t_act + front_dur)
    refr = active & ~front
    state[refr] = 1
    state[front] = 2
    return state

# ============================================================
# 3. СЦЕНАРИИ (ч/б)
# ============================================================
N = 300
cmap_bw = ListedColormap(['black', '#808080', 'white'])

# --- 3.1 Ишемия ---
ischemia_mask = np.zeros((N, N), dtype=bool)
ischemia_mask[:, 150:170] = True
stim_isch = [(100.0, 0, y) for y in range(N)]
res_isch, _ = simulate_2d(N, 400.0, stim_isch, [325.0], obstacle_mask=ischemia_mask)
state_isch = state_from_snapshot(325.0, *res_isch[325.0])

# --- 3.2 Ротор ---
Y, X = np.ogrid[:N, :N]
obstacle_rot = (X - N//2)**2 + (Y - N//2)**2 <= 45**2
stim_rot = [(10.0, 0, y) for y in range(N//2, N)]
res_rot, _ = simulate_2d(N, 700.0, stim_rot, [500.0], obstacle_mask=obstacle_rot)
state_rot = state_from_snapshot(500.0, *res_rot[500.0])

# --- 3.3 Препарат III класса ---
stim_drug = [(t0, 0, y) for t0 in [600.0, 940.0, 1280.0] for y in range(N)]
res_drug, blk_drug = simulate_2d(
    N, 1550.0, stim_drug, [1450.0],
    apd_scale_func=lambda t, x, y: 1.18,
    track_blocked_at_left=True
)
state_drug = state_from_snapshot(1450.0, *res_drug[1450.0])

# --- 3.4 Купирование ---
stim_term = [(900.0, 0, y) for y in range(N)]
res_term, _ = simulate_2d(N, 1450.0, stim_term, [1380.0], block_after=1100.0)
state_term = state_from_snapshot(1380.0, *res_term[1380.0])

# ============================================================
# 4. РИСУНОК 5 (строго ч/б, крупные шрифты)
# ============================================================
fig, ax = plt.subplots(2, 2, figsize=(13.5, 12.2), dpi=300)

# а) Ишемия
ax[0, 0].imshow(state_isch, origin='lower', cmap=cmap_bw,
                vmin=0, vmax=2, interpolation='nearest')
ax[0, 0].add_patch(Rectangle((150, 0), 20, N, fill=False,
                             hatch='///', edgecolor='white', lw=1.4))
ax[0, 0].axvline(150, color='white', ls='--', lw=1.2)
ax[0, 0].axvline(170, color='white', ls='--', lw=1.2)
ax[0, 0].set_title("а) Блокада на ишемии ($t = 325$ мс)", pad=10)

# б) Ротор
ax[0, 1].imshow(state_rot, origin='lower', cmap=cmap_bw,
                vmin=0, vmax=2, interpolation='nearest')
theta = np.linspace(0, 2*np.pi, 200)
ax[0, 1].plot(N//2 + 45*np.cos(theta), N//2 + 45*np.sin(theta),
              color='white', ls='--', lw=1.5)
ax[0, 1].set_title("б) Анатомический ротор ($t = 500$ мс)", pad=10)

# в) Препарат III класса
ax[1, 0].imshow(state_drug, origin='lower', cmap=cmap_bw,
                vmin=0, vmax=2, interpolation='nearest')
ys_blk = sorted(set(y for _, y in blk_drug))[::15]
if ys_blk:
    ax[1, 0].plot([5]*len(ys_blk), ys_blk, 'kx', ms=7, mew=2.0,
                  path_effects=[pe.Stroke(linewidth=3.2, foreground='white'),
                                pe.Normal()])
ax[1, 0].set_title("в) Препарат III класса: блок 2:1 ($t = 1450$ мс)", pad=10)

# г) Купирование
ax[1, 1].imshow(state_term, origin='lower', cmap=cmap_bw,
                vmin=0, vmax=2, interpolation='nearest')
ax[1, 1].text(N//2, N//2, "Все узлы в покое\n(блок после $t = 1100$ мс)",
              color='white', ha='center', va='center', fontsize=16)
ax[1, 1].set_title("г) Купирование возбуждения ($t = 1380$ мс)", pad=10)

for a in ax.ravel():
    a.set_xlabel('$x$, узлы')
    a.set_ylabel('$y$, узлы')
    a.set_xticks([0, 100, 200, 299])
    a.set_xticklabels(['0', '100', '200', '300'])
    a.set_yticks([0, 100, 200, 299])
    a.set_yticklabels(['0', '100', '200', '300'])

plt.tight_layout(pad=2.0)
plt.savefig('fig_5_2d_scenarios_bw.png', dpi=300, bbox_inches='tight')
plt.show()
