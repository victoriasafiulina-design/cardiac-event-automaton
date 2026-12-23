import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

fig, ax = plt.subplots(figsize=(9.5, 2.6), dpi=300)
ax.set_xlim(0, 100)
ax.set_ylim(0, 26)
ax.axis('off')

blocks = [
    (2,  "1. Непрерывная модель (1)–(3)",
         "Быстрая переменная $u(t)$\nМедленные $w(t),\\, r(t)$\nПротокол S1–S2"),
    (36.5, "2. Предельные зависимости",
         "$DI_{\\min} = 65{,}0$ мс\n$APD_*(DI)$\n$\\tau_{\\mathrm{lat},*}(DI)$"),
    (71, "3. Событийный автомат (4)–(5)",
         "Очередь событий\nПамять $t_{\\mathrm{rep}}$, $DI = t - t_{\\mathrm{rep}}$\n1D-волокно и 2D-сетка")
]

w, h = 27, 20
for x, title, text in blocks:
    box = FancyBboxPatch((x, 3), w, h,
                         boxstyle="round,pad=0.3,rounding_size=0.8",
                         facecolor='white', edgecolor='black', lw=1.3)
    ax.add_patch(box)
    ax.plot([x - 0.3, x + w + 0.3], [17.8, 17.8], color='black', lw=1.0)
    ax.text(x + w / 2, 20.4, title, ha='center', va='center', fontsize=9, fontweight='bold')
    ax.text(x + w / 2, 10.4, text, ha='center', va='center', fontsize=8.5, linespacing=1.45)

arrows = [
    (29.6, 35.9, "$\\varepsilon \\to 0$"),
    (64.1, 70.4, "таблицы")
]
for x1, x2, lbl in arrows:
    ax.annotate("", xy=(x2, 13), xytext=(x1, 13),
                arrowprops=dict(arrowstyle="-|>,head_length=0.6,head_width=0.35", lw=1.4, color='black'))
    ax.text((x1 + x2) / 2, 14.3, lbl, ha='center', va='bottom', fontsize=8.2)

plt.tight_layout()
plt.savefig('fig_scheme.png', dpi=300, bbox_inches='tight')
plt.show()
