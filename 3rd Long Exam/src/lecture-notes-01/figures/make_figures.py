"""Figures for MATH 55 (3rd Long Exam) Lecture Notes & Reviewer No. 1.

Run:  python make_figures.py     (writes vector PDFs into this folder)
"""
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from m55plot import BLUE, GREEN, GREY, ORANGE, RED, plt, save, setup  # noqa: E402

setup()


def fig_greens_cancellation():
    """Why Green's Theorem works: interior edge integrals cancel in opposite pairs."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.4))

    # Left: 3x3 grid of tiny CCW loops
    for i in range(3):
        for j in range(3):
            cx, cy = i + 0.5, j + 0.5
            # Draw box
            ax1.plot([i, i + 1, i + 1, i, i], [j, j, j + 1, j + 1, j],
                     color=GREY, lw=0.6, alpha=0.5)
            # Small CCW circular arrow inside cell
            th = np.linspace(0.25 * np.pi, 1.85 * np.pi, 60)
            r = 0.25
            ax1.plot(cx + r * np.cos(th), cy + r * np.sin(th), color=BLUE, lw=1.1)
            ax1.annotate("", xy=(cx + r * np.cos(1.92 * np.pi), cy + r * np.sin(1.92 * np.pi)),
                         xytext=(cx + r * np.cos(1.80 * np.pi), cy + r * np.sin(1.80 * np.pi)),
                         arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.1, mutation_scale=8))
            # Interior shared vertical/horizontal opposing arrows highlight
            if i < 2:
                ax1.annotate("", xy=(i + 0.94, j + 0.72), xytext=(i + 0.94, j + 0.28),
                             arrowprops=dict(arrowstyle="-|>", color=RED, lw=0.9, mutation_scale=7))
                ax1.annotate("", xy=(i + 1.06, j + 0.28), xytext=(i + 1.06, j + 0.72),
                             arrowprops=dict(arrowstyle="-|>", color=RED, lw=0.9, mutation_scale=7))

    ax1.set_xlim(-0.2, 3.2)
    ax1.set_ylim(-0.2, 3.2)
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_title("Interior edges cancel (red pairs)", fontsize=9.5)

    # Right: outer boundary C remains (CCW)
    ax2.fill([0, 3, 3, 0], [0, 0, 3, 3], color=BLUE, alpha=0.08)
    for k in range(3):
        # bottom -> right
        ax2.annotate("", xy=(k + 0.85, 0), xytext=(k + 0.15, 0),
                     arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=1.6, mutation_scale=10))
        # right -> up
        ax2.annotate("", xy=(3, k + 0.85), xytext=(3, k + 0.15),
                     arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=1.6, mutation_scale=10))
        # top -> left
        ax2.annotate("", xy=(k + 0.15, 3), xytext=(k + 0.85, 3),
                     arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=1.6, mutation_scale=10))
        # left -> down
        ax2.annotate("", xy=(0, k + 0.15), xytext=(0, k + 0.85),
                     arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=1.6, mutation_scale=10))
    ax2.text(1.5, 1.5, "$D$", ha="center", va="center", fontsize=12)
    ax2.text(1.5, -0.28, "$C$ (positively oriented)", ha="center", va="top", fontsize=9.5, color=GREEN)
    ax2.set_xlim(-0.35, 3.35)
    ax2.set_ylim(-0.45, 3.35)
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_title("Only the outer boundary $C$ survives", fontsize=9.5)

    fig.tight_layout()
    save(fig, HERE, "greens_cancellation")


def fig_greens_curves_activity():
    """The 6 curves from the Green's Theorem Short Activity (CSPO check)."""
    fig, axs = plt.subplots(2, 3, figsize=(8.2, 5.2))
    t = np.linspace(0, 2 * np.pi, 400)

    # 1. Circle x^2+y^2=9
    ax = axs[0, 0]
    ax.plot(3 * np.cos(t), 3 * np.sin(t), color=GREEN)
    ax.set_title(r"$x^2+y^2=9$ (Valid)", fontsize=9)
    ax.set_xlim(-4, 4); ax.set_ylim(-4, 4)

    # 2. Triangle y=0, x=2, y=x
    ax = axs[0, 1]
    ax.plot([0, 2, 2, 0], [0, 0, 2, 0], color=GREEN)
    ax.set_title(r"$y=0,\,x=2,\,y=x$ (Valid)", fontsize=9)
    ax.set_xlim(-0.5, 2.5); ax.set_ylim(-0.5, 2.5)

    # 3. Upper semicircle y=sqrt(4-x^2)
    ax = axs[0, 2]
    xs = np.linspace(-2, 2, 300)
    ax.plot(xs, np.sqrt(4 - xs ** 2), color=RED)
    ax.plot([-2, 2], [0, 0], "o", color=RED, ms=4)
    ax.set_title(r"$y=\sqrt{4-x^2}$ (Not closed)", fontsize=9)
    ax.set_xlim(-2.6, 2.6); ax.set_ylim(-0.8, 2.6)

    # 4. Lemniscate (x^2+y^2)^2 = x^2-y^2
    ax = axs[1, 0]
    th = np.linspace(-np.pi / 4, np.pi / 4, 300)
    r = np.sqrt(np.maximum(np.cos(2 * th), 0))
    ax.plot(r * np.cos(th), r * np.sin(th), color=RED)
    ax.plot(-r * np.cos(th), r * np.sin(th), color=RED)
    ax.plot(0, 0, "o", color=RED, ms=4)
    ax.set_title(r"$(x^2+y^2)^2=x^2-y^2$ (Not simple)", fontsize=9)
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-0.8, 0.8)

    # 5. Astroid x^(2/3)+y^(2/3)=2 -> a = 2^(3/2) = 2*sqrt(2)
    ax = axs[1, 1]
    a = 2 ** 1.5
    ax.plot(a * np.cos(t) ** 3, a * np.sin(t) ** 3, color=GREEN)
    ax.set_title(r"$x^{2/3}+y^{2/3}=2$ (Piecewise smooth)", fontsize=9)
    ax.set_xlim(-3.4, 3.4); ax.set_ylim(-3.4, 3.4)

    # 6. Spiral r = theta, 0 <= theta <= 4pi
    ax = axs[1, 2]
    th2 = np.linspace(0, 4 * np.pi, 500)
    ax.plot(th2 * np.cos(th2), th2 * np.sin(th2), color=RED)
    ax.plot([0, 4 * np.pi], [0, 0], "o", color=RED, ms=4)
    ax.set_title(r"$r=\theta,\;0 \leq \theta \leq 4\pi$ (Not closed)", fontsize=9)
    ax.set_xlim(-14, 14); ax.set_ylim(-14, 14)

    for ax in axs.flat:
        ax.axhline(0, color=GREY, lw=0.5)
        ax.axvline(0, color=GREY, lw=0.5)
        ax.set_aspect("equal")
        ax.tick_params(labelsize=7.5)

    fig.tight_layout()
    save(fig, HERE, "greens_curves_activity")


def fig_greens_examples():
    """Regions for Worked Example 1 (triangle) and Clockwise Rectangle."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.3))

    # Left: triangle (0,0)->(1,0)->(0,1)->(0,0) CCW
    ax1.fill([0, 1, 0], [0, 0, 1], color=ORANGE, alpha=0.22)
    ax1.plot([0, 1, 0, 0], [0, 0, 1, 0], color=BLUE, lw=1.4)
    ax1.annotate("", xy=(0.6, 0), xytext=(0.4, 0),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax1.annotate("", xy=(0.4, 0.6), xytext=(0.6, 0.4),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax1.annotate("", xy=(0, 0.4), xytext=(0, 0.6),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax1.text(0.32, 0.28, "$D$", fontsize=11)
    ax1.text(0.55, 0.56, "$y=1-x$", fontsize=9, color=BLUE)
    ax1.set_xlim(-0.25, 1.35); ax1.set_ylim(-0.25, 1.35)
    ax1.axhline(0, color=GREY, lw=0.6); ax1.axvline(0, color=GREY, lw=0.6)
    ax1.set_aspect("equal"); ax1.set_xlabel("$x$"); ax1.set_ylabel("$y$")
    ax1.set_title("Example 2.4: CCW triangle", fontsize=9.5)

    # Right: rectangle [0,4]x[0,3] CW
    ax2.fill([0, 4, 4, 0], [0, 0, 3, 3], color=BLUE, alpha=0.14)
    ax2.plot([0, 4, 4, 0, 0], [0, 0, 3, 3, 0], color=BLUE, lw=1.4)
    # CW: (0,0)->(0,3)->(4,3)->(4,0)->(0,0)
    ax2.annotate("", xy=(0, 1.8), xytext=(0, 1.2),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax2.annotate("", xy=(2.3, 3), xytext=(1.7, 3),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax2.annotate("", xy=(4, 1.2), xytext=(4, 1.8),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax2.annotate("", xy=(1.7, 0), xytext=(2.3, 0),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.5))
    ax2.text(2.0, 1.5, "$D$", fontsize=11, ha="center", va="center")
    ax2.set_xlim(-0.6, 4.7); ax2.set_ylim(-0.6, 3.7)
    ax2.axhline(0, color=GREY, lw=0.6); ax2.axvline(0, color=GREY, lw=0.6)
    ax2.set_aspect("equal"); ax2.set_xlabel("$x$"); ax2.set_ylabel("$y$")
    ax2.set_title("Examples 2.6--2.7: CW rectangle", fontsize=9.5)

    fig.tight_layout()
    save(fig, HERE, "greens_examples")


def fig_curl_vs_div():
    """Four canonical 2D fields illustrating curl and divergence signs."""
    fig, axs = plt.subplots(1, 4, figsize=(8.8, 2.35))
    g = np.linspace(-1.8, 1.8, 7)
    X, Y = np.meshgrid(g, g)
    R2 = X ** 2 + Y ** 2

    panels = [
        (r"$\langle -y, x\rangle$ (curl $>0$, div $=0$)", -Y, X, BLUE),
        (r"$\langle x, y\rangle$ (curl $=0$, div $>0$)", X, Y, GREEN),
        (r"$\langle -x, -y\rangle$ (curl $=0$, div $<0$)", -X, -Y, RED),
        (r"$\langle -y/r^2, x/r^2\rangle$ (hole at $0$)",
         np.where(R2 > 0.15, -Y / np.maximum(R2, 0.15), 0),
         np.where(R2 > 0.15, X / np.maximum(R2, 0.15), 0), ORANGE),
    ]
    for ax, (title, U, V, col) in zip(axs, panels):
        ax.quiver(X, Y, U, V, color=col, angles="xy", scale_units="xy", scale=3.2, width=0.011)
        ax.axhline(0, color=GREY, lw=0.5); ax.axvline(0, color=GREY, lw=0.5)
        ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(title, fontsize=8.2)

    fig.tight_layout()
    save(fig, HERE, "curl_vs_div")


def fig_surface_patch():
    """Parametric patch mapping + paraboloid z=x^2+y^2 under z=9."""
    fig = plt.figure(figsize=(8.0, 3.5))

    # Left: 3D curved surface patch with tangent vectors r_u, r_v and normal
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    u = np.linspace(0.2, 1.4, 16)
    v = np.linspace(0.2, 1.4, 16)
    U, V = np.meshgrid(u, v)
    Z = 1.6 - 0.35 * (U - 0.5) ** 2 - 0.35 * (V - 0.5) ** 2
    ax1.plot_wireframe(U, V, Z, color=BLUE, lw=0.55, alpha=0.75)

    u0, v0 = 0.6, 0.6
    z0 = 1.6 - 0.35 * (u0 - 0.5) ** 2 - 0.35 * (v0 - 0.5) ** 2
    ru = np.array([1.0, 0.0, -0.7 * (u0 - 0.5)]) * 0.45
    rv = np.array([0.0, 1.0, -0.7 * (v0 - 0.5)]) * 0.45
    rn = np.cross(ru, rv)
    rn = rn / np.linalg.norm(rn) * 0.55
    ax1.quiver(u0, v0, z0, ru[0], ru[1], ru[2], color=RED, lw=1.5)
    ax1.quiver(u0, v0, z0, rv[0], rv[1], rv[2], color=GREEN, lw=1.5)
    ax1.quiver(u0, v0, z0, rn[0], rn[1], rn[2], color=ORANGE, lw=1.5)
    ax1.text(u0 + ru[0], v0 + ru[1], z0 + ru[2], r"$\mathbf{r}_u\,\Delta u$", color=RED, fontsize=8.5)
    ax1.text(u0 + rv[0], v0 + rv[1], z0 + rv[2], r"$\mathbf{r}_v\,\Delta v$", color=GREEN, fontsize=8.5)
    ax1.text(u0 + rn[0], v0 + rn[1], z0 + rn[2], r"$\mathbf{r}_u\times\mathbf{r}_v$", color=ORANGE, fontsize=8.5)
    ax1.set_title("Tangent parallelogram on $S$", fontsize=9.5)
    ax1.set_xticks([]); ax1.set_yticks([]); ax1.set_zticks([])
    ax1.view_init(elev=24, azim=-55)

    # Right: Paraboloid z=x^2+y^2 below z=9
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    rr = np.linspace(0, 3, 25)
    th = np.linspace(0, 2 * np.pi, 40)
    R, TH = np.meshgrid(rr, th)
    X, Y = R * np.cos(TH), R * np.sin(TH)
    Z2 = R ** 2
    ax2.plot_surface(X, Y, Z2, color=BLUE, alpha=0.25, edgecolor=BLUE, lw=0.25)
    ax2.plot(3 * np.cos(th), 3 * np.sin(th), 9 + 0 * th, color=RED, lw=1.4)
    ax2.plot(3 * np.cos(th), 3 * np.sin(th), 0 * th, color=GREY, ls="--", lw=1.0)
    ax2.set_xlabel("$x$", fontsize=8.5); ax2.set_ylabel("$y$", fontsize=8.5); ax2.set_zlabel("$z$", fontsize=8.5)
    ax2.set_title(r"$z=x^2+y^2$ below $z=9$ ($D:\,r \leq 3$)", fontsize=9.5)
    ax2.view_init(elev=20, azim=-50)

    fig.tight_layout()
    save(fig, HERE, "surface_patch")


def fig_stokes_examples():
    """Three main Stokes' Theorem surfaces and boundary curves."""
    fig = plt.figure(figsize=(8.6, 3.0))
    th = np.linspace(0, 2 * np.pi, 80)

    # (1) Tilted ellipse: z = 2 - y inside x^2+y^2 <= 1
    ax1 = fig.add_subplot(1, 3, 1, projection="3d")
    rr = np.linspace(0, 1, 15)
    R, TH = np.meshgrid(rr, th)
    X, Y = R * np.cos(TH), R * np.sin(TH)
    Z = 2 - Y
    ax1.plot_surface(X, Y, Z, color=BLUE, alpha=0.35, edgecolor="none")
    ax1.plot(np.cos(th), np.sin(th), 2 - np.sin(th), color=RED, lw=1.6)
    ax1.quiver(0, 0, 2, 0, 0.5, 0.5, color=GREEN, lw=1.5)
    ax1.set_title("(1) Tilted ellipse", fontsize=9)
    ax1.set_xticks([]); ax1.set_yticks([]); ax1.set_zticks([])
    ax1.view_init(elev=20, azim=-45)

    # (2) Spherical cap: x^2+y^2+z^2=4 inside x^2+y^2<=1, z>0
    ax2 = fig.add_subplot(1, 3, 2, projection="3d")
    phi = np.linspace(0, np.pi / 6, 15)
    PH, TH2 = np.meshgrid(phi, th)
    X2 = 2 * np.sin(PH) * np.cos(TH2)
    Y2 = 2 * np.sin(PH) * np.sin(TH2)
    Z2 = 2 * np.cos(PH)
    ax2.plot_surface(X2, Y2, Z2, color=BLUE, alpha=0.35, edgecolor="none")
    ax2.plot(np.cos(th), np.sin(th), np.sqrt(3) + 0 * th, color=RED, lw=1.6)
    ax2.quiver(0, 0, 2, 0, 0, 0.6, color=GREEN, lw=1.5)
    ax2.set_title("(2) Spherical cap", fontsize=9)
    ax2.set_xlim(-1.4, 1.4); ax2.set_ylim(-1.4, 1.4); ax2.set_zlim(0, 2.7)
    ax2.set_xticks([]); ax2.set_yticks([]); ax2.set_zticks([])
    ax2.view_init(elev=20, azim=-45)

    # (3) Hemisphere: x^2+y^2+z^2=1, z>=0
    ax3 = fig.add_subplot(1, 3, 3, projection="3d")
    phi3 = np.linspace(0, np.pi / 2, 18)
    PH3, TH3 = np.meshgrid(phi3, th)
    X3 = np.sin(PH3) * np.cos(TH3)
    Y3 = np.sin(PH3) * np.sin(TH3)
    Z3 = np.cos(PH3)
    ax3.plot_surface(X3, Y3, Z3, color=BLUE, alpha=0.35, edgecolor="none")
    ax3.plot(np.cos(th), np.sin(th), 0 * th, color=RED, lw=1.6)
    ax3.quiver(0, 0, 1, 0, 0, 0.45, color=GREEN, lw=1.5)
    ax3.set_title("(3) Upper hemisphere", fontsize=9)
    ax3.set_xlim(-1.2, 1.2); ax3.set_ylim(-1.2, 1.2); ax3.set_zlim(0, 1.5)
    ax3.set_xticks([]); ax3.set_yticks([]); ax3.set_zticks([])
    ax3.view_init(elev=20, azim=-45)

    fig.tight_layout()
    save(fig, HERE, "stokes_examples")


def fig_divergence_examples():
    """Divergence Theorem: internal flux cancellation and open-cone capping."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.8, 3.2))

    # Left: Left Box / Right Box cancellation
    ax1.fill([0.2, 1.6, 1.6, 0.2], [0.4, 0.4, 1.8, 1.8], color=BLUE, alpha=0.14)
    ax1.fill([1.6, 3.0, 3.0, 1.6], [0.4, 0.4, 1.8, 1.8], color=ORANGE, alpha=0.14)
    ax1.plot([0.2, 3.0, 3.0, 0.2, 0.2], [0.4, 0.4, 1.8, 1.8, 0.4], color=GREY, lw=1.3)
    ax1.plot([1.6, 1.6], [0.4, 1.8], color=RED, lw=1.8)
    ax1.annotate("", xy=(2.05, 1.1), xytext=(1.15, 1.1),
                 arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=2.0, mutation_scale=12))
    ax1.text(0.9, 1.48, "Left box", ha="center", fontsize=9.5, fontweight="bold")
    ax1.text(0.9, 0.72, "$+5$ leaves", ha="center", fontsize=9, color=BLUE)
    ax1.text(2.3, 1.48, "Right box", ha="center", fontsize=9.5, fontweight="bold")
    ax1.text(2.3, 0.72, "$-5$ enters", ha="center", fontsize=9, color=RED)
    ax1.text(1.6, 0.14, "Shared interior face cancels: $+5 - 5 = 0$",
             ha="center", fontsize=9)
    ax1.set_xlim(0, 3.2); ax1.set_ylim(0, 2.1); ax1.axis("off")
    ax1.set_title("Why internal fluxes cancel", fontsize=9.5)

    # Right: Open cone vs Capped cone cross-section / schematic
    th = np.linspace(0, 2 * np.pi, 100)
    # Cone cross-section at (x,z) with ellipse top
    ax2.fill([-1.0, 0.0, 1.0], [1.6, 0.2, 1.6], color=BLUE, alpha=0.16)
    ax2.plot([-1.0, 0.0, 1.0], [1.6, 0.2, 1.6], color=BLUE, lw=1.5)
    # Top disk lid at z=3
    ax2.fill(np.cos(th), 1.6 + 0.22 * np.sin(th), color=GREEN, alpha=0.25)
    ax2.plot(np.cos(th), 1.6 + 0.22 * np.sin(th), color=GREEN, lw=1.5)
    ax2.annotate("", xy=(0, 2.25), xytext=(0, 1.65),
                 arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.6, mutation_scale=11))
    ax2.text(0.1, 2.05, r"$\mathbf{n}=\langle 0,0,1\rangle$", color=RED, fontsize=9)
    ax2.text(0, 1.6, "lid $D$ ($z=3$)", ha="center", va="center", fontsize=8.5, color=GREEN)
    ax2.text(0, 0.02, r"$\Phi_{\mathrm{side}}=\Phi_{\mathrm{closed}}-\Phi_{\mathrm{lid}}$",
             ha="center", fontsize=9.5)
    ax2.set_xlim(-1.45, 1.45); ax2.set_ylim(-0.15, 2.45); ax2.axis("off")
    ax2.set_title("Capping an open cone ($z=\\sqrt{x^2+y^2}$)", fontsize=9.5)

    fig.tight_layout()
    save(fig, HERE, "divergence_examples")


if __name__ == "__main__":
    fig_greens_cancellation()
    fig_greens_curves_activity()
    fig_greens_examples()
    fig_curl_vs_div()
    fig_surface_patch()
    fig_stokes_examples()
    fig_divergence_examples()
