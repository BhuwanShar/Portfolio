import numpy as np
import matplotlib.pyplot as plt


def make_emotion_kernel(
    N: int,
    radius: float,
    a: float,
    v: float,
    c: float,
    heading: float = 0.0,
    base_ring: float = 0.50,
):
    """
    Emotion-modulated 2D kernel K(r, theta; a, v, c):
      - a (arousal)   -> increases angular asymmetry & harmonic lobes, slightly narrows radial band
      - v (vigilance) -> shifts peak radius outward (wider protective/scanning ring)
      - c (curiosity) -> shifts peak slightly inward/forward and adds a directional bias
    """
    coords = np.linspace(-N // 2, N // 2 - 1, N)
    xx, yy = np.meshgrid(coords, coords, indexing="xy")

    r = np.sqrt(xx**2 + yy**2) / radius
    theta = np.arctan2(yy, xx) - heading

    # Radial center and spread sculpted by vigilance (v), curiosity (c), and arousal (a)
    rho_center = np.clip(base_ring + 0.14 * v - 0.08 * c, 0.22, 0.78)
    sigma_r = np.clip(0.16 * (1.0 - 0.35 * a + 0.15 * v), 0.05, 0.28)

    radial = np.zeros((N, N), dtype=np.float64)
    inside = r < 1.0
    radial[inside] = np.exp(-((r[inside] - rho_center) ** 2) / (2.0 * sigma_r**2))

    # Angular modulation: low arousal stays circular/smooth; higher arousal adds lobes
    amp = np.clip(0.55 * a + 0.25 * c, 0.0, 0.85)
    lobes = 1 + int(round(1.0 + 3.0 * a))  # 1 lobe (calm/curious) up to 4 lobes (high arousal)
    angular = 1.0 + amp * (0.65 * np.cos(lobes * theta) + 0.35 * np.cos(theta))
    angular = np.clip(angular, 0.1, None)

    kernel = np.where(inside, radial * angular, 0.0)
    total = np.sum(kernel)
    if total > 1e-12:
        kernel /= total

    kernel_fft = np.fft.rfft2(np.fft.ifftshift(kernel))
    return kernel, kernel_fft


def conv2d_periodic(field: np.ndarray, k_fft: np.ndarray) -> np.ndarray:
    N = field.shape[0]
    return np.fft.irfft2(np.fft.rfft2(field) * k_fft, s=(N, N))


def grad_periodic(field: np.ndarray, dx: float = 1.0):
    gx = (np.roll(field, -1, axis=1) - np.roll(field, 1, axis=1)) / (2.0 * dx)
    gy = (np.roll(field, -1, axis=0) - np.roll(field, 1, axis=0)) / (2.0 * dx)
    return gx, gy


def laplacian_periodic(field: np.ndarray, dx: float = 1.0) -> np.ndarray:
    return (
        np.roll(field, -1, axis=1)
        + np.roll(field, 1, axis=1)
        + np.roll(field, -1, axis=0)
        + np.roll(field, 1, axis=0)
        - 4.0 * field
    ) / (dx**2)


def upwind_divergence(u: np.ndarray, vx: np.ndarray, vy: np.ndarray, dx: float = 1.0) -> np.ndarray:
    vx_pos = np.maximum(vx, 0.0)
    vx_neg = np.minimum(vx, 0.0)
    fx_face = vx_pos * u + vx_neg * np.roll(u, -1, axis=1)
    div_x = (fx_face - np.roll(fx_face, 1, axis=1)) / dx

    vy_pos = np.maximum(vy, 0.0)
    vy_neg = np.minimum(vy, 0.0)
    fy_face = vy_pos * u + vy_neg * np.roll(u, -1, axis=0)
    div_y = (fy_face - np.roll(fy_face, 1, axis=0)) / dx

    return div_x + div_y


def init_seed(N: int, center_xy, radius: float = 10.0, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    y, x = np.ogrid[:N, :N]
    dx = np.abs(x - center_xy[0])
    dx = np.minimum(dx, N - dx)
    dy = np.abs(y - center_xy[1])
    dy = np.minimum(dy, N - dy)
    dist = np.sqrt(dx**2 + dy**2)

    field = np.zeros((N, N), dtype=np.float64)
    inside = dist <= radius
    profile = np.exp(-((dist[inside] / radius - 0.5) / 0.25) ** 2)
    field[inside] = np.clip(profile * rng.uniform(0.65, 1.0, size=np.sum(inside)), 0.0, 1.0)
    return field


def preview_shape_gallery(N: int = 96):
    """Show how (a, v, c) sculpts kernel geometry and steady-state shape for 1 entity."""
    regimes = [
        ("Calm / Orb", dict(a=0.10, v=0.10, c=0.15, heading=0.0)),
        ("Vigilant / Ring", dict(a=0.20, v=0.85, c=0.15, heading=0.0)),
        ("Curious / Probing", dict(a=0.25, v=0.15, c=0.85, heading=0.4)),
        ("Aroused / Lobed", dict(a=0.85, v=0.35, c=0.30, heading=0.8)),
    ]

    fig, axes = plt.subplots(2, len(regimes), figsize=(12, 5.5))
    for col, (title, emo) in enumerate(regimes):
        k_mat, k_fft = make_emotion_kernel(N, radius=13.0, **emo)
        u = init_seed(N, (N / 2.0, N / 2.0), radius=11.0, seed=10 + col)

        for _ in range(180):
            U = conv2d_periodic(u, k_fft)
            T = np.exp(-((U - 0.22) ** 2) / (2.0 * (0.055 * (1.0 + 0.5 * emo["a"])) ** 2))
            gx, gy = grad_periodic(U)
            vx = np.clip(1.6 * gx + 0.8 * emo["c"] * np.cos(emo["heading"]), -2.0, 2.0)
            vy = np.clip(1.6 * gy + 0.8 * emo["c"] * np.sin(emo["heading"]), -2.0, 2.0)
            u = np.clip(u + 0.05 * (0.35 * (T - u) - upwind_divergence(u, vx, vy)), 0.0, 1.0)

        # Zoom around center for visual inspection
        crop = slice(N // 2 - 22, N // 2 + 22)
        axes[0, col].imshow(k_mat[crop, crop], cmap="inferno", origin="lower")
        axes[0, col].set_title(f"{title}\na={emo['a']:.1f}, v={emo['v']:.1f}, c={emo['c']:.1f}", fontsize=8.5)
        axes[0, col].set_xticks([])
        axes[0, col].set_yticks([])
        if col == 0:
            axes[0, col].set_ylabel("Kernel K", fontsize=9)

        axes[1, col].imshow(u[crop, crop], cmap="viridis", vmin=0.0, vmax=1.0, origin="lower")
        axes[1, col].set_xticks([])
        axes[1, col].set_yticks([])
        if col == 0:
            axes[1, col].set_ylabel("Emergent u", fontsize=9)

    fig.suptitle("Emotion-to-Shape Mapping: Kernel & Pattern under (a, v, c)", fontsize=11)
    fig.tight_layout()
    plt.show()


def run_two_entity_demo(steps: int = 900, dt: float = 0.05, N: int = 128, plot_every: int = 20):
    """Run 2 entities with dynamic emotions (a, v, c) and visibility/occlusion w."""
    u1 = init_seed(N, (40.0, 64.0), radius=10.5, seed=1)
    u2 = init_seed(N, (88.0, 64.0), radius=10.5, seed=2)
    w = np.ones((N, N), dtype=np.float64)

    # Static blind-spot patch (w = 0.1) in the center-upper region
    yy, xx = np.meshgrid(np.arange(N), np.arange(N), indexing="xy")
    blind_spot = ((xx - 64.0) ** 2 + (yy - 70.0) ** 2) <= (10.0 ** 2)
    w[blind_spot] = 0.10

    a1, v1, c1, th1 = 0.20, 0.20, 0.60, 0.0
    a2, v2, c2, th2 = 0.25, 0.25, 0.50, np.pi

    k1_mat, k1_fft = make_emotion_kernel(N, 13.0, a1, v1, c1, th1)
    k2_mat, k2_fft = make_emotion_kernel(N, 13.0, a2, v2, c2, th2)
    eps = 1e-4

    plt.ion()
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.5))
    ax_w, ax_k1, ax_emo = axes

    rgb = np.zeros((N, N, 3), dtype=np.float64)
    im_w = ax_w.imshow(rgb, origin="lower", interpolation="bilinear")
    ax_w.set_xticks([])
    ax_w.set_yticks([])

    crop = slice(N // 2 - 22, N // 2 + 22)
    im_k1 = ax_k1.imshow(k1_mat[crop, crop], cmap="inferno", origin="lower")
    ax_k1.set_title("Entity 1 Active Kernel K1")
    ax_k1.set_xticks([])
    ax_k1.set_yticks([])

    hist_t = []
    series = {k: [] for k in ["a1", "v1", "c1", "a2", "v2", "c2"]}
    colors = ["tab:cyan", "tab:blue", "teal", "tab:orange", "tab:red", "gold"]
    styles = ["-", "--", ":", "-", "--", ":"]
    lines = {
        k: ax_emo.plot([], [], ls, label=k, color=col)[0]
        for k, col, ls in zip(series.keys(), colors, styles)
    }
    ax_emo.set_ylim(-0.02, 1.05)
    ax_emo.set_title("Emotions (a, v, c)")
    ax_emo.legend(loc="upper left", fontsize=7.5, ncol=2)
    ax_emo.grid(True, alpha=0.3)

    fig.tight_layout()

    for step in range(1, steps + 1):
        # Refresh kernels every 10 steps so shapes track evolving emotions
        if step % 10 == 1:
            _, k1_fft = make_emotion_kernel(N, 13.0, a1, v1, c1, th1)
            k2_mat, k2_fft = make_emotion_kernel(N, 13.0, a2, v2, c2, th2)

        kw1 = conv2d_periodic(w, k1_fft)
        kw2 = conv2d_periodic(w, k2_fft)

        U1 = conv2d_periodic(w * u1, k1_fft) / (kw1 + eps)
        U2 = conv2d_periodic(w * u2, k2_fft) / (kw2 + eps)

        T1 = np.exp(-((U1 - 0.22) ** 2) / (2.0 * (0.055 * (1.0 + 0.6 * a1)) ** 2)) * np.maximum(0.0, 1.0 - 0.4 * U2)
        T2 = np.exp(-((U2 - 0.22) ** 2) / (2.0 * (0.055 * (1.0 + 0.6 * a2)) ** 2)) * np.maximum(0.0, 1.0 - 0.4 * U1)

        gx_U1, gy_U1 = grad_periodic(U1)
        gx_U2, gy_U2 = grad_periodic(U2)
        gx_w, gy_w = grad_periodic(w)

        vx1 = (1.5 - 0.4 * a1) * gx_U1 - (1.0 + 0.8 * v1) * gx_U2 + (1.2 + 0.8 * c1 + 0.8 * v1) * gx_w
        vy1 = (1.5 - 0.4 * a1) * gy_U1 - (1.0 + 0.8 * v1) * gy_U2 + (1.2 + 0.8 * c1 + 0.8 * v1) * gy_w

        vx2 = (1.5 - 0.4 * a2) * gx_U2 - (1.0 + 0.8 * v2) * gx_U1 + (1.2 + 0.8 * c2 + 0.8 * v2) * gx_w
        vy2 = (1.5 - 0.4 * a2) * gy_U2 - (1.0 + 0.8 * v2) * gy_U1 + (1.2 + 0.8 * c2 + 0.8 * v2) * gy_w

        # Update headings smoothly toward mean velocity direction
        m1_x, m1_y = float(np.sum(u1 * vx1)), float(np.sum(u1 * vy1))
        m2_x, m2_y = float(np.sum(u2 * vx2)), float(np.sum(u2 * vy2))
        if m1_x**2 + m1_y**2 > 1e-8:
            th1 = float(np.arctan2(m1_y, m1_x))
        if m2_x**2 + m2_y**2 > 1e-8:
            th2 = float(np.arctan2(m2_y, m2_x))

        # Clamp velocities for CFL stability
        max_v = 0.45 / dt
        s1 = np.maximum(1.0, np.sqrt(vx1**2 + vy1**2) / max_v)
        s2 = np.maximum(1.0, np.sqrt(vx2**2 + vy2**2) / max_v)
        vx1, vy1 = vx1 / s1, vy1 / s1
        vx2, vy2 = vx2 / s2, vy2 / s2

        u1 = np.clip(u1 + dt * (0.35 * (T1 - u1) - upwind_divergence(u1, vx1, vy1)), 0.0, 1.0)
        u2 = np.clip(u2 + dt * (0.35 * (T2 - u2) - upwind_divergence(u2, vx2, vy2)), 0.0, 1.0)

        # Resource/visibility w: consumed gently by entities, slowly replenished (keeping blind spot)
        w_next = np.clip(w + dt * (0.02 * (1.0 - w) - 0.12 * (u1 + u2) * w + 0.05 * laplacian_periodic(w)), 0.0, 1.0)
        w = np.where(blind_spot, 0.10, w_next)

        # Update emotions (a, v, c) from interaction, occlusion overlap, and local clarity
        mass1 = max(float(np.sum(u1)), 1e-6)
        mass2 = max(float(np.sum(u2)), 1e-6)

        occ1 = float(np.sum(u1 * np.clip(1.0 - kw1, 0.0, 1.0)) / mass1)
        occ2 = float(np.sum(u2 * np.clip(1.0 - kw2, 0.0, 1.0)) / mass2)
        clash1 = float(np.sum(u1 * U2) / mass1)
        clash2 = float(np.sum(u2 * U1) / mass2)
        local_w1 = float(np.sum(u1 * w) / mass1)
        local_w2 = float(np.sum(u2 * w) / mass2)

        a1 = float(np.clip(a1 + dt * (2.5 * clash1 + 1.2 * occ1 - a1) / 15.0, 0.0, 1.0))
        v1 = float(np.clip(v1 + dt * (2.2 * occ1 + 1.4 * clash1 - v1) / 18.0, 0.0, 1.0))
        c1 = float(np.clip(c1 + dt * (1.5 * (1.0 - local_w1) - 0.8 * clash1 - c1) / 20.0, 0.0, 1.0))

        a2 = float(np.clip(a2 + dt * (2.5 * clash2 + 1.2 * occ2 - a2) / 15.0, 0.0, 1.0))
        v2 = float(np.clip(v2 + dt * (2.2 * occ2 + 1.4 * clash2 - v2) / 18.0, 0.0, 1.0))
        c2 = float(np.clip(c2 + dt * (1.5 * (1.0 - local_w2) - 0.8 * clash2 - c2) / 20.0, 0.0, 1.0))

        hist_t.append(step)
        for k, val in zip(series.keys(), [a1, v1, c1, a2, v2, c2]):
            series[k].append(val)

        if step % plot_every == 0 or step == 1:
            rgb[..., 0] = np.clip(u2, 0.0, 1.0)
            rgb[..., 1] = np.clip(0.25 * w, 0.0, 1.0)
            rgb[..., 2] = np.clip(u1, 0.0, 1.0)

            im_w.set_data(rgb)
            ax_w.set_title(f"Step {step}/{steps} | u1 (Blue), u2 (Red)")

            # Show Entity 2's kernel so you see its shape response too
            im_k1.set_data(k2_mat[crop, crop])
            ax_k1.set_title(f"K2 Shape (a2={a2:.2f}, v2={v2:.2f}, c2={c2:.2f})", fontsize=9)

            for k, line in lines.items():
                line.set_data(hist_t, series[k])
            ax_emo.set_xlim(0, max(100, step))

            plt.pause(0.001)

    plt.ioff()
    plt.show()


if __name__ == "__main__":
    preview_shape_gallery()
    run_two_entity_demo()