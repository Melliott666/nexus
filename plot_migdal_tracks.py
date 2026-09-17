import h5py
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


INPUT_FILE = "migdal-toy.next.h5"
EVENT_ID = 0
OUTPUT_FILE = "migdal-event-0-tracks.png"


def decode(value):
    if isinstance(value, bytes):
        return value.decode("utf-8").rstrip("\x00")
    return str(value)


with h5py.File(INPUT_FILE, "r") as data:
    particles = data["MC/particles"][:]
    hits = data["MC/hits"][:]

particles = particles[particles["event_id"] == EVENT_ID]
hits = hits[hits["event_id"] == EVENT_ID]

colors = {
    "e-": "red",
    "Xe131": "deepskyblue",
}


def get_track(particle):
    particle_id = int(particle["particle_id"])

    start = np.array([
        particle["initial_x"],
        particle["initial_y"],
        particle["initial_z"],
    ], dtype=float)

    finish = np.array([
        particle["final_x"],
        particle["final_y"],
        particle["final_z"],
    ], dtype=float)

    particle_hits = hits[hits["particle_id"] == particle_id]

    if len(particle_hits):
        deposits = np.column_stack([
            particle_hits["x"],
            particle_hits["y"],
            particle_hits["z"],
        ]).astype(float)

        points = np.vstack([start, deposits, finish])
        energies = particle_hits["energy"].astype(float)
    else:
        deposits = np.empty((0, 3))
        points = np.vstack([start, finish])
        energies = np.empty(0)

    # Nexus stores positions in mm. Convert them to micrometres.
    return points * 1000.0, deposits * 1000.0, energies


def equal_axes(ax, collections):
    all_points = np.vstack(collections)

    minimum = all_points.min(axis=0)
    maximum = all_points.max(axis=0)
    midpoint = (minimum + maximum) / 2.0

    span = max(np.max(maximum - minimum), 1.0)
    half_span = span * 0.60

    ax.set_xlim(midpoint[0] - half_span, midpoint[0] + half_span)
    ax.set_ylim(midpoint[1] - half_span, midpoint[1] + half_span)
    ax.set_zlim(midpoint[2] - half_span, midpoint[2] + half_span)
    ax.set_box_aspect((1, 1, 1))


def draw_track(ax, particle, show_label=True):
    name = decode(particle["particle_name"])
    color = colors.get(name, "purple")

    points, deposits, energies = get_track(particle)
    energy_kev = float(particle["kin_energy"]) * 1000.0

    label = f"{name}: {energy_kev:.1f} keV" if show_label else None

    ax.plot(
        points[:, 0],
        points[:, 1],
        points[:, 2],
        color=color,
        linewidth=2.5,
        label=label,
    )

    ax.scatter(
        points[0, 0],
        points[0, 1],
        points[0, 2],
        color=color,
        marker="*",
        s=120,
    )

    ax.scatter(
        points[-1, 0],
        points[-1, 1],
        points[-1, 2],
        color=color,
        marker="X",
        s=70,
    )

    if len(deposits):
        maximum_energy = max(float(energies.max()), 1e-12)
        sizes = 25.0 + 100.0 * energies / maximum_energy

        ax.scatter(
            deposits[:, 0],
            deposits[:, 1],
            deposits[:, 2],
            color=color,
            s=sizes,
            alpha=0.65,
        )

    return points


def format_axes(ax, title):
    ax.set_title(title)
    ax.set_xlabel("x (micrometres)")
    ax.set_ylabel("y (micrometres)")
    ax.set_zlabel("z (micrometres)")
    ax.view_init(elev=25, azim=40)


figure = plt.figure(figsize=(18, 6))

# Separate close-ups
for index, particle in enumerate(particles, start=1):
    ax = figure.add_subplot(1, 3, index, projection="3d")
    name = decode(particle["particle_name"])
    points = draw_track(ax, particle)
    equal_axes(ax, [points])
    format_axes(ax, f"{name} close-up")

# Both tracks at a shared scale
combined = figure.add_subplot(1, 3, 3, projection="3d")
all_tracks = []

for particle in particles:
    all_tracks.append(draw_track(combined, particle))

equal_axes(combined, all_tracks)
format_axes(combined, "Combined event")
combined.legend()

figure.suptitle(
    "King CRAB toy Migdal event 0\n"
    "Star = shared origin, circles = energy deposits, X = endpoint"
)

figure.tight_layout()
figure.savefig(OUTPUT_FILE, dpi=220, bbox_inches="tight")

print(f"Created {OUTPUT_FILE}")
