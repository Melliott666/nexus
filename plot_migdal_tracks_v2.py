import h5py
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


INPUT_FILE = "migdal-toy.next.h5"
OUTPUT_FILE = "migdal-event-0-improved.png"
EVENT_ID = 0


def decode(value):
    if isinstance(value, bytes):
        return value.decode("utf-8").rstrip("\x00")
    return str(value)


with h5py.File(INPUT_FILE, "r") as data:
    particles = data["MC/particles"][:]
    hits = data["MC/hits"][:]

particles = particles[particles["event_id"] == EVENT_ID]
hits = hits[hits["event_id"] == EVENT_ID]

if len(particles) == 0:
    raise RuntimeError(f"No particles found for event {EVENT_ID}")

# Put the electron first and xenon second.
particles = sorted(
    particles,
    key=lambda p: 0 if decode(p["particle_name"]) == "e-" else 1
)

colors = {
    "e-": "red",
    "Xe131": "deepskyblue",
}

maximum_deposit = (
    float(np.max(hits["energy"])) if len(hits) else 1.0
)


def track_data(particle):
    particle_id = int(particle["particle_id"])
    name = decode(particle["particle_name"])

    start_mm = np.array([
        particle["initial_x"],
        particle["initial_y"],
        particle["initial_z"],
    ], dtype=float)

    finish_mm = np.array([
        particle["final_x"],
        particle["final_y"],
        particle["final_z"],
    ], dtype=float)

    particle_hits = hits[hits["particle_id"] == particle_id]

    if len(particle_hits):
        deposits_mm = np.column_stack([
            particle_hits["x"],
            particle_hits["y"],
            particle_hits["z"],
        ]).astype(float)

        points_mm = np.vstack([
            start_mm,
            deposits_mm,
            finish_mm,
        ])
    else:
        deposits_mm = np.empty((0, 3))
        points_mm = np.vstack([start_mm, finish_mm])

    # Convert mm to micrometres.
    points_um = points_mm * 1000.0
    deposits_um = deposits_mm * 1000.0

    displacement_um = (
        np.linalg.norm(finish_mm - start_mm) * 1000.0
    )

    path_length_um = float(particle["length"]) * 1000.0
    initial_energy_kev = float(particle["kin_energy"]) * 1000.0

    deposited_energy_kev = (
        float(np.sum(particle_hits["energy"])) * 1000.0
        if len(particle_hits) else 0.0
    )

    return {
        "name": name,
        "color": colors.get(name, "purple"),
        "points": points_um,
        "deposits": deposits_um,
        "deposit_energies": (
            particle_hits["energy"].astype(float)
            if len(particle_hits) else np.empty(0)
        ),
        "initial_energy": initial_energy_kev,
        "deposited_energy": deposited_energy_kev,
        "path_length": path_length_um,
        "displacement": displacement_um,
        "number_of_deposits": len(particle_hits),
    }


tracks = [track_data(particle) for particle in particles]


def set_equal_3d(ax, point_sets, minimum_span=0.005):
    points = np.vstack(point_sets)

    minimum = points.min(axis=0)
    maximum = points.max(axis=0)
    midpoint = (minimum + maximum) / 2.0

    span = max(float(np.max(maximum - minimum)), minimum_span)
    half = span * 0.65

    ax.set_xlim(midpoint[0] - half, midpoint[0] + half)
    ax.set_ylim(midpoint[1] - half, midpoint[1] + half)
    ax.set_zlim(midpoint[2] - half, midpoint[2] + half)
    ax.set_box_aspect((1, 1, 1))


def marker_sizes(energies):
    if len(energies) == 0:
        return np.empty(0)

    return 35.0 + 160.0 * np.sqrt(
        energies / max(maximum_deposit, 1e-12)
    )


def draw_3d(ax, track, show_origin=True):
    points = track["points"]
    color = track["color"]

    ax.plot(
        points[:, 0],
        points[:, 1],
        points[:, 2],
        color=color,
        linewidth=2.2,
        linestyle="--",
        label=(
            f'{track["name"]}: '
            f'{track["initial_energy"]:.1f} keV'
        ),
    )

    if show_origin:
        ax.scatter(
            points[0, 0],
            points[0, 1],
            points[0, 2],
            marker="*",
            s=170,
            color="gold",
            edgecolor="black",
            zorder=10,
        )

    if len(track["deposits"]):
        deposits = track["deposits"]

        ax.scatter(
            deposits[:, 0],
            deposits[:, 1],
            deposits[:, 2],
            s=marker_sizes(track["deposit_energies"]),
            color=color,
            alpha=0.70,
            edgecolor="black",
            linewidth=0.4,
        )

    ax.scatter(
        points[-1, 0],
        points[-1, 1],
        points[-1, 2],
        marker="X",
        s=90,
        color=color,
        edgecolor="black",
        linewidth=0.5,
    )


def format_3d(ax, title):
    ax.set_title(title, pad=14)
    ax.set_xlabel("x (micrometres)")
    ax.set_ylabel("y (micrometres)")
    ax.set_zlabel("z (micrometres)")
    ax.view_init(elev=25, azim=40)


def statistics_text(track):
    return (
        f'Initial energy: {track["initial_energy"]:.1f} keV\n'
        f'Geant4 path: {track["path_length"]:.3f} um\n'
        f'Net displacement: {track["displacement"]:.3f} um\n'
        f'Recorded deposits: {track["number_of_deposits"]}\n'
        f'Deposited energy: {track["deposited_energy"]:.3f} keV'
    )


figure = plt.figure(figsize=(15, 11))

# Electron close-up
electron_axis = figure.add_subplot(2, 2, 1, projection="3d")
draw_3d(electron_axis, tracks[0])
set_equal_3d(electron_axis, [tracks[0]["points"]])
format_3d(electron_axis, f'{tracks[0]["name"]} close-up')
electron_axis.text2D(
    0.02, 0.97,
    statistics_text(tracks[0]),
    transform=electron_axis.transAxes,
    verticalalignment="top",
)

# Xenon close-up
xenon_axis = figure.add_subplot(2, 2, 2, projection="3d")
draw_3d(xenon_axis, tracks[1])
set_equal_3d(
    xenon_axis,
    [tracks[1]["points"]],
    minimum_span=0.001,
)
format_3d(xenon_axis, f'{tracks[1]["name"]} close-up')
xenon_axis.text2D(
    0.02, 0.97,
    statistics_text(tracks[1]),
    transform=xenon_axis.transAxes,
    verticalalignment="top",
)

# Combined 3D view
combined_axis = figure.add_subplot(2, 2, 3, projection="3d")

for track in tracks:
    draw_3d(combined_axis, track, show_origin=False)

origin = tracks[0]["points"][0]
combined_axis.scatter(
    origin[0],
    origin[1],
    origin[2],
    marker="*",
    s=180,
    color="gold",
    edgecolor="black",
    label="Shared origin",
    zorder=20,
)

set_equal_3d(
    combined_axis,
    [track["points"] for track in tracks],
)
format_3d(combined_axis, "Combined event: shared scale")
combined_axis.legend(loc="upper left")

# Two-dimensional x-z projection
projection_axis = figure.add_subplot(2, 2, 4)

for track in tracks:
    points = track["points"]
    color = track["color"]

    projection_axis.plot(
        points[:, 0],
        points[:, 2],
        color=color,
        linewidth=2.2,
        linestyle="--",
        label=track["name"],
    )

    if len(track["deposits"]):
        deposits = track["deposits"]
        projection_axis.scatter(
            deposits[:, 0],
            deposits[:, 2],
            s=marker_sizes(track["deposit_energies"]),
            color=color,
            alpha=0.70,
            edgecolor="black",
            linewidth=0.4,
        )

    projection_axis.scatter(
        points[-1, 0],
        points[-1, 2],
        marker="X",
        s=90,
        color=color,
        edgecolor="black",
    )

projection_axis.scatter(
    origin[0],
    origin[2],
    marker="*",
    s=180,
    color="gold",
    edgecolor="black",
    label="Shared origin",
    zorder=20,
)

projection_axis.set_title("x-z projection")
projection_axis.set_xlabel("x (micrometres)")
projection_axis.set_ylabel("z (micrometres)")
projection_axis.axis("equal")
projection_axis.grid(alpha=0.3)
projection_axis.legend()

figure.suptitle(
    "King CRAB toy Migdal event 0",
    fontsize=18,
)

figure.text(
    0.5,
    0.025,
    "Dashed lines connect recorded deposition positions; "
    "they are not every Geant4 tracking step.",
    ha="center",
)

figure.subplots_adjust(
    left=0.06,
    right=0.97,
    bottom=0.08,
    top=0.91,
    wspace=0.20,
    hspace=0.25,
)

figure.savefig(
    OUTPUT_FILE,
    dpi=220,
    bbox_inches="tight",
)

print(f"Created {OUTPUT_FILE}")
