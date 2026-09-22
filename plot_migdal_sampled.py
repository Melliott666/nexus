#!/usr/bin/env python3

import csv
import h5py
import numpy as np
import matplotlib.pyplot as plt


CSV_FILE = (
    "data/migdal/"
    "migdal-xe131-conditional-samples.csv"
)

H5_FILE = "migdal-sampled.next.h5"
OUTPUT_FILE = "migdal-sampled-summary.png"


def decode_name(value):
    if isinstance(value, bytes):
        return value.decode().rstrip("\x00")

    return str(value)


with open(CSV_FILE, newline="") as stream:
    csv_samples = list(csv.DictReader(stream))


with h5py.File(H5_FILE, "r") as data:
    particles = data["MC/particles"][:]
    hits = data["MC/hits"][:]


event_ids = np.asarray(
    sorted(np.unique(particles["event_id"])),
    dtype=int
)

number_of_events = len(event_ids)

recoil_energy = np.zeros(number_of_events)
electron_kinetic = np.zeros(number_of_events)
binding_energy = np.zeros(number_of_events)
electronic_energy = np.zeros(number_of_events)

deposited_xe = np.zeros(number_of_events)
deposited_electron = np.zeros(number_of_events)
deposited_total = np.zeros(number_of_events)

xe_hit_counts = np.zeros(number_of_events, dtype=int)
electron_hit_counts = np.zeros(number_of_events, dtype=int)

orbital_names = []


for index, event_id in enumerate(event_ids):
    sample = csv_samples[event_id]

    recoil_energy[index] = float(
        sample["recoil_energy_keV"]
    )

    electron_kinetic[index] = float(
        sample["electron_kinetic_energy_keV"]
    )

    binding_energy[index] = float(
        sample["binding_energy_keV"]
    )

    electronic_energy[index] = float(
        sample["electronic_energy_keV"]
    )

    orbital_names.append(sample["orbital"])

    event_particles = particles[
        particles["event_id"] == event_id
    ]

    event_hits = hits[
        hits["event_id"] == event_id
    ]

    deposited_total[index] = (
        np.sum(event_hits["energy"]) * 1000.0
    )

    for particle in event_particles:
        name = decode_name(
            particle["particle_name"]
        )

        particle_id = particle["particle_id"]

        particle_hits = event_hits[
            event_hits["particle_id"] == particle_id
        ]

        particle_deposit = (
            np.sum(particle_hits["energy"]) * 1000.0
        )

        if name == "Xe131":
            deposited_xe[index] = particle_deposit
            xe_hit_counts[index] = len(particle_hits)

        elif name == "e-":
            deposited_electron[index] = particle_deposit
            electron_hit_counts[index] = len(
                particle_hits
            )


expected_total = recoil_energy + electronic_energy
residual_keV = deposited_total - expected_total
residual_eV = residual_keV * 1000.0

positions = np.arange(number_of_events)
event_labels = [
    f"{event_id}\n{orbital}"
    for event_id, orbital in zip(
        event_ids,
        orbital_names
    )
]


figure, axes = plt.subplots(
    2,
    2,
    figsize=(14, 10)
)

figure.suptitle(
    "King CRAB conditional Xe-131 Migdal events",
    fontsize=17
)


# ------------------------------------------------------------
# Panel 1: total event energy
# ------------------------------------------------------------

axis = axes[0, 0]

axis.bar(
    positions,
    recoil_energy,
    label="Xe-131 recoil",
    color="#19aee5"
)

axis.bar(
    positions,
    electron_kinetic,
    bottom=recoil_energy,
    label="Electron kinetic energy",
    color="#ef4444"
)

axis.bar(
    positions,
    binding_energy,
    bottom=recoil_energy + electron_kinetic,
    label="Shell binding energy",
    color="#f4c430"
)

axis.scatter(
    positions,
    deposited_total,
    marker="x",
    s=90,
    linewidths=2.5,
    color="black",
    label="Geant4 deposited total",
    zorder=5
)

axis.set_title("Injected and deposited event energy")
axis.set_ylabel("Energy (keV)")
axis.set_xticks(positions)
axis.set_xticklabels(event_labels)
axis.set_xlabel("Event number and ionized orbital")
axis.grid(True, axis="y", alpha=0.25)
axis.legend(fontsize=9)


# ------------------------------------------------------------
# Panel 2: electronic component
# ------------------------------------------------------------

axis = axes[0, 1]

axis.bar(
    positions,
    electron_kinetic,
    label="Emitted-electron kinetic energy",
    color="#ef4444"
)

axis.bar(
    positions,
    binding_energy,
    bottom=electron_kinetic,
    label="Shell binding energy",
    color="#f4c430"
)

axis.scatter(
    positions,
    deposited_electron,
    marker="x",
    s=90,
    linewidths=2.5,
    color="black",
    label="Transported electron deposit",
    zorder=5
)

axis.set_title("Sampled Migdal electronic energy")
axis.set_ylabel("Energy (keV)")
axis.set_xticks(positions)
axis.set_xticklabels(event_labels)
axis.set_xlabel("Event number and ionized orbital")
axis.grid(True, axis="y", alpha=0.25)
axis.legend(fontsize=9)


# ------------------------------------------------------------
# Panel 3: recorded hit counts
# ------------------------------------------------------------

axis = axes[1, 0]

width = 0.38

axis.bar(
    positions - width / 2,
    xe_hit_counts,
    width=width,
    label="Xe-131 hit rows",
    color="#19aee5"
)

axis.bar(
    positions + width / 2,
    electron_hit_counts,
    width=width,
    label="Electron hit rows",
    color="#ef4444"
)

axis.set_title("Recorded Geant4 energy-deposit rows")
axis.set_ylabel("Number of hit rows")
axis.set_xticks(positions)
axis.set_xticklabels(event_labels)
axis.set_xlabel("Event number and ionized orbital")
axis.grid(True, axis="y", alpha=0.25)
axis.legend()


# ------------------------------------------------------------
# Panel 4: energy-conservation residual
# ------------------------------------------------------------

axis = axes[1, 1]

colors = [
    "#2563eb" if value >= 0.0 else "#dc2626"
    for value in residual_eV
]

axis.bar(
    positions,
    residual_eV,
    color=colors
)

axis.axhline(
    0.0,
    color="black",
    linewidth=1
)

axis.set_title(
    "Numerical energy-conservation residual"
)

axis.set_ylabel(
    "Deposited − injected energy (eV)"
)

axis.set_xticks(positions)
axis.set_xticklabels(event_labels)
axis.set_xlabel("Event number and ionized orbital")
axis.grid(True, axis="y", alpha=0.25)

axis.text(
    0.02,
    0.96,
    "These residuals are floating-point rounding,\n"
    "not physical missing energy.",
    transform=axis.transAxes,
    va="top",
    fontsize=10
)


figure.text(
    0.5,
    0.015,
    "Binding energy is currently transported as additional "
    "electron energy; an explicit X-ray/Auger cascade is not yet modeled.",
    ha="center",
    fontsize=10
)

figure.tight_layout(
    rect=(0.0, 0.045, 1.0, 0.96)
)

figure.savefig(
    OUTPUT_FILE,
    dpi=180,
    bbox_inches="tight"
)

print(f"Plot written to {OUTPUT_FILE}")
