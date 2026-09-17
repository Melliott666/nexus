import csv
import statistics

import h5py
import numpy as np


INPUT_FILE = "migdal-toy.next.h5"
OUTPUT_FILE = "migdal-energy-audit.csv"


def decode(value):
    if isinstance(value, bytes):
        return value.decode("utf-8").rstrip("\x00")
    return str(value)


with h5py.File(INPUT_FILE, "r") as data:
    particles = data["MC/particles"][:]
    hits = data["MC/hits"][:]


records = []

for particle in particles:
    event_id = int(particle["event_id"])
    particle_id = int(particle["particle_id"])
    name = decode(particle["particle_name"])

    matching_hits = hits[
        (hits["event_id"] == event_id)
        & (hits["particle_id"] == particle_id)
    ]

    initial_energy_kev = float(particle["kin_energy"]) * 1000.0
    deposited_energy_kev = (
        float(np.sum(matching_hits["energy"])) * 1000.0
    )

    difference_kev = deposited_energy_kev - initial_energy_kev

    initial_position = np.array([
        particle["initial_x"],
        particle["initial_y"],
        particle["initial_z"],
    ], dtype=float)

    final_position = np.array([
        particle["final_x"],
        particle["final_y"],
        particle["final_z"],
    ], dtype=float)

    displacement_um = (
        np.linalg.norm(final_position - initial_position) * 1000.0
    )

    path_length_um = float(particle["length"]) * 1000.0

    records.append({
        "event_id": event_id,
        "particle_id": particle_id,
        "particle_name": name,
        "initial_energy_keV": initial_energy_kev,
        "deposited_energy_keV": deposited_energy_kev,
        "difference_keV": difference_kev,
        "number_of_hits": len(matching_hits),
        "path_length_um": path_length_um,
        "displacement_um": displacement_um,
    })


with open(OUTPUT_FILE, "w", newline="") as output:
    writer = csv.DictWriter(
        output,
        fieldnames=records[0].keys(),
    )
    writer.writeheader()
    writer.writerows(records)


def summarize(name):
    selected = [
        record for record in records
        if record["particle_name"] == name
    ]

    deposits = [
        record["deposited_energy_keV"]
        for record in selected
    ]

    differences = [
        record["difference_keV"]
        for record in selected
    ]

    path_lengths = [
        record["path_length_um"]
        for record in selected
    ]

    displacements = [
        record["displacement_um"]
        for record in selected
    ]

    print()
    print(f"Particle: {name}")
    print(f"  Number of records: {len(selected)}")

    print(
        "  Deposited energy:"
        f" mean={statistics.mean(deposits):.6f} keV,"
        f" min={min(deposits):.6f},"
        f" max={max(deposits):.6f},"
        f" stdev={statistics.pstdev(deposits):.6f}"
    )

    print(
        "  Deposit minus initial:"
        f" mean={statistics.mean(differences):+.6f} keV,"
        f" min={min(differences):+.6f},"
        f" max={max(differences):+.6f},"
        f" stdev={statistics.pstdev(differences):.6f}"
    )

    print(
        "  Geant4 path length:"
        f" mean={statistics.mean(path_lengths):.6f} um"
    )

    print(
        "  Net displacement:"
        f" mean={statistics.mean(displacements):.6f} um"
    )

    violations = sum(
        abs(difference) > 0.001
        for difference in differences
    )

    print(
        "  Events differing from initial energy by more than"
        f" 0.001 keV: {violations}"
    )


names = sorted({
    record["particle_name"]
    for record in records
})

for name in names:
    summarize(name)


print()
print("First five records:")

for record in records[:5]:
    print(
        f'  event={record["event_id"]},'
        f' particle={record["particle_name"]},'
        f' initial={record["initial_energy_keV"]:.6f} keV,'
        f' deposited={record["deposited_energy_keV"]:.6f} keV,'
        f' difference={record["difference_keV"]:+.6f} keV'
    )

print()
print(f"Detailed results written to {OUTPUT_FILE}")
