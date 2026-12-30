"""Read an Ansys thermal result file (.rth) without the Mechanical GUI.

Uses Ansys DPF (ships with Ansys 2025 R2; the Python client is `ansys-dpf-core`).
Prints the stored result sets and the wall temperature range at each one.

Usage (Windows, from the repo root):
    pip install ansys-dpf-core
    python tools/read_thermal_rth.py cad/ansys/_ProjectScratch/Scr2F1E/file.rth

The solver wrote the file in N-mm-s units: lengths in mm, time in s, temperature in degC.
"""
import sys

from ansys.dpf import core as dpf


def main(path):
    dpf.start_local_server()          # finds the Ansys 2025 R2 install (AWP_ROOT252)
    model = dpf.Model(path)

    mesh = model.metadata.meshed_region
    print(f"nodes {mesh.nodes.n_nodes}, elements {mesh.elements.n_elements}")

    times = model.metadata.time_freq_support.time_frequencies.data
    print(f"{len(times)} result sets, t = {times[0]:.1f} ... {times[-1]:.1f} s")

    temp_op = model.results.temperature
    print(f"{'set':>4} {'time_s':>8} {'Tmin_C':>8} {'Tmax_C':>8}")
    for i, t in enumerate(times, start=1):
        field = temp_op(time_scoping=[i]).eval()[0]
        data = field.data
        print(f"{i:4d} {t:8.1f} {data.min():8.2f} {data.max():8.2f}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
