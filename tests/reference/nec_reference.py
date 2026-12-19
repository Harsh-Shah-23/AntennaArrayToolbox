"""Generate independent NEC2 reference data (PyNEC 2.4.1, NEC2++) for the ESPAR impedance/pattern validation.
Run:  pip install PyNEC numpy ; python nec_reference.py        (writes the CSV files next to this script)
Geometry: z-directed wires, centre-fed (voltage source of 1 V on the centre segment), free space, 2.4 GHz.
Network port impedance: each port is excited in turn, all other centre segments are shorted; Z = inv(Y)."""
import os
import numpy as np
from PyNEC import nec_context

C0 = 299792458.0
F = 2.4e9
LAM = C0 / F
HERE = os.path.dirname(os.path.abspath(__file__))


def build(pos, L, a, nseg, loads=None):
    nec = nec_context()
    geo = nec.get_geometry()
    for i, (x, y) in enumerate(pos):
        geo.wire(i + 1, nseg, x*LAM, y*LAM, -L*LAM/2, x*LAM, y*LAM, L*LAM/2, a*LAM, 1.0, 1.0)
    nec.geometry_complete(0)
    if loads:
        for tag, X in loads.items():
            nec.ld_card(4, tag, nseg//2 + 1, nseg//2 + 1, 0.0, X, 0.0)
    return nec


def port_z(pos, L, a, nseg):
    P = len(pos)
    Y = np.zeros((P, P), complex)
    for j in range(P):
        nec = build(pos, L, a, nseg)
        nec.ex_card(0, j + 1, nseg//2 + 1, 0, 1.0, 0, 0, 0, 0, 0)
        nec.fr_card(0, 1, F/1e6, 0)
        nec.xq_card(0)
        cur = np.array(nec.get_structure_currents(0).get_current())
        for i in range(P):
            Y[i, j] = cur[i*nseg + nseg//2]
    return np.linalg.inv(Y)


def loaded_ring(pos, L, a, nseg, X):
    nec = build(pos, L, a, nseg, loads={i + 2: x for i, x in enumerate(X)})
    nec.ex_card(0, 1, nseg//2 + 1, 0, 1.0, 0, 0, 0, 0, 0)
    nec.fr_card(0, 1, F/1e6, 0)
    nec.rp_card(0, 1, 360, 0, 0, 0, 0, 90.0, -180.0, 0.0, 1.0, 0.0, 0.0)
    rp = nec.get_radiation_pattern(0)
    gain = np.array(rp.get_gain()).reshape(-1)
    nec.xq_card(0)
    sc = nec.get_structure_currents(0)
    cur = np.array(sc.get_current())
    Iin = cur[nseg//2]
    return gain, 1.0 / Iin


def ring_pos(npar, r):
    return [(0.0, 0.0)] + [(r*np.cos(2*np.pi*k/npar), r*np.sin(2*np.pi*k/npar)) for k in range(npar)]


if __name__ == "__main__":
    with open(os.path.join(HERE, "nec_dipole_z.csv"), "w") as fh:
        fh.write("L_lambda,a_lambda,nseg,re,im\n")
        for L, a in [(0.46, 0.004), (0.47, 0.004), (0.48, 0.004), (0.50, 0.004), (0.48, 0.001), (0.50, 0.001)]:
            for ns in (11, 21, 41, 81):
                z = port_z([(0, 0)], L, a, ns)[0, 0]
                fh.write(f"{L},{a},{ns},{z.real:.6f},{z.imag:.6f}\n")
    with open(os.path.join(HERE, "nec_two_dipole_z.csv"), "w") as fh:
        fh.write("L_lambda,a_lambda,d_lambda,nseg,z11_re,z11_im,z12_re,z12_im\n")
        for d in (0.25, 0.5, 0.75):
            for ns in (11, 21, 41, 81):
                Z = port_z([(0, 0), (d, 0)], 0.5, 0.001, ns)
                fh.write(f"0.5,0.001,{d},{ns},{Z[0,0].real:.6f},{Z[0,0].imag:.6f},{Z[0,1].real:.6f},{Z[0,1].imag:.6f}\n")
    pos = ring_pos(6, 0.25)
    for ns in (21, 41):
        Z = port_z(pos, 0.48, 0.004, ns)
        np.savetxt(os.path.join(HERE, f"nec_ring_z_nseg{ns}.csv"), np.column_stack([Z.real.reshape(-1), Z.imag.reshape(-1)]), delimiter=",", header="re,im (row-major 7x7, L=0.48 a=0.004 r=0.25 six parasitic)", comments="")
    for name, X in [("zero", [0]*6), ("steer", [-143, 200, 200, -29, 200, 200])]:
        g, zin = loaded_ring(pos, 0.48, 0.004, 41, X)
        np.savetxt(os.path.join(HERE, f"nec_ring_pattern_{name}.csv"), np.column_stack([np.arange(-180, 180), g]), delimiter=",", header=f"phi_deg,gain_dBi (NEC, theta=90, loads X={X}); Zin={zin.real:.4f}{zin.imag:+.4f}j", comments="")
    print("done")
