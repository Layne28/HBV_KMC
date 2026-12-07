"""Bond stretch, binding angle and dihedral energies of a restart snapshot,
computed term by term as in System::compute_energy:

  stretch  (per halfedge, x 1/2):  1/2 epsilon (l - l0)^2, l0 -> l0h for holo dimers
  dihedral (per halfedge, x 1/2):  System::bend_energy; kappa (1 - cos(theta - theta0)),
           x 1000 for a concave dihedral, kappa (1 - n.n') when theta0 <= 0; 0 unless the
           halfedge and its opposite both have a next and a previous contact
  angle    (per contact h -> next): System::dimer_bend_energy; 1/2 kappaPhi (phi - phi0)^2,
           kappaPhi / 5 if h has no previous contact and phi < phi0

The functions take a snapshot from strain_analysis.load_snapshot plus `nxt` / `prv`
arrays, so a removal can be evaluated by clearing contacts and masking halfedges.
"""
import numpy as np

from strain_analysis import angle_type, dihedral_type, preferred_values, read_params


class Model:
    def __init__(self, infile):
        p = read_params(infile)
        self.l0, self.l0h, self.phi0, self.theta0 = preferred_values(p)
        self.theta0 = self.theta0.copy()
        self.theta0[3] = 0.0  # System.cpp: theta0[3] = 0
        self.eps = float(p.get("epsilon0", 1))
        self.kappa = float(p.get("kappa0", 1))
        self.kphi = float(p.get("kappaPhi0", 1))
        self.dgintra = {"AB": float(p.get("dgintraAB", 0)), "CD": float(p.get("dgintraCD", 0))}
        mucd = float(p.get("muCD", 0))
        self.mu = np.array([mucd, mucd + float(p.get("dmu", 0)), mucd + float(p.get("dmu", 0)), mucd])  # System.cpp
        self.atype = np.array([[angle_type(a, b) for b in range(4)] for a in range(4)])


def binding_table(parameters_run_out):
    """find_dg(type, nexttype) from the 'half_edge i -> j : x kT' lines of parameters_run.out."""
    gb = np.zeros((4, 4))
    seen = 0
    for line in open(parameters_run_out):
        t = line.split()
        if len(t) >= 5 and t[0] == "half_edge" and t[2] == "->":
            if seen < 16:
                gb[int(t[1]), int(t[3])] = float(t[5])
            seen += 1
    return gb


def prepare(s, m):
    """Quantities that do not change when halfedges are removed."""
    X, vin, vout, typ = s["X"], s["vin"], s["vout"], s["type"]
    vec = X[vout] - X[vin]
    length = np.linalg.norm(vec, axis=1)
    leq = np.where(s["holo"], m.l0h[typ], m.l0[typ])
    s["vec"], s["len"] = vec, length
    s["stretch_he"] = 0.5 * m.eps * (length - leq) ** 2
    # dihedral type of every halfedge with complete faces on both sides (fixed
    # as long as those faces survive)
    nxt, prv, op = s["nxt"], s["prv"], s["op"]
    dt = np.full(len(typ), -1)
    for h in range(len(typ)):
        o = op[h]
        if min(nxt[h], prv[h], nxt[o], prv[o]) >= 0:
            dt[h] = dihedral_type(typ[h], typ[nxt[h]], typ[prv[h]], typ[o], typ[nxt[o]], typ[prv[o]])
    s["dtype"] = dt
    return s


def energies(s, m, nxt, prv, alive):
    """(stretch, angle, dihedral) of the halfedges in `alive` with contacts nxt/prv."""
    X, vec, length, typ, op, vin = s["X"], s["vec"], s["len"], s["type"], s["op"], s["vin"]
    e_s = 0.5 * s["stretch_he"][alive].sum()

    h = np.where(alive & (nxt >= 0))[0]
    e_a = 0.0
    if len(h):
        n = nxt[h]
        c = np.einsum("ij,ij->i", -vec[h], vec[n]) / (length[h] * length[n])
        phi = np.arccos(np.clip(c, -1.0, 1.0))
        phi0 = m.phi0[m.atype[typ[h], typ[n]]]
        k = np.where((prv[h] == -1) & (phi < phi0), m.kphi / 5, m.kphi)
        e_a = float(np.sum(0.5 * k * (phi - phi0) ** 2))

    o = op
    ok = alive & (nxt >= 0) & (prv >= 0)
    ok &= np.where(ok, (nxt[np.where(ok, o, 0)] >= 0) & (prv[np.where(ok, o, 0)] >= 0), False)
    h = np.where(ok)[0]
    e_d = 0.0
    if len(h):
        oh = o[h]

        def normal(x):
            nv = np.cross(vec[x], vec[nxt[x]])
            return nv / np.linalg.norm(nv, axis=1)[:, None]

        nh, no = normal(h), normal(oh)
        ndot = np.einsum("ij,ij->i", no, nh)
        theta = np.where(ndot >= 1, 0.0, np.arccos(np.clip(ndot, -1.0, 1.0)))
        t = s["dtype"][h]
        th0 = m.theta0[t]
        temp = X[vin[prv[oh]]] - X[vin[prv[h]]]
        concave = np.einsum("ij,ij->i", temp, nh) > 0
        e = np.where(th0 > 0,
                     np.where(concave, 1000 * m.kappa * (1 - np.cos(-theta - th0)), m.kappa * (1 - np.cos(theta - th0))),
                     m.kappa * (1 - ndot))
        e_d = 0.5 * float(np.sum(e))
    return e_s, e_a, e_d


def bind_energy(gb, typ, nxt, alive):
    h = np.where(alive & (nxt >= 0))[0]
    return float(gb[typ[h], typ[nxt[h]]].sum())
