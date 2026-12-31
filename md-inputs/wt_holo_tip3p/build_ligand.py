#!/usr/bin/env python3
"""
build_ligand.py — convert 1IAU chain B (Ac-IEPD-CHO) into the proposal's
Ac-IEPD-NME peptide, and merge it with chain A.

THE CHEMISTRY, stated explicitly so it can be checked:

  1IAU chain B is ACE-ILE-GLU-PRO-ASJ, where ASJ is an aspartyl ALDEHYDE
  (the reactive warhead that covalently traps the catalytic serine).

  ASJ's atoms are:  N  CA  C  O  CB  CG  OD1  OD2
  That is EXACTLY the standard ASP heavy-atom set. In ASJ the C/O pair is
  the aldehyde; in ASP the same C/O pair is the backbone carbonyl. So the
  conversion is:

      ASJ -> ASP            (rename only; no atoms added or removed)
      + NME cap on the ASP C-terminus

  giving ACE-ILE-GLU-PRO-ASP-NME — all standard AMBER ff99SB-ILDN residues,
  exactly as the proposal specifies.

  Capping removes the covalent warhead, which is correct: the proposal
  simulates a substrate-like peptide in the active site, not a covalent
  adduct.

1IAU IS A COVALENT COMPLEX — this drives the NME placement.

  Measured directly from the file:

      ASJ C ... SER195 OG  =  1.47 A     <- a covalent bond
      CA-C-O angle         =  109.9 deg  <- sp3, a tetrahedral hemiacetal

  The aldehyde has been attacked by the catalytic serine. The carbon is
  therefore tetrahedral with substituents CA, O, OG(Ser195) and H.

  Placing the amide nitrogen "opposite the CA/O bisector" — correct for a
  normal sp2 carbonyl — puts it 1.20 A from SER195 OG, i.e. on top of the
  serine. Instead we place it at the FREE tetrahedral vertex, the position
  currently occupied by the aldehyde hydrogen:

      N   = C + 1.33 A * normalise( -(u_CA + u_O + u_OG) )
      CH3 = N + 1.45 A, bent ~120 deg in the amide plane

  This yields N ... SER195 OG = 2.25 A. Tight but non-bonded; energy
  minimisation and equilibration relax it to a normal contact. The final
  distance is reported after EM by prepare_systems.sh.

  Capping removes the covalent warhead by design: these systems simulate a
  substrate-like peptide in the active site, not the covalent adduct that
  1IAU captured.

Usage:
    python3 build_ligand.py --pdb ../../../1iau.pdb --out holo_merged.pdb
"""
import argparse, math, sys

def vsub(a,b): return [a[i]-b[i] for i in range(3)]
def vadd(a,b): return [a[i]+b[i] for i in range(3)]
def vmul(a,s): return [a[i]*s for i in range(3)]
def vlen(a):   return math.sqrt(sum(x*x for x in a))
def vunit(a):
    n = vlen(a)
    if n < 1e-9: raise ValueError("zero-length vector")
    return [x/n for x in a]
def vcross(a,b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

def atom_line(serial, name, resname, chain, resseq, xyz, element):
    # strict PDB column formatting
    # PDB column spec (1-based): 1-6 record, 7-11 serial, 13-16 name, 17 altLoc,
    # 18-20 resName, 22 chainID, 23-26 resSeq, 27 iCode, 31-38 x, 39-46 y, 47-54 z.
    # The altLoc column is easy to omit, which shifts resName and chainID left by
    # one and makes pdb2gmx misread the file. Built explicitly, then asserted.
    nm = f" {name:<3}" if len(name) < 4 else name
    line = (f"ATOM  {serial:5d} {nm:<4}"      # 1-16
            f" "                               # 17 altLoc
            f"{resname:>3}"                    # 18-20
            f" {chain}"                        # 21 blank, 22 chainID
            f"{resseq:4d}"                     # 23-26 resSeq
            f"    "                            # 27 iCode + 28-30 blank
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"  1.00  0.00          {element:>2}")
    assert line[17:20].strip() == resname, f"resName misaligned: {line[17:20]!r}"
    assert line[21] == chain,              f"chainID misaligned: {line[21]!r}"
    assert abs(float(line[30:38]) - xyz[0]) < 1e-3, "x coordinate misaligned"
    return line

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", default="../../../1iau.pdb")
    ap.add_argument("--out", default="holo_merged.pdb")
    ap.add_argument("--chain-a", default="A")
    ap.add_argument("--chain-b", default="B")
    a = ap.parse_args()

    prot, lig = [], []
    for l in open(a.pdb):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        alt = l[16]
        if alt not in (" ", "A"):          # resolve crystallographic disorder
            continue
        ch, resname = l[21], l[17:20].strip()
        if ch == a.chain_a and l.startswith("ATOM"):
            prot.append(l.rstrip("\n"))
        elif ch == a.chain_b and resname != "HOH":
            lig.append(l.rstrip("\n"))

    if not prot: sys.exit(f"no chain {a.chain_a} protein atoms found")
    if not lig:  sys.exit(f"no chain {a.chain_b} ligand atoms found")

    # ---- rebuild the ligand, renaming ASJ -> ASP and renumbering 1..5
    order, seen = [], {}
    for l in lig:
        key = l[22:27].strip()
        if key not in seen:
            seen[key] = len(order) + 1
            order.append(key)

    out_lig, coords = [], {}
    serial = 1
    for l in lig:
        resname = l[17:20].strip()
        key     = l[22:27].strip()
        newnum  = seen[key]
        newname = "ASP" if resname == "ASJ" else resname
        atname  = l[12:16].strip()
        xyz     = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
        elem    = l[76:78].strip() or atname[0]
        if newname == "ASP":
            coords[atname] = xyz
            last_res = newnum
        out_lig.append(atom_line(serial, atname, newname, a.chain_b, newnum, xyz, elem))
        serial += 1

    for req in ("C", "O", "CA"):
        if req not in coords:
            sys.exit(f"ASJ residue is missing atom {req}; cannot build the NME cap")

    # ---- NME cap geometry
    C, O, CA = coords["C"], coords["O"], coords["CA"]
    # locate SER195 OG — the covalently bound catalytic serine
    og = None
    for l in prot:
        if l[22:27].strip() == "195" and l[12:16].strip() == "OG":
            og = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    if og is None:
        sys.exit("SER195 OG not found in chain A — cannot place the NME cap correctly")

    u_ca = vunit(vsub(CA, C))
    u_o  = vunit(vsub(O,  C))
    u_og = vunit(vsub(og, C))
    d_covalent = vlen(vsub(og, C))
    # free tetrahedral vertex: opposite the sum of the other three substituents
    dir_n = vunit(vmul(vadd(vadd(u_ca, u_o), u_og), -1.0))
    N   = vadd(C, vmul(dir_n, 1.33))                  # peptide C–N bond

    # CH3 at ~120 deg from C, in the amide plane
    # CH3 sits at ~120 deg from C about N. The rotation about the C-N axis is
    # free, so scan it and choose the rotamer with the greatest clearance
    # rather than accepting an arbitrary one.
    perp0 = vunit(vcross(dir_n, u_o if abs(sum(dir_n[i]*u_o[i] for i in range(3))) < 0.95
                         else u_ca))
    perp1 = vunit(vcross(dir_n, perp0))
    ang = math.radians(120.0)
    ref_xyz = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in prot]
    ref_xyz += [(float(l[30:38]), float(l[38:46]), float(l[46:54]))
                for l in out_lig if l[22:26].strip() != str(last_res)]

    best = (None, -1.0, None)
    for deg in range(0, 360, 5):
        t = math.radians(deg)
        radial = vadd(vmul(perp0, math.cos(t)), vmul(perp1, math.sin(t)))
        d = vunit(vadd(vmul(dir_n, math.cos(math.pi - ang)),
                       vmul(radial, math.sin(math.pi - ang))))
        cand = vadd(N, vmul(d, 1.45))
        clear = min(vlen(vsub(list(q), cand)) for q in ref_xyz)
        if clear > best[1]:
            best = (cand, clear, deg)
    CH3, ch3_clearance, ch3_deg = best

    nme_num = last_res + 1
    out_lig.append(atom_line(serial,   "N",   "NME", a.chain_b, nme_num, N,   "N")); serial += 1
    out_lig.append(atom_line(serial,   "CH3", "NME", a.chain_b, nme_num, CH3, "C")); serial += 1

    # ---- sanity checks before writing
    d_cn = vlen(vsub(N, C)); d_nc = vlen(vsub(CH3, N))
    problems = []
    if not (1.25 <= d_cn <= 1.45): problems.append(f"C–N bond {d_cn:.2f} A out of range")
    if not (1.35 <= d_nc <= 1.60): problems.append(f"N–CH3 bond {d_nc:.2f} A out of range")
    # clash check, excluding legitimately bonded partners
    prot_xyz = [((float(l[30:38]), float(l[38:46]), float(l[46:54])),
                 f"{l[17:20].strip()}{l[22:27].strip()}:{l[12:16].strip()}") for l in prot]
    # exclude the residue the cap is bonded to — 1-2 and 1-3 contacts are not clashes
    lig_xyz  = [(float(l[30:38]), float(l[38:46]), float(l[46:54]))
                for l in out_lig[:-2] if l[22:26].strip() != str(last_res)]
    warnings = []
    for nm, pt, bonded_to in (("N", N, C), ("CH3", CH3, N)):
        cands = [(vlen(vsub(list(q), pt)), lab) for q, lab in prot_xyz]
        cands += [(vlen(vsub(list(q), pt)), "ligand") for q in lig_xyz]
        cands = [c for c in cands if c[0] > 0.01]
        worst, who = min(cands)
        if worst < 1.5:
            problems.append(f"NME {nm} clashes with {who}: {worst:.2f} A")
        elif worst < 2.4:
            warnings.append(f"NME {nm} is {worst:.2f} A from {who} — tight, EM will relax it")
    if problems:
        sys.exit("GEOMETRY CHECK FAILED:\n  " + "\n  ".join(problems))

    with open(a.out, "w") as fh:
        fh.write("REMARK  Built by build_ligand.py from 1IAU\n")
        fh.write("REMARK  chain B: ACE-ILE-GLU-PRO-ASP-NME (ASJ aldehyde -> ASP + NME cap)\n")
        for l in prot: fh.write(l + "\n")
        fh.write("TER\n")
        for l in out_lig: fh.write(l + "\n")
        fh.write("TER\nEND\n")

    print(f"  chain A protein atoms : {len(prot)}")
    print(f"  ligand residues       : {' '.join(order)} -> ACE ILE GLU PRO ASP NME")
    print(f"  ligand atoms written  : {len(out_lig)}")
    print(f"  NME C–N bond          : {d_cn:.3f} A")
    print(f"  NME N–CH3 bond        : {d_nc:.3f} A")
    print(f"  ASJ C...SER195 OG     : {d_covalent:.2f} A  (covalent adduct in the crystal)")
    print(f"  NME N...SER195 OG     : {vlen(vsub(og, N)):.2f} A  (after capping, non-bonded)")
    print(f"  CH3 rotamer chosen    : {ch3_deg} deg about C-N, clearance {ch3_clearance:.2f} A")
    for w in warnings:
        print(f"  NOTE                  : {w}")
    print(f"  geometry checks       : PASS")
    print(f"  written               : {a.out}")

if __name__ == "__main__":
    main()
