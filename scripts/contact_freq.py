#!/usr/bin/env python3
"""Per-residue substrate contact frequency from `gmx select -oi` output.

    python3 contact_freq.py solute.pdb contacts.dat out.csv [first_ns]

gmx select -oi writes one line per frame:  <time> <count> <atom indices...>
Indices are 1-based and match the ATOM serials in solute.pdb.
Output: resid,insertion_code,resname,frames_in_contact,frames_total,contact_frequency
Residues are keyed on number AND insertion code: chymotrypsin numbering repeats a
number at 36A, 36B, 145A, 172A, 184A and 188A, and keying on the number alone
silently merges those residues with their unlettered namesakes.
"""
import sys, collections

pdb, dat, out = sys.argv[1], sys.argv[2], sys.argv[3]
first_ns = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0

# atom serial -> (resid, resname). Columns are fixed-width per the PDB spec.
atom2res, order = {}, []
with open(pdb) as fh:
    for line in fh:
        if line.startswith(("ATOM", "HETATM")):
            serial = int(line[6:11])
            resname = line[17:20].strip()
            resid = int(line[22:26])
            icode = line[26].strip()
            key = (resid, icode, resname)
            atom2res[serial] = key
            if key not in order:
                order.append(key)

hits, nframes = collections.Counter(), 0
with open(dat) as fh:
    for line in fh:
        line = line.strip()
        if not line or line.startswith(("#", "@")):
            continue
        f = line.split()
        t = float(f[0])
        if t < first_ns:
            continue
        nframes += 1
        # count each residue at most once per frame
        seen = {atom2res[int(i)] for i in f[2:] if int(i) in atom2res}
        hits.update(seen)

if nframes == 0:
    sys.exit("no frames at or after %g; check the time units of %s" % (first_ns, dat))

with open(out, "w") as fh:
    fh.write("resid,insertion_code,resname,frames_in_contact,frames_total,contact_frequency\n")
    for key in order:
        n = hits.get(key, 0)
        if n:
            fh.write("%d,%s,%s,%d,%d,%.6f\n"
                     % (key[0], key[1], key[2], n, nframes, n / nframes))

print("frames counted: %d" % nframes)
print("residues contacting substrate in >=1 frame: %d" % sum(1 for k in order if hits.get(k)))
print("residues in contact in >=50%% of frames: %d"
      % sum(1 for k in order if hits.get(k, 0) / nframes >= 0.5))
