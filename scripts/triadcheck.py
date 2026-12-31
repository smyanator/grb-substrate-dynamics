import sys, math
def load(p):
    rows=[]
    for l in open(p):
        if l[:6] not in ("ATOM  ","HETATM"): continue
        if l[16] not in " A": continue
        rows.append(dict(rn=l[17:20].strip(), ch=l[21], res=l[22:26].strip(),
                         nm=l[12:16].strip(),
                         xyz=(float(l[30:38]),float(l[38:46]),float(l[46:54]))))
    return rows
d=lambda a,b: math.dist(a,b)
for path in sys.argv[1:]:
    rows=load(path)
    print("="*62); print(path)
    sers=[r for r in rows if r['rn']=='SER' and r['nm']=='OG']
    hisN=[r for r in rows if r['rn'] in ('HIS','HIE','HID','HIP') and r['nm'] in ('ND1','NE2')]
    aspO=[r for r in rows if r['rn'] in ('ASP','GLU') and r['nm'] in ('OD1','OD2','OE1','OE2')]
    found=False
    for s in sers:
        for h in hisN:
            ds=d(s['xyz'],h['xyz'])
            if ds>4.0: continue
            other='ND1' if h['nm']=='NE2' else 'NE2'
            o=[r for r in rows if r['ch']==h['ch'] and r['res']==h['res'] and r['nm']==other]
            if not o: continue
            o=o[0]
            near=sorted(((d(o['xyz'],a['xyz']),a) for a in aspO))[:1]
            if not near: continue
            da,a=near[0]
            flag="INTACT" if da<=3.6 else "BROKEN"
            print("  Ser %s%-5s OG -- His %s%-5s %s : %.2f A"%(s['ch'],s['res'],h['ch'],h['res'],h['nm'],ds))
            print("  His %s%-5s %s -- %s %s%-5s %s : %.2f A   <-- %s"%(
                  h['ch'],h['res'],other,a['rn'],a['ch'],a['res'],a['nm'],da,flag))
            found=True
    if not found: print("  no Ser-His pair within 4.0 A anywhere: NO TRIAD")
