# collect c4s outputs (r24_*.out, r28_*.out in given dirs) into a table (fractions of node RHS)
import sys, glob, re, os
rows=[]
for d in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(d,"r2[48]_*.out"))):
        t=open(f).read()
        R=re.search(r"^RAW (.*)$",t,re.M); R3=re.search(r"^RAW3 (.*)$",t,re.M); P=re.search(r"PLIM=(\d+)",t)
        if not R: continue
        v=R.group(1).split(); m=int(v[0]); x=[float(z) for z in v[1:]]
        pot=(11/12)*(m**3/4e8-1/20000); rhs=pot/80
        r=[z/rhs for z in x]
        k3=None
        if R3:
            w=R3.group(1).split(); k3=int(w[1]); a3=float(w[2])/rhs; b3=float(w[3])/rhs
        else: a3=b3=float('nan')
        rows.append((m,int(P.group(1)).bit_length()-1,r,k3,a3,b3,f))
print("m  PLIM | A(all d>H, p<=H)  C3sieved  C4 | C4a_S1 C4b_S1 | C4a_S2 C4b_S2 | C4a_S3 C4b_S3 (K3) | degen-C4 | EST(unsieved->C4b) | U1 U2 NOHIT2")
for m,pl,r,k3,a3,b3,f in sorted(rows):
    print("%4d 2^%d | %.5f %.5f %.5f | %.5f %.5f | %.5f %.5f | %.5f %.5f (%s) | %.5f | %.5f | %.5f %.2e %.2e"%(m,pl,r[0],r[1],r[2],r[3],r[4],r[5],r[6],a3,b3,k3,r[14],r[8],r[9],r[10],r[11]))
