"""Specify physical pulses independently of the exhaustive C++ propagation."""
from surface import Surface
import sys
def emit(d,r,t):
    g=Surface(d)
    f=2*r*t
    phys=[(m,(f if len(v)==1 else t)) for v,m in g.raw.items() if m]
    eff=g.circuit(f,t)
    print(f"{d},{r},{t}",g.n+1,len(phys),len(eff))
    for m,q in phys+eff: print(m,q)
if __name__=="__main__":
    for instance in sys.argv[1:]:
        d,r,t=instance.split(",")
        emit(int(d),float(r),float(t))
