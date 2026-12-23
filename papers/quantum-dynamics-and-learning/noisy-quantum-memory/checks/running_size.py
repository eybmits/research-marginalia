"""Table 3: smallest memory guaranteed by Theorem 10 (search over B, R and the label size), and storing recent inputs for comparison."""
import math
def window(b,tau,delta,c=1): return b*math.ceil(tau*math.log(2*c/delta))
def running(N,b,tau,delta,c=1):
    best=None
    Bs=sorted({max(1,int(1.12**i)) for i in range(0,260)}); Bs=[B for B in Bs if B<=40*tau]
    for B in Bs:
        R0=max(1,int(tau*math.log(2*c/delta)/B))
        for R in {R0+j for j in range(0,6)}|{max(1,int(R0*1.06**j)) for j in range(1,40)}:
            tail=2*c*math.exp(-R*B/tau)/(-math.expm1(-B/tau))
            if tail>=delta: continue
            eta2=((delta-tail)/R)**2
            for q in range(1,60):
                r=eta2-4.0**-q
                if r<=0: continue
                M=math.ceil(2*math.log(2)*N/r)*q+(B-1)*b+math.ceil(math.log2(B))
                if best is None or M<best[0]: best=(M,B,R,q)
                elif M>1.5*best[0] and 4.0**-q<eta2/50: break
    return best
if __name__=='__main__':
    print('10 qubits, readout weight 1, input 8 bits, extra error 0.1')
    for tau in (10,1e2,1e3,1e4,1e5,1e6,1e8):
        w=window(8,tau,.1); r=running(10,8,tau,.1); print(f'memory time {tau:.0e}: window {w:.3e} bits | running machine {r[0]:.3e} bits (B={r[1]}, R={r[2]}, q={r[3]})')
    a=running(10,8,1e6,.1)[0]; b=running(10,8,1e8,.1)[0]; print('growth exponent between 1e6 and 1e8:',round(math.log(b/a)/math.log(100),3))
    print('dependence on N at memory time 1e8:',[f'{running(N,8,1e8,.1)[0]:.2e}' for N in (10,100,1000)])
