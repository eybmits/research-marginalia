"""Integer certificate for the fixed-angle surface-code separation.
Use Python 3 and NumPy with assertions on. All acceptance tests use integers
or Fraction. The last displayed decimals are informational only.
"""
from fractions import Fraction as F
from math import factorial, isqrt
import numpy as np
from transfer import ingredients, geom

Q=2**22             # local Kraus matrix scale
P=2**32             # tabulation scale
D=9*10**18
assert 2*64*(26*Q)**2 < D < 2**63-1

def sincos(k):
    # Approximate 25 sin(k/250), 25 cos(k/250) to within 1/P.
    # Taylor polynomial through degree 28. Lagrange remainder < 1/(2P).
    x=F(int(k),250)
    assert abs(x)<=4 and 25*4**29*2*P<factorial(29)
    term=F(25)
    s=F(0);c=term
    for j in range(1,29):
        term*=x/j
        if j%2: s+=(-1)**(j//2)*term
        else: c+=(-1)**(j//2)*term
    return round(s*P),round(c*P)

def cell_fixed(which):
    h,e=ingredients(which)
    h=(h[0]*10+h[1]*7).astype(np.int32)
    e=(e[0]*10+e[1]*7).astype(np.int32)
    # 25 sin(h/250) exp(i e/250), using sine and cosine addition.
    hp=h+e;hm=h-e
    lim=int(max(np.max(abs(hp)),np.max(abs(hm))))
    assert lim<=1000
    table=np.array([sincos(i) for i in range(-lim,lim+1)],dtype=np.int64)
    re=table[lim+hp,0]+table[lim+hm,0]
    im=table[lim+hm,1]-table[lim+hp,1]
    na,nb,ng,ne,nprev=e.shape
    nr=1 if which=='right' else 4
    def output(a):
        b=a.transpose(0,1,3,4,2).reshape(na,nb,ne,nprev,nr,ng//nr).sum(axis=-1)
        den=2*(P//Q)*ng
        ans=(b+den//2)//den
        assert np.max(abs(ans))<26*Q
        return ans
    a=output(re)
    b=output(im)
    # Each REAL component has error <=1/P+1/(2Q), hence each COMPLEX
    # entry has error <1/Q. No factor nr is missing in the average.
    assert 2*(F(1,P)+F(1,2*Q))**2<F(1,Q)**2
    def prod(x,y):
        return np.einsum("abepu,abeqv->apqbuv",x,y,optimize=False).reshape(na*nprev**2,nb*nr**2)
    assert ne<=64
    real=prod(a,a)+prod(b,b)
    imag=prod(b,a)-prod(a,b)
    # Integer Gram numerator, common positive denominator.
    # Element error <=51/(Q nb). Conjugation under simultaneous spin reversal
    # is unnecessary: both center sines change sign and all other phases agree.
    return real.astype(object),imag.astype(object),Q**2*ne*nb

def sq(x,y):
    return sum(int(a)**2+int(b)**2 for a,b in zip(x.flat,y.flat))
def multiply(A,B,x,y):
    return A@x-B@y,A@y+B@x

def sector(left,mid,right,sgn):
    # first 64 indices as representatives of index pairs i <-> 127-i
    d=64
    a,b,u=left
    l=a[0,:d]+sgn*a[1,:d]; m=b[0,:d]+sgn*b[1,:d]
    a,b,v=mid
    A=a[:d,:d]+sgn*a[:d,:d-1:-1]
    B=b[:d,:d]+sgn*b[:d,:d-1:-1]
    a,b,w=right
    x=a[:d,0]+sgn*a[:d,1]; y=b[:d,0]+sgn*b[:d,1]
    s=sq(x,y)
    # 7 squared norms, all rational. vhat denotes the normalized right vector.
    nl=F(sq(l,m),u*u)
    nr=F(s,w*w)
    nt=F(sq(A,B),v*v)
    lt=F(sq(*multiply(l[None,:],m[None,:],x,y)),u*u*s)
    a,b=multiply(A,B,x,y)
    a1=F(sq(a,b),s*v*v)
    a2=F(sq(*multiply(A.T,-B.T,x,y)),s*v*v)
    f=F(sq(*multiply(x[None,:],-y[None,:],a,b)),s*s*v*v)
    return dict(l=nl,r=nr,T=nt,lv=lt,vtv=f,PTv=a1-f,vTP=a2-f,PTP=nt-a1-a2+f)

def certify_cap(right):
    from transfer import configs
    x,y,w=right
    x=x[:64,0]-x[:64,1]; y=y[:64,0]-y[:64,1]
    # g=E_p exp(2 i t (s-s')p) sin(4 t r+2 phi sum(p)).
    # Build 25 g using integer arithmetic, scale 8P.
    a=[];b=[];u=configs(2)
    for r in configs(3)[:4,0]:
        for s in u:
            for sp in u:
                v=z=0
                for p in u:
                    H=40*int(r)+14*int(p.sum())
                    E=20*int((s-sp)@p)
                    si,ci=sincos(H+E);sj,cj=sincos(H-E)
                    v+=si+sj;z+=cj-ci
                a.append(v);b.append(z)
    a=np.array(a,dtype=object);b=np.array(b,dtype=object)
    norm=sq(x,y);q=sq(a,b)
    proj=sq(*multiply(x[None,:],-y[None,:],a,b))
    # |<v,g>|>1.2, ||Pg||<.04 before perturbation.
    assert F(proj,norm*(25*8*P)**2)>F('1.2')**2
    assert F(norm*q-proj,norm*(25*8*P)**2)<F('.04')**2
    # Error in g-norm <=8 sqrt(2)/(25P), error in unit vector
    # <=2/(4000*54), and ||g||<=8. Thus exact ratio <.04.
    assert F(16,25*P)+F(4*8,4000*54)<F(1,1000)
    assert F('.041')/F('1.199')<F('.04')
    # K=C sin(4t) E sin²(2t xi) /(4 t^4).  E xi²=8.49.
    t=F('.04')
    coslo=lambda x:1-x*x/2
    assert coslo(4*t)**2*coslo(F('.056'))**4>F('.9')
    assert 4*t-(4*t)**3/6>F('.15')
    assert (1-(2*t*5)**2/6)**2 * (2*t)**2 * 8 > F('.045')
    C0=F('.9')*F('.15')*F('.045')/(4*t**4)
    assert C0*F('1.199')>500
    assert F('.05')+F('.5')*F('.04')<F('.02')*F('6.68')
    assert F('6.68')/F('6.74')*500*(F('.61')-F('.7')*F('.02'))>290
    assert F('.81')*8*3*18**2<6400
    base=F('6.74')**2/F('7.7')
    assert 290**2*t*t*F(27,8)/(4*6400*F('1.11')*base**2)>F(1,2500)
    print("Two-center terminal checks passed for d=4k+1, k>=3.")


def certify():
    assert __debug__,"Run Python without -O."
    L,T,R=[cell_fixed(z) for z in ('left','bulk','right')]
    # Entrywise error <=51/(Q nb) for unprojected matrices, where nb
    # is the number of outgoing external strings. After +/- restriction,
    # use Frobenius bounds on the vector/matrix perturbations.
    dl=F(8*2*51,Q*8)
    dr=F(8*2*51,Q*2)
    dt=F(64*2*51,Q*8)
    assert max(dl,dr,dt)<F(1,4000)
    # Both right-vector norms >54, T norm <8, l norm <1.
    # d_v <=2 d_r/54; d_P <=2 d_v. By telescoping, all displayed
    # norm inequalities (incl. PTP) change by < 0.001.
    dv=2*dr/54
    assert max(dt+4*8*dv,dl+dv,dr)<F(1,1000)
    for sgn,ranges in [(1,dict(l=(0,810),r=(54000,57000),T=(0,7700))),
            (-1,dict(l=(0,700),r=(54000,55000),T=(0,8000),lv=(610,700),
                     vtv=(6800,7000),PTv=(0,50),vTP=(0,3000),PTP=(0,500)))]:
        vals=sector(L,T,R,sgn)
        print("sector",sgn,"(display only)")
        for key,(a,b) in ranges.items():
            f=vals[key]
            assert f>=0 and f<F(b-1,1000)**2
            assert a==0 or f>F(a+1,1000)**2
            print(f"  {key:>4s}  {float(f)**.5:.9f}    proved between {a}/1000 and {b}/1000")
    eta=F(1,50)
    gamma=F('6.8')-3*eta
    assert F('.05')+F('.5')*eta < gamma*eta
    assert 54*(F('.61')-F('.70')*eta)>32
    assert F('.81')*57<47
    # Protected walk tilt. Vertices other than L are substochastic.
    z,h=F(27,8),F(7,25)
    H,Fd=F(2,25),F(7,125)
    g=Fd*(z+1/z)
    initial=H*z*z+Fd*z
    assert initial<F('1.11')
    assert H*(z*z+1/z**2)+g*h<1
    assert H*z*z+Fd*(1/z+h*z)<1
    assert H/z**2+Fd*(z+h/z)<1
    assert g*(1+1/h)<1
    base=gamma**2/F('7.7')
    ratio=base*z**4/625
    pref=F(32*32,4*47)/(F('1.11')*z*base**2)
    assert pref>F(1,25) and ratio>F('1.22')
    certify_cap(R)
    print("All rational inequalities passed, prefactor >",1/25,"growth per k >",1.22)
    print("Data angles phi=7/250 theta=1/25. d=4k-1, k>=3.")
if __name__=="__main__":certify()
