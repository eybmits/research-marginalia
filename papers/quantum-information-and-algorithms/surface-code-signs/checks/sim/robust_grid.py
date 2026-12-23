"""Emit prespecified comparison settings for walsh.cpp. No samples fitted."""
import sys
def emit(mode="main"):
    if mode=="main":
        for d in (3,5,7):
            for phi,theta in [(.028,.04),(.04,.04),(.05,.01),(.04,.005),(.04,0.),(.08,.08),(.10,.1)]:
                for pattern in (0,1):
                    print(d,phi,theta,0,0,pattern,0,0)
        for t in (0.0001,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1):
            for frame in (0,1):
                print(7,.028,.04,0,0,frame,t,0)
            print(7,.028,.04,0,0,1,0,t)
            print(7,.028,.04,0,0,1,.001,t)
    if mode=="spread":
        for seed in range(7301,7317):
            for spread in (.05,.1,.25,.5,1.):
                for frame in (0,1):
                    print(7,.028,.04,spread,seed,frame,0,0)
        for seed in range(7301,7365):
            print(7,.028,.04,0,seed,2,0,0)
    if mode=="ratio":
        for t in (.02,.04,.08,.12):
            for r in (.02,.05,.1,.2,.3,.35,.4,.5,.75,1,1.25,1.5,2.,2.5):
                for frame in (0,1):
                    print(7,round(2*r*t,8),t,0,0,frame,0,0)
    if mode=="dephase":
        for t in (.01,.02,.04,.08):
            for bg in (.0001,.0005,.001,.005,.01):
                for frame in (0,1):
                    print(7,round(.7*t,8),t,0,0,frame,bg,0)
                for c in (.0001,.0005,.001):
                    print(7,round(.7*t,8),t,0,0,1,bg,c)
if __name__=="__main__":
    emit(*sys.argv[1:])
