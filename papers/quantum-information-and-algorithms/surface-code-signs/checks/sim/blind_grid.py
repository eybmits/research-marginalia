"""One-shot idle, expected over independent uniform offsets and Z faults."""
for p,t in [(.028,.04),(.04,.04),(.05,.01),(.04,0.)]:
    for s,b,c in [(0,0,0),(.1,0,0),(.25,0,0),(.5,0,0),(1.,0,0),(.25,.001,.001),(.5,.001,.001)]:
        for x in [0,1]:
            print(7,p,t,s,x,b,c)
