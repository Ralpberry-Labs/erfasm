#!/usr/bin/env python3
"""Run the generated programs in a plain Python emulator and compare with stock ERFA.  Needs pyerfa, and `make tables` first."""
import numpy as np, erfa, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf
B=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../build/')
from gen_tables import END, FLUSH2, FLUSH4, S2, S2C, S4C, S8C, L2, PAIRS
def run(z,ph):
    P=np.zeros(int(z['np_']),complex); P[:4]=1; P[4:4+len(ph)]=ph; d=4+len(ph); c=z['code'].astype(int); K=z['K']; i=k=0; acc=np.zeros((4,2)); out=[]
    while c[i]!=END:
        op,g=c[i:i+2]; assert i%8==0 and not c[i+2:i+8].any(); i+=8
        if op in(FLUSH2,FLUSH4): assert op==FLUSH4 or not acc[2:].any(); out.append(acc); acc=np.zeros((4,2)); continue
        conj=op in(S2C,S4C,S8C); w=PAIRS[op-conj]
        for _ in range(g):
            if op<L2: j=c[i:i+5]//16; assert not c[i+5:i+8].any() and j.max()<d; i+=8; b=P[j[0]]; X=P[j[1:]]*(np.conj(b) if conj else b); P[d:d+4]=X; d+=4   # parents come from earlier groups
            else: X=P[c[i:i+4]//16]; i+=4
            V=np.stack([X.real,X.imag],1); acc[:w]+=(K[k:k+8*w].reshape(w,4,2)*V).sum(1); k+=8*w
        i+=-i%8
    assert k==len(K) and d==len(P); return out
def turn(x): c,s_=mp.cos(x),mp.sin(x); return complex(c,s_)
def args(z,t):
    out=[]; t=mpf(t)
    for g in z['args'].reshape(-1,10,4):
        for c4,c3,c2,c1l,c0,c1,inv,qh,ql,rad in g.T:
            x=(((mpf(c4)*t+mpf(c3))*t+mpf(c2))*t+mpf(c1l)+mpf(c1))*t+mpf(c0); out.append(turn(x*mpf(rad)))
    return np.array(out)
D2=4.848136811095359935899141e-6; J=2451545.0; L=lambda n:np.load(B+n+'.npz')
def show(n,mine,ref): print('%-7s'%n,'max |difference| from stock ERFA: %.2e   (value size %.1e)'%(np.max(np.abs(np.array(mine)-np.array(ref))),np.max(np.abs(ref))))
days=[-30000.3,-5123.7,0.1,9500.25,20000.6]; y6=[]
for n in('nut00a','nut00b','nut80'):
    z=L(n); m=[]; r=[]
    for d in days:
        t=d/36525; o=run(z,args(z,t)); r.append(getattr(erfa,n)(J,d))
        if n=='nut00a': dp=o[0][0,1]+o[0][1,0]+t*o[1][0,1]+o[2][0,1]+o[2][1,0]; de=o[0][0,0]+o[0][1,1]+t*o[1][0,0]+o[2][0,0]+o[2][1,1]; u=D2/1e7; e=(0,0)
        elif n=='nut00b': dp=o[0][0,1]+o[0][1,0]+t*o[1][0,1]; de=o[0][0,0]+o[0][1,1]+t*o[1][0,0]; u=D2/1e7; e=(-.135e-3*D2,.388e-3*D2)
        else: dp=o[0][0,1]+t*o[1][0,1]; de=o[0][0,0]+t*o[1][0,0]; u=D2/1e4; e=(0,0)
        m.append((dp*u+e[0],de*u+e[1]))
    show(n,m,r)
z=L('xy06'); m=[]; r=[]; PX=[-0.016617,2004.191898,-0.4297829,-0.19861834,0.000007578,0.0000059285]; PY=[-0.006951,-0.025896,-22.4072747,0.00190059,0.001112526,0.0000001358]
for d in days:
    t=d/36525; o=run(z,args(z,t)); X=sum(c*t**i for i,c in enumerate(PX))+sum((o[p][0,1]+o[p][1,0])*t**p for p in range(5))/1e6; Y=sum(c*t**i for i,c in enumerate(PY))+sum((o[p][0,0]+o[p][1,1])*t**p for p in range(5))/1e6
    m.append((X*D2,Y*D2)); r.append(erfa.xy06(J,d))
show('xy06',m,r)
for n in('s06','s00'):
    z=L(n); m=[]; r=[]
    for d in days: t=d/36525; o=run(z,args(z,t)); w=[o[0][0].sum()]+[o[1][j].sum() for j in range(4)]+[0]; m.append(sum((z['sp'][i]+w[i])*t**i for i in range(6))*D2-1e-4*1e-5/2); r.append(getattr(erfa,n)(J,d,1e-4,1e-5))
    show(n,m,r)
def freq(z,t): return np.array([turn((mpf(h)+mpf(l))*mpf(t)) for g in z['freq'].reshape(-1,2,4) for h,l in g.T])
z=L('epv00'); m=[]; r=[]; R=np.array([[1,0.000000211284,-0.000000091603],[-0.000000230286,0.917482137087,-0.397776982902],[0,0.397776982902,0.917482137087]])
for d in days:
    t=d/365.25; o=run(z,freq(z,t)); S=[]
    for b in(0,6):
        q=[np.array([[o[b+2*p][0].sum(),o[b+2*p][2].sum(),o[b+2*p+1][0].sum()],[o[b+2*p][1].sum(),o[b+2*p][3].sum(),o[b+2*p+1][1].sum()]]) for p in range(3)]
        S.append((q[0][0]+t*q[1][0]+t*t*q[2][0],(q[0][1]+q[1][0]+t*q[1][1]+2*t*q[2][0]+t*t*q[2][1])/365.25))
    h=(R@S[0][0],R@S[0][1]); b=(R@(S[0][0]+S[1][0]),R@(S[0][1]+S[1][1])); m.append([*h[0],*h[1],*b[0],*b[1]]); H,Bc=erfa.epv00(J,d); r.append([*H['p'],*H['v'],*Bc['p'],*Bc['v']])
show('epv00',m,r)
z=L('dtdb'); m=[]; r=[]
for d in days: t=d/365250; o=run(z,freq(z,t)); s=[o[0][0].sum(),o[1][0].sum(),o[2][0].sum(),o[3][0].sum(),o[3][1].sum()]; m.append(sum(s[i]*t**i for i in range(5))+0.03638e-6*t*t); r.append(erfa.dtdb(J,d,0.,0.,0.,0.))
show('dtdb',m,r)
