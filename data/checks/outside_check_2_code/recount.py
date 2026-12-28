import numpy as np, json
c=0.0380998211;K=1.43996455;pi=np.pi
a=json.load(open('/tmp/outside2/answers.json'))
D=np.array([3.4,3.8,5.0,5.1,2.7,3.4,3.6,3.8,4.3]);Y=np.array([2.27,2.22,2.09,2.04,2.41,2.26,2.24,2.21,2.10])
R=D/2;Vs=.6*(8.9/.6)**(np.arange(13)/12);Ms=.13**(1-np.arange(9)/8)
V,M,r=np.meshgrid(Vs,Ms,R,indexing='ij');lv={}
for g in(0,1):
    m=lambda E:.13*(1+g*E/1.74)
    # bisect in E between 0 and min(V, E at kR=pi)
    e0=c*pi**2/.13/r**2;hi=np.minimum(V,1.74/2*(np.sqrt(1+4*e0/1.74)-1) if g else e0)*(1-1e-13);lo=hi*0+1e-9
    for _ in range(80):
        E=(lo+hi)/2;k=np.sqrt(m(E)*E/c)*r;q=np.sqrt(M*(V-E)/c)*r
        up=k/np.tan(k)-1+m(E)/M*(1+q)>0;lo=np.where(up,E,lo);hi=np.where(up,hi,E)
    # f: midpoint rule on wavefunction, phi by cumulative sums (no Ci)
    n=20000;x=(np.arange(n)+.5)/n;uh=2*np.sin(pi*x)**2/n
    ph=(np.cumsum(uh)-uh/2)/x+(np.cumsum((uh/x)[::-1])[::-1]-uh/x/2)
    F=np.empty(E.shape)
    for i in np.ndindex(E.shape):
        s2=np.sin(k[i])**2;w=np.sin(k[i]*x)**2;t=np.linspace(0,18/q[i],4001);d=np.exp(-2*q[i]*t);
        h=t[1];T=lambda y:h/3*(y[0]+y[-1]+4*y[1:-1:2].sum()+2*y[2:-1:2].sum())
        F[i]=(np.mean(w*ph)+s2*T(d/(1+t)))/(w.mean()+s2*T(d))
    lv[g]=(E,F)
f0=np.sum(uh*ph);print('f0',f0)
def P(ei):
    e=ei/2;x=(np.arange(4000)+.5)/4000;w=2*np.sin(pi*x)**2/4000;al=lambda n:(e-1)*(n+1)/ei/((e+1)*n+1)
    return sum(al(n)*(w*x**(2*n)).sum() for n in range(1,1500))
simple=c*pi**2/.13/R**2;mass=.87*(np.sqrt(1+4*simple/1.74)-1)
A=[];Q=[];lx=np.log(D);lx=lx-lx.mean()
for ei in np.linspace(6.2,9.7,6):
    p=P(ei)
    for mh in np.linspace(.45,.63,7):
        b=1.74+c*pi**2/mh/R**2+p*K/R
        T=[np.broadcast_to(b+simple-f0*K/ei/R,r.shape),np.broadcast_to(b+mass-f0*K/ei/R,r.shape)]+[b+lv[g][0]-lv[g][1]*K/ei/R for g in(0,1)]
        A.append([abs(t-Y).mean(-1) for t in T]);Q.append([-(np.log(t-1.74)*lx).sum(-1)/(lx**2).sum() for t in T])
A=np.moveaxis(np.array(A),1,0).reshape(4,-1);Q=np.moveaxis(np.array(Q),1,0).reshape(4,-1)
s=np.sort(A,0);win=s[1]-s[0]>=.03;print('best',np.bincount(A.argmin(0)[win],minlength=4),'tie',(~win).sum(),A.shape)
print(A.min(1),A.max(1),Q.min(1),Q.max(1),(A[1]-A[2]>=.03).sum(),(A[1]-A[2]<=-.03).sum());print(a['grid'])
# MC seeds, both-T dot
def mc(seed,k,q,N=3000000):
    rng=np.random.default_rng(seed)
    def sm(u,b):
        g=np.linspace(0,b,200001);w=u(g);C=np.r_[0,np.cumsum(w[1:]+w[:-1])];rr=np.interp(rng.random(N),C/C[-1],g)
        z=rng.uniform(-1,1,N);p=rng.uniform(0,2*pi,N);s=np.sqrt(1-z*z);return rr*np.array([s*np.cos(p),s*np.sin(p),z])
    ue=lambda y:np.where(y<1,np.sin(k*np.minimum(y,1))**2,np.sin(k)**2*np.exp(-2*q*np.maximum(y-1,0)))
    v=1/np.linalg.norm(sm(ue,1+14/q)-sm(lambda y:np.sin(pi*y)**2,1),axis=0);return v.mean(),v.std()/N**.5
E=0.524965853989396;k=np.sqrt(.13*E/c)*1.35;q=np.sqrt((2.63-E)/c)*1.35
o=[mc(s,k,q) for s in range(10,18)];print('MC',o,np.mean([x[0] for x in o]),'target 1.42805884')
