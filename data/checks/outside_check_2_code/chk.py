import sys;sys.path.insert(0,'/tmp/ob')
from main import *
from scipy.integrate import solve_ivp,quad
def ode(R,mf,V,M,E0):  # log-derivative shooting
    def mis(E):
        m=mf(E);a=1e-4
        s=solve_ivp(lambda r,y:[y[1],-2*y[1]/r-m*E/c*y[0]],(a,R),[1-m*E/c*a*a/6,-m*E/c*a/3],method='DOP853',rtol=1e-12,atol=1e-14)
        q=np.sqrt(M*(V-E)/c);b=R+18/q
        t=solve_ivp(lambda r,y:[y[1],-2*y[1]/r+M*(V-E)/c*y[0]],(b,R),[1e-8,-1e-8*(q+1/b)],method='DOP853',rtol=1e-12,atol=1e-22)
        return s.y[1,-1]/s.y[0,-1]/m-t.y[1,-1]/t.y[0,-1]/M
    return brentq(mis,E0-.002,E0+.002,xtol=1e-13)
KA=lambda E:1/(1/.13+17.5/3*(2/(G+E)+1/(2.16+E)-2/G-1/2.16))
def mfg(m,g):return (lambda E:m*(1+E/G)) if g else (lambda E:m+0*E)
for R,mf,V,M,n in((1.35,mfg(.13,0),2.63,1,'T w'),(2.55,mfg(.13,1),2.63,1,'T b'),(1.35,mfg(.13,0),.6,.13,'L w'),(1.35,mfg(.13,1),.6,.13,'L b'),(1.9,mfg(.11,1),8.9,1,'N b'),(1.35,KA,2.63,1,'kane')):
    E=level(R,mf,V,M);o=ode(R,mf,V,M,E);print(n,E,o-E)
    m=mf(E);f=fac(E,R,m,V,M);k=np.sqrt(m*E/c);q=np.sqrt(M*(V-E)/c)
    rng=np.random.default_rng(3);N=3000000
    def sm(u,b):
        g=np.linspace(0,b,200001);w=u(g);C=np.r_[0,np.cumsum(w[1:]+w[:-1])];r=np.interp(rng.random(N),C/C[-1],g)
        z=rng.uniform(-1,1,N);p=rng.uniform(0,2*pi,N);s=np.sqrt(1-z*z);return r*np.array([s*np.cos(p),s*np.sin(p),z])
    ue=lambda r:np.where(r<R,np.sin(k*np.minimum(r,R))**2,np.sin(k*R)**2*np.exp(-2*q*np.maximum(r-R,0)))
    v=R/np.linalg.norm(sm(ue,R+14/q)-sm(lambda r:np.sin(pi*r/R)**2,R),axis=0);print('  f',f,'MC',v.mean(),'+-',v.std()/N**.5)
    uh=lambda x:2*np.sin(pi*x)**2;Q=lambda x:quad(uh,0,x,epsabs=1e-13)[0]/x+quad(lambda t:uh(t)/t,x,1,epsabs=1e-13)[0]
    nn=quad(lambda x:ue(x*R),0,1)[0]+quad(lambda x:ue(x*R),1,1+20/q/R)[0]
    print('  quad',(quad(lambda x:float(ue(x*R))*Q(x),1e-10,1,epsabs=1e-11)[0]+quad(lambda x:float(ue(x*R))/x,1,1+20/q/R,epsabs=1e-12)[0])/nn-f)
x,w_=np.polynomial.legendre.leggauss(3000);x=(x+1)/2;w_=w_/2
for ei in(9.7,6.2):
    e=ei/2;s=0
    for n in range(1,5001):s+=(e-1)*(n+1)/(ei*(e*n+n+1))*np.sum(w_*2*np.sin(pi*x)**2*x**(2*n))
    print('pol',ei,pol(ei),s)
# Brus table II check, CdS R=3: eps 5.7 in vacuum
print('CdS Brus 0.05,-0.15,0.27:',pol(5.7,1.)*K/3,-1.786*K/5.7/3,c*pi**2/9*(1/.19+1/.8))
# finite-difference independent level (flux-form) for grid corner
E=[level(d/2,mfg(.13,g),.6,1.,) for d in D for g in(0,1)];print('V=.6 M=1',E)
# rough grid recount via alternative formula for f (radial trapezoid) skipped
