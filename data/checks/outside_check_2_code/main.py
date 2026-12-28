import numpy as np, json, csv
from scipy import constants as S
from scipy.optimize import brentq
from scipy.special import sici, hyp2f1
c=S.hbar**2/2/S.m_e/S.e*1e18; K=S.e/(4*np.pi*S.epsilon_0)*1e9; G=1.74; pi=np.pi
rd=lambda f:list(csv.DictReader(open('/tmp/outside2/'+f)))
r9=rd('measurements.csv'); r5=rd('blind_measurements.csv')
D=np.array([float(r['diameter_nm']) for r in r9]);Y=np.array([float(r['energy_eV']) for r in r9])
D5=np.array([float(r['diameter_nm']) for r in r5]);Y5=np.array([float(r['energy_eV']) for r in r5])
MOD=['simple','mass','wall','both']
def hard(R,m,g):
    e=c*pi**2/m/R**2
    return G/2*(np.sqrt(1+4*e/G)-1) if g else e
LOW=[]
def level(R,mf,V,M):
    # phase form: k R = pi - atan2(k R, B-1) with B=(m/M)(1+qR); lowest root = first zero
    def F(E):
        m=mf(E);k=np.sqrt(m*E/c)*R;q=np.sqrt(M*np.maximum(V-E,0)/c)*R
        return k-pi+np.arctan2(k,m/M*(1+q)-1)
    x=np.linspace(V*1e-9,V,3001);y=F(x);i=np.nonzero(y[:-1]*y[1:]<0)[0]
    if len(i)!=1: LOW.append((R,mf(0),V,M,len(i),y[-1]))
    if len(i)==0: return np.nan
    return brentq(F,x[i[0]],x[i[0]+1],xtol=1e-15,rtol=1e-14)
gx,gw=np.polynomial.legendre.leggauss(120);u=(gx+1)/2;w=gw/2
Ci=lambda x:sici(x)[1]
ph=1-np.sinc(2*u)-np.log(u)-Ci(2*pi)+Ci(2*pi*u)
f0=np.sum(w*2*np.sin(pi*u)**2*ph)
lx,lw=np.polynomial.laguerre.laggauss(80)
def fac(E,R,m,V,M):
    k=np.sqrt(m*E/c)*R;q=np.sqrt(M*(V-E)/c)*R;s=np.sin(k)**2
    N=.5-np.sin(2*k)/4/k+s/2/q
    return (np.sum(w*np.sin(k*u)**2*ph)+s*np.sum(lw/(1+lx/2/q))/2/q)/N
def pol(ei,eo=2.):
    e=ei/eo;a=1/(e+1);x,ww=np.polynomial.legendre.leggauss(400);x=(x+1)/2;ww=ww/2;y=x*x
    s=y/(1-y)+(1-a)*y/(1+a)*hyp2f1(1,1+a,2+a,y)
    return (e-1)/ei/(e+1)*np.sum(ww*2*np.sin(pi*x)**2*s)
def el(m,M,V,Ds):
    R=Ds/2; E=np.zeros((4,len(R)));f=np.full((4,len(R)),f0)
    for j,g in((0,0),(1,1)):E[j]=hard(R,m,g)
    for j,g in((2,0),(3,1)):
        mf=(lambda E:m*(1+E/G)) if g else (lambda E:m+0*E)
        for i,r in enumerate(R):
            E[j,i]=level(r,mf,V,M);f[j,i]=fac(E[j,i],r,mf(E[j,i]),V,M)
    return E,f
def pred(E,f,Ds,mh,eps,full=True):
    R=Ds/2;p=G+E+c*pi**2/mh/R**2-(f if full else f0)*K/eps/R
    return p+pol(eps)*K/R if full else p
def power(D,E):return -np.polyfit(np.log(D),np.log(E-G),1)[0]
def stat(p):
    d=p-Y;return [float(abs(d).mean()),float(d.mean()),float(power(D,p))]
if __name__=='__main__':
    SETS={'N':(.11,1.,8.9),'L':(.13,.13,.6),'T':(.13,1.,2.63)};a={}
    a['table']={};a['effect']={};a['blind']={}
    for n,(m,M,V) in SETS.items():
        E,f=el(m,M,V,D);d=E[1]-E[2];a['effect'][n]=[float(d.min()),float(d.max())]
        for e in(9.7,6.2):
            for run in('common','full'):
                p=pred(E,f,D,.53,e,run=='full')
                for j,q in enumerate(MOD):a['table'][f'{n}|{e}|{run}|{q}']=stat(p[j])
        E5,f5=el(m,M,V,D5);p=pred(E5,f5,D5,.53,9.7)
        for j,q in enumerate(MOD):a['blind'][f'{n}|{q}']=[float(v) for v in p[j]-Y5]
        print(n,'E',E,'f',f,sep='\n')
    t=[r for r in r9 if r['tem_diameter_nm'].strip()]
    a['measured_power']={'ms9':float(power(D,Y)),'tem8':float(power(np.array([float(r['tem_diameter_nm']) for r in t]),np.array([float(r['energy_eV']) for r in t])))}
    print(len(t),'tem')
    a['flip']={};
    for M in(.13,.5,1.):
        vs=[]
        for d in D:
            R=d/2;E=hard(R,.13,1);k=np.sqrt(.13*E/c)*R
            # closed form: k cot k = 1-(m/M)(1+qR) at E
            qR=(1-k/np.tan(k))*M/.13-1;vs.append(E+c*(qR/R)**2/M if qR>0 else np.nan)
        a['flip'][str(M)]=[float(min(vs)),float(max(vs))];print('flip',M,dict(zip(D,vs)))
        for d,v in zip(D,vs):assert abs(level(d/2,lambda E:.13+0*E,v,M)-hard(d/2,.13,1))<1e-9
    KA=lambda E:1/(1/.13+17.5/3*(2/(G+E)+1/(2.16+E)-2/G-1/2.16))
    a['kane']={'hard':brentq(lambda E:E*KA(E)-c*pi**2/1.35**2,1e-3,1.5,xtol=1e-15),'finite':level(1.35,KA,2.63,1.)}
    print('kane masses',KA(a['kane']['hard']),KA(a['kane']['finite']),'min 1/m root scan',[(e,KA(e)) for e in(0,.5,1,2,3)])
    LOW0=len(LOW)
    best=dict.fromkeys(MOD+['tie'],0);A=[];Pw=[];marg=[];cl=[]
    hs=np.linspace(.45,.63,7);es=np.linspace(6.2,9.7,6);lowest=9;wherebest={}
    for V in np.geomspace(.6,8.9,13):
        for M in np.geomspace(.13,1,9):
            E,f=el(.13,M,V,D)
            for mh in hs:
                for e in es:
                    p=pred(E,f,D,mh,e);lowest=min(lowest,p.min());s=[stat(q) for q in p]
                    av=np.array([q[0] for q in s]);A.append(av);Pw.append([q[2] for q in s])
                    o=np.sort(av);g=o[1]-o[0];marg.append(g);b=MOD[av.argmin()] if g>=.03 else 'tie'
                    best[b]+=1;cl.append(av[1]-av[2]);wherebest.setdefault(b,[]).append((V,M,mh,e))
    A=np.array(A);Pw=np.array(Pw);cl=np.array(cl);marg=np.array(marg)
    a['grid']={'best':best,'average':{q:[float(A[:,j].min()),float(A[:,j].max())] for j,q in enumerate(MOD)},
     'power':{q:[float(Pw[:,j].min()),float(Pw[:,j].max())] for j,q in enumerate(MOD)},
     'closer':{'wall':int((cl>=.03).sum()),'mass':int((cl<=-.03).sum())}}
    print('n',len(A),'lowest pred',lowest,'nan',np.isnan(A).sum(),'root warnings',LOW)
    print('distance to thresholds',np.sort(abs(marg-.03))[:4],np.sort(abs(abs(cl)-.03))[:4])
    print('strict argmin',np.bincount(A.argmin(1),minlength=4))
    for b,v in wherebest.items():v=np.array(v);print(b,v.min(0),v.max(0))
    print('f0',f0,'pol',pol(9.7),pol(6.2))
    json.dump(a,open('/tmp/outside2/answers.json','w'),indent=1);print(json.dumps(a))
