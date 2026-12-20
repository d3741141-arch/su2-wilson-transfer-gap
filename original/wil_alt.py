"""Alternative numerical certification of the supplied WD415 harmonic-moment bound.

Reuses the supplied sol_wil_audit.py mathematical formulas. Replaces Arb and
trace powers by integer outward interval arithmetic and positive-vector row checks.
Requires numpy. This is not an independent derivation of the full analytic proof.
"""

from interval_exact import A, Q, spectral
from math import comb, factorial as f
from functools import lru_cache

B=A(Q(14,25))
N=320
J=8
assert (6*B).exp()<32 and B<1
haar=[Q(comb(k,k//2),4**(k//2)*(k//2+1)) if not k%2 else Q(0) for k in range(2*J+6+81)]
def ang(j,l):
    v=Q(1,j+l+1)
    for x in range(l):
        v*=Q(j-x,j+l-1-2*x)
    return v
rows = [[(i,j,(B**(i+j)*ang(j,l)/(f(i)*f(j))).sqrt()) for j in range(l,J+1,2) for i in range(J-j+1) if i+j] for l in range(J+1)]
def enclose(x,err):
    return x+A(0,err.upper())
def powder(x,n):
    res=[A(1)]
    for _ in range(n):
        res.append(res[-1]*x)
    return res
bins=[]
third=A(0)
for k in range(N):
    mid=6*B*Q(2*k+1,2*N)
    half=3*B/N
    powtab=powder(mid,81)
    weights=[powtab[i]/f(i) for i in range(81)]
    err=32*powtab[81]/f(81)
    nums=[enclose(sum(weights[j]*haar[i+j] for j in range(i%2,81,2)),err) for i in range(2*J+6)]
    raw=[u/nums[0] for u in nums]
    a=raw[1]
    ap=powder(-a,2*J+5)
    centered=[sum(comb(i,j)*raw[j]*ap[i-j] for j in range(i+1)) for i in range(2*J+6)]
    h=(1+a.upper())*half
    assert 0 < a < 1 and h.exp()<2
    disp=powder(A(0,half.upper()),5)
    me=[enclose(sum(centered[i+j]*disp[j]/f(j) for j in range(6)),2*h**6*(1+a.upper())**i/f(6)) for i in range(2*J+1)]
    du=me[1]/me[0]
    am=a+du
    ps=powder(-du,2*J)
    mm=[sum(comb(i,j)*me[j]*ps[i-j] for j in range(i+1))/me[0] for i in range(2*J+1)]
    @lru_cache(None)
    def mo(i,j):
        if not j:return mm[i]
        return (1-am*am)*mo(i,j-1)-2*am*mo(i+1,j-1)-mo(i+2,j-1)
    third=max(third,(mm[3]*mm[3]+mo(1,1)*mo(1,1)).upper())
    e=abs(du).upper()
    cap=(1+a*a+2*(1+a)*e+e*e)*B
    slope=-2*B*a
    pack=J+1
    exp_bound=(2*half).exp()
    geom=1-B*(1+am.upper())**2/(pack+1)
    assert 0 < am.upper() < 1 and geom>0
    tail=(sum(comb(pack,i)*cap**(pack-i)*slope**i*raw[i] for i in range(pack+1))*exp_bound/f(pack)/geom).upper()
    norm=A(0); mu2=A(0)
    for l,items in enumerate(rows):
        v=[mo(i,j//2)*s if l==0 else A(0) for i,j,s in items]
        if l==0:
            mu2=(sum(p*p for p in v)+tail).upper()
        Jm=[[abs(s*t*mo(i+x,(j+y)//2)-v[ii]*v[jj]).upper() for jj,(x,y,t) in enumerate(items)] for ii,(i,j,s) in enumerate(items)]
        norm=max(norm,(spectral(Jm)+tail).upper())
    d=(mo(0,1)/3).lower()
    bins.append((norm,mu2,min(d,mm[2].lower()),d,am.upper()))
    if (k+1)%80==0: print("bins",k+1,flush=True)
worst=A(0)
win=None
for j,(W,U,C,D,L) in enumerate(bins):
    for i,(w,u,c,d,l) in enumerate(bins[:j+1]):
        assert B*(1+L)*(1+l)<2
        p=B*B*C*(1-l)**2/4
        q=B*B*c*(1-L)**2/4
        H=B*B*(2*d*D+c*D+d*C)/2-B**3*third/6
        assert all(0<t<Q(1,4) for t in (p,q,H))
        R=((W*w*(1+U)*(1+u)/((1+p)*(1+q))).sqrt()/(1+H)).upper()
        if R>worst:
            worst=R;win=(i,j)
print('Wilson alternative integer interval / positive-vector certificate, bins, harmonics:',N,J)
print('max angle upper, worst bins, remainder to threshold',worst.str(20),win,(A(Q(14131,100000))-worst).str(12))
assert worst<Q(14131,100000)
