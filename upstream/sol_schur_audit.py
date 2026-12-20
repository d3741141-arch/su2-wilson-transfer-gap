"""Recompute the WD415 56-port Schur margins and full energy triangle.

Requires python-flint. The audit used the Yang–Mills workspace's external
.venv/bin/python3 -IB. No external source files or saved logs are read.
"""

from flint import arb as A, arb_mat as M, fmpq as Q, ctx
from itertools import combinations
ctx.prec=384
axes=(1,-1,2,-2,3,-3,4,-4)
ports=[(a,b) for a in axes for b in axes if b!=-a]
S={a:[p for p in ports if p[0]==a] for a in axes}
Y={a:[p for p in ports if p[1]==a and p[0]!=a] for a in axes}
r=A(Q(14131,100000))
assert len(ports)==56 and 6*r<1
def mat(u,v):
  return M([[1 if i==j else -r if (i[0]==j[0] and abs(i[1])!=abs(j[1])) or i==j[::-1] else 0 for j in v] for i in u])
def angle(u,v,c=()):
  e=[p for p in ports if p not in u and p not in v and p not in c]
  U,V,C=mat(u,u),mat(v,v),mat(u,v)
  if e:
    W=mat(e,e).inv(); P=mat(u,e); R=mat(v,e)
    U-=P*W*P.transpose(); V-=R*W*R.transpose(); C-=P*W*R.transpose()
  J=U.inv()*C*V.inv()*C.transpose()
  return (J**32).trace().root(64).upper()
x,y=(1,2),(2,1)
rem=lambda u,k:[p for p in u if p!=k]
g0,g1=S[1]+S[-1],S[2]+S[-2]
rest=S[3]+S[-3]+S[4]+S[-4]
a=angle(g0,g1,rest)
b=angle(g0,g1,S[4]+S[-4])
f=angle(S[1],g1+rest,S[-1])
p=angle(rem(S[1],x),rem(Y[1],y),[x])
m=angle([x],[y],rem(Y[1],y))
z=angle(rem(Y[1],y),Y[-1],[y])
w=angle(rem(Y[1],y),Y[2],[y])
ell=max(angle([y],[u],[v for v in Y[1] if v not in [y,u]]) for u in [(-2,1),(3,1)])
hY=2*(1-ell/(1-4*ell))**4
assert 5*ell<1 and 0<hY<2
v0=6*m*m*p*p/(hY+(6-hY)*m*m)
Z=[[(k,1),(k,-1)] for k in [2,-2,3,-3,4,-4]]
tZ=max(angle(Z[0],Z[j],sum(sub,[])) for j in [1,2] for k in range(5) for sub in combinations([Z[i] for i in range(1,6) if i!=j],k))
rho=angle([Z[0][0]],[Z[0][1]],sum(Z[1:],[]))
ee=angle([Z[0][0]],sum(Z[1:],[]),[Z[0][1]])
Hi=2*(1-rho)*(1-tZ)**4
K=A(Q(1105,1000))
alp=2-(4-K*(Hi-K)).sqrt()
V=2*ee*ee
assert 0<rho<1 and 0<tZ<1 and Hi>K and 0<alp<2
margin12=2-V-K-((12-2*alp)*V+alp*alp)/(Hi-K)
assert margin12>0
m2=angle([x],[y],rem(Y[1]+Y[-1],y))
p2=angle(rem(g0,x),rem(Y[1]+Y[-1],y),[x])
F=f*f
G=(12*m2*m2*p2*p2/(K+(12-K)*m2*m2)).upper()
assert 0<G<F and 2*F<1 and 0<a<1 and 0<b<1 and 0<m<1 and 0<m2<1
H=2*(1-a)*(1-b)
hQ=Q(862,1000)
g=A(Q(751,1000)); diff=A(hQ)-g
alpha=1-(1-g*diff).sqrt()
margin=1-v0-g-(v0*(1+z+6*w)-2*alpha*v0+alpha*alpha)/diff
assert margin>Q(53,10000) and margin12>Q(68,10000) and 0<alpha<Q(1,2)
print('high12 m12 f3, hY v0, margin8',*[x.str(12) for x in [Hi,margin12,G.sqrt(),hY,v0,margin]])
pending=[(Q(0),hQ,Q(0),hQ/2)]
minimum=A(1); count=0
while pending:
  L,R,B,T=pending.pop()
  if R<2*B: continue
  T=min(T,R/2)
  d=H-A(R-B)
  X,Yy,Zz = A(T),A(R-2*B),A(4-L+T)
  xo=min((1-G)*Yy/(X+Yy),2*(F-G)) if X+Yy>0 else A(0)
  ww=[(X/(1-xo-G)).sqrt() if X>0 else A(0),(Yy/xo).sqrt() if xo>0 else A(0),(Zz/G).sqrt()]
  u,v,w0=[max(A(Q(1,10**12)),value).mid() for value in ww]
  assert min(u,v,w0)>0
  cs=max((u+(v-u)*i+(w0-u)*j).upper() for i,j in [(A(0),A(0)),(2*F,A(0)),(A(0),G),(2*(F-G),G)])
  gap=((4-A(R-B))*d*(1+2*b+d/(1-a))-3*H*cs*(X/u+Yy/v+Zz/w0)).lower()
  if d>0 and gap>0:
    minimum=min(minimum,gap);count+=1;continue
  assert R-L+T-B>Q(1,2**24),(L,R,B,T,gap)
  if R-L>2*(T-B):
    mid=(L+R)/2
    pending.extend([(L,mid,B,T),(mid,R,B,T)])
  else:
    mid=(B+T)/2
    pending.extend([(L,R,B,mid),(L,R,mid,T)])
print('triangle', count, minimum.str(12))
assert count>0 and minimum>Q(216,1000000)
gamma=4*Q(751,1000)-3
mass=(1+A(gamma)/24**2).log()/100
assert gamma==Q(1,250) and mass>Q(69444,10**12)
print('neutral generator',gamma,'transfer',mass.str(16))
