import numpy as np
from itertools import combinations
from math import ceil,sqrt,isqrt
from fractions import Fraction as Q
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
from functools import lru_cache
r=Q(14131,100000); axes=(1,-1,2,-2,3,-3,4,-4)
ports=[(a,b) for a in axes for b in axes if b!=-a]; P={p:i for i,p in enumerate(ports)}
S={a:[p for p in ports if p[0]==a] for a in axes}; Y={a:[p for p in ports if p[1]==a and p[0]!=a] for a in axes}
J=np.eye(56,dtype=np.int64)*100000
for i,j in combinations(range(56),2):
 a,b=ports[i]; c,d=ports[j]
 if (a==c and abs(b)!=abs(d)) or (a==d and b==c): J[i,j]=J[j,i]=-14131
J=J.tolist(); count=0
# SPD via fraction-free leading-principal determinants. Every division exact.
def spd(A):
 A=[list(map(int,row)) for row in A]; d=1; n=len(A)
 for k in range(n):
  p=A[k][k]
  assert p>0,(k,p)
  for i in range(k+1,n):
   for j in range(i,n):
    val,rem=divmod(p*A[i][j]-A[i][k]*A[k][j],d)
    assert rem==0
    A[i][j]=A[j][i]=val
  d=p
 return True

def dm(i,j):return DomainMatrix.from_list([[J[x][y] for y in j] for x in i],ZZ)
def angle(u,v,c=()):
 global count
 e=[p for p in ports if p not in u and p not in v and p not in c]; k=[P[p] for p in u+v]; e=[P[p] for p in e]
 A=dm(k,k)
 if e:
  W=dm(k,e); inv,den=dm(e,e).inv_den(); A=A*den-W*inv*W.transpose()
  if den<0:A=-A
 B=[[int(x) for x in row] for row in A.to_list()]; n=len(u)
 D=np.array(B,dtype=float); D/=np.max(np.abs(D)); U=D[:n,:n]; V=D[n:,n:]; C=D[:n,n:]
 T=np.linalg.solve(np.linalg.cholesky(U),C); T=np.linalg.solve(np.linalg.cholesky(V),T.T).T
 # use exact rational ceiling slightly above a numerical seed; only SPD test certifies bound
 upper=Q(ceil(np.sum(np.linalg.svd(T,compute_uv=False)**64)**(1/64)*10**9)+1,10**9)
 W=[[x*(upper.numerator if (i<n)==(j<n) else upper.denominator) for j,x in enumerate(row)] for i,row in enumerate(B)]
 assert spd(W);count+=1
 return upper
x,y=(1,2),(2,1); rem=lambda u,k:[p for p in u if p!=k]
g0,g1=S[1]+S[-1],S[2]+S[-2]; rest=S[3]+S[-3]+S[4]+S[-4]
a=angle(g0,g1,rest); b=angle(g0,g1,S[4]+S[-4]); f=angle(S[1],g1+rest,S[-1]); p=angle(rem(S[1],x),rem(Y[1],y),[x]); m=angle([x],[y],rem(Y[1],y)); z=angle(rem(Y[1],y),Y[-1],[y]); w=angle(rem(Y[1],y),Y[2],[y]); c=angle(S[1],rem(S[2],y),[y]); d=angle(rem(S[1],x),S[-1],[x]);
ell=max(angle([y],[u],[v for v in Y[1] if v not in [y,u]]) for u in [(-2,1),(3,1)]); hY=2*(1-ell/(1-4*ell))**4; v0=6*m*m*p*p/(hY+(6-hY)*m*m)
Z=[[(k,1),(k,-1)] for k in [2,-2,3,-3,4,-4]]
tZ=max(angle(Z[0],Z[j],sum(sub,[])) for j in [1,2] for k in range(5) for sub in combinations([Z[i] for i in range(1,6) if i!=j],k)); rho=angle([Z[0][0]],[Z[0][1]],sum(Z[1:],[])); ee=angle([Z[0][0]],sum(Z[1:],[]),[Z[0][1]])
Hi=2*(1-rho)*(1-tZ)**4; K=Q(1105,1000); V=2*ee*ee
m2=angle([x],[y],rem(Y[1]+Y[-1],y)); p2=angle(rem(g0,x),rem(Y[1]+Y[-1],y),[x]); F=f*f; G=12*m2*m2*p2*p2/(K+(12-K)*m2*m2); H=2*(1-a)*(1-b); g=Q(751,1000); hQ=Q(862,1000); diff=hQ-g
# Root enclosure exact rational via integer square root
scale=10**15
def root(x):
 n=isqrt(x.numerator*scale**2//x.denominator)
 return Q(n,scale),Q(n+1,scale)
rl,ru=root(4-K*(Hi-K)); al,au=2-ru,2-rl
margin12=2-V-K-((12-2*al)*V+au*au)/(Hi-K)
rl,ru=root(1-g*diff); al,au=1-ru,1-rl
margin=1-v0-g-(v0*(1+z+6*w)-2*al*v0+au*au)/diff
assert 5*tZ<1 and 6*c+d<1 and margin12>Q(68,10000) and margin>Q(53,10000)
print('exact SPD certificates:',count,'D upper:',float(6*c+d),'tZ:',float(tZ),'margin12 lower:',float(margin12),'margin8 lower:',float(margin),flush=True)
TRIANGLE_MINIMUM = Q(2162, 10**7)


def triangle_area_left_of(x, bottom, top):
    """Antiderivative of the vertical length inside the triangle and strip."""
    return (max(Q(0), x - 2 * bottom)**2 - max(Q(0), x - 2 * top)**2) / 4


def certify_triangle(split_ratio=Q(2)):
    """Certify the full triangle using rational boxes and positive weights."""
    assert split_ratio > 0
    pending = [(Q(0), hQ, Q(0), hQ / 2)]
    minimum = Q(1)
    covered_area = Q(0)
    accepted = 0
    vertices = [(0, 0), (2 * F, 0), (0, G), (2 * (F - G), G)]
    while pending:
        left, right, bottom, top = pending.pop()
        if right < 2 * bottom:
            continue
        top = min(top, right / 2)
        delta = H - (right - bottom)
        x, y, z = top, right - 2 * bottom, 4 - left + top
        xo = min((1 - G) * y / (x + y), 2 * (F - G)) if x + y > 0 else 0
        # Floating point proposes positive weights. The bound below is rational.
        seeds = [
            sqrt(float(x / (1 - xo - G))) if x > 0 else 0,
            sqrt(float(y / xo)) if xo > 0 else 0,
            sqrt(float(z / G)),
        ]
        u, v, w0 = [Q(max(1, round(value * 10**12)), 10**12) for value in seeds]
        cs = max(u + (v - u) * i + (w0 - u) * j for i, j in vertices)
        gap = (4 - (right - bottom)) * delta * (1 + 2 * b + delta / (1 - a))
        gap -= 3 * H * cs * (x / u + y / v + z / w0)
        if delta > 0 and gap > TRIANGLE_MINIMUM:
            minimum = min(minimum, gap)
            covered_area += triangle_area_left_of(right, bottom, top)
            covered_area -= triangle_area_left_of(left, bottom, top)
            accepted += 1
            continue
        assert right - left + top - bottom > Q(1, 2**24)
        if right - left > split_ratio * (top - bottom):
            mid = (left + right) / 2
            pending.extend([(left, mid, bottom, top), (mid, right, bottom, top)])
        else:
            mid = (bottom + top) / 2
            pending.extend([(left, right, bottom, mid), (left, right, mid, top)])
    assert covered_area == hQ**2 / 4 and minimum > TRIANGLE_MINIMUM
    return accepted, minimum, covered_area


if __name__ == '__main__':
    accepted, minimum, _ = certify_triangle()
    print('exact triangle boxes:', accepted, 'minimum lower:', float(minimum))
