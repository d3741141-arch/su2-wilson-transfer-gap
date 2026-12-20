from fractions import Fraction as Q
from math import isqrt, factorial
import numpy as np
S=10**50
class A:
 __slots__=('l','h')
 @classmethod
 def raw(cls,l,h):
  x=object.__new__(cls);x.l=l;x.h=h;return x
 def __init__(self,v=0,rad=None):
  if isinstance(v,A):self.l=v.l;self.h=v.h
  else:
   q=Q(v);self.l=q.numerator*S//q.denominator;self.h=-((-q.numerator*S)//q.denominator)
  if rad is not None:
   rr=A(rad);assert rr.l>=0;self.l-=rr.h;self.h+=rr.h
 def __add__(self,o):
  o=A(o);return A.raw(self.l+o.l,self.h+o.h)
 __radd__=__add__
 def __neg__(self):return A.raw(-self.h,-self.l)
 def __sub__(self,o):return self+-A(o)
 def __rsub__(self,o):return A(o)+-self
 def __mul__(self,o):
  o=A(o);v=[self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h];return A.raw(min(v)//S,-((-max(v))//S))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=A(o);assert o.l>0 or o.h<0
  if o.h<0:return -self/(-o)
  v=[(x*S,y) for x in (self.l,self.h) for y in (o.l,o.h)]
  return A.raw(min(x//y for x,y in v),max(-((-x)//y) for x,y in v))
 def __rtruediv__(self,o):return A(o)/self
 def __pow__(self,n):
  assert n>=0
  if n==0:return A(1)
  if n==1:return self
  if n%2:return self*(self**(n-1))
  a=self**(n//2);x=a.l;y=a.h;return A.raw(0 if x<=0<=y else min(x*x,y*y)//S,-((-max(x*x,y*y))//S))
 def sqrt(self):
  assert self.l>=0,(self.l,self.h)
  return A.raw(isqrt(self.l*S),isqrt(self.h*S)+1)
 def exp(self):
  assert 0<=self.l and self.h<31*S
  t=A(1);u=t
  for k in range(1,31):t=t*self/k;u=u+t
  v=t*self/31/(1-self/32)
  return A.raw(u.l,(u+v).h)
 def upper(self):return A.raw(self.h,self.h)
 def lower(self):return A.raw(self.l,self.l)
 def __abs__(self):return A.raw(0 if self.l<=0<=self.h else min(abs(self.l),abs(self.h)),max(abs(self.l),abs(self.h)))
 def __lt__(self,o):return self.h<A(o).l
 def __gt__(self,o):return self.l>A(o).h
 def __repr__(self):return f'[{self.l/S:.16g},{self.h/S:.16g}]'
 def str(self,n):return repr(self)
# Nonnegative symmetric majorant. Floating point proposes a positive vector only;
# integer arithmetic checks every row of the resulting spectral-radius upper bound.
def spectral(rows):
 M=[[a.h for a in row] for row in rows];n=len(M);D=np.array(M,dtype=float)/S
 c=np.linalg.eigvalsh(D)[-1]+1e-9
 v=np.linalg.solve(c*np.eye(n)-D,np.ones(n));assert min(v)>0
 v=[max(1,int(a*10**12/max(v))) for a in v]
 ub=max((sum(a*b for a,b in zip(row,v))+vv-1)//vv for row,vv in zip(M,v))
 return A.raw(ub,ub)
