"""Independent integral replay for 22a, via cosine interpolation and Beta weights.
Uses only Python 3.10+ standard library. It does not test admissibility.
"""
import json
from fractions import Fraction as F
from math import isqrt
from operator import mul
from hashlib import sha256
from pathlib import Path
K=164
S=1<<K
def require(v):
    if not v:raise ArithmeticError("cosine replay failed")
def ceildiv(u,v):return -((-u)//v)

# Midpoint and outward radius in units of S^-1.
class Ball:
    __slots__=('c','d')
    def __init__(self,c,d=0):
        self.c=c;self.d=d
    def __add__(x,y):return Ball(x.c+y.c,x.d+y.d)
    def __sub__(x,y):return Ball(x.c-y.c,x.d+y.d)
    def __rmul__(x,k):return Ball(k*x.c,abs(k)*x.d)
    def __mul__(x,y):
        return Ball((x.c*y.c)>>K,1+((abs(x.c)*y.d+x.d*(abs(y.c)+y.d))>>K))
    def by(x,y):
        a=y.c-y.d
        require(a>0)
        t=(x.c*S)//y.c
        return Ball(t,ceildiv(y.c+x.d*S+abs(t)*y.d,a))
    def range(x):
        return F(x.c-x.d,S),F(x.c+x.d,S)

def cosines(n):
    # Table of cos(pi*j/(2*n)), j modulo 4*n. Obtain the entire
    # first quadrant by repeated half angles, then reflect.
    if n==1:return [(S,S),(0,0),(-S,-S),(0,0)]
    require(n%2==0)
    prev=cosines(n//2)
    a=[(isqrt(S*(S+lo)//2),isqrt(S*(S+hi)//2)+1) for lo,hi in prev[:n]]
    neg=[(-h,-l) for l,h in a]
    return a+[(0,0)]+neg[:0:-1]+neg+[(0,0)]+a[:0:-1]

def beta(n,a,b,m0):
    # moments of shifted T_j with weight proportional to Beta(a,b)
    z=[m0,(a-b)*m0/(a+b)]
    for j in range(1,n-1):
        z.append((2*(a-b)*z[-1]+(j-a-b)*z[-2])/(j+a+b))
    return [int(t*S//1) for t in z]

def nodes(n,models):
    cs=cosines(n)
    require(len(cs)==4*n and all(0<=h-l<=10000 for l,h in cs))
    c=[l for l,h in cs]
    for j in range(n):
        # T_k(2x_j-1), k=0,...,n-1
        row=[c[(k*(2*j+1))%(4*n)] for k in range(n)]
        weights=[]
        for m in models:
            require(max(map(abs,m))<=S)
            num=2*sum(map(mul,row,m))-S*m[0]
            # exact cosine interpolation weights, rounded with a proven pad
            weights.append(Ball(num//(S*n),30000))
        x=Ball((S+row[1])//2,10000)
        yield (x,weights,row)

def derivative(f):
    # d/dx T_k(2x-1) = 2k U_{k-1}(2x-1)
    return [sum((4 if i else 2)*k*f[k] for k in range(i+1,len(f),2)) for i in range(len(f))]

def trans(q):return list(map(list,zip(*q)))
def dot(a,b):return sum(map(mul,a,b))
def evaluate(raw):
    require(sha256(raw).hexdigest()=='de334930c799755f93e9aa3247b85ad242c94810b7b2de0b22b8f7c4763af935')
    c=json.loads(raw)
    d=c['D']
    require(d==c['Z']==10**12)
    f,Q,P=c['f_int'],c['Q_int'],c['P_int']
    require(len(f)==len(Q)==59 and all(len(col)==27 for col in Q))
    require(len(P)==58 and all(len(col)==34 for col in P))
    df=derivative(f)
    terms=[trans(Q),list(map(derivative,trans(Q))),trans(list(map(derivative,Q))),trans(P)]
    require(all(sum(abs(v) for col in a for v in col)<=10**5*d for a in [[f],[df],*terms]))
    nr,nw=1024,512
    rx=nodes(nr,[beta(nr,F(2),F(3,2),F(4,15)),beta(nr,F(3),F(3),F(1,30))])
    ys=list(nodes(nw,[beta(nw,F(1,2),F(2),F(2,3))]))
    v=hlo=Ball(0)
    one=Ball(S)
    for r,(wv,wr),rr in rx:
        a=Ball(dot(f,rr)//d,10**10)
        ap=Ball(dot(df,rr)//d,10**10)
        v=v+4*(wv*a)
        h=one-r
        reduced=[[dot(col,rr) for col in mat] for mat in terms]
        for w,(ws,),ss in ys:
            q,qr,qw,p=[Ball(dot(col,ss)//(S*d),10**10) for col in reduced]
            phi=one+h*q
            # Calculate the two derivatives of the physical stream function
            # via logarithmic differentiation of the height coordinate.
            radial=(2*one-3*r)*phi+r*h*(h*qr-q)
            slope=phi-(one-w)*h*qw
            xx=(one-w)*a*radial+r*w*slope*(2*(h*ap)-a)
            e=(a*a-xx*xx-4*(r*r*h*w*slope*slope)).by(h)
            z=e*p*p
            hlo=hlo+4*(wr*ws*phi*z*(3*one-z*p*p))
    return v,hlo

def main():
    v,h=evaluate(Path(__file__).with_name('upper.json').read_bytes())
    for name,ball in [('V/pi',v),('H_lo/pi',h)]:
        lo,hi=ball.range()
        require(lo>0 and hi-lo<F(1,10**22))
        print(name,'x 10^22 in',lo*10**22//1,-((-hi*10**22)//1))
    # pi < 3.141592653589793238463 by Machin and the alternating series.
    def at(q,n):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    pi=F('3.141592653589793238463')
    require(16*at(5,19)-4*at(239,6)<pi)
    require(12*pi*v.range()[1]**4<F('8.568830824320')**4*h.range()[0]**3)
    print('PASS: independent moment check')
if __name__=='__main__':main()
