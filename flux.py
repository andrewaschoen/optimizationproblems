"""Angular lower bound for the absolute Gauss integral. Run after the field verification."""
from fractions import Fraction as Q
from math import isqrt,lcm,comb
from hashlib import sha256
import sys
from pathlib import Path
from operator import mul
import runpy
base=Path(__file__).parent
checker=base/'verify_c22a_v1.py'
if sha256(checker.read_bytes()).hexdigest()!='74854aff57ea53d84038a5471379c432b44e1d7e0db430b6373a1bbb83aecbf3':
    raise ValueError('Expected Pinho V1 at commit 98b7a3a')
L=runpy.run_path(str(checker))
pm,pc=L['pmul'],L['pcomb']
N,M,S=32,20,10**14

def need(c):
    if not c:raise ArithmeticError('gap certificate')
def root(x):
    need(x>=0)
    return isqrt((x*S*S)//1)
def moments(n,a,b,p,sign):
    # integral_a^b t^p (sign*(1-2t^2))^j dt from the endpoint recurrence
    jv,x,y=Q(0),a**(p+1),b**(p+1)
    result=[]
    for j in range(n):
        jv=(y-x+2*j*sign*jv)/(p+1+2*j)
        result.append(jv)
        x*=sign*(1-2*a*a)
        y*=sign*(1-2*b*b)
    return result

def vector(n,i,d,sign,weights):
    w=[Q(0)]*n
    for p,c in weights:
        v=moments(n,Q(i,d),Q(i+1,d),p,sign)
        w=[u+c*t for u,t in zip(w,v)]
    den=lcm(*(z.denominator for z in w))
    return [int(z*den) for z in w],den

def grid(P,scale,wx,wy):
    X=[vector(len(P[0]),i,N,1,wx) for i in range(N)]
    Y=[vector(len(P),j,M,-1,wy) for j in range(M)]
    ans=[]
    for y,dy in Y:
        z=[sum(map(mul,y,c)) for c in zip(*P)]
        for x,dx in X:
            ans.append(Q(sum(map(mul,z,x)),dx*dy*scale))
    return ans


def heights(f,d):
    # Bernstein hull of t F(1-t^2) in y=2t-1 on each t bin.
    z=[0]*(2*len(f[0]))
    for i,c in enumerate(f[0]):
        for j in range(i+1):z[2*j+1]+=c*comb(i,j)*(-2)**j
    m=len(z)-1
    scale=lcm(*(comb(m,i) for i in range(m+1)))*d*2**m
    a=[sum(z[j]*comb(j,i)*2**(m-j) for j in range(i,m+1)) for i in range(m+1)]
    boxes=[L['to_bernstein'](a)]
    while len(boxes)<N:
        boxes=[p for a in boxes for p in L['split_line'](a)]
        scale <<= m
    need(len(boxes)==N and all(min(row)>=0 for row in boxes))
    return [(Q(min(row),scale),Q(max(row),scale)) for row in boxes]

def cells(name):
    raw=(base/name).read_bytes()
    need(sha256(raw).hexdigest()=='de334930c799755f93e9aa3247b85ad242c94810b7b2de0b22b8f7c4763af935')
    cert=L['parse_certificate'](raw.decode('utf-8'))
    f,d=cert['f_int'],cert['D']
    F=[L['chebyshev_to_power'](f)]
    P=L['build_phi2'](cert['Q_int'],d)
    A,U=L['build_a2_u4'](P)
    E=L['divide_by_one_minus_x'](L['build_k64'](F,A,U,d))
    de=32*d**4
    J=pc(pm([[1],[-1]],U),pm([[1,1],[1,1]],A),1,-1)
    X=pc(pm(F,J),pm(pm([[2,0,-2],[2,0,-2]],A),L['diff_x'](F)),1,1)
    hh=heights(F,d)
    # F/d, A/(2d), X/(8d^2), E/(32d^4) are the normalized polynomials.
    def rt(j,k):return [(j+2*i,(-1)**i*comb(k,i)) for i in range(k+1)]
    def val(p,scale,j,k,l):return grid(p,scale,rt(j,k),[(l,1)])
    U=val(A,d,3,2,1)
    V=val(X,4*d*d,2,1,0)
    Zu=val(pm(F,A),d*d,4,2,2)
    Rv=val(X,4*d*d,2,2,0)
    # Return flux must cancel even on the upper half (v is even).
    need(sum(V)==0)
    # Integration by parts gives integral z u dmu = -integral r v dmu.
    need(2*sum(Zu)==-sum(Rv))
    print('Computing polynomial moments',N,M,flush=True)
    E2=pm(E,E)
    # For weight 2*t**j*r**power*s**l*p/k, enclose the integral of sqrt(E).
    def bounds(p,k,j,power,l):
        T=[val(pm(p,g),k*b,j,power,l) for g,b in (([[1]],1),(E,de),(E2,de**2))]
        out=[]
        for v,w,z in zip(*T):
            need(min(v,w,z)>0)
            low=root(4*w**3/z); high=1+root(4*v*w)
            need(high>=low)
            out.append((low,high))
        return out
    T=bounds([[1]],1,3,1,0)
    RT=bounds([[1]],1,3,2,0)
    ZT=bounds(F,d,4,1,1)
    wh=[(5,16),(7,-32),(9,16)]
    gh=lambda g,k:grid(g,k,wh,[(0,1),(2,-1)])
    H=sum(root(x*y)+1 for x,y in zip(gh(P,2*d),gh(pm(P,E),2*d*de)))
    print('H/pi <=',H,'/',S,flush=True)
    def point(v):return (S*v//1,-((-S*v)//1))
    blocks=[]
    for k in range(N*M):
        i,j=k%N,k//N
        zl,zh=hh[i]
        z=(S*zl*j//M,-((-S*zh*(j+1))//M))
        r=(S*(N*N-(i+1)**2)//(N*N),-(-S*(N*N-i*i)//(N*N)))
        # (radius, height, U, T, V-prime, W, G, C), all in units 1/S
        blocks.append((r,z,point(2*U[k]),T[k],point(V[k]),ZT[k],point(2*Zu[k]-Rv[k]),RT[k]))
    return blocks,H

def neg(x):return -x[1],-x[0]
def times(x,y):
    a,b=x;c,d=y
    p=(a*c,a*d,b*c,b*d)
    return min(p),max(p)
def plus(*terms):return sum(t[0] for t in terms),sum(t[1] for t in terms)
def reflect(q):
    r,z,u,b,v,w,g,c=q
    return r,neg(z),neg(u),b,v,neg(w),g,c

def angles(n):
    # pi to <2e-45 by Machin. Taylor polynomials about zero at pi0*k/n.
    def atan(b):return sum(Q((-1)**i,(2*i+1)*b**(2*i+1)) for i in range(36))
    pi0=(16*atan(5)-4*atan(239))
    pi0=Q((pi0*10**45)//1,10**45)
    def sc(x):
        a,b=x,Q(1);p,q=a,b
        for j in range(1,36):
            a*= -x*x/((2*j+1)*(2*j))
            b*= -x*x/((2*j)*(2*j-1))
            p+=a;q+=b
        return p,q
    def iv(x):return S*x//1-1,S*x//1+2
    need(0<n<=1024)
    out=[]
    a,b=sc(Q(0))
    for j in range(n):
        c,d=sc(pi0*(j+1)/n)
        co=iv((c-a)*n/pi0);si=iv((b-d)*n/pi0)
        out.append((co,si,S-iv(d)[0]))
        a,b=c,d
    return out

def integrate(cells,H,n):
    arcs=angles(n)
    ans=0
    for i,(r,z,u,b,v,w,g,c) in enumerate(cells):
        for j in range(i+1):
            y=cells[j]
            for R,Z,U,B,V,W,G,C in (y,reflect(y)):
                m=plus(times(c,V),times(C,v))[1]*S
                p=plus(times(neg(w),U),times(g,B),times(neg(W),u),times(G,b))
                q=plus(times(w,B),times(g,U),times(neg(W),b),times(neg(G),u))
                f=max(abs(z[1]-Z[0]),abs(Z[1]-z[0]))**2+max(abs(r[1]-R[0]),abs(R[1]-r[0]))**2
                t=2*r[1]*R[1]
                score=0
                for a,h,d in arcs:
                    k=m+times(p,a)[1]
                    l,rh=times(q,h)
                    # N at opposite azimuth arcs differs only by the sine sign.
                    # k, l, rh are in units S^-3. D is in units S^-1.
                    pay=max(0,-k-rh)+max(0,l-k)
                    if pay:
                        D=isqrt(f+(t*d+S-1)//S)+1
                        score+=pay*S//D**3
                ans+=score*(2 if i!=j else 1)
    # Both signs of first height give identical angular averages.
    # 2/(H/pi) * 2 * sum_ij sum_(sign y) sum_(2n arcs)/(2n)
    rate=Q(2*ans,n*H)
    print('arcs',2*n,'gap lower (millionths)',rate*10**6//1)
    return rate
if __name__=='__main__':
    blocks,H=cells(sys.argv[1])
    rate=integrate(blocks,H,40)
    need(H==15019049873198)
    need(rate>=Q(223440,10**6))
    need(Q('8.568830824320')**4<Q('7.36605')**4*Q('1.223440')**3)
    print('PASS: limiting ACN/c >= 1.223440 and length/ACN^(3/4) < 7.36605')
