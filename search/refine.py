"""Search hints only. The integer verifier decides the bound."""
import numpy as np
from scipy.special import roots_jacobi, eval_jacobi
from numpy.polynomial.chebyshev import chebvander, chebder
from scipy.linalg import solve, cho_factor, cho_solve
from scipy.fft import dctn
import json, sys, os
def G(n,a,b):
    x,u=roots_jacobi(n,a,b)
    return (1+x)/2, u/2**(a+b+1)
def C(x,d):
    V=chebvander(2*x-1,d)
    return V, V[:,:d]@chebder(np.eye(d+1),scl=2)
def kernel(xp,xq,yp,yq,weight):
    def pair(A,B):
        return (A[:,:,None]*B[:,None,:]).reshape(A.shape[0],-1)
    n,m,u,v=xp.shape[1],xq.shape[1],yp.shape[1],yq.shape[1]
    return (pair(xp,xq).T @ weight @ pair(yp,yq)).reshape(n,m,u,v).transpose(0,2,1,3).reshape(n*u,m*v)
def nodes(n):
    return (1-np.cos(np.pi*np.arange(n+1)/n))/2
class Problem:
    def __init__(self,d,j,n=115,m=70,grid=False):
        x,l=G(n,2,2)
        y,t=G(m,1,-.5)
        self.weight=4*np.outer(l,t)
        if grid:
            x=nodes(n)
            x[-1]=1-1e-6
            y=nodes(m)
            self.weight=np.ones((n+1,m+1))
        self.x,self.y=x,y
        r,w=x[:,None],y[None,:]
        h=1-r
        self.r,self.w=r,w
        self.D,self.J=d,j
        self.N=(d+1)*(j+2)
        xv,xw=G(d+3,.5,1)
        self.v=4*xw @ C(xv,d)[0]
        self.dv=np.pad(self.v,(0,self.N-len(self.v)))
        B,G1=C(x,d)
        T,G2=C(y,j)
        One=T[:,:1]
        self.L=[B,G1,h*B,h*B,h*((2-4*r)*B+r*h*G1)]
        self.R=[One,One,T,T-(1-w).T*G2,T]
        self.IX=[slice(0,d+1)]*2+[slice(d+1,None)]*3
    def eval(self,z,der=False,bar=0):
        r,w=self.r,self.w
        h=1-r
        F,Fp,P,A,U=[L@z[I].reshape(self.D+1,-1)@R.T for I,L,R in zip(self.IX,self.L,self.R)]
        P+=1; A+=1; U+=2-3*r
        D=r*w
        C=D*(-F+2*h*Fp)
        X=F*(1-w)*U+C*A
        Y2=4*r**2*h*w
        K=F**2-X*X-Y2*A*A
        E=K/h
        if bar:
            E=E-3.0e-5
            K=E*h
        self.P,self.E=P,E
        self.min=np.array((F.min(),P.min(),E.min()))
        self.ind=np.unravel_index(E.argmin(),E.shape)
        if self.min.min()<=0:
            return 1e6
        if bar and not der: return -bar*np.log(E).sum()
        V=self.dv@z
        W=self.weight*np.sqrt(E)
        H=np.sum(W*P)
        self.V,self.H=V,H
        cost=(12*np.pi*V**4/H**3)**.25
        if not der: return cost
        dx=[(1-w)*U-D*A,2*D*h*A,0,C,F*(1-w)]
        ddx={(0,3):-D,(1,3):2*D*h,(0,4):1-w}
        dh=[((F if i==0 else 0) -X*dx[i] - (Y2*A if i==3 else 0))/K for i in range(5)]
        G=np.zeros(self.N)
        J=np.zeros((self.N,self.N))
        for i in range(5):
            L,R,I=self.L[i],self.R[i],self.IX[i]
            G[I]+=(L.T @ (-2*bar*dh[i] if bar else W*(dh[i]*P+(i==2))) @ R).ravel()
            for j in range(i+1):
                X2=ddx.get((j,i),0)
                d2=((i==j==0)-dx[i]*dx[j]-X*X2-(Y2 if i==j==3 else 0))/K-dh[i]*dh[j]
                val=W*(d2*P+dh[i]*(j==2)+dh[j]*(i==2))
                if bar: val=-2*bar*(d2-dh[i]*dh[j])
                M=kernel(L,self.L[j],R,self.R[j],val)
                J[I,self.IX[j]]+=M
                if i!=j: J[self.IX[j],I]+=M.T
        if bar:
            self.g=G; self.hess=J
            return -bar*np.log(E).sum()
        g=self.dv/V
        self.g=g-0.75*G/H
        self.hess=0.75*(np.outer(G/H,G/H)-J/H)-np.outer(g,g)
        return cost
    def estimateP(self,d,j):
        def point(k):
            return np.cos(np.pi*(np.arange(k)+.5)/k)
        def make(x,d,a,b): return eval_jacobi(np.arange(d+1)[None,:],a,b,x[:,None])
        L=make(2*self.x-1,d,2,2)
        R=make(2*self.y-1,j,1,-.5)
        W=self.weight*self.P*self.E
        H=kernel(L,L,R,R,W)
        g=L.T@(W*self.E**(-.25))@R
        q=solve(H,g.ravel(),assume_a='pos').reshape(d+1,j+1)
        V=make(point(d+1),d,2,2)@q@make(point(j+1),j,1,-.5).T
        P=dctn(V,type=2)/V.size
        P[0,:]*=.5;P[:,0]*=.5
        return P
    def value(self,P):
        T=C(self.x,P.shape[0]-1)[0] @ P @ C(self.y,P.shape[1]-1)[0].T
        ep=self.E*T*T
        H=np.sum(self.weight*self.P*ep*(3-ep*T*T)*.5)
        return (12*np.pi*self.V**4/H**3)**.25
def read(d,j):
    with open('start.json') as f: obj=json.load(f)
    F=np.array(obj['f_int'])/obj['D']
    Q=np.array(obj['Q_int'])/obj['D']
    z=np.zeros((d+1,j+1))
    z[:len(F),:Q.shape[1]]=Q
    return np.concatenate((np.pad(F,(0,d+1-len(F))),z.ravel())),np.array(obj['P_int'])/obj['Z'],obj
def solveit(d,j,iterations,k,m):
    obj=Problem(d,j,210,112)
    z,_,cert=read(d,j)
    b=Problem(d,j,7*d,7*j,True)
    for t in range(iterations):
        bar=[4.5e-13,1.7e-13,8.e-14][min(t//20,2)]
        cost=obj.eval(z,True)
        f=np.log(cost)+b.eval(z,True,bar)
        if f>1e5:
            raise ValueError(('Infeasible',b.min,obj.min))
        g=obj.g+b.g
        J=obj.hess+b.hess
        ridge=[5.e-8,1.e-8,2.e-9,4.e-10][min(t//15,3)]
        while True:
            try:
                fac=cho_factor(J+ridge*np.eye(len(g)),check_finite=False)
                break
            except np.linalg.LinAlgError:
                ridge*=5
                if ridge>1.e6: raise
        step=-cho_solve(fac,g,check_finite=False)
        for i in range(40):
            frac=2.**(-i)
            z2=z+step*frac
            if b.eval(z2,False,bar)+np.log(obj.eval(z2)) < f:
                z=z2
                break
        if t%5==0:
            print('%d bar %.1e cost %.13f pred %.2g ridge %.2g factor %.2g grid %.2g'%(t,bar,cost,g@step,ridge,frac,b.min.min()),flush=True)
        if i==39 and t>=60: break
    D=10**12
    Z=10**12
    z=np.rint(z*D)/D
    grid=Problem(d,j,12*d,12*j,True)
    grid.eval(z)
    print("rounded grid mins",grid.min)
    q=Problem(d,j,284,171)
    print("cost",q.eval(z),"V,H",q.V,q.H)
    for k,m in [(42,24),(k,m)]:
        P=q.estimateP(k,m)
        print('cost with P',k,m,q.value(P),'pmax',abs(P).max())
        val=q.value(np.rint(P*Z)/Z)
        print('cost with rounded P',val)
        cert.update(deg_F=d,deg_Qr=d,deg_Qw=j,P_mr=k,P_mw=m,D=D,Z=Z,
           f_int=np.rint(z[:d+1]*D).astype(int).tolist(),Q_int=np.rint(z[d+1:]*D).astype(int).reshape(d+1,j+1).tolist(),P_int=np.rint(P*Z).astype(int).tolist(),
           target_num=int(np.ceil(val*1e11))+2,target_den=10**11)
        with open(os.path.join(os.environ['MINI_RESULTS_DIR'],f'trial_{k}_{m}.json'),'w') as o:
            json.dump(cert,o)
if __name__=='__main__': solveit(*map(int,sys.argv[1:]))
