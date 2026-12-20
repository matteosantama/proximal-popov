"""Exact verification for the appendix of The proximal Popov method.
Run python3 verify.py next to integers.txt. The only dependency is Python 3.
Shifts are formal. No numerical linear algebra or sampled signs are used.
"""
from pathlib import Path
from math import comb
if not __debug__: raise RuntimeError("Run without -O")
table=[list(map(int,s.split())) for s in Path(__file__).with_name("integers.txt").read_text().splitlines()]
(M,nrows,nedges),*lines=table
rows,edges=lines[:nrows],lines[nrows:]
assert (M,nrows,nedges)==(432000000,20,len(edges)) and nedges==219
assert all(a in (0,1) and b in (0,1) and abs(j)<=20 and w>0 for a,b,j,w in rows)
assert sum((b-a)*w for a,b,j,w in rows)==M and sum(j*w for a,b,j,w in rows)==0
assert all(t in (0,1) and w>0 for a,b,j,t,w in edges)
labels={i for e in edges for i in e[:2]}
seen={0}
for _ in labels:
    for i,j,*_ in edges:
        if i in seen or j in seen: seen.update((i,j))
assert seen==labels and len(labels)==108

# The two routes from one predictor to the next in the lower bound.
def check_link(i,j,k,num,den):
    mass=sum(w for a,b,d,t,w in edges if (a,b,d,t)==(i,j,k,0))
    assert 99999965*mass*den > num*10**15
check_link(0,30,0,6,5)
check_link(24,30,0,2,1)
check_link(0,24,-1,1,6)
check_link(24,31,0,11,10)
check_link(0,31,-1,7,5)
print('Support balance, graph connectivity and paths verified.', flush=True)

# P is Z[J][s,s^{-1}], J^2=-3. The coefficient of s^k is a+bJ.
class P(dict):
    def __init__(self,src=()):
        super().__init__((k,(a,b)) for k,(a,b) in src if a or b)
    def __add__(self,o):
        d=self.copy()
        for k,(c,e) in o.items():
            a,b=d.get(k,(0,0)); d[k]=a+c,b+e
        return P(d.items())
    def __neg__(self): return (-1)*self
    def __sub__(self,o): return self+(-o)
    def __rmul__(self,n): return P((k,(n*a,n*b)) for k,(a,b) in self.items())
    def __mul__(self,o):
        d={}
        for i,(a,b) in self.items():
            for j,(c,e) in o.items():
                r,t=d.get(i+j,(0,0)); d[i+j]=(r+a*c-3*b*e,t+a*e+b*c)
        return P(d.items())
    def __invert__(self): return P((-k,v) for k,v in self.items())
    def re(self): return P((k,(a,0)) for k,(a,b) in self.items())
    def im(self): return P((k,(b,0)) for k,(a,b) in self.items())
    def quotient(self,o):
        # Exact Laurent division. Top exponent and bottom exponent add under multiplication.
        assert o
        if not self: return P()
        lo=min(self)-min(o); hi=max(self)-max(o)
        j=max(o); a,b=o[j]; m=a*a+3*b*b
        d=self.copy(); ans={}
        for i in range(hi,lo-1,-1):
            c,e=d.get(i+j,(0,0))
            if c==e==0: continue
            r,x=divmod(c*a+3*e*b,m); t,y=divmod(e*a-c*b,m)
            assert x==y==0
            ans[i]=r,t
            for k,(v,w) in o.items():
                h,l=d.get(i+k,(0,0)); d[i+k]=h-r*v+3*t*w,l-r*w-t*v
        assert not P(d.items())
        return P(ans.items())
    def value(self,x):
        # Evaluate shift-symmetric polynomials at s + s^{-1} = x.
        assert self==~self and not self.im()
        u,v=2,x; ans=self.get(0,(0,0))[0]
        for k in range(1,max(self,default=0)+1):
            ans+=self.get(k,(0,0))[0]*v; u,v=v,x*v-u
        return ans
def s(k,a=1,b=0): return P([(k,(a,b))])
I=s(0); U=s(1); X=U+~U; Q=2*I-X
# A piece consists of the determinant of its eliminated interior and
# that determinant times its remaining boundary matrix. Different pieces
# have disjoint interiors. See the appendix for the elimination invariant.
def dets():
    # A piece is a bordered Schur complement W divided by the interior determinant d.
    pieces=[]
    for i,j,k,t,w in edges:
        g=s(0,3*w) if t==0 else s(0,0,-w)
        W={}
        for a,b,v in [(i,i,g),(j,j,g),(i,j,-g*s(k)),(j,i,-g*s(-k))]:
            W[a,b]=W.get((a,b),P())+v
        pieces.append((I,W))
    for _ in range(len(labels)-1):
        neighbors={i:set() for d,W in pieces for i,j in W}
        for d,W in pieces:
            for i,j in W:
                if i!=j: neighbors[i].add(j)
        def degree(i): return len(neighbors[i]),sum(len(neighbors[j]) for j in neighbors[i]),i
        h=min(set(neighbors)-{0},key=degree)
        D=I; T={}; rest=[]
        for d,W in pieces:
            if (h,h) not in W:
                rest.append((d,W)); continue
            T={ij:d*v for ij,v in T.items()}
            for ij,v in W.items(): T[ij]=T.get(ij,P())+D*v
            D=D*d
        p=T[h,h]; assert p and p==~p
        C=sorted(neighbors[h]); W={}
        for idx,i in enumerate(C):
            for j in C[idx:]:
                v=(p*T.get((i,j),P())-T[i,h]*T[h,j]).quotient(D)
                W[i,j]=v; W[j,i]=~v
        pieces=rest+[(p,W)]
    D=I; W=P()
    for d,V in pieces:
        assert set(V)=={(0,0)}
        W=d*W+D*V[0,0]; D=D*d
    assert D==~D and W==~W and max(W)==148 and max(D)==124
    return W,D
def reduced():
    W,D=dets()
    a,b=(99999965*M)*W.re(),(99999965*M)*W.im()
    c,d=(3*10**15)*D.re(),(3*10**15)*D.im()
    r0=(c*c+3*d*d).value(1)
    j=171*M*r0-120*(a*c+3*b*d).value(1)
    l=-37*M*r0-120*(b*c-a*d).value(1)
    assert r0>0 and 10**12*j//(120*M*r0)==44447 and -3*10**12*l//(120*M*r0)==521248
    print('Corrections times 10^12, rounded down:',10**12*j//(120*M*r0),-3*10**12*l//(120*M*r0),flush=True)
    a=120*r0*a+Q*(j*c-3*l*d)
    b=120*r0*b+Q*(j*d+l*c)
    c,d=120*r0*c,120*r0*d
    A=B=C=P(); T=M*I
    for i,z,k,w in rows:
        if i==0 and z==0: A=A+w*(I-s(k))
        if i==0 and z==1: A=A+w*I; B=B+w*s(k)
        if i==1 and z==0: C=C+w*s(k); T=T+w*I
        if i==1 and z==1: T=T+w*(I-s(k))
    E=-U*A-(I-U)*C-~B; F=U*A-C-M*I; Z=T-U*B
    r=U*B+(I-U)*T; r=r+~r
    k=Z*~Z; m=r*(A+~A)-E*~E; N=r*F-Z*E
    g=(~F)*Z*E
    H=(A+~A)*k+r*F*~F-g-~g
    assert 48*r==2*M*(164*I) + 3*M*(43*Q+17*Q*Q)
    # At s=(1+J)/2 the formal slopes vanish on a regular hexagon.
    # F + Z*(3+J)/6 must equal 2M*(37/40 + J*57/40).
    def at_hexagon(p):
        powers=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
        a=b=0
        for j,(c,d) in p.items():
            u,v=powers[j%6]
            a+=c*u-3*d*v
            b+=c*v+d*u
        return a,b  # twice the value
    assert at_hexagon(120*F + 20*(s(0,3,1)*Z))==(12*M*37,12*M*57)
    assert r.value(1)==4572000000 and k.value(1)==3386529000000000000
    assert r.value(1)>0 and 6*57*M*r.value(1)>40*k.value(1)
    # Cleared 3 x 3 determinant.
    det=-H*(c*c+3*d*d)+2*(3*m+k)*(a*c+3*b*d)-6*(N+~N)*(b*c-a*d)-12*r*(a*a+3*b*b)
    p=det.quotient(Q*Q*(X-I)*(X-I))
    assert p==~p and not p.im()
    print("Degrees, order and pivot checks:",max(W),max(D),max(p),r.value(1),k.value(1),flush=True)
    return p
bounds=[-32,-28,-24,-16,-8,0,4,8,16,20,22,23,24,26,28,30,32]
mins=[121288,3002283,2756626,2856175,7096148,463067594,253911,2119341406,
      25153027026,1749446849,12680304,1941547,90919071,1202666,945401,143170]
def positive(p):
    n=max(p); h=[p.get(k,(0,0))[0] for k in range(n+1)]
    assert n==305 and h[0]>0
    # For P(s+s^-1)=p(s), compute P(X) by s^k+s^-k=X*(s^(k-1)+s^(1-k))-(s^(k-2)+s^(2-k)).
    c=[h[0]]+[0]*n; v=[2]; w=[0,1]
    for k in range(1,n+1):
        for i,u in enumerate(w): c[i]+=u*h[k]
        v,w=w,[a-b for a,b in zip([0]+w,v+[0,0])]
    # Compute (1+z)^n 16^n P((a+bz)/(16+16z)) by Horner with linear factors.
    choose=[comb(n,i) for i in range(n+1)]
    den=h[0]<<(4*n)
    for a,b,t in zip(bounds,bounds[1:],mins):
        f=[c[n]]; g=[1]
        for k in range(n-1,-1,-1):
            g=[(x+y)<<4 for x,y in zip(g+[0],[0]+g)]
            f=[a*x+b*y+c[k]*v for x,y,v in zip(f+[0],[0]+f,g)]
        low=min(10**10*v//(den*u) for u,v in zip(choose,f))
        assert low==t>0
        print(a,b,low,flush=True)
    assert len(mins)==len(bounds)-1 and bounds[0]==-32 and bounds[-1]==32
    assert all(a<b for a,b in zip(bounds,bounds[1:]))
if __name__=="__main__":
    positive(reduced())
    print('All exact checks passed.')
