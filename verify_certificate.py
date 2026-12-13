#!/usr/bin/env python3
"""Exact finite checks for the 18-point stability theorem. Standard Python >=3.9."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import json, sys

S = 10**42                         # input denominator
D = 10**50                         # approximate inverse denominator
T = 10**36                         # interval denominator
P = (1,0,6,9,5,4,2,10,11,3,7,8,14,16,12,17,13,15)
N = 55

def check(ok, why):
    if not ok:
        raise ValueError(why)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def transpose(x):
    return list(zip(*x))

def sq(x):
    return dot(x,x)

def frob2(a):
    return sum(map(sq,a))

def automorphisms(edges):
    adj = [{j for j in range(18) if tuple(sorted((i,j))) in edges} for i in range(18)]
    def visit(m):
        if len(m)==18:
            yield tuple(m[i] for i in range(18))
            return
        i=max(set(range(18))-m.keys(),key=lambda i:(len(adj[i]&m.keys()),len(adj[i]),-i))
        for j in sorted(set(range(18))-set(m.values())):
            if len(adj[i])==len(adj[j]) and all((k in adj[i])==(v in adj[j]) for k,v in m.items()):
                yield from visit({**m,i:j})
    return set(visit({}))

def matrix(y,edges):
    a=[[0]*N for _ in range(N)]
    for i,p in enumerate(y):
        a[i][3*i:3*i+3]=p
        x1,x2,x3=p
        for r,t in enumerate(((0,-x3,x2),(x3,0,-x1),(-x2,x1,0)),18):
            a[r][3*i:3*i+3]=t
    for k,(i,j) in enumerate(edges,21):
        a[k][3*i:3*i+3]=y[j]
        a[k][3*j:3*j+3]=y[i]
        a[k][-1]=-S
    return a

def inverse_guess(a):
    # This truncated elimination is untrusted. Only the integer residual matters.
    m=[[v*D//S for v in row]+[D*int(i==j) for j in range(N)] for i,row in enumerate(a)]
    for k in range(N):
        i=max(range(k,N),key=lambda j:abs(m[j][k]))
        m[k],m[i]=m[i],m[k]
        t=m[k][k]
        check(t!=0,'zero pivot')
        m[k]=[v*D//t for v in m[k]]
        for j in range(N):
            if j!=k and m[j][k]:
                t=m[j][k]
                m[j]=[u-t*v//D for u,v in zip(m[j],m[k])]
    return [r[N:] for r in m]

class I:
    """Closed [lo/T,hi/T], integer endpoints. Round both ways, also for negatives."""
    def __init__(self,lo,hi):
        check(lo<=hi,'interval order')
        self.l,self.h=lo,hi
    def __neg__(self):
        return I(-self.h,-self.l)
    def __add__(self,b):
        if isinstance(b,int): return I(self.l+b*T,self.h+b*T)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __sub__(self,b): return self+(-b)
    def __mul__(self,b):
        p=[a*c for a in (self.l,self.h) for c in (b.l,b.h)]
        return I(min(p)//T,-((-max(p))//T))
    def __truediv__(self,b):
        check(b.l>0,'positive divisor')
        return self*I(T*T//b.h,-((-T*T)//b.l))
    def root(self):
        check(self.l>=0,'square root')
        return I(isqrt(T*self.l),isqrt(T*self.h)+1)
    def inside(self,lo,hi,msg):
        check(F(lo)*T<self.l<=self.h<F(hi)*T,msg)
    def show(self,n):
        def fmt(z):
            w=str(abs(z)).zfill(n+1)
            return ('-' if z<0 else '')+w[:-n]+'.'+w[-n:]
        return '['+fmt(self.l*10**n//T)+', '+fmt(-((-self.h*10**n)//T))+']'

def H(v,edges):
    z=[v[i:i+3] for i in range(0,54,3)]
    return [sq(p)*I(T//2,T//2) for p in z]+[I(0,0)]*3+[dot(z[i],z[j]) for i,j in edges]

def G(v,z,B,edges):
    h=H(z,edges)
    b=[-dot(row,h) for row in B]
    return [p-q*b[-1] for p,q in zip(b[:-1],v)]

def verify(data):
    y,c=data['center'],data['cosine']
    edges=list(map(tuple,data['edges']))
    check(len(y)==18 and all(len(p)==3 and all(type(t)==int for t in p) for p in y)
          and type(c)==int,'format')
    pairs=set(combinations(range(18),2))
    check(len(edges)==34 and edges==sorted(set(edges)) and set(edges)<=pairs,'edges')
    check(all(y[j]==[-y[i][0],-y[i][1],y[i][2]] for i,j in enumerate(P)),'half turn')
    check(automorphisms(edges)=={tuple(range(18)),P},'automorphism group')
    check(F('.64869583222311652907905517143836931')+F(1,10**37)<F(c,S)
          <F('.64869583222311652907905517143836932')-F(1,10**37),'cosine')
    check(max(dot(y[i],y[j]) for i,j in pairs-set(edges))*10000 <6369*S*S,'nonedge')
    cols=transpose(y)
    check(4*sum((dot(p,q)-6*S*S*(i==j))**2 for i,p in enumerate(cols)
                for j,q in enumerate(cols))<S**4,'frame')
    res=[sq(p)-S*S for p in y]+[2*(dot(y[i],y[j])-c*S) for i,j in edges]
    check(sq(res)*10**80<4*S**4,'nonlinear residual')
    a=matrix(y,edges)
    d=inverse_guess(a)
    dt=transpose(d)
    err=sum((dot(row,col)-S*D*(i==j))**2 for i,row in enumerate(a) for j,col in enumerate(dt))
    check(err*10**80<(S*D)**2,'inverse residual')
    check(frob2(d)*100<249**2*D**2 and sq(d[-1])*10000<39**2*D**2,'inverse norms')
    print('PASS root and inverse residuals < 1e-40, graph Aut order 2, 119 nonedges')
    # Manuscript section 2 gives |B-D_guess|_F < 10^-32.
    B=[[I(u*T//D-10000,-((-u*T)//D)+10000) for u in row] for row in d]
    winners=[]
    for e,column in zip(edges,transpose(B)[21:]):
        w=-column[-1]
        w.inside('.003','.05','positive weights')
        v=[-z/w for z in column[:-1]]
        norm=sq(v).root()
        if e not in [(0,8),(1,11)]:
            norm.inside(0,124,'competitor')
            w.inside('.02','.05','competitor stress')
            continue
        w.inside('.0032474905365','.0032474905366','weak stress')
        norm.inside(*data['slope'],'slope')
        norm.inside('1092.5273713901482','1092.5273713901483','manuscript slope')
        beta=dot(v,G(v,v,B,edges))/norm
        beta.inside(*data['quadratic'],'quadratic')
        beta.inside('27540348.819384558','27540348.819384559','manuscript quadratic')
        print('PASS',e,'weight',w.show(13),'K',norm.show(13),'L',beta.show(9))
        winners.append(v)
    check(len(winners)==2,'two extremizers')
    # Validated endpoint by a posteriori residual in the contraction ball.
    v=winners[0]
    eps=I(T//10**7,T//10**7)
    z=[I(0,0)]*54
    for _ in range(18):
        f=[eps*x+g for x,g in zip(v,G(v,z,B,edges))]
        z=[I((x.l+x.h)//2,(x.l+x.h)//2) for x in f]
    r=[eps*x+g-u for x,g,u in zip(v,G(v,z,B,edges),z)]
    # For intervals across zero use the largest squared endpoint.
    check(sum(max(x.l*x.l,x.h*x.h) for x in r)*10**54<T*T,'endpoint residual')
    end=sq(z).root()+I(-2*10**9,2*10**9)
    end.inside(0,'.00012','endpoint radius')
    end.inside('.0001095295379223787731','.0001095295379223787732','manuscript endpoint')
    end.inside(*data['endpoint'],'endpoint enclosure')
    print('PASS endpoint',end.show(22))
    print('PASS all 34 contacts, other 32 response norms < 124')

if __name__=='__main__':
    try:
        path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('certificate.json')
        verify(json.loads(path.read_text()))
    except (ValueError,KeyError,TypeError,OSError) as exc:
        sys.exit('REJECT '+str(exc))
