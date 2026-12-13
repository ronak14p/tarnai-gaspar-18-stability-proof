#!/usr/bin/env python3
"""Separate deletion systems. No imports from the main checker.
Uses the main proof's bounds on the exact inverse and weights."""
import json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
d=json.loads(Path(__file__).with_name('certificate.json').read_text())
Y=[[F(n,10**42) for n in p] for p in d['center']]
def require(b):
    if not b: raise ArithmeticError('cross-check failed')
def dot(p,q):return sum(u*v for u,v in zip(p,q))
E=[(i,j) for i,j in combinations(range(18),2) if dot(Y[i],Y[j])>F(64,100)]
require(E==[tuple(e) for e in d['edges']])

def solve(edge):
    # Rows: 33 dot derivatives, 18 tangent constraints and 3 rotation constraints.
    # Truncated coordinates for the linear solve only.
    s=10**21
    a=[[0]*55 for _ in range(54)]
    y=[[int(u*s) for u in p] for p in Y]
    for r,(i,j) in enumerate(e for e in E if e!=edge):
        for k in range(3):
            a[r][3*i+k]=y[j][k]
            a[r][3*j+k]=y[i][k]
        a[r][-1]=s
    for i,p in enumerate(y):
        for k in range(3):
            a[33+i][3*i+k]=p[k]
            a[51+(k+1)%3][3*i+k]=p[(k+2)%3]
            a[51+(k+2)%3][3*i+k]=-p[(k+1)%3]
    # Fraction-free elimination. Only the residual certifies the answer.
    prev=1
    for k in range(54):
        j=max(range(k,54),key=lambda i:abs(a[i][k]))
        a[k],a[j]=a[j],a[k]
        pivot=a[k][k]
        for i in range(k+1,54):
            t=a[i][k]
            for h in range(k+1,55):
                a[i][h]=(pivot*a[i][h]-t*a[k][h])//prev
        prev=pivot
    u=[0]*54
    for i in reversed(range(54)):
        u[i]=F(a[i][-1]*10**40-dot(a[i][i+1:54],u[i+1:]),a[i][i])
        u[i]=int(u[i])
    return [[F(t,10**40) for t in u[i:i+3]] for i in range(0,54,3)]

for e in E:
    U=solve(e)
    r=[dot(p,v) for p,v in zip(Y,U)]
    for k in range(3):
        i,j=(k+1)%3,(k+2)%3
        r.append(sum(p[i]*v[j]-p[j]*v[i] for p,v in zip(Y,U)))
    r.extend(dot(Y[i],U[j])+dot(Y[j],U[i])-1 for i,j in E if (i,j)!=e)
    s=sum(dot(u,u) for u in U)
    require(s<1100**2 and dot(r,r)<F(1,10**32))
    # At X residual < 2e-16. Restoring omitted row by adding slack d
    # exactly cancels it. Hence |1-d*w| <= .4*2e-16 and
    # ||U - V_e|| <= (25 + .4*1100)*2e-16 < 1e-13.
    err=F(1,10**13)
    if e in ((0,8),(1,11)):
        require((F('1092.527371390')+err)**2<s<(F('1092.527371391')-err)**2)
    else: require(s<(124-err)**2)
print('PASS 34 independent deletion solves, residual < 1e-16 at Y, response error < 1e-13')
R=F(1200,10**7)
rho=F(2,1000)
require(1100+465*R*1200<1200 and F(1100,10**7)+465*rho**2<rho)
require(930*R<F('.112') and 1-F('.4')*R*1200>F('.942'))
require((930+F('1.6')*1200*F('1.112')/F('.942'))/F('.888')<3600)
require(3600*R<1 and 465*1200*R<67)
print('PASS contraction, shell exclusion, curvature, branch gap constants')
path=Path(__file__).with_name('sources')/'code18'
pts=[[F(t) for t in line.split(',')] for line in path.read_text().splitlines()]
require(len(pts)==18 and all(len(p)==3 for p in pts))
require(max(abs(dot(p,q)-dot(u,v)) for p,u in zip(pts,Y) for q,v in zip(pts,Y))<F(4,10**16))
print('PASS reference Gram comparison < 4e-16 for all 324 entries at Y')
