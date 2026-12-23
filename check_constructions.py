"""Exact check of the constructions for Erdos #1084, n = 2d+1 and n = 2d+2.
Points are written in units where the minimum distance squared is 1.
Cross-polytope vertices are +-e_i/sqrt2. The apex over the facet with sign vector s is a*s with
a = (1+sqrt(d+1))/(d*sqrt2). All squared distances lie in Q(sqrt(d+1)); they are held as x + y*sqrt(d+1).
"""
from fractions import Fraction as F
from math import isqrt
import sys
def sign(x,y,D):
    """sign of x + y*sqrt(D), exact"""
    if y==0: return (x>0)-(x<0)
    r=isqrt(D)
    if r*r==D: v=x+y*r; return (v>0)-(v<0)
    if x>=0 and y>0: return 1
    if x<=0 and y<0: return -1
    c=x*x-y*y*D                      # x and y have opposite signs, c != 0
    return (1 if c>0 else -1) if x>0 else (-1 if c>0 else 1)
def contacts(d,apexes):
    D=d+1
    # a = (1+r)/(d sqrt2): a^2 = (1+D+2r)/(2d^2);  2*a/sqrt2 = (1+r)/d
    a2=(F(1+D,2*d*d),F(2,2*d*d)); c=(F(1,d),F(1,d))
    n=2*d+len(apexes); hit=0
    def look(x,y):
        s=sign(x-1,y,D); assert s>=0,'two points closer than 1'; return s==0
    hit+=2*d*(d-1)                    # cross-polytope: opposite pairs at sqrt2, the rest at distance 1
    for s in apexes:
        for i in range(d):
            for e in(1,-1):           # |a s|^2 + 1/2 - 2 (a/sqrt2) s_i e
                hit+=look(d*a2[0]+F(1,2)-c[0]*s[i]*e, d*a2[1]-c[1]*s[i]*e)
    for i in range(len(apexes)):
        for j in range(i):
            t=sum(p!=q for p,q in zip(apexes[i],apexes[j]))
            hit+=look(4*t*a2[0],4*t*a2[1])
    return n,hit
def main(M=130):
    for d in range(3,M):
        one=(1,)*d
        n,h=contacts(d,[one]); assert (n,h)==(2*d+1,d*(2*d-1)),(d,h)
        r=isqrt(d+1); special = r*r==d+1 and r%2==1
        if special: t=(r-1)**2//2; two=(-1,)*t+(1,)*(d-t)
        else: two=(-1,)*d
        n,h=contacts(d,[one,two]); assert (n,h)==(2*d+2,2*d*d+(1 if special else 0)),(d,h)
        if special: print('d',d,'n',n,'contacts',h,'= 2d^2+1, apexes differ in',t,'signs')
    print('all constructions exact for 3 <= d <',M)
main()
