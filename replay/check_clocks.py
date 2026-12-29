"""Finite exact arithmetic checks. Run under Python 3 with assertions enabled."""
from fractions import Fraction as Q
from itertools import product, accumulate
from collections import Counter
if not __debug__: raise RuntimeError("Enable assertions")

def mv(M,x):
    return tuple(sum(a*b for a,b in zip(row,x)) for row in M)
def tr(M): return tuple(zip(*M))
def mm(A,B): return tuple(mv(tr(B),row) for row in A)
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def scale(c,v): return tuple(c*x for x in v)
I=((1,0),(0,1))
J=((0,-1),(1,0))
H=((1,0),(0,-1))
F=((0,1),(1,0))
rot=[(J,I),(H,F),(I,J)]
assert mm(J,H)!=mm(H,J)
def act(d,K,v):
    # n=m=2, s=2 d log(2), ordered upper and lower vector blocks
    return (scale(Q(2)**(-d),mv(K[0],v[0])),scale(Q(2)**d,mv(K[1],v[1])))
def shear(x,v):
    return v[0],tuple(a+b for a,b in zip(v[1],mv(x,v[0])))
def mul(K,L): return tuple(mm(a,b) for a,b in zip(K,L))
def inv(K): return tuple(map(tr,K))

tested=0
for w in product(range(3),repeat=6):
    v=((Q(1),Q(-3)),(Q(2),Q(5)))
    K=(I,I)
    d=0
    history=[(d,K,v)]
    for i in w:
        v=act(i+1,rot[i],v)
        K=mul(rot[i],K)
        d+=i+1
        history.append((d,K,v))
    x=((1,w[-1]+1),(-2,w[0]))
    z=shear(tuple(scale(-1,r) for r in x),v)
    for dj,Kj,truth in history:
        R=mul(Kj,inv(K))
        delta=dj-d
        assert act(delta,R,shear(x,z))==truth
        pred=act(delta,R,z)
        assert pred[0]==truth[0]
        twist=mm(mm(R[1],x),tr(R[0]))
        assert sub(pred[1],truth[1])==scale(-Q(4)**delta,mv(twist,truth[0]))
        tested+=1
print("Endpoint reconstruction and exact omitted shear error:",tested,"prefixes")

# Integer quarter units. Include exact equality at the stopping boundary.
counts=Counter()
for w in product((4,8,12),repeat=6):
    S=list(accumulate(w,initial=0))
    for t in range(S[-1]+1):
        for delay in (0,1,2,4,5,8,9,12,16,20):
            tau=next(j for j,s in enumerate(S) if s>=t-delay)
            for radius in (1,5,9):
                missed=[j for j,s in enumerate(S) if j<tau and abs(t-s)<=radius]
                assert len(missed)<=1+(2*radius)//4
                if missed:
                    assert delay<radius
                    counts["cropped"]+=1
                counts["total"]+=1
print("Stopped windows:",counts["total"],"with cropping:",counts["cropped"])

# Compare direct affine products with integer binary indexing for biased words.
total=0
for n in range(1,13):
    law={}
    for w in product((0,1),repeat=n):
        a,b,weight=1,0,1
        for bit in w:
            a,b=2*a,2*b+bit
            weight*=1 if bit else 6
        assert a==2**n and b==sum(bit<<j for j,bit in enumerate(reversed(w)))
        assert b not in law
        law[b]=weight
        total+=1
    assert len(law)==2**n and sum(law.values())==7**n
    assert sum(bin(b).count('1')*v for b,v in law.items())==n*7**(n-1)
print("Distinct binary endpoint indices per level and exact biased masses:",total,"words")
# 3-adic observations, direct full integers vs. updating one residue.
cases=0
for b in range(1,5):
    m=3**b
    for suffix in product((0,1),repeat=5):
        itineraries=set()
        for start in range(2**9):
            y=start
            q=y%m
            path=[q]
            for i in suffix:
                y=2*y+i
                q=(2*q+i)%m
                assert y%m==q
                path.append(q)
            itineraries.add(tuple(path))
            cases+=1
        assert len(itineraries)==min(m,2**9)
print("Residue itinerary checks:",cases,"prefix, suffix and precision triples")
print("Finite algebra and counting only. No rigidity or limit theorem tested.")
