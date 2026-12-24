"""Independent integer checks of the extension-field results.
Run with Python 3.10+.  No external packages or random numerical approximations.
"""
from fractions import Fraction
from random import Random
from itertools import product
from math import comb

def multiply(a,b,m):
    """Product in a binary field, using an irreducible polynomial m."""
    z=0
    while b:
        if b&1:z^=a
        b>>=1
        a<<=1
        if a>=1<<(m.bit_length()-1): a^=m
    return z

def inverse_table(m):
    q=1<<(m.bit_length()-1)
    return [0]+[next(b for b in range(1,q) if multiply(a,b,m)==1) for a in range(1,q)]

def poly_slopes(H):
    """Compute all lower-half integer trace coefficients before taking slopes."""
    q=len(H)
    P=H
    traces=[None]
    coeffs=[1]
    vertices=[(0,0)]
    cols=list(zip(*H))
    for k in range(1,q//2+1):
        if k>1:
            P=[[sum(x*y for x,y in zip(row,col)) for col in cols] for row in P]
        traces.append(sum(P[i][i] for i in range(q)))
        n=-sum(coeffs[k-j]*traces[j] for j in range(1,k+1))
        assert n%k==0
        coeffs.append(n//k)
        a=abs(n//k)
        if a: vertices.append((k,(a&-a).bit_length()-1))
    f=q.bit_length()-1
    vertices+=[(q-k,w+(q//2-k)*f) for k,w in reversed(vertices) if k<q//2]
    hull=[]
    for k,w in vertices:
        while len(hull)>=2:
            a,b=hull[-2]; c,d=hull[-1]
            if (d-b)*(k-c)<(w-d)*(c-a):break
            hull.pop()
        hull.append((k,w))
    return [Fraction(d-b,c-a) for (a,b),(c,d) in zip(hull,hull[1:]) for i in range(c-a)]

def rank(A):
    """Rank of binary columns presented as integer bit masks."""
    basis={}
    for a in A:
        while a:
            p=a.bit_length()
            if p not in basis:
                basis[p]=a
                break
            a^=basis[p]
    return len(basis)

def pairing(x,y):return (x&y).bit_count()%2

def test(sigma,seed,tag,n):
    q=len(sigma)
    f=q.bit_length()-1
    t=f
    assert f in (3,4,5)
    R=(f-1)//2
    P=[i for i in range(f+1) for j in range(comb(f,i))]
    P[0]=1;P[-1]=f-1
    P2=P[:]
    P2[f]=min(2,Fraction(f,2));P2[-f-1]=f-P2[f]
    Tindices=[]
    for r in range(1,R+1):
        J=[j for j in range(1,q) if j.bit_count()<=r]
        U=[sum(1<<x for x in range(q) if x&j==j) for j in J]
        W=[sum(1<<x for x in range(q) if sigma[x]&j==j) for j in J]
        B=[sum(pairing(u,w)<<i for i,u in enumerate(U)) for w in W]
        Tindices.append((U,W,B,len(J)-rank(B)))
    failures=[s[-1] for s in Tindices]
    counts=[0,0,0]
    for k in range(n):
        b=k*2 if q==8 and n==128 else seed.randrange(1<<(q-1))*2
        parity=b.bit_count()%2
        low=not any(failures) and parity
        lower=not parity and not failures[0]
        for U,W,B,_ in Tindices[1:]:
            Z=[b.bit_count()//2%2+sum(pairing(b,u)<<(1+i) for i,u in enumerate(U))]
            Z+=[2*y+pairing(b,w) for y,w in zip(B,W)]
            lower=lower and rank(Z)==len(Z)
        H=[[(-1)**(pairing(x,sigma[y])+((b>>y)&1)) for y in range(q)] for x in range(q)]
        slopes=poly_slopes(H)
        assert bool(low)==(slopes==P)
        if not parity:assert bool(lower)==(slopes==P2)
        counts[0]+=int(slopes==P)
        counts[1]+=int(not parity and slopes==P2)
        counts[2]+=int(parity and slopes==P2)
    print('q',q,tag,'samples',n,'deficits',failures,'P1 P2-in P2-out',*counts)
    return counts

if __name__=='__main__':
    seed=Random(410573)
    for f,m in ((3,0b1011),(4,0b10011),(5,0b100101)):
        s=inverse_table(m)
        n={3:128,4:80,5:18}[f]
        c=test(s,seed,'inverse',n)
        if f==3:assert c==[64,64,0]
        if f==5:
            assert c[1]==0
            def trace(z):
                a=0
                for _ in range(f):a^=z; z=multiply(z,z,m)
                assert a in (0,1)
                return a
            z=next(i for i in range(2,32) if trace(s[i]^i)==0)
            s[1],s[z]=s[z],s[1]
            c=test(s,seed,'interchange-1-'+str(z),28)
            assert c[0]==0 and c[1]>0
        seed.shuffle(s)
        test(s,seed,'shuffled',n)
