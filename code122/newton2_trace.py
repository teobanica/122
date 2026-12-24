"""Exact trace spot checks against the offset criterion. Python 3.12."""
from pathlib import Path
from math import comb, factorial
from random import Random
rng=Random(261101151)

def determinant(M):
    if not M:return 1
    return sum((-1)**a*x*determinant([r[:a]+r[a+1:] for r in M[1:]])
               for a,x in enumerate(M[0]) if x)%p

def predicted(s,t,r):
    def mixed(a,b):
        return sum(s[j]**a*j**b for j in range(p))%p
    I=list(range(1,r+1))
    J=I[:-1]+[r+1]
    T=sum(t)%p
    B=[[mixed(a,b) for b in I]for a in I]
    assert determinant(B)==0
    # Rank-one border and coefficient of z in det(B + z D).
    X=[sum(j**a*t[j] for j in range(p))%p for a in I]
    Y=[sum(s[j]**a*t[j] for j in range(p))%p for a in I]
    corner=determinant([[0]+X]+[[y]+row for y,row in zip(Y,B)])
    shift=determinant([[mixed(a,b) for b in J] for a in J])
    v=corner+T*shift*pow(r+1,-1,p)
    for a in I:
        row=[sum(s[j]**a*j**b*t[j] for j in range(p))%p for b in I]
        v+=T*determinant(B[:a-1]+[row]+B[a:])
    return v%p

def traces(s,t):
    # Work over the integral group algebra of a cyclic group.
    H=[[(i*s[j]+t[j])%p for j in range(p)] for i in range(p)]
    W=[[[int(a==h) for a in range(p)] for h in row] for row in H]
    tr=[[0]*p]
    E=[[1]+[0]*(p-1)]
    c=1
    for k in range(1,(p-1)//2+1):
        if k>1:
            M=[[[0]*p for j in range(p)] for i in range(p)]
            for i in range(p):
                for l,w in enumerate(W[i]):
                    for j,a in enumerate(H[l]):
                        dest=M[i][j]
                        for b,v in enumerate(w):dest[(a+b)%p]+=v
            W=M
        tr.append([sum(W[i][i][a] for i in range(p))for a in range(p)])
        e=[0]*p
        for j in range(1,k+1):
            for a,x in enumerate(tr[j]):
                for b,y in enumerate(E[k-j]):
                    e[(a+b)%p]+=(-1)**(j-1)*x*y
        assert all(x%k==0 for x in e)
        e=[x//k for x in e]
        E.append(e)
        c*=factorial(k-1)
        if k<3:continue
        h=k*(k-1)//2+2
        answer=0
        for i in range(p-1):
            v=sum(comb(j,i)*(e[j]-e[-1]) for j in range(i,p-1))
            if not v:continue
            level=i
            while v%p==0:
                v=-v//p # p/pi^(p-1) == -1 mod pi
                level+=p-1
            assert level>=h
            if level==h:answer+=v*c
        yield answer%p

checks=0
for line in (Path(__file__).parent/'newton2_offset.txt').read_text().splitlines():
    if not line.startswith('orbit'):continue
    s=list(map(int,line.split()[1:-2]))
    p=len(s)
    for _ in range(4):
        t=[0]+[rng.randrange(p) for j in range(p-1)]
        if sum(t)%p==0:t[1]=(t[1]+1)%p
        for r,x in enumerate(traces(s,t),2):
            assert predicted(s,t,r)==x
            checks+=1
print(f'{checks} exact residue checks passed using Newton identities in the integral cyclic group algebra.')
