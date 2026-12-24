"""Finite checks for Fourier matrices on finite abelian groups. Standard Python 3."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def vp(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def pascal(n):
    """Check F = L diag(Delta) L^t in Z[q]/(q^n-1), with L Gaussian Pascal."""
    one = [1] + [0]*(n-1)
    def shift(a, s):
        return a[-s:] + a[:-s] if s else a[:]
    def multiply(a, b):
        c = [0]*n
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    c[(i+j) % n] += x*y
        return c
    L = [[one]]
    delta = [one]
    for i in range(1,n):
        prev = L[-1]
        L.append([one] + [[x+y for x,y in zip(prev[k],shift(prev[k-1],i-k))]
                          for k in range(1,i)] + [one])
        # Delta_i = Delta_{i-1} q^{i-1}(q^i-1).
        a = delta[-1]
        delta.append(shift([x-y for x,y in zip(shift(a,i),a)],i-1))
    for i in range(n):
        U = [multiply(a,b) for a,b in zip(L[i],delta)]
        for j in range(i+1):
            row = [0]*n
            for a,b in zip(U,L[j]):
                row = [x+y for x,y in zip(row,multiply(a,b))]
            assert row == shift(one, i*j % n)


def mixed(p,n):
    """Direct no-pivot test of reduced L^t P D L in F_p or F_4."""
    if p == 2:
        # 0,1,2,3 stand for 0,1,u,u^2, where u^2+u+1=0.
        alpha = 2
        def add(a,b): return a ^ b
        def neg(a): return a
        def mul(a,b): return 1+(a+b-2)%3 if a*b else 0
        def inv(a): return 1+(1-a)%3
    else:
        alpha = p-1
        def add(a,b): return (a+b)%p
        def neg(a): return -a%p
        def mul(a,b): return (a*b)%p
        def inv(a): return pow(a,-1,p)
    M = [[0]*n for _ in range(n)]
    for x in range(n):
        y,phase,b = 0,1,1
        while b < n:
            d = x//b % p
            if d:
                y += pow(d,-1,p)*b
            else:
                phase = mul(phase,alpha)
            b *= p
        assert b == n
        for i in range(y+1):
            a = mul(phase,comb(y,i)%p)
            for j in range(x+1):
                M[i][j] = add(M[i][j],mul(a,comb(x,j)%p))
    for k in range(n):
        assert M[k][k] and mul(M[k][k],inv(M[k][k])) == 1
        for i in range(k+1,n):
            c = neg(mul(M[i][k],inv(M[k][k])))
            M[i] = [add(x,mul(c,y)) for x,y in zip(M[i],M[k])]
            assert M[i][k] == 0


def nonsingular(A, p):
    """Gaussian elimination of a square array over F_p."""
    M = [list(row) for row in A]
    for j in range(len(M)):
        k = next((i for i in range(j, len(M)) if M[i][j] % p), None)
        if k is None:
            return False
        M[j], M[k] = M[k], M[j]
        inverse = pow(M[j][j], -1, p)
        for i in range(j+1, len(M)):
            t = M[i][j]*inverse % p
            if t:
                M[i] = [(x-t*y) % p for x, y in zip(M[i], M[j])]
    return True


def flags(p, orders):
    """Sort product binomials by weight, taking only complete layers."""
    points = list(product(*(range(n) for n in orders)))
    weights = [[(max(orders)//n)*sum(p**vp(j,p) for j in range(1,k+1))
                for k in range(n)] for n in orders]
    def weight(x):
        return sum(row[j] for row,j in zip(weights,x))
    top = max(map(weight,points))
    assert top == sum(weights[i][-1] for i in range(len(orders)))
    cols = sorted((weight(x), x) for x in points if 0 < 2*weight(x) < top)
    cuts = [i+1 for i,(w,_) in enumerate(cols)
            if i+1 == len(cols) or cols[i+1][0] != w]
    E = [[prod(comb(xi,ji) for xi,ji in zip(x,j)) % p for x in points]
         for _,j in cols]
    return cuts, E, sorted(map(weight,points))


def det_terms(K):
    for pi in permutations(K):
        sign = (-1)**sum(x>y for i,x in enumerate(pi) for y in pi[i+1:])
        yield pi, sign


def characteristic(A,m):
    """Coefficients of det(XI-H), H[i,j]=zeta_m**A[i,j], in Z[Z_m]."""
    out = []
    for k in range(len(A)+1):
        v = [0]*m
        for I in combinations(range(len(A)),k):
            for J, sign in det_terms(I):
                v[sum(A[i][j] for i,j in zip(I,J)) % m] += (-1)**k*sign
        out.append(v)
    return out


def power_val(v,p):
    m=len(v)
    h=m//p
    a=[v[i]-v[m-h+i%h] for i in range(m-h)]
    b=[sum(comb(j,i)*a[j] for j in range(i,m-h)) for i in range(m-h)]
    return min((i+(m-h)*vp(z,p) for i,z in enumerate(b) if z),default=float("inf"))


def profile(E,cuts,s,p):
    M=[[sum(u[i]*v[j] for j,i in enumerate(s)) % p for v in E] for u in E]
    return ''.join(str(int(nonsingular([row[:k] for row in M[:k]],p))) for k in cuts)


def census(p,orders):
    cuts, E, weights = flags(p,orders)
    n = prod(orders)
    # Adding a constant to the outputs gives a unitriangular change
    # modulo constants in the low weight flag. Constants pair to zero.
    hist = Counter(profile(E,cuts,(0,)+s,p) for s in permutations(range(1,n)))
    assert sum(hist.values()) == factorial(n-1)
    good = hist['1'*len(cuts)]
    print(' x '.join(f'Z_{m}' for m in orders),'cuts',cuts,'good fixing zero',good,'good total',n*good,'of',factorial(n))
    if orders == (8,):
        full = {format(i,'03b'): n*hist[format(i,'03b')] for i in range(8)}
        print('Z_8 determinant patterns',full)
        assert list(full.values()) == [7552,10240,4096,0,2048,8192,8192,0]
    return good


def slopes(vals):
    """Exact lower convex hull slopes, with multiplicity."""
    from fractions import Fraction
    hull = []
    def slope(a,b):
        return Fraction(b[1]-a[1],b[0]-a[0])
    for point in enumerate(vals):
        if point[1] == float('inf'):
            continue
        while len(hull)>1 and slope(hull[-2],hull[-1]) >= slope(hull[-1],point):
            hull.pop()
        hull.append(point)
    return [slope(a,b) for a,b in zip(hull,hull[1:]) for _ in range(b[0]-a[0])]


def examples():
    # The coefficient at index k multiplies X^(n-k).
    def cyclic(s,n):
        return characteristic([[i*x+(j==1) for j,x in enumerate(s)] for i in range(n)],n)
    f = [(a-c,b-d) for a,b,c,d in cyclic([0,2,1,3],4)]
    assert f == [(1,0),(0,0),(0,-2),(0,0),(-16,0)]
    print('Z_4 coefficients in (1,i)',f)

    # F2 diag(1,zeta_3) tensor F3 diag(1,-1,-1).
    points = list(product(range(2),range(3)))
    A = [[3*a*c+2*b*d+2*c+3*(d!=0) for c,d in points] for a,b in points]
    f = [(a-c-d+g,b+c-e-g) for a,b,c,d,e,g in characteristic(A,6)]
    print('Z_2 x Z_3 coefficients in (1,zeta_6)',f)
    for p in (2,3):
        # 2 is inert and 3 ramified in the Eisenstein integers.
        vals = [vp(a*a+a*b+b*b,p)//(2 if p==2 else 1) for a,b in f]
        assert slopes(vals) == [i for i in range(p) for _ in range(6//p)]
        print('Z_2 x Z_3 valuations at',p,vals)

    cuts,E,_ = flags(2,(8,))
    for s,target in [([0,1,2,3,4,6,7,5],[2,2,6,12,12,18,22,22]),
                     ([0,1,2,3,5,7,4,6],[2,2,7,7,17,17,22,22])]:
        v = [power_val(c,2) for c in cyclic(s,8)]
        assert [2*x for x in slopes(v)] == target
        print('Z_8',s,profile(E,cuts,s,2),'valuations',v)


def mul64(a,b):
    v=0
    while b:
        if b&1:
            v ^= a
        a <<= 1
        if a&64:
            a ^= 67
        b >>= 1
    return v


def trace_check(q, s, cuts):
    """Independent coefficient check for Z_8 x Z_q in Z[z]/(z^4+1).

    Entries of H are powers of z, so left multiplication by H only
    needs signed shifts. Use Newton's identities through the midpoint.
    """
    n = 8*q
    H = [[(i%8*(x%8) + (8//q)*(i//8)*(x//8) + (j==1)) % 8
          for j,x in enumerate(s)] for i in range(n)]
    B = [[[int(i==j)]+[0]*3 for j in range(n)] for i in range(n)]
    traces = []
    coeff = [[1,0,0,0]]
    values = [0]
    for k in range(1, n//2+1):
        # For each output column cache its entry times each power of z.
        C = [[None]*n for _ in range(n)]
        trace = [0]*4
        for col in range(n):
            shifts = []
            for row in range(n):
                a,b,c,d = B[row][col]
                shifts.append(((a,b,c,d),(-d,a,b,c),(-c,-d,a,b),(-b,-c,-d,a),
                               (-a,-b,-c,-d),(d,-a,-b,-c),(c,d,-a,-b),(b,c,d,-a)))
            for row in range(n):
                a=b=c=d=0
                for options,e in zip(shifts,H[row]):
                    u,v,w,x = options[e]
                    a+=u
                    b+=v
                    c+=w
                    d+=x
                C[row][col]=[a,b,c,d]
            trace=[x+y for x,y in zip(trace,C[col][col])]
        B=C
        traces.append(trace)
        z=[0]*4
        for r,tr in enumerate(traces,1):
            for i,x in enumerate(coeff[k-r]):
                for j,y in enumerate(tr):
                    z[(i+j)%4] += x*y*(1 if i+j<4 else -1)
        assert all(x%k==0 for x in z)
        coeff.append([-x//k for x in z])
        values.append(power_val(coeff[-1]+[0]*4,2))
    _,_,weights = flags(2,(q,8))
    assert all(v >= 1+sum(weights[:k]) for k,v in enumerate(values[1:],1))
    assert all(values[h+1] == 1+sum(weights[:h+1]) for h in cuts)
    print('Z_8 x Z_%d power traces, valuations at the lower vertices'%q,
          [values[h+1] for h in cuts])


def positive():
    # The low bits describe the last variable in product().

    cuts,E,_ = flags(2,(2,4))
    assert profile(E,cuts,[0,1,2,4,5,3,6,7],2)=='11'

    s = [7,0,13,3,6,8,15,14,12,2,1,9,10,4,11,5]
    assert sorted(s) == list(range(16))
    cuts, E, _ = flags(2,(2,8))
    assert cuts == [1,2,4,5,6] and profile(E,cuts,s,2) == '11111'
    print('Z_8 x Z_2 mixed determinants all one at',cuts)
    trace_check(2,s,cuts)

    # Encode coefficients of 1,t,...,t^5 in bits 0,...,5. The modulus
    # t^6+t+1 is the bit mask 67. For the first example u=(1+t+t^2)/x.
    inv = [0]+[next(a for a in range(64) if mul64(x,a) == 1) for x in range(1,64)]
    t = []
    for z in inv:
        u = [(mul64(7,z)>>i)&1 for i in range(6)]
        bits = [u[3]^u[5],u[0],u[5],u[1],u[2],u[4]]
        t.append(sum(b<<i for i,b in enumerate(bits)))
    # A second construction uses (1+t^2+t^4)/x and an interchange.
    v = [mul64(21,z) for z in inv]
    v[10],v[27] = v[27],v[10]
    cuts, E, _ = flags(2,(8,8))
    assert cuts == [2,3,5,9,11,12,14,17,21,23,27]
    for perm in t,v:
        assert sorted(perm) == list(range(64))
        assert profile(E,cuts,perm,2) == '1'*len(cuts)
        trace_check(8,perm,cuts)
    print('Z_8 x Z_8 two examples with mixed determinants all one at',cuts)


if __name__ == '__main__':
    examples()
    positive()
    for p,orders,target in [(2,(4,),4),(2,(8,),0),(3,(9,),17496),
                            (2,(2,4),1024),(2,(2,2,2),1344)]:
        assert census(p,orders) == target
    for p,n in [(2,2),(3,3),(2,4),(2,8),(3,9),(2,16),(5,25),(3,27),(7,49)]:
        pascal(n)
        mixed(p,n)
        print('Gaussian Pascal and mixed digit pivots verified for Z_%d'%n)
