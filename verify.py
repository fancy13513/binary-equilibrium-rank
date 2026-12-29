"""Reproduce the algebra and finite observations. Standard library only, Python >=3.10.
Prints to stdout. No external data, packages, randomness or file writes.
"""
from fractions import Fraction as F
from itertools import product
import sys

def check(test, name):
    if not test:
        raise ArithmeticError(name)

def T(a):
    return [list(row) for row in zip(*a, strict=True)]

def dot(a, b):
    return sum((x*y for x, y in zip(a, b, strict=True)), F(0))

def mv(a, x):
    return [dot(r, x) for r in a]

def mul(a, b):
    return [[dot(r, c) for c in T(b)] for r in a]

def diag(v):
    return [[F(x if i == j else 0) for j in range(len(v))] for i, x in enumerate(v)]

def eye(n):
    return diag([1]*n)

def plus(a, b, t=1):
    return [[x+t*y for x, y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]

def elim(a):
    """Gauss-Jordan for nonsingular square matrices, also returns determinant."""
    n = len(a)
    g = [list(map(F,r))+s for r,s in zip(a,eye(n),strict=True)]
    d = F(1)
    for j in range(n):
        k = next((i for i in range(j,n) if g[i][j]), None)
        if k is None:
            return F(0), None
        if k != j:
            g[j],g[k] = g[k],g[j]
            d = -d
        p = g[j][j]
        d *= p
        g[j] = [x/p for x in g[j]]
        for i in range(n):
            if i != j:
                v = g[i][j]
                g[i] = [x-v*y for x,y in zip(g[i],g[j])]
    return d, [r[n:] for r in g]

def powers(a, w, n):
    out = [w]
    for _ in range(n):
        out.append(mv(a, out[-1]))
    return out

def system():
    # Construction in the weighted coordinates of the manuscript.
    p = [F(6,25), F(6,25), F(40,77), F(1,1925)]
    x = [1,-1,0,0]
    y = [1,1,-1,76]
    w = p + [F(1), F(1)]
    d = diag(w)
    m = [[F(0)]*6 for _ in range(6)]
    for i,r in [(0,F(1)),(1,F(1)),(3,F(152,77))]:
        m[i][2] = r
        m[2][i] = r*p[i]/p[2]
    for i in range(4):
        m[i][i] = -sum(m[i])-1
        m[i][4] = F(1+2*x[i]+y[i])
        m[i][5] = 1-F(7,4)*x[i]+y[i]
        for j in (4,5):
            m[j][i] = p[i]*m[i][j]
    m[4][4],m[5][5] = -F(157,25),-F(763,200)
    v = [F(13,4),F(19,4),F(2),F(79),F(1),F(2)]
    n = dot(v,mv(d,v))
    check(n==F(1827,100) and sum(p)==1, 'normalization')
    check(mv(m,v)==[0]*6 and mul(d,m)==T(mul(d,m)), 'weighted symmetry')
    q = [[r[j]*v[j]/v[i] for j in range(6)] for i,r in enumerate(m)]
    pi = [w[i]*v[i]**2/n for i in range(6)]
    check(sum(pi)==1 and min(pi)>0, 'probabilities')
    check(mv(q,[1]*6)==[0]*6 and mv(T(q),pi)==[0]*6, 'generator and stationarity')
    check(all(q[i][j]>=0 for i in range(6) for j in range(6) if i!=j), 'rates')
    check(mul(diag(pi),q)==T(mul(diag(pi),q)),'detailed balance')
    seen = {0}
    for _ in range(5):
        seen |= {j for i in seen for j in range(6) if q[i][j]>0}
    check(len(seen)==6,'connected')
    # columns are 1_A, X, Y, e_5, e_6. No square roots needed.
    u = T([[1]*4+[0,0],x+[0,0],y+[0,0],eye(6)[4],eye(6)[5]])
    g = diag([1,F(12,25),4,1,1])
    b = [[-1,0,0,1,1], [0,-2,0,2,-F(7,4)], [0,0,-3,1,1],
         [1,F(24,25),4,-F(157,25),0], [1,-F(21,25),4,0,-F(763,200)]]
    h = [3,-F(3,4),1,1,2]
    check(mul(T(u),mul(d,u))==g and mul(m,u)==mul(u,b),'invariant space')
    check(mv(u,h)==v and mul(g,b)==T(mul(g,b)),'reduced coordinates')
    f = h[:3]+[0,0]
    det = elim(T([h]+powers(b,f,3)))[0]
    check(det==F(299777777,320000),'cyclicity')
    # Universal scalar checks in the cone obstruction.
    s = F(12,25)*2*F(7,4)
    beta = F(2)
    gap = s/2*(1-1/beta**2)+s-1-1
    check(s==F(42,25) and gap==F(31,100) and s>1,'triangle contradiction')
    check(m[4][4]<m[5][5]<0 and 2>F(7,4)>0, 'strict orientation')
    return q,pi,b,h,g,f,n,det

def finite_test(q,pi,b,h,g,f,n):
    # Observation at iid Exp(1) gaps. Compute independently in dimensions 5 and 6.
    r6 = elim(plus(eye(6),q,-1))[1]
    r5 = elim(plus(eye(5),b,-1))[1]
    check(min(map(min,r6))>0 and mv(r6,[1]*6)==[1]*6,'resolvent')
    def obs(r,z,d,norm,na):
        a = powers(r,z,7)
        c = [dot(z,mv(d,a[k]))/norm for k in range(8)]
        t = {(i,j):dot(a[i][:na],mv(d,a[j])[:na])/norm
             for i,j in product(range(1,4),repeat=2)}
        return c,t
    c,t = obs(r6,[1]*4+[0]*2,diag(pi),1,4)
    check((c,t)==obs(r5,f,g,n,3),'two representations of 17 observations')
    # Assemble the three data matrices only from the observations.
    def entry(i,j,name):
        if name=='mask':
            return t[i,j] if min(i,j)>0 else c[max(i,j,0)]
        if min(i,j)<0:
            return F(1) if max(i,j)<0 else c[0]
        return c[i+j+int(name=='step')]
    def data(name):
        return [[entry(i,j,name) for j in range(-1,4)] for i in range(-1,4)]
    H = data('gram')
    detH,invH = elim(H)
    check(detH>0,'rank five')
    v = T([h]+powers(r5,f,3))
    check(mul(v,mul(invH,data('step')))==mul(r5,v),'recover propagator')
    check(mul(v,mul(invH,data('mask')))==mul(diag([1,1,1,0,0]),v),'recover mask')
    # Check every sampled word of length 1..8 using both representations.
    tally = 0
    def word(w,r,base,d,norm,na):
        a = base
        for letter in reversed(w):
            a = [x if (k<na)==(letter=='A') else 0 for k,x in enumerate(mv(r,a))]
        return dot(base,mv(d,a))/norm
    for length in range(1,9):
        total = F(0)
        for w in product('AB',repeat=length):
            p = word(w,r6,[1]*6,diag(pi),1,4)
            check(p>0 and p==word(w,r5,h,g,n,3),'word '+''.join(w))
            total += p
            tally += 1
        check(total==1,'word sum')
    return c,t,detH,tally

def main():
    q,pi,b,h,g,f,n,det = system()
    if '--rates' in sys.argv:
        print('state,label,pi,q1,q2,q3,q4,q5,q6')
        for i,row in enumerate(q):
            print(i+1, 'A' if i<4 else 'B', pi[i], *row, sep=',')
        return
    c,t,detH,tally = finite_test(q,pi,b,h,g,f,n)
    if '--csv' in sys.argv:
        print('quantity,i,j,exact,decimal')
        for i,v in enumerate(c):
            print(f'C,{i},,{v},{float(v):.14g}')
        for (i,j),v in t.items():
            print(f'T,{i},{j},{v},{float(v):.14g}')
        return
    print('Q (rows 1..6, original time unit)')
    for row in q:
        print(' '.join(map(str,row)))
    print('pi =',' '.join(map(str,pi)))
    print('N =',n)
    print('det[h,f,Bf,B^2f,B^3f] =',det)
    print('Tangent bound = -31/100 in cone coordinates')
    print('Exp(1) observations: det H =',detH,'~',float(detH))
    H = [[F(1) if max(i,j)==-1 else c[0] if min(i,j)==-1 else c[i+j]
          for j in range(-1,4)] for i in range(-1,4)]
    def inf_norm(a):
        return max(sum(map(abs,row)) for row in a)
    print('cond_infinity(H) ~',float(inf_norm(H)*inf_norm(elim(H)[1])))
    print('C0 =',c[0],'C1 =',c[1],'T11 =',t[1,1])
    delta = t[1,1] - c[1]**2/c[0]
    print('T11 minus the single-A pair-matched star =',delta,'~',float(delta))
    check(delta>0,'third-order star comparison')
    print('PASS: exact generator checks, cyclicity, scalar inequalities, all 17 moments,')
    print('      mask and propagator reconstruction,',tally,'sampled words.')
    print('The universal no-five-state proof is analytic, not a numerical search.')

if __name__=='__main__':
    main()
