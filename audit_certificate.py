"""A second, independent rational check, starting from the rates as printed.
Python >=3.10, standard library. No dependency on the construction script.
Read-only exact arithmetic. Run from the supplement directory.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations, product
import csv

def require(cond, label):
    if not cond:
        raise ArithmeticError(label)

def rows(text):
    return [[F(s) for s in line.split()] for line in text.strip().splitlines()]

def tr(m):
    return [list(col) for col in zip(*m,strict=True)]

def ip(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),F(0))

def apply(m,x):
    return [ip(row,x) for row in m]

def mm(a,b):
    return tr([apply(a,col) for col in tr(b)])

def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]

def shift(a,c):
    return [[v+c*(i==j) for j,v in enumerate(row)] for i,row in enumerate(a)]

def det(a):
    # Direct signed permutation sum; deliberately not Gauss-Jordan.
    n=len(a)
    ans=F()
    for p in permutations(range(n)):
        term=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        for i,j in enumerate(p):
            term*=a[i][j]
            if not term: break
        ans+=term
    return ans

def inverse(a):
    d=det(a)
    require(d!=0,'singular')
    def cofactor(i,j):
        return (-1)**(i+j)*det([row[:j]+row[j+1:] for row in a[:i]+a[i+1:]])
    u=[[cofactor(j,i)/d for j in range(len(a))] for i in range(len(a))]
    require(mm(a,u)==eye(len(a)), 'adjugate')
    return u

def powers(a,v,n):
    out=[v]
    for _ in range(n):
        out.append(apply(a,out[-1]))
    return out

Q=rows("""
-2 0 8/13 0 16/13 2/13
0 -2 8/19 0 0 30/19
3003/4000 4389/4000 -1483/770 1501/19250 0 0
0 0 304/6083 -229/77 77/79 154/79
78/25 0 0 79/25 -157/25 0
39/400 171/80 0 79/50 0 -763/200
""")
B=rows("""
-1 0 0 1 1
0 -2 0 2 -7/4
0 0 -3 1 1
1 24/25 4 -157/25 0
1 -21/25 4 0 -763/200
""")
G=rows("1 12/25 4 1 1")[0]
h=rows("3 -3/4 1 1 2")[0]
f=h[:3]+[0,0]
N=F(1827,100)

def physical_checks():
    require(all(sum(r)==0 for r in Q),'row sums')
    require(all(Q[i][j]>=0 for i in range(6) for j in range(6) if i!=j),'sign')
    # Compute pi via principal cofactors, without using the ground vector.
    a=[-det([r[:i]+r[i+1:] for r in Q[:i]+Q[i+1:]]) for i in range(6)]
    require(min(a)>0, 'directed spanning trees')
    p=[v/sum(a) for v in a]
    require(apply(tr(Q),p)==[0]*6,'stationarity')
    require(all(p[i]*Q[i][j]==p[j]*Q[j][i] for i,j in product(range(6),repeat=2)), 'balance')
    require(apply(B,h)==[0]*5 and ip([g*x for g,x in zip(G,h)],h)==N,'reduced null')
    require(all(G[i]*B[i][j]==G[j]*B[j][i] for i,j in product(range(5),repeat=2)),'metric')
    Z=tr([h]+powers(B,f,3))
    require(det(Z)==F(299777777,320000),'printed determinant')
    # Recover the intertwiner from the physical Krylov columns alone.
    H=tr([[1]*6]+powers(Q,[1]*4+[0,0],3))
    J=mm(H,inverse(Z))
    require(mm(Q,J)==mm(J,B),'intertwining')
    require(all(J[i][j]==0 for i in range(6) for j in range(5) if (i<4)!=(j<3)),'mask')
    require(mm(tr(J),[[p[i]*v*N for v in row] for i,row in enumerate(J)])==
            [[G[i]*(i==j) for j in range(5)] for i in range(5)],'metric recovery')
    print('Physical stationary law from cofactors:',*p)
    print('Krylov determinant:',det(Z))
    vals=[F(1),F(3,2),F(2),F(7),F(9)]
    ds=[det(shift(B,x)) for x in vals]
    require(all(u*v<0 for u,v in zip(ds,ds[1:])),'eigenvalue bracketing')
    print('det(B+xI) at 1, 3/2, 2, 7, 9:',*ds)
    # exp(2) > partial Taylor sum > 1827/250.
    term=F(1); total=term
    for k in range(1,7):
        term*=F(2,k); total+=term
    require(total>F(1827,250),'coarse sampling')
    print('Coarse grid: Taylor lower bound for exp(2) =',total)
    with Path(__file__).with_name('rates.csv').open(encoding='utf-8-sig') as stream:
        records=list(csv.reader(stream))
    require(records[0]==['state','label','pi']+['q'+str(i) for i in range(1,7)],'rate columns')
    require(records[1:]==[[str(i+1),'A' if i<4 else 'B',str(p[i])]+list(map(str,row))
                         for i,row in enumerate(Q)],'physical rate file')
    return p

def cone():
    # r=2 sqrt(g), s=(7/4) sqrt(g). Check coefficients of
    # (r-sv)(s+rv)-S(1-v^2) and the two endpoint signs.
    g=G[1]
    r,s=B[1][3],-B[1][4]
    b=F(2)
    require(B[0][3:]==B[2][3:]==[1,1] and G[2]==b*b,'coupling rows')
    require([B[i][:3] for i in range(3)]==[[-1,0,0],[0,-2,0],[0,0,-3]],'A spectrum')
    require(B[3][4]==B[4][3]==0 and B[3][3]<B[4][4]<0,'slow B direction')
    S=g*r*s
    coef=[g*r*s-S,g*(r*r-s*s),-g*r*s+S]
    require(coef==[0,F(9,20),0] and r>s>0 and S>1,'crossed ray bound')
    # At u or t = 1 the primal and dual pairing is negative.
    require(-g*(r+s)*(r-s)==-F(9,20),'closed endpoint')
    # Finite-step edge inequality. Multiply the two-dimensional determinant
    # by 1/(1-q); coefficients ordered as mz, mh, x0 h (left edge).
    q=F(7,8)
    coeff=[(1-q)/(1-q), (q*q-1+1-q)/(1-q), (q*q-1)/(1-q)]
    require(coeff==[1,-q,-(1+q)],'orientation')
    low=(S-1)/b
    rho=(q-1/b**2)/(1+q)
    finite=1-S*rho-q*(S-1)
    tangent=1-S*(1-1/b**2)/2-(S-1)
    require(low==F(17,50) and rho==F(1,3),'height and offset')
    require(finite==-F(31,200) and tangent==-F(31,100),'strict signs')
    print('Endpoint pairing:',-coef[1],' minimum height:',low)
    print('Finite-step bound:',finite,' tangent bound:',tangent)
    # Negative control: the forbidden endpoint argument must fail if r=s.
    require(g*(r-r)*(r+r)==0,'symmetric control')

def sampled(p):
    # All probabilities come from the six physical rates. No fitted parameters.
    U=inverse([[-x for x in row] for row in shift(Q,-1)])
    R=inverse([[-x for x in row] for row in shift(B,-1)])
    right=powers(U,[1]*4+[0,0],7)
    left=powers(tr(U),p[:4]+[0,0],7)
    c=[sum(x[:4]) for x in left]
    t={(i,j):ip(left[i][:4],right[j][:4]) for i,j in product(range(4),repeat=2)}
    require(F(331,45)>1/F(250,1827) and min(sum(p[:4])/3,sum(p[4:])/2)==F(250,1827),'coarse threshold')
    with Path(__file__).with_name('moments.csv').open(encoding='utf-8-sig') as stream:
        records=list(csv.DictReader(stream))
        require(len(records)==17,'CSV length')
        saved={(row['quantity'],int(row['i']),int(row['j'] or 0)):F(row['exact']) for row in records}
    expected={('C',i,0):x for i,x in enumerate(c)}
    expected.update({('T',i,j):t[i,j] for i,j in t if min(i,j)>0})
    require(expected==saved,'17 table entries')
    L=[p]+left[:4]; V=tr([[1]*6]+right[:4])
    H=mm(L,V); HP=mm(L,mm(U,V)); HE=mm(L,V[:4]+[[0]*5]*2)
    for i,j in product(range(4),repeat=2):
        require([H[i+1][j+1],HP[i+1][j+1],HE[i+1][j+1]]==[c[i+j],c[i+j+1],t[i,j]],'lag indices')
    inv=inverse(H)
    A=mm(inv,HP); E=mm(inv,HE)
    Z=tr([h]+powers(R,f,3))
    require(mm(Z,A)==mm(R,Z) and mm(Z,E)==Z[:3]+[[0]*5]*2,'same similarity')
    # A and E use a genuinely nonsymmetric change of coordinates.
    require(A!=tr(A) and E!=tr(E) and mm(E,E)==E,'coordinate control')
    require(mm(Z,shift([[-x for x in row] for row in inverse(A)],1))==mm(B,Z),'generator')
    print('17 exact moments from Q alone. det(H) =',det(H))
    # An actual irreversible stochastic chain with uniform stationary law.
    # Flow biased along a cycle makes left and right factors distinct.
    W=[[F(i==j,4)+F((i+1)%5==j,2)+F((j+1)%5==i,4) for j in range(5)] for i in range(5)]
    qrow=[F(1,5)]*5
    z=[1,1,0,0,0]
    require(apply(tr(W),qrow)==qrow and apply(W,z)!=apply(tr(W),z),'irreversible test chain')
    # Deliberately replace the left factor by a transposed future vector.
    # Even the joint event involving two lags changes.
    wrong=ip(apply(W,z),apply(W,z))/5
    correct=ip(z,apply(W,apply(W,z)))/5
    require((wrong,correct)==(F(9,40),F(1,5)),'irreversible negative control')
    print('Irreversible control: true two-step probability',correct,'Gram shortcut',wrong)


def transported(b,v,J):
    # J has mutually orthogonal columns and respects the label blocks.
    h=apply(inverse(J),v)
    S=[[x*h[j] for j,x in enumerate(row)] for row in J]
    t=inverse(S)
    q=mm(t,mm(b,S))
    p=[ip(col,col)/ip(v,v) for col in tr(S)]
    e=eye(5)[:3]+[[0]*5]*2
    require(min(h)>0 and min(p)>0 and sum(p)==1,'positive normalized mass')
    require(mm(q,t)==mm(t,b) and mm(t,e)==mm(e,t) and apply(t,v)==[1]*5,'transport')
    require(mm(tr(t),[[ip(v,v)*p[i]*x for x in row] for i,row in enumerate(t)])==eye(5),'pairing')
    require(apply(q,[1]*5)==[0]*5 and apply(tr(q),p)==[0]*5,'two null equations')
    require(all(q[i][j]>=0 and p[i]*q[i][j]==p[j]*q[j][i]
                for i,j in product(range(5),repeat=2) if i!=j),'equilibrium')
    seen={0}
    for _ in p:
        seen |= {j for i in seen for j in range(5) if q[i][j]>0}
    require(len(seen)==5,'irreducible')
    return t,h

def petkov():
    # Edge weights and rotation parameters from Petkov, Hexagon
    # 2611.00658v1, Appendix M.2-M.3, eqs. (130)-(131).
    q=[[F(0)]*6 for _ in range(6)]
    for i,j,k in [(1,2,1),(1,3,1),(2,4,3),(3,4,5),(1,5,8),
                  (1,6,4),(2,5,8),(3,6,4),(5,6,2)]:
        q[i-1][j-1]=q[j-1][i-1]=F(k,2)
    for i in range(6):
        q[i][i]=-sum(q[i])
    X=[1,1,-1,-1]; Y=[1,-1,1,-1]
    P=tr([[F(z,2) for z in col]+[0,0] for col in ([1]*4,X,Y)]+eye(6)[4:])
    b=mm(tr(P),mm(q,P))
    v=apply(tr(P),[1]*6)
    require(mm(tr(P),P)==eye(5) and mm(q,P)==mm(P,b) and apply(P,v)==[1]*6,'reducing basis')
    e=eye(5)[:3]+[[0]*5]*2
    require(mm(P,e)==P[:4]+[[0]*5]*2,'six-state mask')
    a=apply(e,v); c=[0]*3+v[3:]
    z=apply(b,c); d=[0]*3+z[3:]
    require(det(tr([a,c,d,apply(e,z),apply(e,apply(b,d))]))!=0,'full cyclic rank')
    x,y,z,w=F(-5,12),F(1,5),F(-3,8),F(-1,12)
    U=[[0,-z,y,0,0],[z,0,-x,0,0],[-y,x,0,0,0],[0,0,0,0,-w],[0,0,0,w,0]]
    O=mm(inverse(shift(tr(U),1)),shift(U,1))
    require(mm(tr(O),O)==eye(5) and mm(O,e)==mm(e,O),'block orthogonality')
    H=mm(tr(O),mm(b,O))
    t,h=transported(b,v,O)
    least=min(H[i][j] for i in range(5) for j in range(i))
    require(least==F(2756,2827645) and min(h)==F(119,145),'M.5 feasible witness')
    require(2*t[1][1]==F(1493,1200)>1,'outside original square')
    print('Petkov M.2-M.3: compression succeeds. min H_ij =',least,'X2 =',2*t[1][1])

def boundary_tests():
    # The triangle with vertex at the origin satisfies the two static bounds.
    require(1-F(42,25)+4>0,'z=0 allowed by static bounds')
    q=F(7,8)
    require(q*q<q,'contracted vertex falls below edge to origin')
    A=rows("""
    -1 0 0 1 1
    0 -2 0 4/3 -4/3
    0 0 -3 2 2
    1 4/3 2 -55/9 0
    1 -4/3 2 0 -71/18
    """)
    v=rows("3 -2/3 2 1 2")[0]
    J=rows("1 0 0 0 0\n0 -1 0 0 0\n0 0 1 0 0\n0 0 0 1 -1\n0 0 0 1 1")
    require(A==tr(A) and apply(A,v)==[0]*5 and A[3][3]<A[4][4],'equal coupling input')
    require(A[1][3]==-A[1][4]==F(4,3) and F(4,3)**2*F(11,4)>4,'scalar condition')
    require(det(tr([v]+powers(A,v[:3]+[0,0],3)))==F(100274,81),'boundary cyclicity')
    transported(A,v,J)
    print('Boundary checks: z=0 fails contraction. r=s=4/3 admits five reversible states.')

if __name__=='__main__':
    p=physical_checks()
    cone()
    sampled(p)
    petkov()
    boundary_tests()
    print('PASS. Exact checks of the identities and margins. The geometric proof is analytic.')
