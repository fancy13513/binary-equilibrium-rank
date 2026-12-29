"""Floating-point comparison of the six-state chain and a five-state star.
No network, external libraries, random sampling or file writes. Use --csv or --svg for data.
"""
import math
import sys
from verify import system, check, T, plus, mul, mv, dot, eye, diag, powers

def normalize(v):
    return [x / math.sqrt(dot(v,v)) for x in v]

def eigen(a):
    """Cyclic Jacobi diagonalization of a small symmetric matrix, eigenvectors in columns."""
    n = len(a)
    v = eye(n)
    for _ in range(30):
        for i in range(n):
            for j in range(i+1,n):
                if abs(a[i][j]) < 2e-16:
                    continue
                t = 0.5*math.atan2(2*a[i][j],a[j][j]-a[i][i])
                r = eye(n)
                r[i][i] = r[j][j] = math.cos(t)
                r[j][i],r[i][j] = -math.sin(t),math.sin(t)
                a = mul(T(r),mul(a,r))
                v = mul(v,r)
    check(max(abs(a[i][j]) for i in range(n) for j in range(i))<1e-12,'Jacobi')
    return [a[i][i] for i in range(n)],v

def star(b,h,g,f):
    scale = [math.sqrt(g[i][i]) for i in range(5)]
    s = [[scale[i]*b[i][j]/scale[j] for j in range(5)] for i in range(5)]
    root = [a*w for a,w in zip(scale,h)]
    e = normalize([a*w for a,w in zip(scale,f)])
    u = normalize([e[0]-1]+e[1:])
    reflect = plus(eye(5),mul(T([u]),[u]),-2)
    rest = T(T(reflect)[1:])
    vals,v = eigen(mul(T(rest),mul(s,rest)))
    leaves = T(mul(rest,v))
    for i,row in enumerate(leaves):
        if dot(e,mv(s,row))<0:
            leaves[i] = [-x for x in row]
    o = [e]+leaves
    d = mv(o,root)
    check(min(d)>0 and max(vals)<0,'positive star')
    a = mul(o,mul(s,T(o)))
    q = [[a[i][j]*d[j]/d[i] if i*j==0 else 0.0 for j in range(5)] for i in range(5)]
    for i in range(5):
        q[i][i] = 0.0
        q[i][i] = -sum(q[i])
    m = dot(d,d)
    pi = [x*x/m for x in d]
    check(all(q[i][j] >= 0 for i in range(5) for j in range(5) if i!=j), 'star rates')
    check(max(abs(sum(row)) for row in q) < 1e-13, 'star row sums')
    check(max(abs(pi[i]*q[i][j]-pi[j]*q[j][i]) for i in range(5) for j in range(5))
          < 1e-13, 'star detailed balance')
    return q,pi

def statistics(q,p,na):
    """Poisson uniformization with rate 10. Keep terms 0 through 160 for t in [0,4]."""
    n = len(q)
    trans = plus(eye(n),q,0.1)
    check(min(map(min,trans))>=0,'uniformization rate')
    basis = T(powers(trans,[1.0]*na+[0.0]*(n-na),160))
    def calc(t):
        terms = [math.exp(-10*t)]
        for k in range(1,161):
            terms.append(terms[-1]*10*t/k)
        a = mv(basis,terms)
        return sum(p[i]*a[i] for i in range(na)),sum(p[i]*a[i]**2 for i in range(na))
    return calc

def figure(rows):
    print('''<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="480" viewBox="0 0 1080 480" role="img">
<title>Six-state equilibrium network and excess three-time probability</title>
<desc>All edges are reversible. The three-time excess compares this network only to the pair-matched single-A star.</desc>
<rect width="1080" height="480" fill="#f7f9fa"/>
<g font-family="Arial,sans-serif" fill="#142b3c">
<text x="35" y="42" font-size="21" font-weight="bold">a   Equilibrium network</text>
<text x="463" y="42" font-size="21" font-weight="bold">b   Same pairs, different triples</text>
<path d="M420 25V452" stroke="#ced9df"/>
<text x="35" y="73" font-size="15">Each line permits jumps in both directions.</text>
<text x="463" y="73" font-size="15">Triple probability excess over the single-A star (&#215; 1000)</text>''')
    pts = [(73,182),(207,317),(207,241),(341,182),(207,125),(207,399)]
    for i,j in [(1,3),(1,5),(1,6),(2,3),(2,6),(3,4),(4,5),(4,6)]:
        x,y = pts[i-1]
        u,v = pts[j-1]
        print(f'<path d="M{x} {y}L{u} {v}" stroke="#758896" stroke-width="2.5"/>')
    for i,(x,y) in enumerate(pts):
        color = '#146f71' if i<4 else '#9e4325'
        label = 'A' if i<4 else 'B'
        print(f'<circle cx="{x}" cy="{y}" r="26" fill="{color}"/><text x="{x}" y="{y+6}" text-anchor="middle" font-weight="bold" fill="white" font-size="18">{label}{i+1}</text>')
    peak = max(rows,key=lambda r:r[-1])
    top = math.ceil(peak[-1]*1000)
    def xy(t,z):
        return 511+252*t,384-260*z*1000/top
    for i in range(top+1):
        x,y = xy(0,i/1000)
        print(f'<path d="M{x} {y}h504" stroke="#d1dce0"/><text x="491" y="{y+5}" font-size="15" text-anchor="end">{i}</text>')
    for t in (0,0.5,1,1.5,2):
        print(f'<text x="{xy(t,0)[0]}" y="410" font-size="15" text-anchor="middle">{t}</text>')
    line = ' '.join('%.2f,%.2f'%xy(r[0],r[-1]) for r in rows if r[0]<=2)
    print(f'<polyline fill="none" stroke="#146f71" stroke-width="4" points="{line}"/>')
    x,y = xy(peak[0],peak[-1])
    print(f'<circle cx="{x}" cy="{y}" r="6" fill="#9e4325"/><text x="{x+16}" y="{y-8}" font-size="16" fill="#9e4325">t = {peak[0]:.2f}, excess = {peak[-1]:.5f}</text>')
    print('<text x="762" y="447" font-size="16" text-anchor="middle">Equal lag t between readings 0, t, 2t</text></g></svg>')

def main():
    q,pi,b,h,g,f,_,_ = system()
    q5,pi5 = star(b,h,g,f)
    f6,f5 = statistics(q,pi,4),statistics(q5,pi5,1)
    rows = []
    for j in range(401):
        t = j/100
        c,r = f6(t)
        d,s = f5(t)
        rows.append((t,c,d,r,s,r-s))
    err = max(abs(v[1]-v[2]) for v in rows)
    check(err<2e-13 and min(v[-1] for v in rows)>-1e-13,'pair and triple comparison')
    if '--csv' in sys.argv:
        print('t,C6,C5,T6,T5,excess')
        for v in rows:
            print(','.join(f'{a:.15g}' for a in v))
    elif '--svg' in sys.argv:
        figure(rows)
    else:
        print('Pair-matched star generator (state 1 is A):')
        for r in q5:
            print(' '.join(f'{x:.12g}' for x in r))
        print('pi =',' '.join(f'{v:.12g}' for v in pi5))
        print('401 equal lags t=0..4, step 0.01, max pair discrepancy =',err)
        print('t, C6, C5, T6, T5, excess at grid maximum:')
        print(*max(rows,key=lambda v:v[-1]))
        print('PASS. This comparison alone does not exclude other five-state models.')

if __name__=='__main__':
    main()
