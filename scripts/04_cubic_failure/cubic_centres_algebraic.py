"""cubic_centres_algebraic.py — centros de periodo 2, 3, 4 (Newton) y 2, 3 (Halley)
para p_λ = (z-1)(z^2+z+λ), y su agrupación en clases (misma cúbica).
Requiere sympy y mpmath:  python3 scripts/04_cubic_failure/cubic_centres_algebraic.py
Escribe las listas de representantes con max|r_j| = 1 (usadas en
scripts/04_cubic_failure/cubic_period34_centres.jl)."""

# ---- Newton ----
import sympy as sp, time
l=sp.symbols('l')
def newton_orbit_poly(n):
    # homogeneous iteration of [z:t] starting at [0:1]
    z,t=sp.Integer(0),sp.Integer(1)
    for k in range(n):
        z,t=sp.expand(2*z**3+l*t**3), sp.expand(3*z**2*t+(l-1)*t**3)
        g=sp.gcd(z,t); z=sp.cancel(z/g); t=sp.cancel(t/g)
    return sp.Poly(z,l)   # N^n(0)=0  <=> z=0
t0=time.time()
P={}
for n in (1,2,3,4):
    P[n]=newton_orbit_poly(n); print(n,P[n].degree(), time.time()-t0)
for n in (3,4):
    f=P[n]
    for d in [d for d in (1,2) if n%d==0]:
        while True:
            q,r=sp.div(f,P[d])
            if r.is_zero and q.degree()>=0: f=q
            else: break
    print('exact',n,f.degree(), sp.factor_list(f.as_expr())[1].__len__())
    sp.Poly(f,l)
    open(f'/tmp/rb_newton_p{n}.txt','w').write(str(f.all_coeffs()))

# ---- Newton: clases ----
import sympy as sp, mpmath as mp, cmath, ast
l=sp.symbols('l')
mp.mp.dps=40
def classes(roots):
    def rp(x):
        s=cmath.sqrt(1-4*x); r2=(-1+s)/2; r3=(-1-s)/2
        return [x, r3/r2**2, r2/r3**2], [1,abs(r2),abs(r3)]
    left=list(roots); out=[]
    while left:
        x=left.pop(0); R,_=rp(x)
        cls=[x]
        for y in list(left):
            if any(abs(y-r)<1e-7 or abs(y-r.conjugate())<1e-7 for r in R):
                cls.append(y); left.remove(y)
        # max-norm rep: member with |r2|,|r3|<=1
        best=min(cls,key=lambda u: max(rp(u)[1]))
        out.append((best,max(rp(best)[1]),len(cls),cls))
    return out
for n in (3,4):
    f=sp.Poly(ast.literal_eval(open(f'/tmp/rb_newton_p{n}.txt').read()),l)
    fl=sp.factor_list(f.as_expr())[1]
    for fac,m in fl:
        fp=sp.Poly(fac,l)
        if fp.degree()==3 and sp.rem(fp, sp.Poly(l**3-l**2+3*l-1,l)).is_zero: continue
        rts=[complex(r) for r in mp.polyroots([int(c) for c in fp.all_coeffs()],maxsteps=500,extraprec=500)]
        cl=classes(rts)
        print(f'period {n}: factor degree {fp.degree()}, {len(cl)} classes')
        for b,m,k,c in cl: print(f'   rep {b.real:.8f}{b.imag:+.8f}i  maxmod {m:.4f}  size {k}')

# ---- Halley: iterados ----
import sympy as sp, time, ast
c=sp.symbols('c')
lam=1+6*c**2; a=lam-1
def H(z,t):
    num=3*z**5-a*z**3*t**2+6*lam*z**2*t**3+lam*a*t**5
    den=6*z**4*t+3*a*z**2*t**3+3*lam*z*t**4+a**2*t**5
    return sp.expand(num), sp.expand(den)
t0=time.time()
z,t=c,sp.Integer(1)
res={}
for n in range(1,4):
    z,t=H(z,t)
    g=sp.gcd(z,t)
    if g!=1: z=sp.cancel(z/g); t=sp.cancel(t/g)
    F=sp.Poly(sp.expand(z-c*t),c); res[n]=F
    print(n,F.degree(),time.time()-t0,flush=True)
open('/tmp/rb_hal3.txt','w').write(str(res[3].all_coeffs()))
open('/tmp/rb_hal1.txt','w').write(str(res[1].all_coeffs()))
open('/tmp/rb_hal2.txt','w').write(str(res[2].all_coeffs()))

# ---- Halley: periodo 3 ----
import sympy as sp, mpmath as mp, cmath, ast, time
c=sp.symbols('c')
F=sp.Poly(ast.literal_eval(open('/tmp/rb_hal3.txt').read()),c)
F1=sp.Poly(ast.literal_eval(open('/tmp/rb_hal1.txt').read()),c)
t0=time.time()
g=sp.gcd(F,F1); print('gcd deg',g.degree())
q,r=sp.div(F,g); print('rem zero',r.is_zero, q.degree())
# remove repeated factors
q=sp.Poly(sp.quo(q, sp.gcd(q, q.diff(c))),c) if sp.gcd(q,q.diff(c)).degree()>0 else q
print('squarefree deg',q.degree(), time.time()-t0, flush=True)
mp.mp.dps=60
rts=mp.polyroots([int(x) for x in q.all_coeffs()],maxsteps=2000,extraprec=3000)
print('roots',len(rts),time.time()-t0,flush=True)
open('/tmp/rb_hal3roots.txt','w').write(str([complex(x) for x in rts]))

# ---- Halley: clases ----
import cmath, ast
cs=ast.literal_eval(open('/tmp/rb_hal3roots.txt').read())
def rp(x):
    s=cmath.sqrt(1-4*x); r2=(-1+s)/2; r3=(-1-s)/2
    return [x, r3/r2**2, r2/r3**2], max(1,abs(r2),abs(r3))
items=[]
for c in cs:
    l=1+6*c*c
    if min(abs(l-1),abs(l+2),abs(l-0.25))<1e-6: print('degenerate',l); continue
    items.append((l,c))
left=items[:]; out=[]
while left:
    l,c=left.pop(0); R,_=rp(l); cls=[(l,c)]
    for it in list(left):
        y=it[0]
        if any(abs(y-r)<1e-6*max(1,abs(r)) or abs(y-r.conjugate())<1e-6*max(1,abs(r)) for r in R):
            cls.append(it); left.remove(it)
    best=min(cls,key=lambda u: rp(u[0])[1])
    out.append((best,rp(best[0])[1],len(cls)))
print(len(items),'params',len(out),'classes')
for (l,c),m,k in out:
    s=cmath.sqrt((l-1)/6); sg='c+' if abs(c-s)<1e-6*max(1,abs(s)) else 'c-'
    print(f'{l.real:.8f} {l.imag:+.8f} {sg} maxmod={m:.4f} size={k}')
