#!/usr/bin/env python3
"""Finite checks for PROOF.md. Python 3 with python-flint 0.9.0.
No optimization, network, surrounding proof files, or external data are used.
"""
import os
import sys
from functools import lru_cache
from math import comb, factorial
try:
    from flint import arb as A, arb_poly as AP, fmpq as Q, fmpq_poly as P, ctx
except ImportError:
    exe = "/opt/miniconda3/bin/python3"
    if os.path.isfile(exe) and not os.path.samefile(exe, sys.executable):
        os.execv(exe, [exe, "-B"] + sys.argv)
    raise

ctx.threads = 1
ctx.prec = 320
pi = A.pi()
X = P([0, 1])


def check(value, why):
    if not value:
        raise ArithmeticError(why)


def rat(v):
    """Read a terminating decimal exactly."""
    v = str(v)
    if "." not in v:
        return Q(v)
    return Q(int(v.replace(".", "")), 10**len(v.split(".")[1]))


def arbpoly(f):
    return AP([A(x) for x in f.coeffs()])


def bern_bound(f, a=Q(0), b=Q(1), parts=1):
    """Bound |f| on [a,b] by the convex hull of its Bernstein coefficients."""
    n = f.degree()
    if n < 0:
        return Q(0)
    best = Q(0)
    for k in range(parts):
        g = f(a + (X + k) * ((b-a)/parts))
        for i in range(n+1):
            v = sum(Q(comb(i,j), comb(n,j))*g[j] for j in range(i+1))
            best = max(best, abs(v))
    return best


def witnesses():
    check(pi < Q(22,7), "pi")
    check(4*Q(27,2)*320**2/(10*Q(22,7)) > 56**3, "M")
    upper = Q(20,3)*4*Q(43,100)**2/56
    lower = Q(99,100)*Q(9,16)*Q(4,3)/(2*Q(22,7))
    check(Q(27,25) / sum(Q(20**i, factorial(i)) for i in range(4)) < Q(1,100), "Gaussian")
    check(upper == Q(1849,21000) and lower == Q(189,1600), "bounds")
    check(lower-upper == Q(5053,168000), "separation")
    print("d=5 radial witnesses, separation >", lower-upper)


def shells():
    tri = (2-X)**3/24 - (1-X)**2/2
    # For z in [0,1] tri can be negative. Only upper bounds are needed.
    check(bern_bound(tri+1, parts=32) < Q(1053,1000) and Q(1,24)<Q(53,1000), "long")
    dist = (X*X-2*X**3/3-X**4/8)
    check((1-Q(2,3)-Q(1,8))>0 and dist(1)>0, "short")
    r = Q(127,100)
    for lo,a,q in [(512,Q(4,25),Q(3,2)),(220,Q(11,50),Q(153,100))]:
        check(a**3*lo > r**3, "radius")
        ell2 = a*a/(1-a)
        cm, cp = 4-ell2-4*a, 4-ell2+4*a
        check(cm>0 and 4*(1-a)>ell2, "short support")
        small = Q(3,64)*(Q(8,15)*(1/cm+1/cp)-Q(1,10))
        R = 2*A(1-a).sqrt()
        large = Q(3,80)/r**3*(Q(106,1000)/R+2*a/(3*R**3))
        v = Q(20,3)*(Q(2,5)/r+r*r*(small+large).sqrt())**2
        check(v<q, "shell bound")
        print("M >=",lo,"shell coefficient",v.str(10),"<",q)


@lru_cache(None)
def ratio(d):
    return A(Q(d,2)+1).gamma()/pi.sqrt()/A(Q(d+1,2)).gamma()


def cheb(n, x):
    a, b = P([1]), x
    for _ in range(n):
        a,b = b,2*x*b-a
    return a


def symbol(T, U, alpha, N):
    check(T>1 and T<=U and U<=2*T and alpha>0, "symbol parameters")
    p = cheb(N,1-2*X/U)
    h = p(-1/alpha)
    check(h>1, "Chebyshev denominator")
    g, r = divmod((T-X)*(1-p/h), 1+alpha*X)
    check(r==0, "division")
    return g+T/h


def lens_terms(d, g, U):
    """Half-lens angular integration. Result is indexed by powers of h."""
    b = g(U*(1-X))
    n = b.degree()
    moments = [Q(1)]
    for i in range(1,2*n+1):
        moments.append(moments[-1]*Q(2*i,2*i+d-1))
    powers = [(1-X*X)**i*moments[i] for i in range(2*n+1)]
    result = [P([]) for _ in range(2*n+1)]
    for l in range(n+1):
        coeff = b*P([b[j]*comb(j,l) for j in range(l,n+1)])
        f = sum((z*powers[i] for i,z in enumerate(coeff.coeffs())),P([]))
        for j in range(l+1):
            result[l+j] += f.left_shift(l-j)*((-1)**j*4**l*comb(l,j))
    return result


def odd_lens(d,g,U):
    out = P([])
    for k,f in enumerate(lens_terms(d,g,U)):
        u = (f*(1-X*X)**((d-1)//2)).integral()
        out += (u(1)-u).left_shift(k)
    check(out(1)==0 and out.derivative()(1)==0, "lens join")
    # Independent value at zero displacement.
    m0 = sum(c*U**i*Q(d,d+2*i) for i,c in enumerate((g*g).coeffs()))
    check(abs(2*ratio(d)*A(out(0))-m0) < A("1e-72"), "lens origin")
    return out


class Low:
    def __init__(self,d,T,U,alpha,N=10):
        g = symbol(T,U,alpha,N)
        B0 = 1+alpha**2
        B1 = d*alpha-alpha**2
        check((T-1)*B1 <= 2*B0, "deficit sign")
        self.mult = B0/(T-1)**2 * 2*ratio(d)*A(U)**Q(d,2)
        self.R = 2*A(U).sqrt()
        self.U = U
        f = odd_lens(d,g,U)
        self.d2 = self.mult*bern_bound(f.derivative().derivative(),parts=4)/(4*U)
        self.f = arbpoly(f)

    def __call__(self,s):
        if s*s >= 4*self.U:
            return A(0)
        check(s*s < 4*self.U, "lens cutoff")
        return self.mult*self.f(s/self.R)


def section5():
    """W_29 PROOF sections 4,7,8. Taylor majorant through b^8."""
    def beta(k):
        x = A(Q(7-k,2))
        return x.gamma()*A(Q(3,2)).gamma()/(x+Q(3,2)).gamma()/2

    p = {0:Q(1),2:Q(5,2),3:Q(-5,2),5:Q(-1)}
    out = [A(0)]*16
    for k,t in p.items():
        out[k] = t*beta(k)/beta(0)
    r = Q(1)
    for i in range(5):
        l = 7+2*i
        out[l] = r*sum(-t/(l-k) for k,t in p.items())/beta(0)
        r *= (i-Q(1,2))/(i+1)
    for i in range(len(out)):
        x = A(Q(i+4,2))
        out[i] *= Q(3,4)*pi.sqrt()*x.gamma()/(x+Q(1,2)).gamma()/2**i
    f = AP(out)
    d2 = sum(abs(t)*i*(i-1)*2**(i-2) for i,t in enumerate(out) if i>=2)
    return f, d2.max(5*f(2))


def j5(x):
    if x==0:
        return A(1)
    s,c = x.sin_cos()
    return 3*(s/x-c)/x**2


def j7(x):
    if x==0:
        return A(1)
    s,c = x.sin_cos()
    return 15*((3-x*x)*s-3*x*c)/x**5


# L, U (None for the infinite row), coefficient of n/M, shell constant,
# constant cap for the last row only, and dual weights in exact decimals.
# T is a two-step translation, c a positive overlap, L a ball average,
# Q a linearization of X_1^2 <= q B.
ROWS = [
 (220,512,0,"1.53",None,
  "T0.2 0.0061111 T0.4 0.0195213 T0.6 0.001095 T0.8 0.0012787 T1 0.174456 Q0.36 4.201134 "
  "c24 16.6615053 c32 6.4995267 c34 38.7065411 c36 10.6636445 c40 22.6402563 c42 25.8613462 "
  "c44 14.9325057 c46 28.678919 c48 9.8118054 L40 40.0665164 L48 135.9814297"),
 (512,920,1,"1.5",None,
  "T0.2 0.0128787 T0.4 0.0275747 T0.6 0.0281808 T1 0.3592062 Q0.34 2.4435264 Q0.35 3.5117249 "
  "c24 14.9163919 c28 10.0227877 c34 23.0056567 c36 31.5062235 c38 21.6371927 c42 3.611818 "
  "c44 18.7380869 c46 18.66248 L40 77.2621611 L48 66.9796489"),
 (920,3200,1,"1.5",None,
  "T0.2 0.0089678 T0.4 0.0311523 T0.8 0.0194687 T1 0.29281 Q0.32 7.622988 "
  "c28 1.6065049 c30 18.4394299 c38 2.4324673 c40 20.4983826 c42 15.8697426 "
  "c44 23.1198638 c48 15.6370509 L48 99.7259324"),
 (3200,24000,1,"1.5",None,
  "T0.2 0.004824 T0.4 0.0285077 T0.8 0.116344 T1 0.1613522 Q0.29 1.4624622 Q0.30 10.1127084 "
  "c40 7.9465378 c42 4.8849853 c48 1.7629625 L48 16.7563149"),
 (24000,None,1,"1.5","0.25",
  "T0.2 0.0054771 T0.4 0.0172328 T0.8 0.137668 T1 0.0234431 Q0.27 7.2691242 Q0.28 4.0493651")
]


def parse(text):
    tok = text.split()
    check(len(tok)%2==0,"unpaired test")
    out = {ch:[] for ch in "TcLQ"}
    for t,a in zip(tok[::2],tok[1::2]):
        v,w=rat(t[1:]),rat(a)
        check(v>0 and w>0, "positive weights")
        out[t[0]].append((v,w))
    return out


def upper_by_chords(fun,d2,cap,a,b,depth=0):
    """For each accepted interval, certify the entire graph below cap."""
    lo,hi = A(a),A(b)
    fa,fb = fun(a),fun(b)
    if fa.max(fb)+(hi-lo)**2*d2(lo,hi)/8 < cap:
        return 1
    check(depth<32 and fa<cap and fb<cap,
          f"pointwise check on [{a},{b}], values {fa.str(8)}, {fb.str(8)}, cap {cap.str(8)}")
    mid = (a+b)/2
    return (upper_by_chords(fun,d2,cap,a,mid,depth+1)
            +upper_by_chords(fun,d2,cap,mid,b,depth+1))


def excess(fun,d2,cap,N):
    """Bound integral from 0 to 1 of (fun-cap)_+."""
    v = A(0)
    for i in range(N):
        a,b=Q(i,N),Q(i+1,N)
        error = d2(A(a),A(b))/(8*N*N)
        v += (fun(a)+error-cap).max(A(0))+(fun(b)+error-cap).max(A(0))
    return v/(2*N)


def row5(L,U,scale,C,level,text,D,S,s2,k=512,slack=Q(1,500)):
    C = rat(C)
    check((L>=512 and C>=Q(3,2)) or (L>=220 and C>=Q(153,100)), "shell range")
    check(scale in (0,1), "scale")
    coef = parse(text)
    T,c,B,Qa = [coef[i] for i in "TcLQ"]
    Z = 2*pi*ratio(5)*A(8).sqrt()/6/A(12).sqrt()
    v = A(Q(7,10))
    theta = scale*3*Z/(2*v.sqrt())
    e = scale*Z/(2*v*v.sqrt())
    b = sum(w*32*A(Q(7,2)).gamma()**2/t**5 for t,w in B)
    z = sum(w/(4*beta) for beta,w in Qa)
    if U is None:
        check(scale==1 and not B and level is not None, "infinite row")

    def budget(M):
        target = theta-Q(4,M) if scale else Q(k,U)*(2-Q(M,U))
        return target - b*M - z*C*A(M)**Q(-1,3)

    allowance = budget(L)
    if U is not None:
        allowance = allowance.min(budget(U))
    cap = A(rat(level)) if level is not None else allowance-slack

    @lru_cache(None)
    def fun(r):
        s=A(r)
        y = D(s)+e*(S(s) if s<=2 else S(2)*(2/s)**4)
        if s<2:
            y -= sum(w*s*(1-s*s/4)*(1-beta*s*s) for beta,w in Qa)
        y += sum(w*(1+j5(2*s*t)-2*j5(s*t)) for t,w in T)
        y += sum(w*j5(s*t) for t,w in c)
        y -= sum(w*j7(s*t) for t,w in B)
        return y

    def d2(a,h):
        def bound(t,D0):
            w = A(t*t)/D0
            return w if a==0 else w.min(8/(a*a))
        val = (D.d2 if a*a<4*D.U else A(0)) + e*(s2 if a<2 else 20*S(2)*(2/a)**4/a**2)
        if a<2:
            val += sum(w*(6*(beta+Q(1,4))*2 + 5*beta*8) for beta,w in Qa)
        val += sum(w*(2*bound(t,5)+bound(2*t,5)) for t,w in T)
        val += sum(w*bound(t,5) for t,w in c)
        val += sum(w*bound(t,7) for t,w in B)
        return val

    N = 0
    if U is None:
        cost = 48*C*A(L)**Q(-1,3)*excess(fun,d2,cap,1024)
        check(cap+cost+slack<allowance, "infinite row excess")
        margin = allowance-cap-cost
    else:
        N += upper_by_chords(fun,d2,cap,Q(0),Q(1))
        margin = allowance-cap
    R = 128
    check(R*R>=4*D.U and R>=2, "tail start")
    for a in [1,2,4,8,16,32,64]:
        N += upper_by_chords(fun,d2,cap,Q(a),Q(2*a))
    far = e*S(2)*Q(2,R)**4
    far += sum(w*(1+Q(81,10)/(t*R)**2) for t,w in T)
    far += sum(w*Q(18,5)/(t*R)**2 for t,w in c)
    far += sum(w*6/(t*R)**2 for t,w in B)
    check(far<cap, ("infinite tail",far,cap))
    print(f"d=5 M=[{L},{U or 'inf'}]  cap {cap.str(9)}  intervals {N}  margin >=",margin.str(7))
    fun.cache_clear()


def five():
    check(Q(512,220)**2 > Q(7,5)**5, "filling start")
    D = Low(5,Q(79,40),Q(12,5),Q(7,10))
    S,s2 = section5()
    start = 220
    for fields in ROWS:
        check(start is not None and fields[0]==start and
              (fields[1] is None or fields[1]>start), "coverage")
        row5(*fields,D,S,s2)
        start = fields[1]
    check(start is None, "unbounded coverage")




def even_value(d,g,U,s):
    """Exact trigonometric recurrence at rational h with sqrt(U) rational."""
    terms = [f*(1-X*X)**(d//2) for f in lens_terms(d,g,U)]
    n = max(p.degree() for p in terms)
    h = A(s)/(2*A(U).sqrt())
    C,S = [Q(1),Q(0)], [P([]),P([1])]
    for i in range(2,n+1):
        C.append(C[i-2]*Q(i-1,i))
        S.append((X**(i-1)+(i-1)*S[i-2])/i)
    weights = [h.acos()*c+(1-h*h).sqrt()*arbpoly(f)(h) for c,f in zip(C,S)]
    return 2*ratio(d)*U**(d//2)*sum(h**j*sum(a*w for a,w in zip(p.coeffs(),weights))
                                    for j,p in enumerate(terms))


def section4():
    p = {0:Q(1),2:Q(5,2),3:Q(-5,2),5:Q(-1)}
    out = [A(0)]*8
    for i,v in p.items():
        out[i] = A(7*v/(7-i))
        out[7] -= out[i]
    for i in range(8):
        x = A(Q(i+3,2))
        out[i] *= 2/pi.sqrt()*x.gamma()/(x+Q(1,2)).gamma()/2**i
    return AP(out)


def shell4():
    # (1-sinc z) <= .195 z^(3/2), z<=4 via sine Taylor.
    # Divide by z^(3/2) and use y=sqrt(z).
    f = sum((-1)**(i+1)*X**(4*i-3)/factorial(2*i+1) for i in range(1,8))
    check(bern_bound(f,Q(0),Q(2),64) < Q(195,1000), "sinc polynomial")
    check(Q(5,4)<Q(195,1000)*8,"sinc tail")
    z = A(8)
    y = z**Q(3,2)*(-z*z/4).hypgeom_0f1(2)
    yp = 3*y/(2*z)-z**Q(5,2)/4*(-z*z/4).hypgeom_0f1(3)
    check(y*y+yp*yp/(1-3/(4*z*z)) < Q(8,5)**2, "Bessel energy")
    r = Q(73,100)
    a = Q(1,80000)
    check(r*A(10**12)**Q(-2,5)<a, "shell width")
    check(9*(1-a)>8 and Q(3,4)/(1-a)**2<1, "ODE interval")
    check((1+a)**2*82<83, "small argument second derivative")
    check(Q(8,5)/9 < Q(1,5), "large argument forcing")
    check(Q(83,6)*A(a).sqrt()<Q(313,1000), "small argument error")
    check(Q(8,5)*Q(195,1000)+A(a).sqrt()/6 < Q(313,1000), "large argument error")
    C = 2*pi*(A(3).sqrt()/(8*r*A(1-a)**Q(3,2))+Q(313,1000)*A(r)**Q(3,2))**2
    check(C<Q(38,25),"four-dimensional shell")
    print("d=4 shell coefficient",C.str(11),"< 1.52")


def four():
    shell4()
    lo = 10**12
    cutoff = 3*lo
    T,alpha = Q(9,4),Q(2,3)
    check((T-1)*(4*alpha-alpha**2)<2*(1+alpha**2),"d=4 deficit")
    g = symbol(T,T,alpha,10)
    factor = (1+alpha**2)/(T-1)**2
    D0 = factor*even_value(4,g,T,Q(0))
    D1 = factor*even_value(4,g,T,Q(199,100))
    check(D0<Q(172,100) and D1<Q(55,1000), "d=4 monotone lens bounds")
    S=section4()
    # H_3/H_3(0) <= 1.293 by the maximum of the one-dimensional polynomial.
    check(bern_bound(1+Q(5,2)*X**2*(1-X)-X**5,parts=64)<Q(1293,1000), "slice")
    check(S[2]<Q(4,5) and S[3]<0 and S[5]<0 and S[7]>0 and S[5]+4*S[7]<0,
          "small argument majorant")
    # Enclose S' on the terminal interval.
    check(S.derivative()(A("1.995 +/- 0.005"))<0 and S(A(Q(199,100)))<Q(38,100), "S4 near 2")
    Z=2*pi*ratio(4)*A(7).sqrt()/5/A(12).sqrt()
    v=A(Q(7,10))
    theta=3*Z/(2*v.sqrt())
    e=Z/(2*v*v.sqrt())
    check(e<Q(696,1000) and theta>Q(146,100), "tangent")
    check(Q(55,1000)+Q(696,1000)*Q(38,100)<Q(32,100), "outer cap")
    for x in [Q(1,5),Q(199,100)]:
        check(x*x*(1-x*x/4)>Q(19,100)**2, "middle interval")
    check(Q(172,100)+Q(696,1000)*Q(1293,1000) < Q(31,2)*Q(19,100)+Q(32,100), "middle joint")
    check(Q(172,100)<13*Q(19,100)+Q(55,1000), "middle low")
    check(Q(21,10)*A(50).sqrt()+Q(696,1000)*Q(4,5)*Q(1,5)<Q(31,2)*A(Q(99,100)).sqrt(), "inner joint")
    check(Q(1665,1000)*A(50).sqrt()<13*A(Q(99,100)).sqrt(), "inner low")
    B = Q(3,5)*A(cutoff)**Q(3,5)
    q = Q(38,25)*A(cutoff)**Q(-1,5)
    U = 2*cutoff/B**2 + 24/pi*q*(B/100).log()
    check((Q(3,500)*A(lo)**Q(3,5)).log()>3, "decreasing")
    nmx = Q(32,100)+Q(21,10)*U+31*q
    x = Q(55,1000)+Q(1665,1000)*U+26*q
    check(Q(3,cutoff)<Q(8,1000) and nmx+Q(8,1000)<theta
          and x<Q(960,1000) and Q(9,4)*lo<cutoff, "d=4 count")
    print("d=4 monotone lens bounds",D0.str(8),D1.str(8),"small band",U.str(9))
    print("d=4 upper on m at cutoff divided by cutoff",x.str(8),"gap/M >=", (theta-nmx).str(8))


# k, volume endpoint, inverse temperature. Entries are exact decimals.
HEAT = [(5,"10.55","4.22"),(6,"11.72","4.05"),(7,"12.87","3.92"),
        (8,"13.98","3.82"),(9,"15.04","3.74"),(10,"16.09","3.66"),
        (11,"17.11","3.60"),(12,"18.12","3.55")]


def zeros5(l,R):
    # As in W_29 section 7, the positive zeros and the origin are pi-separated.
    def sign(x):
        y = A(-x*x/4).hypgeom_0f1(A(Q(5,2)+l))
        check(y>0 or y<0,"Bessel zero")
        return 1 if y>0 else -1

    last = 1
    out = []
    for k in range(2,R+1,2):
        a,b = Q(k-2),Q(k)
        cur = sign(b)
        if cur!=last:
            for _ in range(25):
                c=(a+b)/2
                if sign(c)==last:
                    a=c
                else:
                    b=c
            out.append(a)
        last=cur
    return out


def thermal5():
    R=24
    gam=A(Q(7,2)).gamma()
    tab=[]
    for l in range(R):
        mult=comb(l+4,4)-(comb(l+2,4) if l>=2 else 0)
        for v in zeros5(l,R):
            tab.append((mult,v*v))
    F=(tab[0][1]/4)**2 * A(tab[0][1]/4).sqrt()/gam**2
    check(F>Q(518,100),"Faber-Krahn")
    z0=Q(9,5)
    for k,lo,inv in HEAT:
        t=A(rat(inv))
        M=rat(lo)
        r2=4*(M*gam**2)**Q(2,5)
        mass=sum(h*(t-t*zz/r2).exp() for h,zz in tab)
        tail=M*gam*(t-(t-1)*R**2/r2).exp()
        # Integral from z0 to infinity of (z/z0)^(9/2) exp(-t z).
        x=t*z0
        a=Q(11,2)
        g=pi.sqrt()*x.sqrt().erfc()
        for j in range(5):
            b=Q(2*j+1,2)
            g=b*g+x**b*(-x).exp()
        new=(z0-1)**2*g/(t**a*A(z0)**(a-1))
        old=(-x).exp()*((z0-1)**2/t+2*(z0-1)/t**2+2/t**3)
        factor=1+t**3*t.exp()/2*(new-old)
        check(factor>1 and mass+tail<k*factor, ("heat",k,mass+tail,k*factor))
        print("heat k >=",k,"M >",lo,"upper",((mass+tail)/factor).str(9))

def fbeta(a,b):
    a,b=A(a),A(b)
    return a.gamma()*b.gamma()/(a+b).gamma()


class ReducedSection:
    """Dimension five, transverse radius R. Normalize by H^1_4(0)."""
    def __init__(self):
        R=Q(47,50)
        self.cut=2*R
        self.R=R
        V=Q(19,25)
        Z=2*pi*ratio(5)*A(8).sqrt()/6/A(12).sqrt()
        self.theta=3*Z*R**4*(3-2*R**2)/(2*A(V).sqrt())
        self.e=Z/(2*A(V)**Q(3,2))
        tbl=[(2,2*(1-R*R)**2,{0:1,1:-1}),
             (4,Q(8,3)*R*R*(1-R*R),{0:1,3:-1}),
             (6,Q(16,15)*R**4,{0:1,2:Q(5,2),3:Q(-5,2),5:-1})]
        weights = self.e*R**4*48/pi
        cc=[A(0)]*28
        for j,w,c in tbl:
            for i,v in c.items():
                cc[i]+=w*v*fbeta(Q(j-i+1,2),Q(3,2))/2
            coef=Q(1)
            for n in range(11):
                l=j+1+2*n
                cc[l]+=w*coef*sum(-Q(z)/(l-k) for k,z in c.items())
                coef*=(n-Q(1,2))/(n+1)
        for i in range(len(cc)):
            cc[i]*=weights*Q(3,4)*fbeta(Q(i+4,2),Q(1,2))/self.cut**i
        self.poly=AP(cc)
        # split off eight known positive terms of the angular expansion
        self.tail=[]
        for i in range(8):
            x=weights*Q(3,2)*Q(comb(2*i,i),4**i)
            z=x*sum(w*sum(Q(v)/(4+2*i+k) for k,v in c.items())
                    *fbeta(Q(j+5+2*i,2),Q(3,2))/2 for j,w,c in tbl)
            check(z>0,"positive tail coefficient")
            self.tail.append(z)
        end=self.poly(A(self.cut))
        check(end>sum(self.tail), "tail majorant")
        self.tail.append(end-sum(self.tail))
        self.d0=sum(abs(y) for y in cc)
        self.d1=sum(i*abs(y) for i,y in enumerate(cc))
        self.head2=sum(i*(i-1)*abs(y)*self.cut**(i-2) for i,y in enumerate(cc) if i>=2)
        self.last2=sum((4+2*i)*(5+2*i)*y for i,y in enumerate(self.tail))

    def __call__(self,x):
        if x<=self.cut:
            return self.poly(x)
        t=(self.cut/x)**2
        return t*t*sum(y*t**i for i,y in enumerate(self.tail))

    def d2(self,a):
        if a<self.cut:
            return self.head2
        return self.last2*(self.cut/a)**4/(a*a)


def low5_2(U0):
    """Anisotropic stretching of a column of D."""
    f=(A(Q(518,100))/U0)**Q(2,5)
    z=(f/5)**Q(5,4)
    loss=4*z/(1-z)
    check(0<f and f<1 and 0<loss and loss<1, "stretch parameters")
    T,U,alpha=Q(49,25),Q(12,5),Q(4,5)
    obj=Low.__new__(Low)
    B0=1+(1-loss)*alpha**2
    B1=5*alpha-(1-loss)*(1+f)*alpha**2
    h=((T-1)/B0).min(2/B1)
    check(B1>0 and h>0 and (T-1)*2*h-h*h*B0>0,"positive Young coefficient")
    obj.mult=2*ratio(5)*A(U)**Q(5,2)/((T-1)*2*h-h*h*B0)
    obj.U=U
    obj.R=2*A(U).sqrt()
    g=symbol(T,U,alpha,10)
    poly=odd_lens(5,g,U)
    obj.d2=obj.mult*bern_bound(poly.derivative().derivative(),parts=4)/(4*U)
    obj.f=arbpoly(poly)
    return obj


@lru_cache(None)
def clipped_cap(i,j,k,dim):
    """Return s^5 times the cap fraction on k/10 < s < (k+1)/10.
    Cap latitude is (s^2+a^2-b^2)/(2 s a), a=i/10, b=j/10.
    """
    if k>=i+j or k<i-j:
        return P([])
    if k<j-i:
        return X**5
    a,b=Q(i,10),Q(j,10)
    t=(X**2+a*a-b*b)/(2*a)
    if dim==5:
        return X**5/2-Q(3,4)*t*X**4+t**3*X**2/4
    check(dim==7,"cap dimension")
    return X**5/2-Q(15,16)*(t*X**4-Q(2,3)*t**3*X**2+t**5/5)


def residual5(k,Hrows):
    """Combine residuals before taking any absolute values."""
    p=P([])
    for w,t,m in Hrows:
        z=X**4*(1-X*X/4) if k<20 else P([])
        cross=P([])
        lens=P([])
        for i,v in m:
            cross+=v*clipped_cap(10,i,k,5)
            for j,o in m:
                lens+=2*v*o*Q(i,10)**5*clipped_cap(i,j,k,7)
        p+=w/(1-t)*(z+Q(20,3)*(lens-2*cross))
    return p


class Physical:
    def __init__(self,table):
        self.T,self.c,self.B,self.qa=[table[s] for s in "TcLQ"]
        self.cost=sum(w*32*A(Q(7,2)).gamma()**2/t**5 for t,w in self.B)
        self.P0=sum(w for _,w in self.B+self.c)+4*sum(w for _,w in self.T)
        self.P1=sum(w*t for t,w in self.B+self.c)+4*sum(w*t for t,w in self.T)
        self.P2=sum(w*t*t/7 for t,w in self.B)+sum(w*t*t/5 for t,w in self.c)+sum(6*w*t*t/5 for t,w in self.T)
        self.P2far=8*(sum(w for _,w in self.B+self.c)+3*sum(w for _,w in self.T))

    def __call__(self,s):
        v=sum(w*(1+j5(2*s*t)-2*j5(s*t)) for t,w in self.T)
        v+=sum(w*j5(s*t) for t,w in self.c)
        v-=sum(w*j7(s*t) for t,w in self.B)
        return v

    def d2(self,a):
        return A(self.P2) if a==0 else A(self.P2).min(self.P2far/(a*a))

    def far(self,R):
        return (sum(w*(1+Q(81,10)/(t*R)**2) for t,w in self.T)
                +sum(w*Q(18,5)/(t*R)**2 for t,w in self.c)
                +sum(w*6/(t*R)**2 for t,w in self.B))

def splitq(text):
    v=list(map(rat,text.split()))
    check(len(v)%3==0,"Q tuple")
    return list(zip(v[::3],v[1::3],v[2::3]))


def weighted_excess(fun,a,b,d2,tol,depth=0):
    # Integral of the positive part of fun. fun has already been multiplied by s^4.
    e=A((b-a)**2)*d2/8
    x=fun(a)+e
    y=fun(b)+e
    if x<0 and y<0:
        return A(0)
    if e<tol:
        return (b-a)*(x.max(A(0))+y.max(A(0)))/2
    check(depth<30,"integral bisection")
    m=(a+b)/2
    return weighted_excess(fun,a,m,d2,tol,depth+1)+weighted_excess(fun,m,b,d2,tol,depth+1)


def bounds_mid(row,S,normal,claimed):
    head,phys,charge,filters=row
    L,U,goal,dmode,cap=map(rat,head.split())
    check(0<L and L<U and dmode in (0,1,2),"midrange row type")
    check((goal>0)==(dmode==0),"midrange count type")
    ph=Physical(parse(phys))
    qs=splitq(charge)
    hrs=[];budget=A(0)
    for txt in filters:
        w,t,*zs=map(rat,txt.split())
        check(0<t and t<1 and w>0 and len(zs)==20,"step data")
        h=max(Q(0),max(sum(zs[i:]) for i in range(len(zs))))
        budget+=Q(80,3)*w*h*h/t
        hrs.append((w,t,[(i+1,z) for i,z in enumerate(zs) if z]))
    check(sum(w for w,t,y in hrs)>=sum(w/(4*b) for z,b,w in qs),"q charge")
    check(all(0<=z<1 and b>0 and w>0 for z,b,w in qs), "angular weights")
    cuts=[]
    for z,b,w in qs:
        g=1-z+z*X**2/2
        h=w*X*(1-X**2/4)*(g-b*X**2)
        j=h.derivative()*g-h*g.derivative()
        r=j.derivative()*g-2*j*g.derivative()
        cuts.append((z,b,w,h,j,r))
    # Each term is h/g. Its first two derivatives are j/g^2 and r/g^3.
    D=normal if dmode==1 else (low5_2(U) if dmode==2 else None)
    d2D=D.d2 if D else A(0)
    d0D=abs(D(A(0))) if D else A(0)
    # Mean value theorem from the zero derivative at 2 sqrt(U_symbol).
    d1D=D.R*D.d2 if D else A(0)
    C=A(cap)

    @lru_cache(None)
    def base(s):
        y=A(s)
        out=S(y)+ph(y)
        if D:out+=D(y)
        if s<2:
            out-=sum(w*y*(1-y*y/4)*(1-b*y*y/(1-z+z*y*y/2)) for z,b,w,_,_,_ in cuts)
        return out

    n=0
    area=A(0)
    prev=None
    for k in range(40):
        a,b=Q(k,10),Q(k+1,10)
        f=residual5(k,hrs)
        if prev is not None:
            check(f(a)==prev(a),"residual join")
        prev=f
        q2=sum(bern_bound(r,a,b)/(1-z+z*a*a/2)**3 for z,_,_,_,_,r in cuts) if a<2 else 0
        rest2=ph.d2(A(a))+d2D+q2
        if k<3:
            # Differentiate s^4(base(s)-cap)+f(s)/s.
            ff,rem=divmod(f,X)
            check(rem==0,"removable origin")
            p=arbpoly(ff)
            top0=d0D+ph.P0+S.d0+cap+sum(bern_bound(h,a,b)/(1-z) for z,_,_,h,_,_ in cuts)
            top1=d1D+ph.P1+S.d1+sum(bern_bound(j,a,b)/(1-z)**2 for z,_,_,_,j,_ in cuts)
            total2=bern_bound(ff.derivative().derivative(),a,b)+b**4*(rest2+S.head2)+8*b**3*top1+12*b*b*top0
            area+=weighted_excess(lambda s:A(s)**4*(base(s)-C)+p(A(s)),a,b,total2,A(Q(1,4000)/U))
        else:
            num=30*f-10*X*f.derivative()+X*X*f.derivative().derivative()
            extra=bern_bound(num,a,b)/a**7
            p=arbpoly(f)
            def f0(s):
                return base(s)+p(A(s))/A(s)**5
            def d2(s,x):
                return rest2+extra+S.d2(s)
            endpoints=[a,S.cut,b] if a<S.cut<b else [a,b]
            for aa,bb in zip(endpoints,endpoints[1:]):
                n+=upper_by_chords(f0,d2,C,aa,bb)
    check(prev(Q(4))==0 and (D is None or D.R<4),"tail join")
    for j in (4,8,16,32,64,128):
        n+=upper_by_chords(base,lambda a,b:S.d2(a)+ph.d2(a),C,Q(j),Q(2*j))
    check(ph.far(256)+S(A(256))<C,"midrange tail")
    # In both cases it suffices to bound a convex function of M at both endpoints.
    x=budget+(4 if dmode else 0)
    y=ph.cost+5*area
    margin=S.theta-C-goal-(x/L+y*L).max(x/U+y*U)
    check(margin>claimed, ("margin",L,U,margin,area))
    print("d=5",head.split()[:2],"intervals",n,"excess coeff", (5*area).str(6),
          "slack",margin.str(7))
    base.cache_clear()
    return L,U,goal


def middle5():
    S=ReducedSection()
    D=Low(5,Q(79,40),Q(12,5),Q(7,10))
    prev=rat(HEAT[0][1])
    check([t[0] for t in HEAT]==list(range(5,13)), "heat index coverage")
    thresholds=[rat(t[1]) for t in HEAT]
    check(thresholds==sorted(thresholds),"volume order")
    margins=[7,11,8,8,14,30,76,115,46]
    check(len(MID_ROWS)==len(margins),"number of middle rows")
    for row,margin in zip(MID_ROWS,margins):
        L,U,g=bounds_mid(row,S,D,Q(margin,1000))
        check(L==prev,"midrange coverage")
        if g>0:
            check(U<=thresholds[-1],"finite k range")
            for k,x,_ in HEAT:
                if rat(x)<U:
                    check(g*max(L,rat(x))>k+4,("small k comparison",k,L,U))
        prev=U
    check(prev==512,"large range join")

# Smaller volume certificates. See PROOF for the field definitions.
MID_ROWS = [
    ("10.55 12.87 0.854 0 0.284740567",
     "T0.2 0.003970205 T0.4 0.01127823 T0.6 0.009083106 T0.8 0.022011843 T1.4 0.235767429 "
     "c13.0 3.850022658 c14.0 0.852065704 c15.0 3.744279057 c16.0 8.122599608 c17.0 6.485335752 "
     "c18.0 5.664462041 c19.0 1.18586967 c20.0 3.932161361 c22.0 5.394026381 c23.0 2.909158124 "
     "c24.0 6.405207867 c25.0 1.345858693 c26.0 11.87114588 c27.0 4.227155532 c28.0 5.482933597 "
     "c32.0 1.033989788 c33.0 0.618997991 L18.0 29.749389851 L28.0 49.931416885 L34.0 6.687098479",
     "0 0.47 0.68088047", [
       "0.121582537 0.628512602 -1.2 -1.2 -1.2 -0.867938075 0 0 0 0 0 0 0 0 0 0.233055139 0.511718213 -0.744773353 0.488764112 -0.478751199 0.363717535 -0.103224373",
       "0.160880121 0.639062425 0 1.085908925 0.114091075 -1.2 0 0 0 0 0 0 0 0 0 0.508871931 -0.202747693 0.136810905 -0.442935143 0.41968439 -0.171723476 0.028990655",
       "0.079708105 0.679873197 -0.002093042 1.2 -1.2 -1.2 -0.081707429 0 0 0 0 0 0 0 0 0.554853344 -0.122322601 -0.146322751 -0.095386967 0.080037877 0.061221002 -0.039166085",
     ]),
    ("12.87 15.04 0.8585 0 0.238641131",
     "T0.2 0.001631105 T0.4 0.011859419 T0.6 0.009913649 T0.8 0.009939108 T1.2 0.056983987 "
     "T1.4 0.146281346 c14.0 0.513525638 c15.0 1.197648442 c16.0 6.746198049 c17.0 4.259075631 "
     "c18.0 4.607933243 c19.0 2.402620575 c21.0 4.505445841 c23.0 2.863877178 c24.0 0.790532181 "
     "c25.0 1.194107333 c26.0 5.081081183 c27.0 0.017855625 c28.0 3.313396703 c31.0 1.278473862 "
     "c33.0 2.110966057 L18.0 25.616443208 L22.0 6.752331757 L28.0 3.050034928 L30.0 14.933763243 "
     "L32.0 11.698067226",
     "0 0.4 0.568149736 0 0.47 0.211283332", [
       "0.0603383 0.657312259 -1.174507014 0 0.519188358 0.539375483 -1.058563841 0 0 0 0 0 0 0 0 0.531761713 0.218315567 -0.75007728 0 0.719031037 -0.561777058 0.146188561",
       "0.316557251 0.689363637 -1.179548012 0 1.2 -0.286189333 -0.913810667 0 0 0 0 0 0 0 0 0.949060421 -0.949060421 0.552241057 -0.552241057 0.551167909 -0.305282732 0.071806407",
       "0.090583085 0.695454469 -1.2 0 1.188608667 -0.190541999 -0.998066669 0 0 0 0 0 0 0 0 0.744311984 -0.185646352 -0.558665632 0.250292594 0.253289877 -0.248633694 0.064871956",
     ]),
    ("15.04 17.11 0.871 0 0.212113969",
     "T0.2 0.004915079 T0.4 0.00953048 T0.6 0.014647344 T1.2 0.173935503 T1.4 0.006314563 "
     "c16.0 8.154087025 c17.0 2.258826771 c18.0 5.43595816 c19.0 8.886535254 c20.0 0.957591394 "
     "c21.0 11.082020846 c22.0 6.52634228 c23.0 14.490824887 c24.0 2.274798895 c25.0 14.348848707 "
     "c26.0 1.197942003 c27.0 12.313490464 c28.0 3.919895421 c29.0 13.627600505 c31.0 16.750213427 "
     "c33.0 3.380952687 L18.0 15.818345342 L24.0 33.871656352 L30.0 26.186316053 L32.0 73.053135716",
     "0 0.4 0.844264813", [
       "0.294193257 0.680033281 0 0 1.022415519 0.177584481 -1.2 0 0 0 0 0 0 0 0 0.964853973 -0.762868303 0.135753596 -0.337739267 0.692771211 -0.491869597 0.127765838",
       "0.233472451 0.637318859 -0.056718446 0.498962929 1.2 -1.183445536 -0.515517394 0 0 0 0 0 0 0 0 0.908994673 -0.908994673 0.536984757 -0.536984757 0.56734226 -0.351082413 0.093666665",
     ]),
    ("17.11 18.12 0.877 0 0.211486158",
     "T0.2 0.00733676 T0.4 0.004463227 T0.6 0.018483023 T1.2 0.178287977 c16.0 6.301624069 "
     "c17.0 1.379464216 c18.0 1.836617486 c19.0 9.632845857 c21.0 8.038064372 c22.0 10.958746347 "
     "c23.0 4.264985118 c24.0 13.717818372 c26.0 14.096786899 c27.0 1.779354688 c28.0 9.414189423 "
     "c29.0 11.961489507 c31.0 22.637863625 c33.0 3.941404499 L16.0 3.623650862 L18.0 8.410376764 "
     "L24.0 25.368916602 L30.0 7.147358778 L32.0 98.091921857",
     "0 0.4 0.836192724", [
       "0.27736973 0.65695385 -1.2 0.020329442 1.2 -0.020329442 -1.2 0 0 0 0 0 0 0 0 1.119949671 -1.119949671 0.441778531 -0.398118641 0.62116376 -0.450600073 0.123818546",
       "0.138132765 0.625667631 -1.2 0.584277933 1.2 -1.171855477 -0.612422456 0 0 0 0 0 0 0 0 0.925833935 -0.925833935 0.594549907 -0.594549907 0.50454458 -0.239773454 0.052060973",
       "0.107118257 0.630566911 -1.2 0 0.844315946 0.355684054 -1.2 0 0 0 0 0 0 0 0 1.0203315 -1.0203315 0.390402063 -0.223600866 0.356780199 -0.291929017 0.089426311",
     ]),
    ("18.12 20 0 2 0.301036611",
     "T0.2 0.00555727 T0.4 0.029343821 T0.6 0.012576736 T1.0 0.054017141 T1.2 0.195151173 "
     "c15.0 4.96898989 c16.0 19.596014161 c18.0 44.147784934 c19.0 1.47548907 c21.0 1.290751607 "
     "c22.0 20.159469516 c24.0 44.603176333 c25.0 5.954879682 c27.0 16.089349604 c28.0 35.88092219 "
     "c30.0 29.428402691 c33.0 17.04427178 L18.0 82.912805478 L20.0 5.743382716 L30.0 98.856272952 "
     "L32.0 128.730096599",
     "0.15 0.4 2.289655032 0.15 0.47 0.378440721", [
       "1.632332751 0.670723287 -1.188039312 0.144403902 1.2 -0.144403902 -1.2 0 0 0 0 0 0 0 0 1.123157763 -1.123157763 0.529903128 -0.529903128 0.597311388 -0.321181342 0.066243762",
     ]),
    ("20 25 0 2 0.27496963",
     "T0.2 0.005344223 T0.4 0.025256571 T0.6 0.01298939 T1.0 0.070858246 T1.2 0.156578329 "
     "c15.0 4.309794125 c16.0 14.215514743 c18.0 45.559216529 c19.0 2.002191657 c21.0 9.477605863 "
     "c22.0 2.133570736 c23.0 6.178580909 c24.0 35.511592948 c27.0 6.50868447 c28.0 18.050338501 "
     "c30.0 16.193319207 c33.0 11.485096243 L18.0 82.082825891 L22.0 24.513282133 L30.0 51.431344529 "
     "L32.0 94.931147752",
     "0.15 0.4 2.790847324", [
       "1.744279678 0.640523116 -1.2 -1.2 1.2 0.01545172 -1.2 -0.01545172 0 0 0 0 0 0 0 1.087643403 -1.003427295 0.360094843 -0.444310951 0.650119902 -0.404841219 0.095474775",
     ]),
    ("25 45 0 2 0.219614663",
     "T0.2 0.006360982 T0.4 0.028759015 T1.0 0.063907312 T1.2 0.116598737 c18.0 34.791037483 "
     "c19.0 3.197981603 c22.0 7.236157176 c24.0 28.016942515 c25.0 4.285216128 c26.0 13.267231674 "
     "c27.0 20.266419331 c28.0 32.887859368 c30.0 45.930801441 c31.0 29.75920855 c32.0 24.837136289 "
     "c33.0 58.976154295 L18.0 45.997633753 L20.0 14.65344968 L34.0 300.719796433",
     "0.3 0.4 3.206098983", [
       "0.083416464 0.685125338 0 0 0.234850349 1.2 -0.816700501 -0.618149849 0 0 0 0 0 0 0.645681879 -0.194156871 -0.131592605 0.206090957 -0.192278249 -0.031126053 0.158515263 -0.066603988",
       "1.507145608 0.711413791 0 0 0 0.95921779 0.24078221 -1.2 0 0 0 0 0 0 0.781984579 -0.391275803 0.138749186 -0.213484638 0.011479733 0.212846753 -0.15884449 0.036901342",
       "0.413250092 0.690716505 -1.199534068 -1.2 -1.2 0.410557627 0.789442373 -1.2 0 0 0 0 0 0 0.734686715 -0.372905119 0.180258599 -0.438557804 0.581480719 -0.434858886 0.184255283 -0.032924166",
     ]),
    ("45 110 0 1 0.164508202",
     "T0.2 0.016832904 T0.4 0.045462075 T1.0 0.095269015 c21.0 28.204075236 c22.0 0.766864005 "
     "c24.0 37.097425941 c25.0 38.509780203 c26.0 69.199148669 c28.0 78.296134581 c29.0 9.812370878 "
     "c30.0 120.909298934 c31.0 105.444132062 c32.0 56.810547509 c33.0 142.378257385 L34.0 828.15168509",
     "0.45 0.4 4.372401675", [
       "2.361545078 0.700226033 0 0.617837675 -0.260374879 -0.093564825 0.496163488 0.43993854 -1.2 0 0 0 0 0.592258217 0.17458339 -0.493781977 0.502440094 -0.367018248 0.140192282 -0.000966036 -0.013794065 0.001959758",
       "0.367938743 0.677610759 -1.2 -1.2 -0.252809756 0.082174542 1.2 -0.481582936 -0.800591606 0 0 0 0 0.076854398 1.2 -1.055470776 0.254986619 -0.185843122 0.613429763 -0.692265203 0.364229415 -0.07840989",
       "0.003267526 0.714293559 -1.199999707 -1.19999957 -1.2 0 0.940331931 0.316298121 -1.2 -0.056630053 0 0 0 0.583229842 0.245342642 -0.414909758 0.185380568 -0.147639025 0.235116509 -0.21546312 0.103633261 -0.021194897",
     ]),
    ("110 512 0 1 0.257217185",
     "T0.2 0.007536534 T0.4 0.01894705 T0.6 0.010773904 T1.0 0.216532781 c31.0 33.61577078 "
     "c33.0 3.005717271 L32.0 124.954663335",
     "0.45 0.4 3.45175848 0.45 0.47 2.11295661", [
       "0.259395081 0.688315499 -1.2 -1.2 0.573826407 0.757002275 -1.2 0.353084216 0.912441542 -1.2 -0.569727784 0 1.2 -0.463312562 0.779596471 -0.877212753 0.497857016 0.03851418 -0.353592086 0.346118154 -0.176586755 0.040883807",
       "0.07314135 0.53090596 0 1.2 0.093306748 -1.2 0.171341101 1.2 -0.718102179 -0.74654567 0 0 0.125419278 0.811288522 -0.073484409 -0.33802628 0.097749179 0.178196738 -0.139399141 -0.02070241 0.067647235 -0.024990653",
       "2.825359752 0.54151945 -1.185229819 -0.20226573 -1.2 0.822624914 -0.11821842 -0.13173792 0.566237756 -1.2 0 0 0.193064331 1.002880831 -0.783226548 0.521840856 -0.346008582 0.161823047 -0.025743907 -0.01916189 0.013511162 -0.002880164",
       "0.123366358 0.787269868 -1.2 -0.521501773 1.2 -1.2 0.732710963 -0.315216441 0.339784214 -0.344887144 -0.976946984 0 1.2 -0.081627849 -0.146903266 0.340304011 -0.519758776 0.550447227 -0.427935649 0.247264187 -0.098819382 0.020586713",
     ]),
]

def main():
    witnesses()
    shells()
    thermal5()
    middle5()
    five()
    four()
    print("All specified finite checks passed.")


if __name__ == "__main__":
    main()

