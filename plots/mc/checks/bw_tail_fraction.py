import math
m0=1.019461; G=0.004249; mK=0.493677
lo=2*mK; hi=m0+5*G
def f(m): return m/((m*m-m0*m0)**2+(m0*G)**2)
def integ(a,b,n=200000,g=lambda m:1.0):
    h=(b-a)/n; s=0.0
    for i in range(n):
        m=a+(i+0.5)*h; s+=f(m)*g(m)
    return s*h
# analytic: (1/(2 m0 G)) [atan((u-m0^2)/(m0 G))]
def F(m): return math.atan((m*m-m0*m0)/(m0*G))/(2*m0*G)
tot_inf=(math.pi/2)/(2*m0*G)-F(lo)
above=(math.pi/2)/(2*m0*G)-F(hi)
inside=F(hi)-F(lo)
print("hi=%.6f lo=%.6f"%(hi,lo))
print("fraction above hi of [2mK,inf): %.4f"%(above/tot_inf))
print("numeric inside %.6g analytic %.6g"%(integ(lo,hi),inside))
mean=integ(lo,hi,g=lambda m:m)/inside
print("mean of truncated shape [MeV]: %.2f"%(mean*1000))
# also non-relativistic-like Breit-Wigner in m (Cauchy) for comparison
def cauchy_frac():
    c=lambda m: math.atan((m-m0)/(G/2))
    return (math.pi/2-c(hi))/(math.pi/2-c(lo))
print("Cauchy (non-rel BW, FWHM G) fraction above: %.4f"%cauchy_frac())
# fraction of window 1.00-1.04 inside the generated range
band=F(1.045)-F(hi)
print("band %.6f-1.045 GeV/c2 (beyond the generated limit, inside the wide mass window): %.4f of the generated shape, %.4f of [2mK,inf)"%(hi,band/inside,band/tot_inf))
# for comparison only: the tail above hi for a p-wave mass-dependent width (Blatt-Weisskopf R = 3/GeV)
def pwave(m,R=3.0):
    q=lambda x: math.sqrt(max(x*x/4-mK*mK,0.0)); q0=q(m0)
    Gm=G*(q(m)/q0)**3*(m0/m)*(1+(q0*R)**2)/(1+(q(m)*R)**2)
    return m*m0*Gm/((m*m-m0*m0)**2+(m0*Gm)**2)
def integ_t(f,a,b,n=200000):
    ta=math.atan((a-m0)/(G/2)); tb=math.atan((b-m0)/(G/2)); h=(tb-ta)/n; s=0.0
    for i in range(n):
        t=ta+(i+0.5)*h; m=m0+(G/2)*math.tan(t); s+=f(m)*(G/2)/math.cos(t)**2*h
    return s
print("p-wave width with Blatt-Weisskopf (R=3/GeV), fraction above hi: %.4f"%(integ_t(pwave,hi,30.0)/integ_t(pwave,lo,30.0)))
