# check_charged_d6.py : tests of the formulas on paper in Section 9 (charged Gauss-Bonnet holes). Exact fractions at random data, except where "floating point" is said.
# The interval arithmetic for Theorem 12 (c) is not here but in the folder charged_gb6.
from fractions import Fraction as F
from math import sqrt
import random, sys
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def ok(name,cond,more=''):
    print(('ok      ' if cond else 'FAILED  ')+name,more)
    if not cond: sys.exit(1)
def rq(a=40,b=30): return F(random.randint(1,a),random.randint(1,b))



# (tpp): r^2 T''/T = 6-t^2-12z and J tau^2 = 3(2-t)^2+12z, against the derivatives of Y=(W')^2, T=r^3 sqrt(Y)
def geo(a,L,Q2,x):                                   # r_h=1, x=1/r
    mu=1+a+L+Q2; A=1-4*a*L; u=mu*x**5; v=Q2*x**8; Y=A+4*a*(u-v); Y1=4*a*(-5*u+8*v); Y2=4*a*(30*u-72*v)     # Y, r Y', r^2 Y''
    T1=3+Y1/(2*Y); T2=6+3*Y1/Y+Y2/(2*Y)-Y1**2/(4*Y**2)                                                     # r T'/T, r^2 T''/T
    return Y,T1,T2,2*a*(5*u-8*v)/Y,4*a*v/Y,A
def holes(N,s=1):
    for _ in range(N):
        a,L=rq(),s*rq(20,40)
        if 1-4*a*L>0: yield a,L,F(random.randint(0,20),20)*(1+(a+5*L)/3)
c=0
for a,L,Q2 in holes(400):
    for x in (F(1),F(random.randint(1,20),20)):
        Y,T1,T2,t,z,A=geo(a,L,Q2,x); c+=1
        if not (T1==3-t and T2==6-t*t-12*z and 2*T1**2-T2==3*(2-t)**2+12*z and t>=0): ok('relations (tpp)',False)
    Y,T1,T2,t,z,A=geo(a,L,Q2,F(1)); be=1+2*a
    if not (Y==be**2 and z==4*a*Q2/be**2 and t==F(5,2)*(1-A/be**2)-F(3,2)*z): ok('t_h and z_h of Theorem 12',False)
    Y,T1,T2,t,z,A=geo(a,L,1+(a+5*L)/3,F(1))
    if not (t==4*a/be and (T2>=0)==(8*a*a+(24+80*L)*a<=6)): ok('the extremal hole',False)
ok('T\'\' and J, t_h, z_h, the extremal hole',c>100,'%d points'%c)

# corollary, Lambda=0
a0=(2*sqrt(3)-3)/2; r2=1/a0; Q=sqrt(1+a0/3)*r2**1.5; aN=((1-2*sqrt(6)/5)**-.5-1)/2; muN=(1+aN)/aN**1.5; mu=(2+4*a0/3)*r2**1.5
ok('corollary, end points (floating point)',abs(Q-2/3*(2+sqrt(3))**2)<1e-12,'|Q|=%.6f mu=%.6f; Q=0: mu=%.6f; with alpha=1/2: %.4f %.4f %.4f'%(Q,mu,muN,Q*.5**1.5,mu*.5**1.5,muN*.5**1.5))
def G(r2,Q2):                                        # alpha=1
    a=1/r2; Y,T1,T2,t,z,A=geo(a,F(0),Q2/r2**3,F(1)); return T2
c=0
for _ in range(300):
    Q2=F(random.randint(0,200)); r=F(random.randint(1,200),20)
    if Q2<=r**3*(1+1/(3*r)):
        c+=1
        if not G(r*F(11,10),Q2)>G(r,Q2): ok('G increases with r_h',False)
ok('T\'\'(r_h) r_h^2/T increases with r_h at fixed charge',c>50,'%d pairs'%c)

# Theorem 13: det V in the limit, N_2, and the Einstein case against the text after Theorem 5
for _ in range(300):
    n=random.randint(3,9); J,q,tau=rq(),rq(),rq(); l=random.randint(2,9); g=l*(l+n-1); m=g-n
    V11=tau*(g*J/n-2); V22=n*q/tau*(g+2*q); N=2*(n+2*q)/(g+2*q); N5=F(2*n)/g*(1+2*m*q/(n*(g+2*q)))
    if not (V11*V22-4*q*q*m==q*g*((g+2*q)*J-2*(n+2*q)) and N==N5): ok('Theorem 13, determinant',False)
    X=rq(); H=m+X; p=X/H; xi=q*X; bd=2*p*(n+2*q)/(n+2*q*p)                                                 # Theorem 11 with theta=phi=0
    if not ((F(g)/n*tau*(J-2*p))*(g*(1+2*xi/(n*H)))-m*tau*xi/H**2*(F(2*g)/n)**2==F(g*g)/n*tau*(1+2*q*p/n)*(J-bd) and (m!=n+2 or bd==2*X*(n+2*q)/(n*(X+n+2)+2*q*X))): ok('Theorem 13, the condition without l',False)
    q=F(random.randint(1,100),101)*(n-1); Q2=q/(n*(n-1))                                                    # alpha=0: T=1, tau=n-1, J=n/(n-1)
    if (F(n,n-1)<(n+2*q)/(n+1+q))!=(Q2>F(2,(n-1)*(n-2))): ok('Theorem 13, Einstein case',False)
ok('Theorem 13: determinant, the bound N_l, the Einstein case',True)

# Theorem 14. U from Theorem 5 with T', T'', k computed from W; then the polynomials
def Pi(t,q,g): tau=3-t; k=q-tau; Ga=3*(2-t)**2+q*t; return (g*Ga+(k-8*tau)*tau)*(4*g+8*q+k)-16*(g-4)*tau**2*q
P10=lambda t,q:27*(1+3*t)*q*q-6*(67-53*t-17*t*t)*q+3*(481-801*t+237*t*t+7*t**3)
D10=lambda t,q:9*t*q*q+(12*t*t+61*t-24)*q+3*t**3+183*t*t-696*t+600
P18=lambda t,q:9*((3+17*t)*q*q+(22*t*t+118*t-66)*q+5*t**3+327*t*t-1227*t+1035)
delta=lambda t:20*t**4-932*t**3+4005*t*t-2576*t+32
c=0
for a,L,_ in holes(300,-1):
    Q2=1+(a+5*L)/3; T=1+2*a
    if 12*Q2/T+4*a/T<=3: continue
    c+=1; Y,tau,T2,t,z,A=geo(a,L,Q2,F(1)); k=(12*Q2-(3+2*a))/T; q=12*Q2/T; rho=(2*tau**2-T2)/tau
    psi2=6-2*k; ok1=T2*T==6*T-24*a+2*a*psi2 and t==4*a/T and q==k+tau and q<=12-5*t
    for l in range(2,7):
        g=l*(l+3); m=g-4; det=(g*rho/4-2*tau+k/4)*(g+2*(k+tau)+k/4)-m*tau*(k+tau); ok1&=16*tau*det==Pi(t,q,g) and (l==2 or det>0)
    if not ok1: ok('Theorem 14, matrix U',False)
ok('Theorem 14: 16 tau det(U+k/4) from U, and l=3 to 6 positive',c>30,'%d holes'%c)
# identities of polynomials of degree <=4 in t and <=3 in q: a 7 x 6 grid proves them
gr=[(F(i,2),F(j)) for i in range(7) for j in range(6)]
ok('Theorem 14: polynomials for l=2, l=3 and the derivative at l=2',all(P10(t,q)==Pi(t,q,10) and P18(t,q)==Pi(t,q,18) and D10(t,q)==(Pi(t,q,11)-Pi(t,q,9))/2 for t,q in gr))
ok('Theorem 14: values at q=3-t',all(D10(t,3-t)==104*t*t-408*t+528 and P18(t,3-t)==144*(11*t*t-42*t+54) and P10(t,3-t)==240*((t-1)**2+1) for t in [F(i,2) for i in range(-4,5)]))
ok('Theorem 14: discriminant',all(36*(67-53*t-17*t*t)**2-4*27*(1+3*t)*3*(481-801*t+237*t*t+7*t**3)==180*delta(t) for t in [F(i,2) for i in range(-4,5)]))
ok('  control: a changed polynomial is rejected',any(P10(t,q)+t!=Pi(t,q,10) for t,q in gr))
lo,hi=F(12,1000),F(13,1000); ok('t_* between 0.012 and 0.013',delta(lo)>0>delta(hi) and delta(F(1,3))<0)
for _ in range(40): mid=(lo+hi)/2; lo,hi=(mid,hi) if delta(mid)>0 else (lo,mid)
al=lo/(4-2*lo); ok('alpha_* = 0.0031880...',F(31880,10**7)<al and hi/(4-2*hi)<F(31881,10**7),'t_*=%.8f alpha_*=%.8f'%(lo,al))
neg=[(t,q) for t in [F(i,100) for i in range(200)] for q in [3-t+(9-4*t)*F(j,60) for j in range(1,61)] if P10(t,q)<0 and t>hi]; one=[1 for j in range(1,61) if P10(F(1,100),3-F(1,100)+(9-F(4,100))*F(j,60))<0]
ok('sign of the polynomial on a grid of the range: negative values only for t<t_*',not neg and len(one)>0)
# comparison with Cai, Li, Sun, Fig. 10 (floating point): r_h/r_c=0.5748, coupling alpha/(6 r_c^2)
def yc(a,q):
    Q2=q*(1+2*a)/12; mu=(2*(1+2*a)+8*Q2)/5; la=1+a-mu+Q2; g=lambda r:1/r**2+a/r**4-la-mu/r**5+Q2/r**8; lo,hi=1.02,1e3
    if g(lo)<=0 or g(hi)>=0: return None
    for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if g(m)>0 else (lo,m)
    return 1/lo
def qy(a,y):
    lo,hi=5.,11.5
    for _ in range(50): m=(lo+hi)/2; v=yc(a,m); lo,hi=(m,hi) if v is None or v>y else (lo,m)
    return lo
y=.5748; lo,hi=0.,.0033; val=lambda a:P10(4*a/(1+2*a),qy(a,y))
ok('Fig. 10 of Cai, Li, Sun: sign change exists',val(lo)<0<val(hi))
for _ in range(40): m=(lo+hi)/2; lo,hi=(m,hi) if val(m)<0 else (lo,m)
ok('  end of the violation (floating point)',abs(lo*y*y/6-1.705e-4)<1e-7,'alpha/(6 r_c^2)=%.4e'%(lo*y*y/6))
print('RESULT ALL CHECKS PASSED')
