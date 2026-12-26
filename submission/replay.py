"""Solve the reflection law at the turning points without perimeter optimization."""
import mpmath as M
M.mp.dps=140
pi=M.pi
H=pi/2
k=M.sqrt(3)
def alpha(t):
    u=M.cos(t)+k*M.sin(t)
    v=M.sin(t)+k*M.cos(t)
    return M.acos(1/M.sqrt(u*u+v*v))-M.atan2(v,u)

def xy(s,d):
    # Equivalent harmonic expansion of h e + h' e'.
    return (M.cos(s)+d*(5*M.sin(3*s)-3*M.sin(5*s))/8,
            M.sin(s)+d*(5*M.cos(3*s)+3*M.cos(5*s))/8)

def residual(t,d):
    r=H-t
    B=xy(pi-t,d)
    def chords(w,z):
        a,c=t+t*t*w,r+r*r*z
        A=xy(pi+a,d)
        C=xy(H-c,d)
        u,v=B[0]-A[0],B[1]-A[1]
        x,y=C[0]-B[0],C[1]-B[1]
        return a,c,u,v,x,y
    def turning(w,z):
        a,c,u,v,x,y=chords(w,z)
        return ((v*(v+y)*M.sin(a)**2-u*(u+x)*M.cos(a)**2)/t**3,
                (y*(v+y)*M.cos(c)**2-x*(u+x)*M.sin(c)**2)/r**3)
    w,z=M.findroot(turning,((alpha(t)-t)/t**2,(alpha(r)-r)/r**2),
                   tol=M.mpf('1e-90'),maxsteps=20)
    a,c,u,v,x,y=chords(w,z)
    assert min(a,c,H-a,H-c,u,v,x,y)>0
    # Ratios of the products of incident slopes to squared tangent slopes.
    ra=v*(v+y)/(u*(u+x))*M.tan(a)**2
    rc=y*(v+y)/(x*(u+x))/M.tan(c)**2
    rb=v*y/(u*x)*M.tan(t)**2
    assert max(abs(ra-1),abs(rc-1))<M.mpf('1e-70')
    rho=1+15*d*M.sin(4*t)/4
    deriv=rho*(M.sqrt(v/u)-M.sqrt(y/x))*(M.sin(t)-M.cos(t)/M.sqrt(v*y/(u*x)))/2
    perimeter=M.sqrt(u*v)+M.sqrt(x*y)+M.sqrt((u+x)*(v+y))
    return deriv,rb,perimeter

def predicted(t):
    D=4+2*k*M.sin(2*t)
    V=1+4*(D-2)/D**2
    return M.sqrt(k)*(V+48*M.cos(2*t)**2/D**3)

ts=[pi*j/32 for j in range(1,16)]
for exponent in (2,5,9,15):
    s=M.mpf(10)**-exponent
    ts.extend([s,H-s])
for t in ts:
    ut,rb,per=residual(t,0)
    assert max(abs(ut),abs(rb-1),abs(per-3**M.mpf('.75')))<M.mpf('1e-69')
print(len(ts),'circle controls with both turning and middle reflection laws.')
for d in map(M.mpf,['0.0001','-0.0001','1e-22','-1e-22']):
    ratios=[]
    for t in ts:
        ut,rb,per=residual(t,d)
        assert (rb-1)*d<0
        ratio=-ut/(d*M.sin(2*t))
        assert ratio>1
        assert abs(ratio-predicted(t))<200*abs(d)
        if t in ts[:2]+ts[-2:]:
            h=M.mpf('1e-32')
            fd=(residual(t+h,d)[2]-residual(t-h,d)[2])/(2*h)
            assert abs((ut-fd)/ut)<M.mpf('1e-21')
        ratios.append(ratio)
    print('delta',d,'normalized magnitude',M.nstr(min(ratios),10),M.nstr(max(ratios),10),
          'max deviation from first variation',M.nstr(max(abs(x-predicted(t)) for x,t in zip(ratios,ts)),6))
print(4*len(ts),'perturbed middle-reflection failures and 16 finite-difference checks.')
