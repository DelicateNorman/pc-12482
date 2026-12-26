"""Symbolic tests for the circle incidence, perturbation and endpoint calculations."""
import sympy as S
u,v,m,D,a,b,t,w,d=S.symbols('u v m D a b t w d',real=True)
p=S.sqrt(3)
G=S.Matrix([[1,-p],[-p,1]])
E=S.diag(1,-1)
J=S.Matrix([[0,-1],[1,0]])
X=S.Matrix([u,v])
I=S.eye(2)
assert S.simplify(G**3-3*G**2+2*I)==S.zeros(2)
assert J.T*G*J==2*I-G and J.T*E*J==-E
assert G.T*E*G==-2*E
def reduce(expr):
    num=S.expand(S.together(expr).as_numer_denom()[0])
    return S.simplify(S.rem(num,u*u+v*v-1,u))
Y=X-2*(u+m*v)/(1+m*m)*S.Matrix([1,m])
assert reduce(Y.dot(Y)-1)==0
assert reduce((X.dot(G*Y)-1)*(1+m*m)+2*((u+m*v)**2-p*m))==0
N=G*X
q=N.dot(N)
inter=[N+i*S.sqrt(q-1)*J*N for i in (-1,1)]
assert reduce(inter[0].dot(G*inter[1])-q**2)==0
assert reduce(sum(A.dot(E*A) for A in inter)-4*(q-2)*X.dot(E*X))==0
print('All circle, chord and quadratic-moment identities passed.')
h=1+d*S.sin(4*t)/4
direction=S.Matrix([S.cos(t),S.sin(t)])
P=h*direction+h.diff(t)*J*direction
assert S.trigsimp(P.diff(t)-(1-15*d*S.sin(4*t)/4)*J*direction)==S.zeros(2,1)
assert S.trigsimp(P.subs(t,t+S.pi/2)-J*P)==S.zeros(2,1)
assert S.trigsimp(P.subs({t:3*S.pi/2-t,d:-d})+S.Matrix([P[1],P[0]]))==S.zeros(2,1)
assert S.trigsimp(P.diff(d).dot(direction)-S.cos(t)*S.sin(t)*S.cos(2*t))==0
# Reject a purely tangential deformation of the support parameter.
assert S.trigsimp((J*direction).dot(direction))==0
assert (h.diff(d)).subs(t,S.pi/8)!=0
print('Normal velocity, radius of curvature and both symmetries passed.')
A=P.subs(t,S.pi+t+w*t**2)
B=P.subs(t,S.pi-t)
assert S.expand(S.series((B-A)[0],t,0,4).removeO())==S.expand(t**3*(10*d-w))
assert S.expand(S.series((B-A)[1],t,0,2).removeO())==2*t
assert S.simplify((-1/S.sqrt(-2*w)+S.sqrt(p)/2).subs(w,-2/p))==0
assert S.diff(-1/S.sqrt(-2*w),w).subs(w,-2/p)<0
radius2=(1+S.sin(t))*S.cos(t)
assert S.simplify(radius2.diff(t).subs(t,S.pi/6))==0
assert S.simplify(radius2.diff(t,2).subs(t,S.pi/6))<0
print('Endpoint leading coefficients and nondegenerate Jacobian passed.')
H=1+4*(D-2)/D**2
q=4+2*p*S.sin(2*t)
v0=S.cos(2*t)*H.subs(D,q)/2
assert S.simplify(v0.diff(t)+S.sin(2*t)*(H.subs(D,q)+48*S.cos(2*t)**2/q**3))==0
assert S.simplify(v0.diff(t,2).subs(t,0))==-S.Rational(9,2)
assert S.simplify(v0.diff(t,2).subs(t,S.pi/2))==S.Rational(9,2)
print('Derivative factorization and endpoint curvatures passed.')
