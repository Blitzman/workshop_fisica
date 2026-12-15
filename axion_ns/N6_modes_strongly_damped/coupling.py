"""Linear-in-tail diagnostic on N3's verified exterior reduction, l=2."""
from types import FunctionType
import sympy as s
from .run import matrices


def analyze():
    # Reuse cached arithmetic, with exact exp and pi instead of numpy floats.
    fn = matrices()[1]
    exact = FunctionType(fn.__code__, {'exp': s.exp, 'pi': s.pi})
    r, M, w, mu, fa, t, p, h = s.symbols('r M w mu fa t p h')
    F = 1-2*M/r
    P = s.log(F)/2
    P1 = s.diff(P, r)
    # g differs from Schwarzschild only at O(h^2), V_theta = fa^2 mu^2 h t.
    a = exact(r, w, s.Integer(2), P, P1, s.diff(P1, r), -P, -P1,
              0, 0, h*t, h*p, 0, 0, 1, fa, 0, 0, 0, 0, fa**2*mu**2*h*t, fa**2*mu**2)
    A = s.Matrix(4,4,a).applyfunc(lambda e: e.xreplace({v: s.Rational(v) for v in e.atoms(s.Float)}))
    A0 = A.subs(h,0).applyfunc(s.factor)
    A1 = A.diff(h).subs(h,0).applyfunc(s.factor)
    if any(A0[:2,2:]) or any(A0[2:,:2]) or any(A1[:2,:2]) or any(A1[2:,2:]):
        raise ValueError('Unexpected block parity')
    # First rows of the two second-order equations in tortoise radius.
    G, B = A0[:2,:2], A0[2:,2:]
    C, D = A1[:2,2:], A1[2:,:2]
    J = r**4/(2*r+3*M)*s.Matrix([[-F,1]])
    L = (J.diff(r)+J*G).applyfunc(s.factor)
    H = (J*C).applyfunc(s.factor)
    print("Z' mixing", H)
    # p = theta_0', p' from the static massive wave equation.
    Hp = H.diff(r)+p*H.diff(t)+((mu**2*t-F.diff(r)*p)/F-2*p/r)*H.diff(p)
    g_src = (F**2*(Hp+H*B+L*C)+F*F.diff(r)*H).applyfunc(s.factor)
    # T = u_a/r^3, H1,K recovered at zeroth order from (Z, dZ/dr*).
    S = s.Matrix([[r**-3,0],[-3*r**-4,r**-3/F]])
    R = J.col_join(F*L).inv().applyfunc(s.factor)
    gw = (g_src*S).applyfunc(s.factor)
    ax = (F**2*r**3*D[1,:]*R).applyfunc(s.factor)
    print('linear', A1)
    print('GW from scalar', gw)
    print('scalar from GW', ax)

    # Independent check: apply d_* twice to the full 4-component rows,
    # retaining the two Taylor coefficients of each row.
    pp = (mu**2*t-F.diff(r)*p)/F-2*p/r
    def step(v0, v1):
        dv = v1.diff(r)+v1.diff(t)*p+v1.diff(p)*pp
        return ((F*(v0.diff(r)+v0*A0)).applyfunc(s.factor),
                (F*(dv+v1*A0+v0*A1)).applyfunc(s.factor))

    z = J.row_join(s.zeros(1,2))
    u = s.Matrix([[0,0,r**3,0]])
    vz = F*(24*r**3+24*M*r**2+36*M**2*r+18*M**3)/(r**3*(2*r+3*M)**2)
    va = F*(mu**2+6/r**2+2*M/r**3)
    for v, potential, other, src in ((z,vz,u,gw), (u,va,z,ax)):
        base, linear = step(*step(v,s.zeros(1,4)))
        du, _ = step(other,s.zeros(1,4))
        expected = src*other.col_join(du)
        if any((base+(w**2-potential)*v).applyfunc(s.factor)):
            raise ValueError('Vacuum wave residual')
        for sign in (1,0,-1):
            zero = not any((linear-sign*expected).applyfunc(s.factor))
            if zero != (sign == 1):
                raise ValueError('Source or mutation check failed')
    print('Both vacuum and linear residuals vanish, four mutations rejected.')
    return gw, ax


if __name__ == '__main__':
    analyze()
