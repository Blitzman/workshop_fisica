"""Static Einstein–Klein–Gordon vacuum on a ray. All derivatives refer to r."""
import numpy as np
from scipy.integrate import solve_ivp


def surface_data(st, r):
    m, _, phi, t, p = st.y_at(r)
    return np.array([m, phi + st.Phi_shift, t, p], complex)


def vacuum(st, r, y):
    """S1 exterior, analytic products (no complex conjugation)."""
    m, _, t, p = y
    f = 1 - 2*m/r
    z = st.beta*np.sin(t/2)**2
    g = np.sqrt(1-z)
    v = st.E0*z/(1+g)
    kin = st.fa2*p*p*f/2
    dm = 4*np.pi*r*r*(v+kin)
    dphi = (m+4*np.pi*r**3*(kin-v))/(r*r*f)
    dp = (st.ma**2*np.sin(t)/g - 2*p/r*(1-m/r-4*np.pi*r*r*v))/f
    return np.array([dm, dphi, p, dp])


class Ray:
    """Coordinate x = ma Re(r-R), starting at x=offset."""
    def __init__(self, st, angle, offset=0):
        if not st.nu_a or not 0 <= angle < 90 or not 0 <= offset < 5:
            raise ValueError('Require axion star, first quadrant and offset in [0,5)')
        self.st, self.offset = st, offset
        self.rc = st.R + offset/st.ma
        self.start = surface_data(st, self.rc)
        self.dr = (1+1j*np.tan(np.deg2rad(angle)))/st.ma

    def radius(self, x):
        return self.rc + (x-self.offset)*self.dr

    def integrate(self, fun, a, b, y, ric=False):
        pars = self.st.meta['parameters']['integrator']
        sol = solve_ivp(lambda x, y: self.dr*fun(self.radius(x), y), (a,b), np.asarray(y, complex),
                        method='DOP853', dense_output=True,
                        rtol=1e-10 if ric else pars['rtol'], atol=1e-12 if ric else pars['atol'],
                        max_step=np.inf if ric else pars['max_step_km']/abs(self.dr))
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.sol

    def slope(self, mass, x, far):
        ma = self.st.ma

        def ric(r, s):
            f = 1-2*mass/r
            return (ma**2-2*(1-mass/r)*s/r)/f-s*s

        return self.integrate(ric, far, x, [-ma-(1+mass*ma)/self.radius(far)], ric=True)

    def split(self):
        """Continue S1's two exterior regions. Return slope jump and the state evaluator for scalar x."""
        st = self.st
        par = st.meta['parameters']
        cut, end = par['match_lambda'], par['tail_lambda']
        near = self.integrate(lambda r,y: vacuum(st,r,y), self.offset, cut, self.start)
        m, phi, t, p = near(cut)
        slope = self.slope(m, cut, cut+30)
        jump = abs(p/t-slope(cut)[0])/st.ma

        def tail(r, y):
            mass, lapse, logt = y
            theta = np.exp(logt)
            s = slope(self.offset + (r.real-self.rc)*st.ma)[0]
            dm, dphi = vacuum(st,r,(mass,lapse,theta,s*theta))[:2]
            return np.array([dm,dphi,s])

        far = self.integrate(tail, cut, end, [m,phi,np.log(t)])

        def state(x):
            if not self.offset <= x <= end:
                raise ValueError('Outside computed ray')
            if x < cut:
                return near(x)
            mass, lapse, logt = far(x)
            theta = np.exp(logt)
            return np.array([mass,lapse,theta,slope(x)[0]*theta])

        return jump, state

    def inward(self, end=15):
        """Nonlinear decaying exterior. Only the far scalar amplitude is fitted."""
        from scipy.optimize import newton

        st = self.st
        if not st.meta['parameters']['match_lambda'] < end <= st.meta['parameters']['tail_lambda']:
            raise ValueError('Endpoint must be within the far S1 segment')
        guess = self.split()[1](end)[2]
        slope = self.slope(st.Mt, end, end+30)(end)[0]
        phi = np.log(1-2*st.Mt/self.radius(end))/2
        target = self.start[2]

        def launch(scale):
            t = scale*guess
            return self.integrate(lambda r,y: vacuum(st,r,y), end, self.offset,
                                  [st.Mt,phi,t,slope*t])

        def mismatch(scale):
            return launch(scale)(self.offset)[2]/target-1

        scale = newton(mismatch, 1+0j, x1=1.0001+0j, tol=1e-12, maxiter=10)
        sol = launch(scale)
        if abs(sol(self.offset)[2]/target-1) > 1e-10:
            raise RuntimeError('Inward solution misses the scalar amplitude')

        def state(x):
            if np.any(np.asarray(x) < self.offset) or np.any(np.asarray(x) > end):
                raise ValueError('Outside computed ray')
            return sol(x)

        return scale, state
