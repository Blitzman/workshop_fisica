"""Stage 3. Match regular interior columns to the coupled outgoing subspace."""
import argparse
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

from common.star_table import StarTable
from .equilibrium import Ray, vacuum
from .run import ROOT, LaurentTables, matrices, modes, outgoing


def coefficients(st, r, state):
    """Analytic exterior background in the argument order of the verified cache."""
    m, phi, t, p = state
    F = 1-2*m/r
    if st.nu_a:
        dm, dp, _, pp = vacuum(st, r, state)
        z = st.beta*np.sin(t/2)**2
        g = np.sqrt(1-z)
        v = st.E0*z/(1+g)
        v1 = st.E0*st.beta*np.sin(t)/(4*g)
        v2 = st.E0*st.beta*np.cos(t)/(4*g)+v1*v1/(st.E0*g)
        fa = np.sqrt(st.fa2)
        df = 2*(m/r-dm)/r
        press = fa**2*p*p*F/2-v
        dpress = fa**2*(p*pp*F+p*p*df/2)-v1*p
        ddp = (dm+4*np.pi*r*r*(3*press+r*dpress))/(r*r*F)-dp*(2/r+df/F)
    else:
        fa, v, v1, v2 = 1., 0., 0., 0.
        df = 2*m/r**2
        dp = df/(2*F)
        ddp = -dp*(2/r+df/F)
    return (phi,dp,ddp,-np.log(F)/2,-df/(2*F),0,0,t,p,0,0,1,fa,-v,-v1,-v2,v,v1,v2)


def launch(w, r, mass, angle, ext, st):
    """Convert outgoing Schwarzschild data at the far endpoint to LD variables."""
    f = 1-2*mass/r
    state = (mass, np.log(f)/2, 0j, 0j)
    a = np.asarray(ext(r,w,2,*coefficients(st,r,state))).reshape(4,4)
    h = r**4/(2*r+3*mass)
    j = h*np.array([-f,1])
    dj = j*(4/r-2/(2*r+3*mass))+h*np.array([-2*mass/r**2,0])
    z, dz = outgoing(w,mass,r,angle,40)
    gw = np.linalg.solve(np.stack([j, f*(dj+j@a[:2,:2])]), [z,dz])
    if not st.nu_a:
        return gw[:,None]
    u, du = outgoing(w,mass,r,angle,40,st.ma)
    return np.array([[gw[0],0],[gw[1],0],[0,u/r**3],[0,(du/f-3*u/r)/r**3]])


class Problem:
    def __init__(self, st, tabs, ext, angle=40, offset=0, end=15):
        self.st, self.tabs, self.ext = st, tabs, ext
        self.angle, self.offset, self.end = angle, offset, end
        if st.nu_a:
            ray = Ray(st,angle,offset)
            self.rc, self.dr = ray.rc, ray.dr
            self.state = ray.inward(end)[1]
        else:
            if offset != 0:
                raise ValueError('Ordinary star rotates at the surface')
            self.rc = st.R
            self.dr = st.R*(1+1j*np.tan(np.deg2rad(angle)))
            self.state = lambda x: (st.M, np.log(1-2*st.M/self.radius(x))/2,0j,0j)

    def radius(self,x):
        return self.rc + (x-self.offset)*self.dr

    def exterior(self,w,scales):
        st = self.st
        r = self.radius(self.end)
        cols = launch(w,r,st.Mt,self.angle,self.ext,st)
        n = len(cols)
        q = np.array([w,np.sqrt(w*w-st.ma**2+0j)] if st.nu_a else [w])
        # Each entire column can be multiplied by a nonzero phase. Strip
        # exp(i q (r-r_far)) to limit growth without changing its span.
        def rhs(x, flat):
            r = self.radius(x)
            bg = coefficients(st,r,self.state(x))
            a = np.asarray(self.ext(r,w,2,*bg)).reshape(4,4)[:n,:n]
            y = flat.reshape(cols.shape)
            return (self.dr*(a@y-y*(1j*q))).ravel()

        sol = solve_ivp(rhs,(self.end,self.offset),(cols*scales).ravel(),
                        method='DOP853',rtol=1e-10,atol=1e-40)
        return modes._ok(sol).y[:,-1].reshape(cols.shape)

    def match(self,w,scales=1):
        outside = self.exterior(w,scales)
        seeds = modes.basis(self.st,self.tabs,w,2,rm=self.rc)
        x, y = zip(*seeds)
        rows = np.column_stack((np.array(y).T[:len(outside)],-outside))
        return np.vstack((np.r_[x,np.zeros(outside.shape[1])],rows))

    def solve(self,seed,unit,scales=1):
        def det(q):
            return np.linalg.det(self.match(q*unit,scales))
        q = modes.muller(det,seed*.999,seed*1.001,seed,tol=1e-9)
        mat = self.match(q*unit,scales)
        n = 3 if self.st.nu_a else 2
        cols = mat[1:,n:]
        cond = np.linalg.cond(cols/np.linalg.norm(cols,axis=0))
        a = mat/np.linalg.norm(mat,axis=1)[:,None]
        a /= np.linalg.norm(a,axis=0)
        _, s, vh = np.linalg.svd(a)
        c = vh[-1].conj()
        residuals = abs(a@c)/(abs(a)@abs(c))
        print(f'{q=:.12g} nu={modes.kHz(q*unit):.12g} cond={cond:.4g} sv={s[-2:]} residuals={residuals}',flush=True)
        if self.st.nu_a:
            withheld_rows(mat)
        return q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    model = parser.add_mutually_exclusive_group()
    model.add_argument('--aks',type=Path)
    model.add_argument('--ordinary',action='store_true')
    parser.add_argument('--angle',type=float,default=40)
    parser.add_argument('--offset',type=float,default=0)
    parser.add_argument('--end',type=float,default=15)
    parser.add_argument('--rescale',action='store_true')
    parser.add_argument('seeds',type=complex,nargs='+')
    args = parser.parse_args()
    folder = args.aks or ROOT/'S1_star_background/outputs'
    eos = 'eos_polytrope_kappa66743.csv' if args.aks else 'eos_bsk26.csv'
    star = 'aks' if args.aks else ('noaxion' if args.ordinary else 'nua4')
    st = StarTable(folder/eos, folder/f'star_{star}.csv')
    fn = matrices()
    problem = Problem(st,LaurentTables(st,*fn),fn[1],args.angle,args.offset,args.end)
    unit = 1/st.M if args.aks else modes.omega_of(1)
    scales = np.array([2j,-0.5]) if args.rescale and st.nu_a else 1
    for seed in args.seeds:
        print('Seed',seed,flush=True)
        problem.solve(seed,unit,scales)


def withheld_rows(mat):
    """Residuals in the H1 and T' matches after enforcing the other four rows.

    The exterior columns are already outgoing. These are separate matching
    diagnostics, not an independent derivation of the asymptotic conditions.
    """
    if mat.shape != (5,5):
        raise ValueError('Two-channel diagnostic only')
    a = mat / np.linalg.norm(mat,axis=1)[:,None]
    a /= np.linalg.norm(a,axis=0)
    for i, name in [(1,'H1'),(4,'Tprime')]:
        _, _, vh = np.linalg.svd(np.delete(a,i,axis=0), full_matrices=True)
        c = vh[-1].conj()
        inner, outer = a[i,:3]@c[:3], a[i,3:]@c[3:]
        print(name,abs(inner+outer)/(abs(inner)+abs(outer)))


if __name__ == '__main__':
    main()
