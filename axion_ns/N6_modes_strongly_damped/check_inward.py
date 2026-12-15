"""Nonlinear background only. Compare endpoints, real data and intersecting rays."""
import numpy as np
from common.star_table import StarTable
from .run import ROOT
from .equilibrium import Ray, surface_data
from .check_tail import crossing


def main():
    folder = ROOT/'S1_star_background/outputs'
    st = StarTable(folder/'eos_bsk26.csv', folder/'star_nua4.csv')
    print('Relative differences: m, Phi, theta, theta-prime')
    for angle in (0,35,40,45):
        ray = Ray(st,angle)
        scale, state = ray.inward()
        grid = np.linspace(0,15,151)
        y = state(grid)
        disc = 1-st.beta*np.sin(y[2]/2)**2
        print(angle, 'scale', scale, 'closure', abs(y[:,0]/ray.start-1),
              'max |theta_next/theta|', max(abs(y[2,1:]/y[2,:-1])),
              'min Re(g²)', min(disc.real))
        if angle == 0:
            ref = np.array([surface_data(st,ray.radius(x).real) for x in grid]).T
            print('real S1 max', np.max(abs(y/ref-1), axis=1))
        if angle == 35:
            common = state
        if angle in (0, 40):
            _, shorter = ray.inward(12)
            x = grid[grid <= 12]
            print(angle, 'endpoint max', np.max(abs(state(x)/shorter(x)-1),axis=1))
    for x in (2,5,10,15):
        _, b = crossing(st,x)
        _, other = b.inward()
        print('crossing', x, abs(common(x)/other(x)-1),
              'closure', abs(other(b.offset)/b.start-1))


if __name__ == '__main__':
    main()
