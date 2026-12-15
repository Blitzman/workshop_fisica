"""Small Stage 2 diagnostics for the 4 kHz BSk26 equilibrium, no modes."""
import numpy as np
from common.star_table import StarTable
from .run import ROOT
from .equilibrium import Ray, surface_data


def crossing(st, x):
    """Two rays passing through the same complex point at coordinate x."""
    a = Ray(st, 35)
    angle = np.rad2deg(np.arctan(x*np.tan(np.deg2rad(35))/(x-0.5)))
    b = Ray(st, angle, 0.5)
    if abs(a.radius(x)-b.radius(x)) > 1e-10:
        raise ValueError('Different endpoints')
    return a, b


def main():
    folder = ROOT/'S1_star_background/outputs'
    st = StarTable(folder/'eos_bsk26.csv', folder/'star_nua4.csv')
    print('Errors in order m, Phi, theta, theta-prime')
    for angle in (0,35,40,45):
        ray = Ray(st, angle)
        jump, state = ray.split()
        m, phi, theta, _ = state(15)
        print(angle, 'jump, |theta|, dm, dPhi:', jump, abs(theta), abs(m-st.Mt),
              abs(phi-np.log(1-2*st.Mt/ray.radius(15))/2))
        if angle == 0:
            errors = [abs(state(x)/surface_data(st,ray.radius(x).real)-1)
                      for x in np.linspace(0,15,151)]
            print('real S1 max relative:', np.max(errors, axis=0))
    for x in (2, 5, 10, 15):
        a,b = crossing(st,x)
        print('split path relative', x, abs(a.split()[1](x)/b.split()[1](x)-1))


if __name__ == '__main__':
    main()
