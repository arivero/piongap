"""Independent Gaussian and folded-mode checks for baryon-wall.md, Python 3/SciPy."""
import numpy as np
from scipy.integrate import quad
from scipy.special import ai_zeros


def check_bounds():
    # Integrate the ordered region 0 < y < x for two independent half Gaussians.
    a = (4*(np.sqrt(2)-1)/(3*np.sqrt(np.pi)))**(2/3)
    def density(x):
        return 2*np.sqrt(a/np.pi)*np.exp(-a*x*x)
    def ordered(x):
        return density(x)*quad(lambda y: (x-y)*density(y), 0, x)[0]
    distance = 2*quad(ordered, 0, np.inf, epsabs=1e-12)[0]
    kinetic = 1.5*quad(lambda x: (a*x)**2*density(x), 0, np.inf)[0]
    wall = distance+kinetic
    lower = 2**(1/3)*abs(ai_zeros(1)[1][0])
    upper = 1.5*(2/np.pi)**(1/3)
    assert np.isclose(distance, 2*(np.sqrt(2)-1)/np.sqrt(a*np.pi))
    assert np.isclose(distance, 2*kinetic)
    assert wall < 1.035 and lower < upper
    assert 2**(1/3)*26/27 - wall > .177
    print(f"Wall upper {wall:.9f}, bulk bracket [{lower:.9f}, {upper:.9f}]")


def check_fold(a):
    # Test the first 40 input shells with all outputs of the indicated shifts.
    # Rotate explicit sine and cosine matrices, retaining reflected low indices.
    s = np.arange(40)+.5
    scale = np.pi/a
    t = np.arange(40+int(2*a))+.5
    p, q = np.arctan(scale*s)/2, np.arctan(scale*t[:, None])/2
    errors = []
    for k in (1, 3, 7, int(a), int(2*a)):
        direct = (np.abs(t[:, None]-s) == k).astype(float)/2
        reflected = (t[:, None]+s == k).astype(float)/2
        odd, even = direct-reflected, direct+reflected
        pos = np.cos(q)*odd*np.cos(p)+np.sin(q)*even*np.sin(p)
        cross = -np.sin(q)*odd*np.cos(p)+np.cos(q)*even*np.sin(p)
        assert np.allclose(pos, direct*np.cos(q-p)-reflected*np.cos(q+p))
        assert np.linalg.norm(cross, 2) <= min(1., k*scale/2)+1e-12
        err = np.linalg.norm(pos-odd, 2)
        assert err <= min(2., (k*scale/2)**2/2)+1e-12
        errors.append(err)
    print(f"A={a}, A^2 times the k=1 positive-block difference {a*a*errors[0]:.6f}")


if __name__ == "__main__":
    check_bounds()
    for a in (32, 64, 128, 256):
        check_fold(a)
