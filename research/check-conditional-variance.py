"""Numerical diagnostic of exact one-link SU(2) conditional covariance.
Requires mpmath; tests quadrature against independently evaluated Bessel ratios.
No lattice simulation, rigorous rounding bounds, or proof of the analytic lemma.
"""
import mpmath as mp
mp.mp.dps = 65

def moments(k):
    if k <= 1:
        z = lambda r: mp.exp(-k*r)*mp.sqrt(max(mp.mpf(0),r*(2-r)))
        m = [mp.quad(lambda r: r**j*z(r), [0,1,2]) for j in range(3)]
        mean, second = m[1]/m[0], m[2]/m[0]
    else:
        end = 2*k
        cuts = [0] + [t for t in (1,10,100) if t<end] + [end]
        z = lambda y: mp.exp(-y)*mp.sqrt(max(mp.mpf(0), y*(2-y/k)))
        m = [mp.quad(lambda y: y**j*z(y), cuts) for j in range(3)]
        mean, second = m[1]/m[0]/k, m[2]/m[0]/k**2
    return second-mean**2, (2*mean-second)/3

def bessel(k):
    if not k:
        return mp.mpf(1)/4, mp.mpf(1)/4
    a = mp.besseli(2,k)/mp.besseli(1,k)
    return 1-3*a/k-a*a, a/k

if __name__ == "__main__":
    print("kappa | radial variance | tangent variance | kappa² min eigenvalue")
    for k in map(mp.mpf, ['0','0.01','0.1','1','2','6','10','100','1000','10000']):
        q=moments(k); b=bessel(k)
        assert max(abs(x-y) for x,y in zip(q,b)) < mp.mpf('1e-50')
        assert min(q) >= 1/(2**24*(1+k)**2)
        print(*[mp.nstr(x,12) for x in [k,*q,k*k*min(q)]], sep=" | ")
    q=moments(mp.mpf(1024)*6)
    print("beta² min covariance at kappa=6 beta, beta=1024:",
          mp.nstr(1024**2*min(q),15),"limit",mp.nstr(mp.mpf(1)/24,15))
