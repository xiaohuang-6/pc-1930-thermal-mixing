"""Independent checks of finite-moment identities, error bounds and archived inputs."""
import json, math
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
if not __debug__:
    raise RuntimeError('requires Python assertions')
root=Path(__file__).resolve().parent


def symmetric_spectrum(x,y,z):
    gap=math.hypot(x-z,2*y)
    lo=(x+z-gap)*.5
    hi=(x+z+gap)*.5
    return lo,hi


def matrix_function(x,y,z,f):
    lo,hi=symmetric_spectrum(x,y,z)
    if lo==hi:
        return f(lo),0.,f(lo)
    m=(f(hi)-f(lo))/(hi-lo)
    return f(lo)+m*(x-lo),m*y,f(lo)+m*(z-lo)


def exact_three_lags():
    count=0
    vals=[Q(3,10),Q(2,5),Q(1,2),Q(3,5),Q(7,10)]
    # Includes exact zero mixing and near-degenerate modes.
    for x,z,y in product(vals,vals,[0,Q(-1,10),Q(1,10),Q(1,10**15)]):
        v,w=Q(1),Q(0)
        m=[]
        for j in range(3):
            v,w=x*v+y*w,y*v+z*w
            m.append((v,w))
        m1,m2,m3=[p[0] for p in m]
        assert m1==x and m2-m1*m1==y*y
        assert m3-2*m1*m2+m1**3==y*y*z
        assert m[1][1]==y*(x+z)
        assert m3==x**3+x*y*y+y*m[1][1]
        count+=1
    return count


def semigroup(a,b,c,t):
    return matrix_function(a,b,c,lambda x:math.exp(-x*t))


def analytic_checks():
    # d0=1, d1=4. Equation (3) with two values of the hidden diagonal.
    n=0
    for k in range(1,10):
        r=2.**(-k)
        eta=.15
        a,c=3.,1.75
        dmin,dmax=symmetric_spectrum(a,r,c)
        dmin2,dmax2=symmetric_spectrum(a,r,c+eta)
        assert 1<dmin<dmax<4 and 1<dmin2<dmax2<4
        assert dmin2-dmin>=eta/2
        for j in range(1,101):
            t=j/10
            A,B=semigroup(a,r,c,t),semigroup(a,r,c+eta,t)
            for x,z,y in [A,B]:
                assert r*t*math.exp(-4*t)-1e-13<=abs(z)<=r*t*math.exp(-t)+1e-13
            bounds=[r*r*t**3/6,r*t*t/2,t]
            for x,y,bound in zip(A,B,bounds):
                assert abs(x-y)<=eta*math.exp(-t)*bound+1e-13
            n+=1
    # Same m1 and m2 but distinct projected logarithms
    x,y=.5,.01
    a1,b1,c1=matrix_function(x,y,.4,lambda v:-math.log(v))
    a2,b2,c2=matrix_function(x,y,.6,lambda v:-math.log(v))
    assert a1>a2 and 0.015<abs(b1)<.03 and 0.015<abs(b2)<.03
    return dict(bound_cases=n,two_lag_example=dict(m1=x,m2=x*x+y*y,
                projected_log_1=a1,projected_log_2=a2))


def reconstruct():
    rows=json.loads((root/'bubble_table.json').read_text())
    assert len(rows)==288
    table={}
    maxerr=0.
    for r in rows:
        u,n,t=[r[k] for k in ('U','n_target','T')]
        key=(u,n,t)
        assert key not in table and all(math.isfinite(x) for x in r.values())
        chi=r['chi_c']
        kappa=t*r['zeta']/chi
        h=t*r['c_mu']-chi*kappa**2
        sigma,g,l=r['sigma_dc'],r['L12'],r['L22']
        assert chi>0 and h>0 and sigma>0 and sigma*l>g*g
        a=sigma/chi
        b=(g-kappa*sigma)/math.sqrt(chi*h)
        c=(l-2*kappa*g+kappa*kappa*sigma)/h
        lo,hi=symmetric_spectrum(a,b,c)
        assert 0<lo<=a<=hi and hi>lo
        w=(a-lo)/(hi-lo)
        table[key]=a,hi,lo,w
        maxerr=max(maxerr,*(abs(val/r[label]-1) for val,label in
                 [(a,'D_NE'),(hi,'D_plus'),(lo,'D_minus')]))
    assert maxerr<1e-6
    assert min(x[3] for x in table.values())>.845
    logs=[]
    for n in [1,.90,.82,.75]:
        for u in [1.5,2,2.5,3,4,5]:
            low=table[u,n,.15]
            high=table[u,n,.8]
            logs.append(dict(n=n,U=u,secant_a_plus_minus=[
                round(math.log(x/y)/math.log(.8/.15),9) for x,y in zip(low[:3],high[:3])]))
    return dict(rows=len(rows),worst_relative_rate_difference=maxerr,
          minimum_fast_weight=min(q[3] for q in table.values()),
          largest_density_error=max(abs(r['n_target']-r['n_actual']) for r in rows),
          secants=logs)


if __name__=='__main__':
    print(json.dumps(dict(rational_cases=exact_three_lags(),
                          synthetic=analytic_checks(),table=reconstruct()),indent=2,allow_nan=False))
