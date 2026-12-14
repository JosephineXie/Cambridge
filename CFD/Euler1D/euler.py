"""Finite-volume and exact Riemann solutions for an ideal gas."""
import numpy as np

G = 1.4
B = (G-1)/(G+1)
CASES = [
    ("Sod", (1,0,1), (.125,0,.1), .25),
    ("Double rarefaction", (1,-2,.4), (1,2,.4), .15),
    ("Strong blast", (1,0,1000), (1,0,.01), .012),
    ("Reverse blast", (1,0,.01), (1,0,100), .035),
    ("Colliding streams", (5.99924,19.5975,460.894), (5.99242,-6.19633,46.095), .035)
]

def conserved(w):
    r,u,p = w.T
    return np.stack((r,r*u,p/(G-1)+.5*r*u*u),axis=-1)

def primitive(q):
    r,m,e = q.T
    if np.any(r<=0):
        raise ValueError("Nonpositive density")
    p = (G-1)*(e-.5*m*m/r)
    if np.any(p<=0) or not np.isfinite(q).all():
        raise ValueError("Invalid state")
    return np.stack((r,m/r,p),axis=-1)

def flux(q):
    r,u,p = primitive(q).T
    return np.column_stack((r*u,r*u*u+p,(q[:,2]+p)*u))

def force(l,r,h):
    fl,fr = flux(l),flux(r)
    lax = .5*(fl+fr-(r-l)/h)
    richtmyer = flux(.5*(l+r-h*(fr-fl)))
    return .5*(lax+richtmyer)

def interfaces(q,h,second):
    v = np.pad(q,((1,1),(0,0)),mode='edge')
    if not second:
        return force(v[:-1],v[1:],h)
    # Minbee on centred slopes equals minmod of the two differences.
    d = np.diff(v,axis=0)
    a,b = d[:-1],d[1:]
    slope = np.zeros_like(v)
    slope[1:-1] = .5*(np.sign(a)+np.sign(b))*np.minimum(abs(a),abs(b))
    lo,hi = v-.5*slope,v+.5*slope
    shift = .5*h*(flux(lo)-flux(hi))
    return force((hi-shift)[:-1],(lo-shift)[1:],h)

def solve(case,n=400,method='SLIC',cfl=.8):
    if n<2 or n%2 or method not in ('FORCE','SLIC') or not 0<cfl<=1:
        raise ValueError("Use an even grid, FORCE or SLIC, and 0 < CFL <= 1")
    _,left,right,end = case
    x = (np.arange(n)+.5)/n
    q = conserved(np.where(x[:,None]<.5,left,right))
    expected = q.mean(axis=0)
    t = 0.
    steps = fallback = 0
    while t<end:
        r,u,p = primitive(q).T
        dt = min(end-t,cfl/(n*max(abs(u)+np.sqrt(G*p/r))))
        h = n*dt
        try:
            f = interfaces(q,h,method=='SLIC')
            new = q-h*np.diff(f,axis=0)
            primitive(new)
        except ValueError:
            if method!='SLIC':
                raise
            f = interfaces(q,h,False)
            new = q-h*np.diff(f,axis=0)
            primitive(new)
            fallback += 1
        expected += dt*(f[0]-f[-1])
        q = new
        steps += 1
        t += dt
    return x,primitive(q),q.mean(axis=0)-expected,steps,fallback

def wave(p,w):
    r,u,p0 = w
    if p>p0:
        return (p-p0)*np.sqrt(2/((G+1)*r*(p+B*p0)))
    return 2*np.sqrt(G*p0/r)/(G-1)*((p/p0)**((G-1)/(2*G))-1)

def star(l,r):
    def residual(p):
        return wave(p,l)+wave(p,r)+r[1]-l[1]
    if residual(0)>=0:
        raise ValueError("Vacuum is outside this solver's scope")
    lo,hi = 0.,max(l[2],r[2])
    while residual(hi)<0:
        hi *= 2
    for _ in range(100):
        p = (lo+hi)/2
        if residual(p)>0:
            hi = p
        else:
            lo = p
    return p,l[1]-wave(p,l)

def exact(case,x):
    """Sample each side in coordinates increasing away from the contact."""
    _,l,r,t = case
    s = (np.asarray(x)-.5)/t
    ps,us = star(l,r)
    out = np.empty((len(s),3))
    for sign,w in [(-1,l),(1,r)]:
        rho,u,p = w
        c = np.sqrt(G*p/rho)
        side = s<=us if sign<0 else s>us
        z = sign*(s-u)
        ratio = ps/p
        out[side] = w
        if ratio>1:
            speed = c*np.sqrt(((G+1)*ratio+G-1)/(2*G))
            rs = rho*(ratio+B)/(1+B*ratio)
            out[side & (z<speed)] = rs,us,ps
        else:
            tail = sign*(us-u)+c*ratio**((G-1)/(2*G))
            out[side & (z<=tail)] = rho*ratio**(1/G),us,ps
            fan = side & (z>tail) & (z<c)
            a = (2+(G-1)*z[fan]/c)/(G+1)
            out[fan] = np.column_stack((rho*a**(2/(G-1)),
                u+sign*2*(z[fan]-c)/(G+1),p*a**(2*G/(G-1))))
    return out
