"""Independent Fock optics, piecewise quadrature and finite JSON diagnostic."""
import hashlib, importlib.util, sys, json
from pathlib import Path
from math import sqrt, pi, atanh
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from check import G, T

src = Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() == (
    "aff45110982d664a7949354667786b7c71aef64dacaa532bbfa13c09b770250a")
spec = importlib.util.spec_from_file_location("cal",src)
cal = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cal)
# Local ordering: two input ports followed by a single vacuum port.
def gate(theta):
    return cal.bs_full_two_mode_unitary(2,theta)

unitary = np.kron(np.eye(3),gate(np.arccos(1/sqrt(3)))) @ np.kron(gate(pi/4),np.eye(3))
# Postselect the reflected port on vacuum. Input indices 00,01,10,11.
m = unitary.reshape(9,3,27)[:,0,[0,3,9,12]]
amp = m @ np.diag([.8,.4,.4,.2]) @ m.T
p = np.linalg.norm(amp)**2
print("p",p)
assert abs(p-1681/2025)<1e-14


def rotate(theta):
    return np.exp(1j*np.arange(3)*theta[:,None])


def run(order):
    # Rotate integration coordinates so the sign boundary splits into axes.
    u,w = leggauss(order)
    u,w = 5.5*(1+u),5.5*w
    w *= np.exp(-u*u/2)/sqrt(2*pi)
    u = np.r_[-u,u]
    w = np.r_[w,w]
    U,V = np.meshgrid(u,u)
    x,y = (U+V).ravel()/sqrt(2),(U-V).ravel()/sqrt(2)
    def hermite(z):
        return np.array([np.ones_like(z),z,(z*z-1)/sqrt(2)]).T
    a = hermite(x)
    b = hermite(y)*[1,1j,-1]
    A = np.einsum("ijab,qj,qb->qia",amp.reshape(3,3,3,3),a,b,optimize=True)
    shift = (y*y<x*x)*pi/2
    half = .055*x*y
    A *= rotate(half+shift)[:,:,None]*rotate(half-shift)[:,None,:]
    J = A.reshape(-1,9)
    return (J.T*np.outer(w,w).ravel()) @ J.conj()/p


F = np.zeros((4,9))
F[0,0]=F[1,4]=F[2,8]=F[3,2]=F[3,6]=1
G0 = np.array([[float(t.l) for t in r] for r in G()])
for order in [26,48]:
    rho = run(order)
    delta = np.max(abs(F@rho@F.T-G0))
    print("quadrature",order,"per half-axis: block error %.3g"%delta)
assert delta < 1e-12 and abs(rho.trace()-1)<1e-12
a = np.diag(np.sqrt(np.arange(1,32)),1)
D = expm(.23*(a.T-a))[:,:3]
V = np.array([[float(t.l) for t in r] for r in T])
assert np.max(abs(V[:,:3]-D[:16]**2)) < 1e-14
assert np.max(abs(V[:,3]-D[:16,0]*D[:16,2])) < 1e-14
for n in (8,10,14):
    K = np.kron(D[:n],D[:n])
    out = K@rho@K.T
    diff = np.subtract.outer(np.arange(n),np.arange(n)).ravel()
    out *= diff[:,None]==diff[None,:]
    out /= out.trace()
    assert np.max(abs(out.imag)) < 1e-13
    dist = cal.exact_trace_distance_to_tmsv(out,atanh(.5),n-1)
    print("cutoff",n-1,"distance %.14f"%dist)
    if n==10:
        sample = dict(kind="fock_output",m=2,r=atanh(.5),eps=sqrt(47/1728),
                      cutoff=n-1,tau_real=out.real.tolist(),p_success=1681/2025,
                      rho_input_pt_norm=1.8,
                      note="Normalized cutoff diagnostic only. See proof for physical output.")
assert .164834 < dist < .164835

# Compare the exact phase average with the 19-point version on this cutoff.
K = np.kron(D[:10],D[:10])
pre = K@rho@K.T
dif = np.subtract.outer(np.arange(10),np.arange(10)).ravel()
ch = np.exp(2j*pi*np.outer(np.arange(19),dif)/19)
averaged = pre*(ch.T@ch.conj()/19)
averaged /= averaged.trace()
assert np.max(abs(averaged-np.array(sample["tau_real"]))) < 1e-13
assert cal.validate_candidate_dict(sample)[0]
assert not cal.validate_candidate_dict(dict(sample,eps=.1648))[0]
bad = np.array(sample["tau_real"])
bad[0,0] += .002
bad[-1,-1] -= .002
assert not cal.validate_candidate_dict(dict(sample,tau_real=bad.tolist()))[0]
dst = Path(__file__).with_name("diagnostic.json")
if "--write" in sys.argv:
    dst.write_text(json.dumps(sample,separators=(",",":"))+"\n")
saved = json.loads(dst.read_text())
assert cal.validate_candidate_dict(saved)[0]
assert np.max(abs(np.array(saved["tau_real"])-np.array(sample["tau_real"]))) < 1e-12
print("PASS: phase grid, cutoff diagnostic, tighter-distance and nonpositive controls")
