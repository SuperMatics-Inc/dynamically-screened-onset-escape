#!/usr/bin/env python3
"""Finite checks only; this does not calculate the continuum N1 onset."""
import argparse
import sys
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument('--mutant', default='none', choices=['none', 'scaling', 'odd', 'green', 'floor', 'normal-identity', 'telescoping', 'tail', 'weighted-residual', 'positive-margin', 'diagonal-reflection', 'signed-rayleigh', 'coulomb-cap', 'crossing', 'holder'])
arg = parser.parse_args().mutant

def check(name, ok):
    if not bool(ok):
        print('FAIL:', name)
        sys.exit(1)

# A finite-frequency N0 comparator, not the actual N1 branch. The exact energy
# integral is retained; no claim about a continuum spectral limit follows.
n = 256
j = 10
t = float(j**4)
om = float(j**3)
beta = 2*np.pi*t/om
x = 2*np.arange(n) + 1
w = np.pi*t*x
q = np.arange(n)
f = lambda l: 1/(1+(beta*l)**2)
odd = f(abs(q[:, None]-q[None, :])) - f(q[:, None]+q[None, :]+1)
J = lambda a: np.pi*np.sqrt((np.sqrt(1+a*a)+1)/2)
z = np.ones(n)
for it in range(10000):
    nxt = 1 + t/w*(odd @ J(w*z))
    if np.max(abs(nxt-z)/(1+abs(nxt))) < 1e-13:
        z = nxt
        break
    z = nxt
else:
    raise RuntimeError('finite normal comparator did not converge')
a = w*z
g = J(a)
I = g/a
R = t*I[0]
d = f(1)
if arg == 'scaling':
    d = 1/(1+beta**4)
check('fast frequency scaling', abs(d*(1+beta**2)-1) < 1e-12)
if arg == 'odd':
    odd00 = 1+f(1)
else:
    odd00 = odd[0, 0]
check('normal odd reflection', abs(odd00-(1-f(1))) < 1e-13)
if arg == 'green':
    g0 = g[0]/2
else:
    g0 = g[0]
check('exact full-band scalar Green identity', abs(g0*g0-(np.pi**2/2)*(np.sqrt(1+a[0]**2)+1)) < 1e-5)
g_floor = 4*np.pi**2/(1+4*np.pi**2)
floor = 2*np.pi**2*g_floor**2*t**2/9
if arg == 'floor':
    floor *= 3
check('positive true-width floor', a[0] >= floor > 0)
residual = np.dot(odd[0, 1:], g[1:])
lhs = z[0]
rhs = 1+t/w[0]*(odd[0, 0]*g[0]+residual)
if arg == 'normal-identity':
    rhs -= t/w[0]*residual
check('normal diagonal plus off-diagonal identity', abs(lhs-rhs) < 1e-7)
seq = np.arange(1, 5001)
delta = f(seq)-f(seq+1)
sum_delta = np.sum(delta)
telescoped = f(1)-f(5001)
if arg == 'telescoping':
    telescoped = f(1)+f(5001)
check('finite difference telescoping', abs(sum_delta-telescoped) < 1e-18)
bound = 8*d/(seq+1)**3
if arg == 'tail':
    bound = d/(100*(seq+1)**3)
check('cubic normalized odd tail', np.all(delta <= bound))
finite_deltas = f(q[1:])-f(q[1:]+1)
weighted = np.dot(finite_deltas, g[1:]/g[0])
if arg == 'weighted-residual':
    weighted *= 2
check('finite weighted residual scale', abs(weighted/d-1) < 0.01)
margin = (1+f(1))*R-1
if arg == 'positive-margin':
    margin = (1-f(1))*R-1
check('finite diagonal positive margin', margin > 0)
even = 1+f(1)
if arg == 'diagonal-reflection':
    even = 1-f(1)
check('pairing even reflection', even > 1 and abs(even-(1+f(1))) < 1e-14)
# Finite dimensional symmetric counterexample to assuming that subtracting a
# positive-entry matrix lowers the top eigenvalue.
A = np.ones((2, 2)); B = np.array([[0., 3.], [3., 0.]])
top = np.linalg.eigvalsh(A-B)[-1]
if arg == 'signed-rayleigh':
    top = np.linalg.eigvalsh(A)[-1]
check('signed top spectral value', abs(top-3) < 1e-14)
# An exact radial integral of a rational integrand at k=0: int_0^inf dp/(1+p^4).
radial = np.pi/(2*np.sqrt(2))
cap = 1.2
if arg == 'coulomb-cap':
    cap = 1.0
check('radial bare integral cap', radial < cap)
# A finite-dimensional continuous self-adjoint crossing. This is not the N1
# continuum operator and does not establish its continuity or its crossing.
low = np.array([[1.2, .1], [.1, .4]])
high = np.array([[.6, .02], [.02, .2]])
lo = np.linalg.eigvalsh(low)[-1]
hi = np.linalg.eigvalsh(high)[-1]
if arg == 'crossing':
    hi = 1.1
check('finite symmetric crossing endpoints', lo > 1 > hi)
# At 6/5 the local 3D radial exponent is 2-12/5 > -1, and the
# far exponent is 2-24/5 < -1.
near = 2-12/5
far = 2-24/5
if arg == 'holder':
    near = 2-4
check('Holder potential integrability exponents', near > -1 and far < -1)
print('PASS: finite N0 comparator only')
print('iterations=%d Z0=%.12g R=%.12g d=%.12g diagonal=%.12g' % (it+1,z[0],R,d,(1+d)*R))
print('The finite comparator is not the full N1 model or an onset calculation.')
