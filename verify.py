"""Finite diagnostics for PC-90630. All logarithms in the code are natural."""
import numpy as np

J = np.array([[0., 1.], [-1., 0.]])
I = np.eye(2)


def root(a):
    d, u = np.linalg.eigh(a)
    assert np.min(d) > 0
    return (u * np.sqrt(d)) @ u.conj().T


def norm2(m):
    return np.vdot(m, m).real


def program():
    # Include asymmetric and rectangular cases. Entries are [x,p] per mode.
    rng = np.random.default_rng(90630)
    for a, b in [(1, 1), (1, 2), (2, 2), (3, 2)]:
        g = root(np.kron(np.diag(1.1+rng.random(a)), I)+1j*np.kron(np.eye(a), J))
        h = root(np.kron(np.diag(1.1+rng.random(b)), I)+1j*np.kron(np.eye(b), J))
        n = 4*a*b
        matrix = np.kron(g, h)
        linear = 2*np.hstack([matrix.real, -matrix.imag])
        k = rng.normal(size=n)
        y = linear.T @ np.linalg.solve(linear @ linear.T, k)
        z = (y[:n]+1j*y[n:]).reshape(2*a, 2*b)
        assert np.allclose((2*g@z@h.T).real.ravel(), k, atol=1e-11, rtol=0.)
        assert np.linalg.norm(y - np.linalg.lstsq(linear, k, rcond=None)[0]) < 1e-11
        # Build real physical rows in q,p order and differentiate the
        # cross-party squeezing action directly in those coordinates.
        def rows(m):
            return np.stack([m.T.real, m.T.imag], axis=-1).reshape(len(m), -1)
        p, q = rows(g), rows(h)
        assert np.allclose(p @ np.kron(np.eye(2*a), J) @ p.T, np.kron(np.eye(a), J))
        generator = np.kron(z.real, np.diag([1., -1.]))
        generator += np.kron(z.imag, np.array([[0., 1.], [1., 0.]]))
        assert np.max(np.abs((2*p @ generator @ q.T).ravel()-k)) < 1e-11
    print("Minimum-norm map and physical row differential: 4 dimension pairs passed.")


def squeeze(i, j, r):
    k = np.eye(8)
    p, q = slice(2*i, 2*i+2), slice(2*j, 2*j+2)
    k[p, p] = k[q, q] = np.cosh(r)*I
    k[p, q] = k[q, p] = np.sinh(r)*np.diag([1., -1.])
    return k


def pairs(m):
    # Two-excitation coefficient matrix of R^T m R on vacuum.
    u = np.kron(np.eye(4), np.array([[1], [1j]]))
    a = u.T @ m @ u
    return np.hstack([a.real.ravel(), a.imag.ravel()])


def example():
    v = 2
    print("t        entropy (bits)  leading+constant    scaled error")
    for t in [0.2, 0.1, 0.05, 0.02, 0.01, 0.005]:
        d = v*v-1-t*t
        x = 2*t*t/(d+np.sqrt(d*d-4*t*t))
        s = np.arcsinh(np.sqrt(x))/2
        r = np.arccosh(v/np.sqrt(1+x))/2
        cross = squeeze(0, 3, s) @ squeeze(1, 2, s)
        local = squeeze(0, 1, r) @ squeeze(2, 3, r)
        physical = (local @ cross)[[0, 1, 4, 5]]
        target = np.block([[v*I, t*I], [t*I, v*I]])
        assert np.max(np.abs(physical @ physical.T-target)) < 1e-12
        # Eq. (8) modulo the vacuum component. The real constant fixes it.
        # The number operators on the two modes of the first party give G.
        g = -np.log(np.tanh(s)**2) * cross[:4].T @ cross[:4] / 4
        obs = []
        for i in range(4):
            for j in range(i+1):
                b = np.outer(physical[i], physical[j])
                obs.append(pairs((b+b.T)/2))
        coeff = np.linalg.lstsq(np.array(obs).T, pairs(g), rcond=None)[0]
        assert np.linalg.norm(coeff @ obs - pairs(g)) < 1e-11
        # Independently evaluate the two prescribed coefficients in gaussian.md.
        total = physical.T @ physical / 4
        mixing = physical[:2].T @ physical[2:] / 4
        mixing = mixing + mixing.T
        u = np.sinh(2*r)*np.cosh(2*s)/2
        w = np.sinh(2*s)*np.cosh(2*r)/2
        ell = -np.log(np.tanh(s)**2)
        quadratic = ell * np.sinh(2*s)/2 * (u*mixing-w*total)/(u*u-w*w)
        assert np.linalg.norm(pairs(quadratic)-pairs(g)) < 1e-11
        u = np.sinh(s)**2
        entropy = 2*((1+u)*np.log1p(u)-u*np.log(u))/np.log(2)
        formula = t*t/6*np.log2(12*np.e/t**2)
        err = (entropy-formula)/(t**4*np.log(1/t))
        print(f"{t:.3f}    {entropy:.10f}    {formula:.10f}       {err:.6f}")
    print("Physical covariance and two-excitation gradient: 6 examples passed.")


def entropy(x):
    p = np.linalg.svd(x, compute_uv=False)**2
    return -(1-np.sum(p))*np.log1p(-np.sum(p)) - p @ np.log(p)


def convexity():
    rng = np.random.default_rng(231226)
    t = .01

    def sample():
        v = rng.normal(size=(7, 8))+1j*rng.normal(size=(7, 8))
        return v*t/np.linalg.norm(v)

    for _ in range(100):
        x, z = sample(), sample()
        u, s, h = np.linalg.svd(x, full_matrices=False)
        g = (u*(s*np.log((1-norm2(x))/s**2))) @ h
        cost = entropy(z)-entropy(x)-2*np.vdot(g, z-x).real
        assert cost >= np.log(1/t)*norm2(z-x)
    print("Schmidt residual entropy supporting inequality: 100 pairs passed.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    program()
    example()
    convexity()
