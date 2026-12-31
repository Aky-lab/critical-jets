"""Numerical checks of the matrix identities, independent of manuscript compilation.

Requires NumPy and SciPy. These tests are illustrative. All claims in the
manuscript have mathematical proofs and do not depend on these tests.
"""
import numpy as np
from scipy.linalg import solve_continuous_are, solve_continuous_lyapunov

rng = np.random.default_rng(3126)
errors = []
cases = 0


def check_error(delta, scale=1):
    err = np.linalg.norm(delta) / max(1.0, np.linalg.norm(scale))
    errors.append(err)
    assert err < 1e-8, err


def positive(n):
    x = rng.standard_normal((n, n))
    return np.eye(n) * 0.3 + x.T @ x


for n in range(1, 9):
    for k in range(n + 1):
        for trial in range(10):
            cases += 1
            r = n - k
            P = np.zeros((n, n))
            P[k:, k:] = positive(r)
            B = np.zeros_like(P)
            B[:, k:] = rng.standard_normal((n, r))
            R = np.zeros_like(P)
            if r:
                R[k:, k:] = solve_continuous_are(
                    -B[k:, k:], np.eye(r), P[k:, k:], np.eye(r))
            check_error(R @ R + R @ B + B.T @ R - P, P)
            b = rng.standard_normal(n)
            sig = rng.standard_normal(k)
            w = rng.standard_normal(r)
            U, D = B[:k, k:], B[k:, k:]
            v = np.linalg.solve(P[k:, k:] + D.T @ D, U.T @ sig - D.T @ b[k:])
            p = -b[k:] - D @ v

            def energy(x, q):
                xi = np.concatenate((sig, q))
                return (-0.5 * (x @ P[k:, k:] @ x)
                        + (b + B[:, k:] @ x) @ xi + 0.5 * (xi @ xi))

            for scale in [0.0, 0.4, 1.0]:
                S = scale * R[k:, k:]
                residual = S @ S + S @ D + D.T @ S - P[k:, k:]
                diff = energy(v + w, p + S @ w) - energy(v, p)
                check_error(diff - 0.5 * w @ residual @ w, energy(v, p))
                assert diff <= 1e-8

            # Change coordinates so the momentum Hessian need not be the identity.
            T = positive(n)
            inv = np.linalg.inv(T)
            Q = T @ T.T
            R = inv.T @ R @ inv
            B = T @ B @ inv
            P = inv.T @ P @ inv
            check_error(R @ Q @ R + R @ B + B.T @ R - P, P)
            A = positive(n)
            eta = 0.125
            F = Q @ R + B + eta * np.eye(n)
            cov = solve_continuous_lyapunov(F, 2 * A)
            assert np.linalg.eigvalsh(cov).min() > 0
            K = F @ cov - A
            check_error(K + K.T, A)
            D = F - B
            rate = 0.5 * np.trace((P + D.T @ np.linalg.solve(Q, D)) @ cov)
            target = np.trace(A @ R) + 0.5 * eta**2 * np.trace(np.linalg.solve(Q, cov))
            check_error(rate - target, target)

print(f"{cases} matrix configurations, {len(errors)} identities, max scaled error {max(errors):.3g}")
