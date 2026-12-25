"""Modal state-space integration using a matrix-exponential time step."""

import numpy as np
from scipy.linalg import eig, expm


def _right_solve(matrix, divisor):
    """Compute the square-matrix right division used by MATLAB ``A / B``."""
    return np.linalg.solve(divisor.T, matrix.T).T


def matrix_exponential_integrator(K, M, C, f, dt):
    """Integrate the state response with the MATLAB modal algorithm."""
    stiffness = np.atleast_2d(np.asarray(K))
    mass = np.atleast_2d(np.asarray(M))
    damping = np.atleast_2d(np.asarray(C))
    force = np.asarray(f).ravel(order="F")
    n = stiffness.shape[0]

    eigenvalues, PHI = eig(stiffness, mass)
    omega = np.sqrt(eigenvalues)
    norm_matrix = PHI.conj().T @ mass @ PHI
    modal_mass = np.diag(norm_matrix)
    PHI_norm = np.empty_like(PHI, dtype=np.result_type(PHI, complex))
    for index in range(n):
        PHI_norm[:, index] = PHI[:, index] / np.sqrt(modal_mass[index])

    OM = np.diag(omega)
    CC = PHI_norm.conj().T @ damping @ PHI_norm
    D_M = np.block(
        [
            [np.zeros((n, n)), np.eye(n)],
            [-OM**2, -CC],
        ]
    )
    identity = np.eye(2 * n)
    teta = expm(D_M * dt)
    L_M = _right_solve(teta - identity, D_M)
    gamma0 = _right_solve(teta - L_M / dt, D_M)
    gamma1 = _right_solve(L_M / dt - identity, D_M)

    PI = np.block(
        [
            [PHI_norm, np.zeros((n, n))],
            [np.zeros((n, n)), PHI_norm],
        ]
    )
    p = PHI_norm.conj().T
    Vm = np.vstack((np.zeros((n, n)), p))

    state = np.zeros(
        (2 * n, force.size), dtype=np.result_type(PI, teta, force, complex)
    )
    Y = np.empty((2 * n, force.size), dtype=state.dtype)
    Y[:, 0] = PI @ state[:, 0]
    for index in range(force.size - 1):
        state[:, index + 1] = (
            teta @ state[:, index]
            + gamma0 @ Vm @ force[index]
            + gamma1 @ Vm @ force[index + 1]
        )
        Y[:, index + 1] = PI @ state[:, index + 1]
    return Y
