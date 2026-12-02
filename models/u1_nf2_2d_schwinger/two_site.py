"""Flavour-parity matrix elements in the two-site, zero-flux Schwinger sector."""

import numpy as np


def transfer_hamiltonian(m_u, m_d, electric, hopping):
    """Return the neutral Hamiltonian in the 0, even, odd, ud transfer basis."""
    t = hopping
    occupation_basis = np.array([
        [0, t, t, 0],
        [t, electric + 2*m_u, 0, t],
        [t, 0, electric + 2*m_d, t],
        [0, t, t, 4*electric + 2*(m_u + m_d)],
    ])
    parity_basis = np.eye(4)
    parity_basis[1:3, 1:3] = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    return parity_basis.T @ occupation_basis @ parity_basis


if __name__ == "__main__":
    for m_u, m_d in [(0.3, 0.3), (0.4, 0.2), (0.2, 0.4)]:
        matrix = transfer_hamiltonian(m_u, m_d, electric=1.0, hopping=0.25)
        np.testing.assert_allclose(matrix[1, 2], m_u - m_d, atol=1e-14)
        print(f"m_u={m_u:.1f} m_d={m_d:.1f} mixing={matrix[1, 2]:+.6f}",
              "energies", np.round(np.linalg.eigvalsh(matrix), 6))
