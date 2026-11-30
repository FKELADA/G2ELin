"""Eigenvalue / participation-factor modal analysis, ported from the numeric
core of ``Functions/modal_analysis.m`` (plotting and the sensitivity tensor
aren't ported yet — this covers the eigenvalues, damping/frequency table,
and the participation-factor matrix).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.linalg


@dataclass
class ModalAnalysisResult:
    eigenvalues: np.ndarray  # sorted ascending by real part, matching modal_analysis.m
    right_eigenvectors: np.ndarray  # columns
    left_eigenvectors: np.ndarray  # rows (already normalized so left @ right = I)
    participation: np.ndarray  # [state, mode], each column sums to 1
    state_names: list[str]

    def summary_table(self) -> pd.DataFrame:
        """One row per mode: eigenvalue, frequency/damping, and the top
        3 participating states — mirrors the table ``modal_analysis.m`` prints.
        """
        rows = []
        for i, lam in enumerate(self.eigenvalues):
            undamped_hz = abs(lam) / (2 * np.pi)
            damp_ratio = -lam.real / abs(lam) if abs(lam) > 0 else 0.0
            damped_hz = undamped_hz * np.sqrt(max(0.0, 1 - damp_ratio**2))
            part_col = np.abs(self.participation[:, i])
            top_idx = np.argsort(part_col)[::-1][:3]
            rows.append(
                {
                    "mode": i,
                    "real": lam.real,
                    "imag": lam.imag,
                    "undamped_hz": undamped_hz,
                    "damped_hz": damped_hz,
                    "damping_pct": damp_ratio * 100,
                    "state1": self.state_names[top_idx[0]],
                    "part1_pct": part_col[top_idx[0]] * 100,
                    "state2": self.state_names[top_idx[1]] if len(top_idx) > 1 else "",
                    "part2_pct": part_col[top_idx[1]] * 100 if len(top_idx) > 1 else 0.0,
                    "state3": self.state_names[top_idx[2]] if len(top_idx) > 2 else "",
                    "part3_pct": part_col[top_idx[2]] * 100 if len(top_idx) > 2 else 0.0,
                }
            )
        return pd.DataFrame(rows)


# A mode this close to the origin, made only of angle states, is one of the
# model's free reference angles rather than a physical mode -- see
# reference_angle_modes(). The physical modes of every case in this
# repository sit at least four orders of magnitude further out.
REFERENCE_MODE_TOL = 1e-4
_ANGLE_PARTICIPATION = 0.9
# A drifting frequency is aperiodic. The bound is loose because it only has
# to separate a real eigenvalue from an oscillatory one, not to measure it.
_FREE_FREQUENCY_IMAG_TOL = 1e-6


def reference_angle_modes(result: "ModalAnalysisResult") -> list[int]:
    """The modes that are only the model's own reference angles.

    Nothing pins the absolute position of the dq frame, so the model always
    has one marginal direction: turn every angle by the same amount and
    nothing physical changes. With a frame of its own
    (``components/frame.py``) there is a second one, since the frame and the
    unit it follows turn at the same speed and their difference is therefore
    conserved -- a redundancy of the coordinates, not a mode of the system.

    Both show up as eigenvalues at the origin (numerically a hair either
    side of it, which is why a plain ``max(Re) < 0`` test on the raw
    spectrum is the wrong question to ask) and both are made *entirely* of
    angle states, which is how they are told apart from a genuinely slow
    mode sitting near the origin.
    """
    angle = [i for i, n in enumerate(result.state_names) if n.startswith("theta")]
    out = []
    for j, lam in enumerate(result.eigenvalues):
        if abs(lam) <= REFERENCE_MODE_TOL and sum(result.participation[i, j] for i in angle) > _ANGLE_PARTICIPATION:
            out.append(j)
    return out


def unregulated_frequency_mode(
    result: "ModalAnalysisResult", exclude: "list[int] | None" = None
) -> int | None:
    """The mode that is the whole fleet's frequency drifting together.

    Only call this when nothing in the network regulates frequency
    (:meth:`g2elin_core.network.schema.Network.frequency_is_regulated`).
    Then the model has one more marginal direction than the reference
    angles account for: with every machine's mechanical power fixed, a
    uniform speed change meets almost no restoring torque, so the fleet's
    speed drifts and its angles ramp with it. It is a small *real*
    eigenvalue, not an exact zero -- +3.2e-4 on the Kundur two-area preset,
    +7.8e-3 on its classic variant -- whose eigenvector is almost the uniform
    rotation's. :func:`analyze` takes that rotation out exactly before
    decomposing; decomposed together, the near-parallel pair came back as
    two reals on one machine and a complex pair with a positive real part
    on another.

    Exactly one such mode exists whenever the caller's precondition holds,
    so it is identified, without a tolerance, as the real eigenvalue nearest
    the origin whose participation lies wholly in the angle and speed
    states, with the reference angles set aside. Returns None if no
    candidate qualifies, which would mean the precondition did not really
    hold.
    """
    skip = set(exclude or ())
    rotor = [
        i for i, n in enumerate(result.state_names)
        if n.startswith("theta") or n.startswith("dw_r") or n.startswith("w_pll")
    ]
    best, best_mag = None, None
    for j, lam in enumerate(result.eigenvalues):
        if j in skip or abs(lam.imag) > _FREE_FREQUENCY_IMAG_TOL:
            continue  # a drifting frequency does not oscillate
        share = sum(result.participation[i, j].real for i in rotor)
        if share <= _ANGLE_PARTICIPATION:
            continue
        if best_mag is None or abs(lam) < best_mag:
            best, best_mag = j, abs(lam)
    return best


# Turning every angle state by the same amount is an exact null direction of
# A whenever nothing pins the absolute angle (no infinite bus): |A h| / |A|
# is ~1e-21 on every such case here. When something does pin it, the
# synchronising torque that comes back is ~1e-8 of |A| or more. The bound
# sits between the two with seven orders of margin either way.
_ROTATION_NULL_TOL = 1e-14


def _uniform_rotation(A: np.ndarray, state_names: list[str]) -> np.ndarray | None:
    """Unit vector turning every angle state together, if ``A`` maps it to zero."""
    angle = [i for i, n in enumerate(state_names) if n.startswith("theta")]
    if not angle:
        return None
    h = np.zeros(A.shape[0])
    h[angle] = 1.0 / np.sqrt(len(angle))
    scale = np.linalg.norm(A)
    if not scale or np.linalg.norm(A @ h) > _ROTATION_NULL_TOL * scale:
        return None
    return h


def _eig_normalized(A: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Eigenvalues, right eigenvectors (columns) and left eigenvectors (rows,
    scaled so ``W @ V = I``), from one ``scipy.linalg.eig`` call."""
    eigvals, W_raw, V = scipy.linalg.eig(A, left=True, right=True)
    W = W_raw.conj().T  # rows are left eigenvectors, unnormalized
    coef = np.diag(W @ V)
    return eigvals, V, W / coef[:, None]


def _eig_with_rotation_deflated(A: np.ndarray, h: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Eigen-decomposition of ``A`` with its exact null vector ``h`` taken out first.

    In the orthonormal basis ``[h, Q]`` (a Householder reflector, so exactly
    orthogonal) ``A`` becomes ``[[0, t], [0, T]]``: the first column is zero
    because ``A h = 0``. Its spectrum is ``{0}`` plus that of ``T = Q'AQ``,
    which no longer holds the rotation. That matters because the free
    frequency of a network with no frequency regulation is a small real
    eigenvalue sitting right next to that zero with an almost parallel
    eigenvector: decomposed together, the pair is nearly defective and comes
    back from LAPACK as two reals on one machine and a complex pair on
    another. Decomposed apart, each is a well-conditioned simple eigenvalue.

    Back in the state coordinates, a mode ``(mu, y, z)`` of ``T`` has right
    eigenvector ``h x + Q y`` with ``x = t y / mu`` and left eigenvector
    ``Q z`` (orthogonal to ``h``); the rotation has right eigenvector ``h``
    and the left eigenvector biorthogonal to all the others, so ``W @ V = I``
    holds exactly as it does for the plain decomposition.
    """
    n = A.shape[0]
    # Reflect h onto one of the angle states it is made of, not onto state 0:
    # the reflector then mixes angle states only, all on one scale, and the
    # balancing LAPACK applies to a badly scaled A (|A| ~ 1e9 from the network
    # states) still works on T. Mixing an angle with a network current costs
    # about two digits on every eigenvalue.
    a = int(np.flatnonzero(h)[0])
    ea = np.zeros(n)
    ea[a] = 1.0
    u = h - ea
    if np.linalg.norm(u) < 1e-12:   # a single angle state: h already is e_a
        P = np.eye(n)
    else:
        P = np.eye(n) - 2.0 * np.outer(u, u) / (u @ u)  # symmetric, orthogonal, P e_a = h
    Q = np.delete(P, a, axis=1)
    t = h @ A @ Q            # coupling of the rest into the rotation
    T = Q.T @ A @ Q
    mu, Y, Z = _eig_normalized(T)      # Z rows: left eigenvectors of T, Z @ Y = I
    # x_j = t y_j / mu_j -- except for a mode of T that is zero to working
    # precision (|mu| below machine epsilon times |T|): a frame's own reference
    # angle, which forms a Jordan pair with the rotation. Dividing by a
    # rounding-level mu would turn its vector into a copy of h; it keeps its
    # generalized vector Q y instead (residual |t y| / |A| ~ 1e-12) and is
    # reported at exactly zero, like the rotation.
    ty = t @ Y
    numerically_zero = np.abs(mu) <= np.finfo(float).eps * np.linalg.norm(T)
    x = np.divide(ty, mu, out=np.zeros_like(ty), where=~numerically_zero)
    mu = np.where(numerically_zero, 0.0, mu)
    V_rest = np.outer(h, x) + Q @ Y
    W_rest = Z @ Q.T                    # rows, orthogonal to h
    left_rotation = h - x @ W_rest      # biorthogonal to every V_rest column, h-component 1
    eigvals = np.concatenate([[0.0 + 0.0j], mu])
    V = np.column_stack([h.astype(complex), V_rest])
    W = np.vstack([left_rotation, W_rest])
    # Unit right eigenvectors, as LAPACK returns them (callers compare modes by
    # |v_a^H v_b|); the left ones take the inverse scale so W @ V = I still holds.
    norms = np.linalg.norm(V, axis=0)
    return eigvals, V / norms, W * norms[:, None]


def analyze(A: np.ndarray, state_names: list[str]) -> ModalAnalysisResult:
    """Eigen-decompose ``A`` and compute the participation-factor matrix.

    Right eigenvectors ``V`` and left eigenvectors ``W`` are computed by a
    single ``scipy.linalg.eig(A, left=True, right=True)`` call so they come
    back consistently paired and ordered — computing them from two separate
    ``eig()`` calls (once on ``A``, once on ``A.conj().T``) and assuming a
    shared ordering is a real bug: nothing guarantees two independent LAPACK
    calls return eigenvalues in matching order, and mismatched pairing shows
    up as near-zero (or exactly zero) ``W @ V`` normalization coefficients.
    They're normalized so ``W @ V = I`` (``modal_analysis.m``'s
    ``coef = diag(W'*V)`` normalization), then the participation factor of
    state ``i`` in mode ``j`` is ``|V[i,j]| * |W[j,i]| / sum_k(|V[k,j]|*|W[j,k]|)``.

    When nothing pins the absolute angle, the uniform rotation of every angle
    state is an exact null vector of ``A``; it is taken out before the
    decomposition (:func:`_eig_with_rotation_deflated`) and reported as an
    eigenvalue of exactly zero. Without that, the free frequency of a network
    that does not regulate frequency lands on either side of the real axis
    depending on the machine's rounding.
    """
    h = _uniform_rotation(A, state_names)
    if h is None:
        eigvals, V, W = _eig_normalized(A)
    else:
        eigvals, V, W = _eig_with_rotation_deflated(A, h)
    order = np.argsort(eigvals.real, kind="stable")
    eigvals = eigvals[order]
    V = V[:, order]
    W = W[order, :]

    n = A.shape[0]
    participation = np.zeros((n, n))
    for j in range(n):
        denom = np.sum(np.abs(W[j, :]) * np.abs(V[:, j]))
        for i in range(n):
            participation[i, j] = np.abs(V[i, j]) * np.abs(W[j, i]) / denom if denom else 0.0

    return ModalAnalysisResult(
        eigenvalues=eigvals,
        right_eigenvectors=V,
        left_eigenvectors=W,
        participation=participation,
        state_names=state_names,
    )
