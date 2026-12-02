"""Core definitions for the bilayer crush-wave project.

All symbols follow PROJECT.md.  Compression is positive.  ``x`` is the consumed
length (front position), never the physical stroke; the stroke is ``eps_d*x``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable
import math

# ---------------------------------------------------------------------------
# reference material system (closed-cell aluminium foam, Tan et al. 2005 family)
# ---------------------------------------------------------------------------
RHO_BAR = 300.0       # kg/m^3, equal-mass reference density
SIGMA_U = 3.0e6       # Pa, plateau stress of the reference foam
E_U = 1.0e9           # Pa, Young's modulus of the reference foam
RHO_S = 2700.0        # kg/m^3, cell-wall solid
ALPHA_D = 2.0         # eps_d = 1 - alpha_d * rho / rho_s
E_D = 3.0e9           # Pa, densification modulus (sensitivity reported)


@dataclass(frozen=True)
class Material:
    rho: float
    E: float
    sigma: float
    eps_d: float
    name: str = ""

    @property
    def Vstar(self) -> float:
        """Characteristic crushing velocity sqrt(eps_d*sigma/rho)."""
        return math.sqrt(self.eps_d * self.sigma / self.rho)

    @property
    def Z(self) -> float:
        """Elastic impedance sqrt(rho*E)."""
        return math.sqrt(self.rho * self.E)


@dataclass(frozen=True)
class Layer:
    mat: Material
    h: float
    name: str = ""


@dataclass
class Stack:
    layers: list[Layer]
    A: float
    name: str = ""

    @property
    def H(self) -> float:
        return sum(l.h for l in self.layers)

    @property
    def m_a(self) -> float:
        return sum(l.mat.rho * self.A * l.h for l in self.layers)

    @property
    def rho_bar(self) -> float:
        return self.m_a / (self.A * self.H)

    def swapped(self, name: str | None = None) -> "Stack":
        return Stack(list(reversed(self.layers)), self.A, name or (self.name + "-swap"))


def family_material(rho: float, rho_bar: float = RHO_BAR, sigma_u: float = SIGMA_U,
                    e_u: float = E_U, rho_s: float = RHO_S, alpha_d: float = ALPHA_D,
                    name: str = "") -> Material:
    """Bending-dominated family: E ~ rho^2, sigma ~ rho^(3/2), eps_d linear in rho."""
    s = rho / rho_bar
    eps_d = 1.0 - alpha_d * rho / rho_s
    if eps_d <= 0.0:
        raise ValueError(f"density {rho:.1f} exceeds the densification limit "
                         f"rho_s/alpha = {rho_s/alpha_d:.1f}")
    return Material(rho=rho, E=e_u * s ** 2, sigma=sigma_u * s ** 1.5,
                    eps_d=eps_d, name=name)


def stretching_material(rho: float, rho_bar: float = RHO_BAR, sigma_u: float = SIGMA_U,
                        e_u: float = E_U, rho_s: float = RHO_S, alpha_d: float = ALPHA_D,
                        name: str = "") -> Material:
    """Stretching-dominated control family: E ~ rho, sigma ~ rho."""
    s = rho / rho_bar
    eps_d = 1.0 - alpha_d * rho / rho_s
    if eps_d <= 0.0:
        raise ValueError(f"density {rho:.1f} exceeds the densification limit "
                         f"rho_s/alpha = {rho_s/alpha_d:.1f}")
    return Material(rho=rho, E=e_u * s, sigma=sigma_u * s,
                    eps_d=eps_d, name=name)


def uniform_stack(A: float = 0.01, H: float = 0.1, **kw) -> Stack:
    return Stack([Layer(family_material(RHO_BAR, **kw), H, "U")], A, "U")


def canonical_stack(lambda_soft: float, r_soft_hard: float, A: float = 0.01, H: float = 0.1,
                    rho_bar: float = RHO_BAR, alpha_d: float = ALPHA_D,
                    law: str = "bending") -> tuple[Stack, Stack]:
    """Return the AB (soft first) and BA (hard first) stacks of one physical pair.

    ``lambda_soft`` is the volume/thickness fraction of the soft layer and
    ``r_soft_hard = rho_soft/rho_hard < 1``.  Both stacks have the same layer
    thicknesses and materials, only the order changes, so the mass and envelope
    are identical by construction.
    """
    if not (0.0 < lambda_soft < 1.0):
        raise ValueError("lambda_soft must be in (0,1)")
    if not (0.0 < r_soft_hard < 1.0):
        raise ValueError("r_soft_hard must be in (0,1)")
    rho_hard = rho_bar / ((1.0 - lambda_soft) + lambda_soft * r_soft_hard)
    rho_soft = r_soft_hard * rho_hard
    make = family_material if law == "bending" else stretching_material
    soft = make(rho_soft, rho_bar=rho_bar, alpha_d=alpha_d, name="soft")
    hard = make(rho_hard, rho_bar=rho_bar, alpha_d=alpha_d, name="hard")
    ab = Stack([Layer(soft, lambda_soft * H, "soft"), Layer(hard, (1 - lambda_soft) * H, "hard")],
               A, "AB")
    ba = Stack([Layer(hard, (1 - lambda_soft) * H, "hard"), Layer(soft, lambda_soft * H, "soft")],
               A, "BA")
    return ab, ba


def literal_stack(lambda_1: float, r: float, A: float = 0.01, H: float = 0.1,
                  rho_bar: float = RHO_BAR, alpha_d: float = ALPHA_D,
                  law: str = "bending") -> Stack:
    """Stack with layer-1 volume fraction ``lambda_1`` and density ratio r=rho1/rho2."""
    rho2 = rho_bar / (1.0 + lambda_1 * (r - 1.0))
    rho1 = r * rho2
    make = family_material if law == "bending" else stretching_material
    m1 = make(rho1, rho_bar=rho_bar, alpha_d=alpha_d, name="L1")
    m2 = make(rho2, rho_bar=rho_bar, alpha_d=alpha_d, name="L2")
    return Stack([Layer(m1, lambda_1 * H, "L1"), Layer(m2, (1 - lambda_1) * H, "L2")], A,
                 f"r{r:g}-l{lambda_1:g}")


# ---------------------------------------------------------------------------
# homogeneous closed forms
# ---------------------------------------------------------------------------
def Vstar(eps_d: float, sigma: float, rho: float) -> float:
    return math.sqrt(eps_d * sigma / rho)


def eta_of(mu: float, V0: float, Vstar_U: float) -> float:
    """Impact energy / capacity of the equal-mass uniform stack."""
    return 0.5 * mu * (V0 / Vstar_U) ** 2


def V0_of(eta: float, mu: float, Vstar_U: float) -> float:
    return Vstar_U * math.sqrt(2.0 * eta / mu)


def v2_homogeneous(x: float, M: float, V0: float, mat: Material, A: float) -> float:
    y = 1.0 + mat.rho * A * x / M
    vs2 = mat.Vstar ** 2
    return (V0 ** 2 + vs2) / y ** 2 - vs2


def arrest_depth(M: float, V0: float, mat: Material, A: float) -> float:
    vs2 = mat.Vstar ** 2
    return M / (mat.rho * A) * (math.sqrt(1.0 + V0 ** 2 / vs2) - 1.0)


def arrest_time(M: float, V0: float, mat: Material, A: float) -> float:
    """Exact for the R-PP-L stroke formulation: M*V0/(A*sigma)."""
    return M * V0 / (A * mat.sigma)


def full_compaction_eta(mu: float) -> float:
    return 1.0 + 1.0 / (2.0 * mu)


def Fi_homogeneous(x: float, V: float, M: float, mat: Material, A: float) -> float:
    y = 1.0 + mat.rho * A * x / M
    return A * mat.sigma * (1.0 + V ** 2 / mat.Vstar ** 2) / y


# ---------------------------------------------------------------------------
# AB layer-by-layer closed forms
# ---------------------------------------------------------------------------
def AB_lock_velocity(stack: Stack, M: float, V0: float) -> float:
    l1 = stack.layers[0]
    m1 = l1.mat.rho * stack.A * l1.h
    vs2 = l1.mat.Vstar ** 2
    return math.sqrt((V0 ** 2 + vs2) / (1.0 + m1 / M) ** 2 - vs2)


def AB_wall_velocity(stack: Stack, M: float, V0: float) -> float:
    """Velocity when the front reaches the wall (negative/NaN if it stops first)."""
    l1, l2 = stack.layers
    m1 = l1.mat.rho * stack.A * l1.h
    m2 = l2.mat.rho * stack.A * l2.h
    vL2 = AB_lock_velocity(stack, M, V0) ** 2
    vs2 = l2.mat.Vstar ** 2
    val = (vL2 + vs2) / (1.0 + m2 / (M + m1)) ** 2 - vs2
    tol = 1e-12 * (vL2 + vs2)
    return math.sqrt(max(val, 0.0)) if val >= -tol else float("nan")


def AB_wall_condition_q(stack: Stack, mu: float, Vstar_U: float | None = None) -> float:
    """Return q_wall = V0^2/V*_U^2 for wall arrival.

    The stack must be the AB order (single front).  ``Vstar_U`` is the
    characteristic velocity of the equal-mass uniform material; if omitted it is
    reconstructed with the default bending family.
    """
    l1, l2 = stack.layers
    rho_bar = stack.rho_bar
    f1 = l1.mat.rho * l1.h / (rho_bar * stack.H)
    f2 = l2.mat.rho * l2.h / (rho_bar * stack.H)
    if abs(f1 + f2 - 1.0) > 1e-9:
        raise ValueError("equal-mass closure is not satisfied")
    vu2 = (Vstar_U or family_material(rho_bar).Vstar) ** 2
    v1 = l1.mat.Vstar ** 2 / vu2
    v2 = l2.mat.Vstar ** 2 / vu2
    return (1.0 + f1 / mu) ** 2 * (
        v1 + v2 * ((1.0 + f2 / (mu + f1)) ** 2 - 1.0)
    ) - v1


def AB_wall_eta(stack: Stack, M: float, Vstar_U: float | None = None) -> float:
    mu = M / stack.m_a
    return 0.5 * mu * AB_wall_condition_q(stack, mu, Vstar_U)


def wall_velocity_closed(stack: Stack, M: float, V0: float) -> float:
    return AB_wall_velocity(stack, M, V0)


# ---------------------------------------------------------------------------
# compressible densification estimate (C4)
# ---------------------------------------------------------------------------
def densification_peak(stack: Stack, M: float, VH: float, E_d: float = E_D) -> float:
    """Distal stress peak: incident shock stress + elastic densification impedance.

    The locked column is treated as a rod of modulus E_d impinging on the rigid
    wall; the reflected increment is sqrt(rho_locked*E_d)*VH with the equal-mass
    density.  The incident term is the shock stress of the last layer.
    """
    last = stack.layers[-1]
    sig_inc = last.mat.sigma * (1.0 + VH ** 2 / last.mat.Vstar ** 2)
    eps_eff = sum(l.mat.eps_d * l.h for l in stack.layers) / stack.H
    rho_bar = stack.rho_bar
    mu = M / stack.m_a
    inc = VH * math.sqrt(E_d * rho_bar * (1.0 + 1.0 / mu) / max(1.0 - eps_eff, 1e-6))
    return sig_inc + inc
