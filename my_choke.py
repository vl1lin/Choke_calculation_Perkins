"""
perkins_choke_v2.py
Оптимизированная реализация методики Perkins (1993).
Вынос предрассчитанных параметров в иммутабельный dataclass.
"""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import root_scalar

CONST_K_DEFAULT = 0.826
ATM_TO_PA = 101325.0
DAY_TO_SEC = 86400.0


@dataclass(frozen=True)
class FluidProps:
    """PVT-свойства флюида на входе (Upstream)."""
    fm_gas_fr: float
    fm_oil_fr: float
    fm_wat_fr: float
    rho_gas: float
    rho_oil: float
    rho_wat: float
    cv_gas: float
    cv_oil: float
    cv_wat: float
    heat_capacity_ratio_gas: float
    polytropic_exponent: float
    gamma_gas: float = 0.75
    gamma_oil: float = 0.86


@dataclass
class ChokeInput:
    p_up_atma: float
    p_down_atma: float
    t_up_c: float
    d_up_m: float
    d_choke_m: float
    d_down_m: float
    k_discharge: float = CONST_K_DEFAULT
    calibr_fr: float = 1.0
    d_choke_mm: float = 12.0
    d_pipe_mm: float = 72.0


@dataclass(frozen=True)
class ChokeConstants:
    """
    Математические и геометрические константы, не зависящие от Pr.
    Рассчитываются 1 раз на вызов calculate_choke_flow.
    frozen=True гарантирует, что они не будут изменены внутри итераций оптимизатора.
    """
    n: float
    fg: float
    alpha: float
    lambda_: float
    gamma: float
    area_ratio: float
    rho_gas: float
    a_choke: float


def _build_constants(choke: ChokeInput, props: FluidProps) -> ChokeConstants:
    """Собирает все инвариантные параметры в один объект."""
    a_up = np.pi * (choke.d_up_m ** 2) / 4.0
    a_choke = np.pi * (choke.d_choke_m ** 2) / 4.0

    alpha = props.rho_gas * (props.fm_oil_fr / props.rho_oil + props.fm_wat_fr / props.rho_wat)
    lambda_ = (props.fm_gas_fr +
               (props.fm_gas_fr * props.cv_gas + props.fm_oil_fr * props.cv_oil + props.fm_wat_fr * props.cv_wat) /
               (props.cv_gas * (props.heat_capacity_ratio_gas - 1)))
    gamma = props.fm_gas_fr + alpha

    return ChokeConstants(
        n=props.polytropic_exponent,
        fg=props.fm_gas_fr,
        alpha=alpha,
        lambda_=lambda_,
        gamma=gamma,
        area_ratio=a_choke / a_up,
        rho_gas=props.rho_gas,
        a_choke=a_choke
    )


def _isentropic_mass_flow(pr: float, constants: ChokeConstants, p_up_pa: float) -> float:
    """Расчет wi по Ур. A-28."""
    pr = np.clip(pr, 1e-6, 1.0)
    delta = constants.fg * (pr ** (-1.0 / constants.n)) + constants.alpha
    if delta <= 1e-9:
        return 0.0

    term1 = constants.lambda_ * (1.0 - pr ** ((constants.n - 1.0) / constants.n)) + constants.alpha * (1.0 - pr)
    term2 = 1.0 - (constants.area_ratio * constants.gamma / delta) ** 2
    if term2 <= 1e-9:
        return 0.0

    # В СИ коэффициент 288*gc заменяется на 2.0 при использовании кг/м³ и Па
    return constants.a_choke * np.sqrt((2.0 * p_up_pa * constants.rho_gas / delta ** 2) * (term1 / term2))


def _derivative_wi(pr: float, constants: ChokeConstants) -> float:
    """
    Производная d(wi)/d(Pr) для поиска Pr_crit (Ур. A-30).
    Примечание: p_up_pa и a_choke опущены, т.к. они являются мультипликативными
    константами и не влияют на положение корня производной.
    """
    delta = constants.fg * (pr ** (-1.0 / constants.n)) + constants.alpha
    betta = (constants.fg / constants.n) * (pr ** (-1.0 - 1.0 / constants.n))

    term1 = (2.0 * constants.lambda_ * (1.0 - pr ** ((constants.n - 1.0) / constants.n))
             + 2.0 * constants.alpha * (1.0 - pr))
    term2 = delta * (1.0 - (constants.area_ratio * constants.gamma / delta) ** 2)
    term3 = constants.lambda_ * (1.0 - 1.0 / constants.n) * (pr ** (-1.0 / constants.n)) + constants.alpha

    return term1 * betta - term2 * term3


def calculate_choke_flow(choke: ChokeInput, props: FluidProps) -> dict:
    """Основной расчет штуцера."""
    # 1. Предрасчет констант (выполняется 1 раз)
    constants = _build_constants(choke, props)
    p_up_pa = choke.p_up_atma * ATM_TO_PA

    # 2. Поиск Pr_crit
    try:
        sol = root_scalar(_derivative_wi, args=(constants,), bracket=[0.01, 0.99], method='brentq')
        """Алгоритм Брента. Комбинирует бисекцию, метод секущих и обратную квадратичную интерполяцию. 
        Гарантирует сходимость, если функция меняет знак на отрезке. Работает за 3-7 итераций."""
        pr_crit = sol.root
    except ValueError:
        pr_crit = 0.0

    # 3. Восстановленное давление P3
    ratio_d = (choke.d_choke_m / choke.d_down_m) ** 1.85
    p3_pa = p_up_pa - (p_up_pa - choke.p_down_atma * ATM_TO_PA) / (1.0 - ratio_d)
    pr_actual = p3_pa / p_up_pa

    # 4. Выбор режима
    pr_use = max(pr_crit, min(pr_actual, 1.0))
    is_critical = pr_use == pr_crit

    # 5. Расчет расхода
    wi = _isentropic_mass_flow(pr_use, constants, p_up_pa)
    w_actual = wi * choke.k_discharge * choke.calibr_fr

    # 6. Объемные дебиты
    q_oil = (w_actual * props.fm_oil_fr / props.rho_oil) * DAY_TO_SEC
    q_wat = (w_actual * props.fm_wat_fr / props.rho_wat) * DAY_TO_SEC
    q_liq = q_oil + q_wat

    return {
        "pr_crit": round(pr_crit, 4),
        "pr_actual": round(pr_actual, 4),
        "pr_used": round(pr_use, 4),
        "is_critical": is_critical,
        "wi_kgsec": round(wi, 4),
        "w_actual_kgsec": round(w_actual, 4),
        "q_oil_m3day": round(q_oil, 2),
        "q_wat_m3day": round(q_wat, 2),
        "q_liq_m3day": round(q_liq, 2)
    }
