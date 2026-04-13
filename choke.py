"""
perkins_choke.py
Реализация методики Perkins (1993) для расчета многофазного потока через штуцер.
Зависимости: scipy, numpy, dataclasses
"""

from dataclasses import dataclass
from typing import Tuple
import numpy as np
from scipy.optimize import root_scalar

# Константы и единицы
CONST_K_DEFAULT = 0.826  # Дисcharge coefficient (Perkins avg)
CONST_GC = 9.80665  # Гравитационная постоянная (м/с²) для согласования единиц
ATM_TO_PA = 101325.0
DAY_TO_SEC = 86400.0


@dataclass
class FluidProps:
    """Интерфейс PVT-свойств флюида в точке upstream."""
    fm_gas_fr: float  # Массовая доля газа
    fm_oil_fr: float  # Массовая доля нефти
    fm_wat_fr: float  # Массовая доля воды

    rho_gas: float  # Плотность газа (кг/м³)
    rho_oil: float  # Плотность нефти (кг/м³)
    rho_wat: float  # Плотность воды (кг/м³)

    cv_gas: float  # Уд. теплоемкость газа при const V (Дж/кг·К)
    cv_oil: float  # Уд. теплоемкость нефти (Дж/кг·К)
    cv_wat: float  # Уд. теплоемкость воды (Дж/кг·К)

    heat_capacity_ratio_gas: float  # F = Cp/Cv для газа
    polytropic_exponent: float  # n


@dataclass
class ChokeInput:
    p_up_atma: float  # Давление на входе (атм)
    p_down_atma: float  # Давление на выходе (атм)
    t_up_c: float  # Температура на входе (°C)
    d_up_m: float  # Диаметр трубы до штуцера (м)
    d_choke_m: float  # Диаметр штуцера (м)
    d_down_m: float  # Диаметр трубы после штуцера (м)
    k_discharge: float = CONST_K_DEFAULT
    calibr_fr: float = 1.0


@dataclass
class Constant:


def _calc_auxiliary(props: FluidProps) -> Tuple[float, float, float]:
    """Вспомогательные коэффициенты для уравнений Перкинса."""
    alpha = props.rho_gas * (props.fm_oil_fr / props.rho_oil + props.fm_wat_fr / props.rho_wat)
    lambda_ = (props.fm_gas_fr +
               (props.fm_gas_fr * props.cv_gas + props.fm_oil_fr * props.cv_oil + props.fm_wat_fr * props.cv_wat) /
               (props.cv_gas * (props.heat_capacity_ratio_gas - 1)))
    gamma = props.fm_gas_fr + alpha
    return alpha, lambda_, gamma


def _isentropic_mass_flow(
        pr: float, props: FluidProps, a_up: float, a_choke: float, p_up_pa: float) -> float:
    """Расчет изоэнтропийного массового расхода wi (кг/с) по Ур. A-28."""
    n = props.polytropic_exponent
    alpha, lambda_, gamma = _calc_auxiliary(props)
    delta = props.fm_gas_fr * (pr ** (-1.0 / n)) + alpha

    # Защита от деления на ноль и недопустимых Pr
    pr = np.clip(pr, 1e-6, 1.0)
    if delta <= 1e-9:
        return 0.0

    area_ratio = a_choke / a_up
    term1 = lambda_ * (1.0 - pr ** ((n - 1.0) / n)) + alpha * (1.0 - pr)
    term2 = 1.0 - (area_ratio * gamma / delta) ** 2

    if term2 <= 1e-9:
        return 0.0

    # 288 * gc в системе СИ заменяется на 2.0 * (коэффициент согласования единиц)
    # В оригинале 288*gc = 2 * (144*32.174) для field units. В СИ: просто 2.0
    wi = a_choke * np.sqrt(
        (2.0 * p_up_pa * props.rho_gas / (delta ** 2)) * (term1 / term2)
    )
    return wi


def _derivative_wi(
        pr: float, props: FluidProps, a_up: float, a_choke: float) -> float:
    """Производная d(wi)/d(Pr) для поиска критического режима (Ур. A-30)."""
    n = props.polytropic_exponent
    alpha, lambda_, gamma = _calc_auxiliary(props)
    delta = props.fm_gas_fr * (pr ** (-1.0 / n)) + alpha
    betta = (props.fm_gas_fr / n) * (pr ** (-1.0 - 1.0 / n))

    area_ratio = a_choke / a_up
    term1 = 2.0 * lambda_ * (1.0 - pr ** ((n - 1.0) / n)) + 2.0 * alpha * (1.0 - pr)
    term2 = delta * (1.0 - (area_ratio * gamma / delta) ** 2)
    term3 = lambda_ * (1.0 - 1.0 / n) * (pr ** (-1.0 / n)) + alpha

    return term1 * betta - term2 * term3


def calculate_choke_flow(inp: ChokeInput, props: FluidProps) -> dict:
    """
    Основной расчет штуцера по методике Perkins.
    Возвращает словарь с результатами в удобных единицах.
    """
    # 1. Подготовка геометрии и давлений
    a_up = np.pi * (inp.d_up_m ** 2) / 4.0
    a_choke = np.pi * (inp.d_choke_m ** 2) / 4.0
    p_up_pa = inp.p_up_atma * ATM_TO_PA

    # 2. Поиск критического отношения давлений Pr_crit (dwi/dPr = 0)
    # Используем robust бисекцию/брендт, так как функция унимодальна на [0, 1]
    try:
        sol = root_scalar(_derivative_wi, args=(props, a_up, a_choke, p_up_pa),
                          bracket=[0.01, 0.99], method='brentq')
        """Алгоритм Брента. Комбинирует бисекцию, метод секущих и обратную квадратичную интерполяцию. 
        Гарантирует сходимость, если функция меняет знак на отрезке. Работает за 3-7 итераций."""
        pr_crit = sol.root
    except ValueError:
        # Если производная не меняет знак (редкий случай, чисто жидкостной поток)
        pr_crit = 0.0

    # 3. Восстановленное давление сразу за горловиной (P3)
    ratio_d = (inp.d_choke_m / inp.d_down_m) ** 1.85
    p3_pa = p_up_pa - (p_up_pa - inp.p_down_atma * ATM_TO_PA) / (1.0 - ratio_d)
    pr_actual = p3_pa / p_up_pa

    # 4. Выбор режима течения
    pr_use = max(pr_crit, min(pr_actual, 1.0))
    is_critical = pr_use == pr_crit

    # 5. Расчет изэнтропного и фактического расхода
    wi = _isentropic_mass_flow(pr_use, props, a_up, a_choke, p_up_pa)
    w_actual = wi * inp.k_discharge * inp.calibr_fr  # кг/с

    # 6. Перевод в объемные дебиты (м³/сут)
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
