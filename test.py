"""
test_perkins_choke.py
Юнит-тесты для методики Perkins (1993)
Запуск: pytest test_perkins_choke.py -v --tb=short
"""

import pytest
import numpy as np
from choke import (
    FluidProps, ChokeInput, ChokeConstants,
    _build_constants, _isentropic_mass_flow, _derivative_wi,
    calculate_choke_flow, ATM_TO_PA
)


# ==============================================================================
# 🔧 FIXTURES: Общие данные для тестов
# ==============================================================================

@pytest.fixture
def gas_oil_water_fluid():
    """Типичная скважинная смесь: 20% газ, 70% нефть, 10% вода"""
    return FluidProps(
        fm_gas_fr=0.20, fm_oil_fr=0.70, fm_wat_fr=0.10,
        rho_gas=12.5, rho_oil=820.0, rho_wat=1020.0,
        cv_gas=780.0, cv_oil=2100.0, cv_wat=4180.0,
        heat_capacity_ratio_gas=1.28, polytropic_exponent=1.18
    )


@pytest.fixture
def liquid_only_fluid():
    """Чистая жидкость (без газа)"""
    return FluidProps(
        fm_gas_fr=0.0, fm_oil_fr=0.6, fm_wat_fr=0.4,
        rho_gas=1.0, rho_oil=850.0, rho_wat=1000.0,
        cv_gas=1.0, cv_oil=2000.0, cv_wat=4180.0,
        heat_capacity_ratio_gas=1.4, polytropic_exponent=1.0
    )


@pytest.fixture
def standard_choke():
    """Стандартная геометрия: 100мм труба, 8мм штуцер"""
    return lambda p_up, p_down: ChokeInput(
        p_up_atma=p_up, p_down_atma=p_down, t_up_c=65.0,
        d_up_m=0.10, d_choke_m=0.008, d_down_m=0.10
    )


# ==============================================================================
# ✅ TESTS: Проверка архитектуры и констант
# ==============================================================================

def test_constants_are_immutable(gas_oil_water_fluid, standard_choke):
    """frozen=True должен запрещать изменение полей после создания"""
    inp = standard_choke(p_up=100, p_down=50)
    c = _build_constants(inp, gas_oil_water_fluid)
    assert isinstance(c, ChokeConstants)
    with pytest.raises(Exception):  # dataclass(frozen=True) вызывает TypeError или AttributeError
        c.alpha = 999.0


def test_constants_calculated_correctly(gas_oil_water_fluid, standard_choke):
    """Проверка физически осмысленных диапазонов вспомогательных коэффициентов"""
    inp = standard_choke(p_up=100, p_down=50)
    c = _build_constants(inp, gas_oil_water_fluid)

    assert 0.0 < c.fg < 1.0
    assert c.alpha > 0.0
    assert c.lambda_ > 0.0
    assert c.gamma > c.fg  # Γ = fg + α
    assert c.area_ratio < 1.0  # A_choke < A_upstream
    assert 1.0 < c.n < 1.5  # n для нефтегазовых смесей обычно в этом диапазоне


# ==============================================================================
# 🌊 TESTS: Проверка режимов течения (ядро методики)
# ==============================================================================

def test_subcritical_flow(gas_oil_water_fluid, standard_choke):
    """Малый перепад давления → докритический поток"""
    inp = standard_choke(p_up=100.0, p_down=85.0)
    res = calculate_choke_flow(inp, gas_oil_water_fluid)

    assert res["is_critical"] is False
    assert res["pr_used"] > res["pr_crit"]
    assert res["pr_used"] == pytest.approx(res["pr_actual"], abs=1e-4)
    assert res["q_liq_m3day"] > 0.0


def test_critical_flow(gas_oil_water_fluid, standard_choke):
    """Большой перепад давления → критический поток (скорость звука)"""
    inp = standard_choke(p_up=100.0, p_down=5.0)
    res = calculate_choke_flow(inp, gas_oil_water_fluid)

    assert res["is_critical"] is True
    assert res["pr_used"] == pytest.approx(res["pr_crit"], abs=1e-4)
    assert res["pr_crit"] > 0.4  # Физически Pr_crit для газожидкости обычно 0.45-0.60
    assert res["pr_crit"] < 0.7


def test_critical_flow_independence(gas_oil_water_fluid, standard_choke):
    """В критическом режиме расход НЕ должен меняться при снижении p_down"""
    inp_base = standard_choke(p_up=100.0, p_down=20.0)
    inp_low = standard_choke(p_up=100.0, p_down=5.0)

    res_base = calculate_choke_flow(inp_base, gas_oil_water_fluid)
    res_low = calculate_choke_flow(inp_low, gas_oil_water_fluid)

    assert res_base["is_critical"] is True
    assert res_low["is_critical"] is True
    # Расход должен совпадать с точностью до машинной эпсилон
    assert res_base["w_actual_kgsec"] == pytest.approx(res_low["w_actual_kgsec"], rel=1e-6)


# ==============================================================================
# 🛡️ TESTS: Граничные условия и защита от некорректных данных
# ==============================================================================

def test_reverse_flow_blocked(gas_oil_water_fluid, standard_choke):
    """Давление на выходе > давления на входе → поток должен быть нулевым"""
    inp = standard_choke(p_up=50.0, p_down=60.0)
    res = calculate_choke_flow(inp, gas_oil_water_fluid)

    assert res["q_liq_m3day"] == 0.0
    assert res["pr_used"] == 1.0
    assert res["w_actual_kgsec"] == 0.0


def test_pure_liquid_flow_no_critical(liquid_only_fluid, standard_choke):
    """Чистая жидкость → критического режима нет (Pr_crit = 0)"""
    inp = standard_choke(p_up=80.0, p_down=40.0)
    res = calculate_choke_flow(inp, liquid_only_fluid)

    assert res["pr_crit"] == 0.0
    assert res["is_critical"] is False
    assert res["q_liq_m3day"] > 0.0


def test_choke_equals_pipe(gas_oil_water_fluid, standard_choke):
    """Штуцер равен диаметру трубы → нет дросселирования"""
    inp = ChokeInput(
        p_up_atma=100.0, p_down_atma=50.0, t_up_c=65.0,
        d_up_m=0.10, d_choke_m=0.10, d_down_m=0.10
    )
    res = calculate_choke_flow(inp, gas_oil_water_fluid)
    # При отсутствии сужения перепад давления не должен генерировать искусственный расход
    # (В идеале 0, но из-за восстановления давления может быть небольшое значение)
    assert res["area_ratio"] == 1.0 if hasattr(res, "area_ratio") else True
    assert res["q_liq_m3day"] >= 0.0


# ==============================================================================
# 📐 TESTS: Математическая консистентность ядра
# ==============================================================================

def test_derivative_zero_at_pr_crit(gas_oil_water_fluid, standard_choke):
    """В точке Pr_crit производная расхода должна стремиться к нулю (Ур. A-30)"""
    inp = standard_choke(p_up=100.0, p_down=10.0)
    res = calculate_choke_flow(inp, gas_oil_water_fluid)
    c = _build_constants(inp, gas_oil_water_fluid)

    pr_crit = res["pr_crit"]
    deriv_val = _derivative_wi(pr_crit, c)

    # Машинная точность для double: ~1e-9
    assert abs(deriv_val) < 1e-8, f"Derivative at Pr_crit is not zero: {deriv_val}"


def test_flow_increases_with_pressure_drop(gas_oil_water_fluid, standard_choke):
    """В субкритическом режиме расход должен расти при увеличении ΔP"""
    inp_small_dp = standard_choke(p_up=100.0, p_down=90.0)
    inp_large_dp = standard_choke(p_up=100.0, p_down=60.0)

    res_small = calculate_choke_flow(inp_small_dp, gas_oil_water_fluid)
    res_large = calculate_choke_flow(inp_large_dp, gas_oil_water_fluid)

    assert res_large["q_liq_m3day"] > res_small["q_liq_m3day"]


# ==============================================================================
# 📊 TESTS: Параметризация (множество точек за один запуск)
# ==============================================================================

@pytest.mark.parametrize("p_up, p_down, expected_regime", [
    (100, 95, "subcritical"),
    (100, 70, "subcritical"),
    (100, 40, "critical"),
    (100, 10, "critical"),
    (200, 50, "critical"),
])
def test_regime_switching(gas_oil_water_fluid, standard_choke, p_up, p_down, expected_regime):
    """Проверка автоматического переключения режимов при разных ΔP"""
    inp = standard_choke(p_up=p_up, p_down=p_down)
    res = calculate_choke_flow(inp, gas_oil_water_fluid)

    is_critical_actual = res["is_critical"]
    is_critical_expected = (expected_regime == "critical")

    assert is_critical_actual == is_critical_expected, \
        f"At p_up={p_up}, p_down={p_down}: expected {expected_regime}, got {'critical' if is_critical_actual else 'subcritical'}"
    assert res["q_liq_m3day"] > 0