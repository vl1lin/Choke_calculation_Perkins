"""
characteristics.py
Класс для построения характеристик штуцера по методике Перкинса.
Отвечает за генерацию кривых "давление ↔ дебит" в обоих режимах.
"""

from dataclasses import dataclass
from typing import List, Optional
import numpy as np
from scipy.optimize import brentq

from choke import (FluidProps, ChokeInput, calculate_choke_flow)


@dataclass(frozen=True)
class ChokeCurvePoint:
    """Одна точка на характеристике штуцера."""
    q_liq_m3day: float  # Дебит жидкости, м³/сут
    p_in_atma: float  # Давление на входе, атм
    p_out_atma: float  # Давление на выходе, атм
    is_critical: bool  # Режим течения в этой точке
    pr_used: float  # Фактическое отношение давлений
    w_actual_kgsec: float  # Массовый расход, кг/с


@dataclass
class ChokeCurve:
    """Полная характеристика штуцера (набор точек + метаданные)."""
    points: List[ChokeCurvePoint]
    q_critical_m3day: Optional[float] = None  # Дебит в точке перехода в критический режим
    p_in_critical_atma: Optional[float] = None  # Входное давление в критической точке
    p_out_critical_atma: Optional[float] = None  # Выходное давление в критической точке
    description: str = ""

    def to_arrays(self) -> dict:
        """Конвертирует в словари массивов для удобного построения графиков."""
        if not self.points:
            return {}
        return {
            "q_liq": [p.q_liq_m3day for p in self.points],
            "p_in": [p.p_in_atma for p in self.points],
            "p_out": [p.p_out_atma for p in self.points],
            "is_critical": [p.is_critical for p in self.points],
            "pr_used": [p.pr_used for p in self.points]
        }


@dataclass(frozen=True)
class ChokeGeometry:
    d_up_m: float
    d_choke_m: float
    d_down_m: float
    t_up_c: float
    k_discharge: float
    calibr_fr: float


class ChokeCharacteristics:
    """
    Генератор характеристик штуцера.

    Поддерживает два типа кривых:
    1. "Inlet curve": p_in = f(Q) при фиксированном p_out
    2. "Outlet curve": p_out = f(Q) при фиксированном p_in

    Использует бинарный поиск для обращения функции calculate_choke_flow.
    """

    def __init__(self, base_props: FluidProps, base_geometry: ChokeGeometry):
        """
        Инициализация.

        :param base_props: PVT-свойства флюида (фиксированные для всей кривой)
        :param base_geometry: Класс - структура данных с геометрией
        """
        self.base_props = base_props
        self.base_geom = base_geometry

    def _make_input(self, p_in: float, p_out: float) -> ChokeInput:
        """Создаёт ChokeInput из базовой геометрии и заданных давлений."""
        return ChokeInput(
            p_up_atma=p_in,
            p_down_atma=p_out,
            t_up_c=self.base_geom.t_up_c,
            d_up_m=self.base_geom.d_up_m,
            d_choke_m=self.base_geom.d_choke_m,
            d_down_m=self.base_geom.d_down_m,
            k_discharge=self.base_geom.k_discharge if bool(self.base_geom.k_discharge) else 0.826,
            calibr_fr=self.base_geom.calibr_fr if bool(self.base_geom.calibr_fr) else 1.0
        )

    def _calc_flow_for_pressures(self, p_in: float, p_out: float) -> dict:
        """Обёртка над calculate_choke_flow"""
        return calculate_choke_flow(
            self._make_input(p_in, p_out),
            self.base_props
        )

    def _find_pressure_for_flow(
            self,
            target_q: float,
            fixed_pressure: float,
            variable_is_inlet: bool,
            p_min: float,
            p_max: float,
            tol: float = 0.01  # Точность по давлению, атм
    ) -> float:
        """
        Находит давление, при котором дебит равен target_q.

        :param target_q: Целевой дебит жидкости, м³/сут
        :param fixed_pressure: Фиксированное давление (входное или выходное)
        :param variable_is_inlet: Если True — ищем p_in, иначе — p_out
        :param p_min, p_max: Границы поиска давления, атм
        :return: Найденное давление, атм
        """

        def objective(p_var: float) -> float:
            """Разница между целевым и расчётным дебитом."""
            if variable_is_inlet:
                res = self._calc_flow_for_pressures(p_var, fixed_pressure)
            else:
                res = self._calc_flow_for_pressures(fixed_pressure, p_var)
            return res["q_liq_m3day"] - target_q

        # Проверка границ: функция должна менять знак
        try:
            root = brentq(
                objective,
                p_min, p_max,
                xtol=tol,
                maxiter=50
            )
            return root[0]

        except ValueError:
            # Если корень не найден (например, дебит выше критического)
            # Возвращаем границу, где дебит ближе к целевому
            q_min = objective(p_min) + target_q
            q_max = objective(p_max) + target_q
            if abs(q_min - target_q) < abs(q_max - target_q):
                return p_min
            return p_max

    def generate_inlet_curve(
            self,
            p_out_fixed: float,
            q_min: float,
            q_max: float,
            n_points: int = 50
    ) -> ChokeCurve:
        """
        Строит кривую "входное давление ↔ дебит" при фиксированном выходном.

        :param p_out_fixed: Фиксированное давление на выходе, атм
        :param q_min: Минимальный дебит, нижняя граница диапазон
        :param q_max: верхняя граница диапазона, м3 / сут
        :param n_points: Количество точек на кривой
        :return: Объект ChokeCurve с данными
        """
        points = []
        q_values = np.linspace(q_min, q_max, n_points)

        # Оценочные границы для поиска p_in: [p_out + 0.1, p_out * 10]
        p_in_min = max(p_out_fixed + 0.1, 1.0)
        p_in_max = p_out_fixed * 10 + 100

        q_critical = None

        for q_target in q_values:
            p_in_found = self._find_pressure_for_flow(
                target_q=q_target,
                fixed_pressure=p_out_fixed,
                variable_is_inlet=True,
                p_min=p_in_min,
                p_max=p_in_max
            )

            res = self._calc_flow_for_pressures(p_in_found, p_out_fixed)

            point = ChokeCurvePoint(
                q_liq_m3day=q_target,
                p_in_atma=p_in_found,
                p_out_atma=p_out_fixed,
                is_critical=res["is_critical"],
                pr_used=res["pr_used"],
                w_actual_kgsec=res["w_actual_kgsec"]
            )
            points.append(point)

            # Запоминаем первую точку перехода в критический режим
            if res["is_critical"] and q_critical is None:
                q_critical = q_target

        return ChokeCurve(
            points=points,
            q_critical_m3day=q_critical,
            p_out_critical_atma=p_out_fixed,
            description=f"Inlet curve: p_out={p_out_fixed} атм"
        )

    def generate_outlet_curve(
            self,
            p_in_fixed: float,
            q_min: float,
            q_max: float,
            n_points: int = 50
    ) -> ChokeCurve:
        """
        Строит кривую "выходное давление ↔ дебит" при фиксированном входном.

        :param p_in_fixed: Фиксированное давление на входе, атм
        :param q_min: Минимальный дебит, нижняя граница диапазона
        :param q_max: Диапазон дебитов, м³/сут
        :param n_points: Количество точек на кривой
        :return: Объект ChokeCurve с данными
        """
        points = []
        q_values = np.linspace(q_min, q_max, n_points)

        # Границы для p_out: [0.1 атм, p_in - 0.1]
        p_out_min = 0.1
        p_out_max = p_in_fixed - 0.1

        q_critical = None

        for q_target in q_values:
            p_out_found = self._find_pressure_for_flow(
                target_q=q_target,
                fixed_pressure=p_in_fixed,
                variable_is_inlet=False,
                p_min=p_out_min,
                p_max=p_out_max
            )

            res = self._calc_flow_for_pressures(p_in_fixed, p_out_found)

            point = ChokeCurvePoint(
                q_liq_m3day=q_target,
                p_in_atma=p_in_fixed,
                p_out_atma=p_out_found,
                is_critical=res["is_critical"],
                pr_used=res["pr_used"],
                w_actual_kgsec=res["w_actual_kgsec"]
            )
            points.append(point)

            if res["is_critical"] and q_critical is None:
                q_critical = q_target

        return ChokeCurve(
            points=points,
            q_critical_m3day=q_critical,
            p_in_critical_atma=p_in_fixed,
            description=f"Outlet curve: p_in={p_in_fixed} атм"
        )

    def get_critical_flow_rate(
            self,
            p_in: float,
            p_out: float
    ) -> dict:
        """
        Быстрый расчёт критического дебита для заданных давлений.

        :return: Словарь с параметрами в критической точке
        """
        res = self._calc_flow_for_pressures(p_in, p_out)
        return {
            "q_liq_critical_m3day": res["q_liq_m3day"] if res["is_critical"] else None,
            "pr_crit": res["pr_crit"],
            "w_critical_kgsec": res["w_actual_kgsec"] if res["is_critical"] else None,
            "is_achievable": res["is_critical"]
        }
