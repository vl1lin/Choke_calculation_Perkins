"""
Сравнение расчета дебита через штуцер: Unifloc VBA vs ufpy
Senior-level архитектура: единый конфиг, адаптеры, защита от типов, чистый вывод.
"""
import logging
from pathlib import Path
from typing import Any, Dict, Union
from pydantic import BaseModel, Field

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")


# ==========================================
# 1. ЕДИНАЯ КОНФИГУРАЦИЯ (Shared Input)
# ==========================================
class ChokeConfig(BaseModel):
    # PVT свойства
    gamma_gas: float = Field(0.75, description="Отн. плотность газа (по воздуху)")
    gamma_oil: float = Field(0.86, description="Отн. плотность нефти (по воде)")
    rsb_m3m3: float = Field(120.0, description="Газосодержание при насыщении, м³/м³")
    t_res_C: float = Field(90.0, description="Пластовая температура, °С")
    PVT_corr_set: int = Field(0, description="0=Standing, 1=McCain")

    # Параметры потока
    q_liq_sm3day: float = Field(150.0, description="Дебит жидкости, ст. м³/сут")
    fw_perc: float = Field(30.0, description="Обводненность, %")
    rp_m3m3: float = Field(80.0, description="Газовый фактор, ст. м³/м³")

    # Параметры штуцера
    d_choke_mm: float = Field(12.0, description="Эффективный диаметр штуцера, мм")
    d_pipe_mm: float = Field(72.0, description="Диаметр трубы, мм")
    calibr: float = Field(1.0, description="Калибровочный множитель")
    CDischarge: float = Field(0.826, description="Коэффициент расхода")

    # Условия расчета
    p_in_atma: float = Field(85.0, description="Давление на входе, атм (абс.)")
    p_out_atma: float = Field(45.0, description="Давление на выходе, атм (абс.)")
    t_choke_C: float = Field(65.0, description="Температура в штуцере, °С")


# ==========================================
# 2. АДАПТЕР: Unifloc VBA API
# ==========================================
def calc_unifloc(cfg: ChokeConfig, addin_path: str) -> float:
    from python_api import API

    if not Path(addin_path).exists():
        raise FileNotFoundError(f"Надстройка не найдена: {addin_path}")

    api = API(addin_path)

    # Генерация JSON-строк
    pvt_json = api.encode_PVT(
        gamma_gas=cfg.gamma_gas, gamma_oil=cfg.gamma_oil,
        rsb_m3m3=cfg.rsb_m3m3, t_res_C=cfg.t_res_C,
        PVT_corr_set=cfg.PVT_corr_set
    )
    feed_json = api.encode_feed(
        q_liq_sm3day=cfg.q_liq_sm3day, fw_perc=cfg.fw_perc,
        rp_m3m3=cfg.rp_m3m3, fluid=pvt_json
    )
    choke_json = api.encode_choke(
        d_choke_mm=cfg.d_choke_mm, d_pipe_mm=cfg.d_pipe_mm,
        calibr=cfg.calibr, CDischarge=cfg.CDischarge
    )

    # Вызов расчета
    raw = api.MF_choke_q_sm3day(
        choke_json=choke_json, feed_json=feed_json,
        p_in_atma=cfg.p_in_atma, p_out_atma=cfg.p_out_atma,
        t_choke_C=cfg.t_choke_C
    )

    # Безопасный парсинг результата
    decoded = api.decode_json(raw)
    if isinstance(decoded, dict):
        return decoded.get("q_liq_sm3day", decoded.get("q", 0.0))
    if isinstance(decoded, (int, float)):
        return float(decoded)
    if isinstance(decoded, (list, tuple)) and decoded:
        return float(decoded[0])
    raise ValueError(f"Неизвестный формат ответа Unifloc: {type(decoded)}")


# ==========================================
# 3. АДАПТЕР: ufpy
# ==========================================
import inspect
import logging

def calc_ufpy(cfg: ChokeConfig) -> float:
    """Расчет дебита через штуцер с использованием ufpy (Perkins model)."""
    try:
        from ufpy.pvt import PVT
        from ufpy.choke import Choke

        # 1. Инициализация PVT (имена взяты из официального README ufpy)
        pvt = PVT(
            gamma_o=cfg.gamma_oil,      # в ufpy: gamma_o
            gamma_g=cfg.gamma_gas,      # в ufpy: gamma_g
            rsb_m3m3=cfg.rsb_m3m3,
            model=cfg.PVT_corr_set      # 0=Standing, 1=McCain
        )

        # 2. Инициализация штуцера
        choke = Choke(
            d_choke_mm=cfg.d_choke_mm,
            d_pipe_mm=cfg.d_pipe_mm,    # может быть d_up_m/d_down_m, проверим при ошибке
            Cd=cfg.CDischarge,          # может быть k
            calibr=cfg.calibr           # может быть calibr_fr
        )

        # 3. Расчет (точное имя метода из вашего лога)
        res = choke.calc_choke_q_liq_sm3day(
            p_in_atma=cfg.p_in_atma,
            p_out_atma=cfg.p_out_atma,
            t_C=cfg.t_choke_C,
            fluid=pvt,                  # ufpy ожидает аргумент fluid
            fw_perc=cfg.fw_perc,
            rp_m3m3=cfg.rp_m3m3
        )

        return _extract_flow_rate(res)

    except TypeError as e:
        # 🛡️ АВТО-ДИАГНОСТИКА: если имена параметров неверны, выводим точные сигнатуры
        from ufpy.pvt import PVT
        from ufpy.choke import Choke
        logging.error("❌ Ошибка параметров ufpy. Ниже точные сигнатуры для ручной правки:")
        logging.error(f"🔹 PVT.__init__              -> {inspect.signature(PVT.__init__)}")
        logging.error(f"🔹 Choke.__init__             -> {inspect.signature(Choke.__init__)}")
        logging.error(f"🔹 calc_choke_q_liq_sm3day    -> {inspect.signature(Choke.calc_choke_q_liq_sm3day)}")
        raise
    except ImportError as e:
        raise RuntimeError("❌ Модуль ufpy не установлен. Выполните: pip install ufpy") from e
    except Exception as e:
        logging.error(f"⚠️ Критическая ошибка при вызове ufpy: {e}")
        raise


def _extract_flow_rate(res: Any) -> float:
    """Универсальный парсер результата ufpy."""
    if isinstance(res, (int, float)):
        return float(res)
    if isinstance(res, dict):
        return res.get("q_liq_sm3day", res.get("q", res.get("flow_rate", 0.0)))
    # ufpy часто возвращает dataclass или pydantic-model
    for attr in ("q_liq_sm3day", "q", "flow_rate", "q_sm3day", "value"):
        if hasattr(res, attr):
            val = getattr(res, attr)
            return float(val) if isinstance(val, (int, float)) else float(val[0] if isinstance(val, (list, tuple)) else val)
    raise ValueError(f"Не удалось извлечь дебит из результата ufpy: {type(res)} | {repr(res)}")

# ==========================================
# 4. СРАВНЕНИЕ И ВЫВОД
# ==========================================
def run_comparison(addin_path: str):
    cfg = ChokeConfig()

    logging.info("🔍 Запуск сравнения методов расчета штуцера...")
    logging.info(f"Входные данные: ΔP={cfg.p_in_atma - cfg.p_out_atma:.0f} атм, "
                 f"d_choke={cfg.d_choke_mm} мм, Q_liq={cfg.q_liq_sm3day} м³/сут")

    # 1. Unifloc
    try:
        q_unifloc = calc_unifloc(cfg, addin_path)
        logging.info(f"✅ Unifloc VBA : {q_unifloc:.4f} м³/сут")
    except Exception as e:
        logging.error(f"❌ Unifloc упал: {e}")
        return

    # 2. ufpy
    try:
        q_ufpy = calc_ufpy(cfg)
        logging.info(f"✅ ufpy model  : {q_ufpy:.4f} м³/сут")
    except Exception as e:
        logging.error(f"❌ ufpy упал: {e}")
        return

    # 3. Метрики расхождения
    if q_unifloc != 0:
        abs_diff = q_ufpy - q_unifloc
        rel_diff = abs_diff / q_unifloc * 100

        print("\n" + "=" * 50)
        print("📊 РЕЗУЛЬТАТЫ СРАВНЕНИЯ")
        print("=" * 50)
        print(f"{'Модель':<15} | {'Дебит (м³/сут)':<15} | {'Δ (абс.)':<12} | {'Δ (%)':<8}")
        print("-" * 50)
        print(f"{'Unifloc VBA':<15} | {q_unifloc:<15.4f} | {'---':<12} | {'---':<8}")
        print(f"{'ufpy':<15} | {q_ufpy:<15.4f} | {abs_diff:<+12.4f} | {rel_diff:<+8.2f}")
        print("=" * 50)

        if abs(rel_diff) < 1.0:
            logging.info("🟢 Расхождение < 1%. Модели согласованы.")
        elif abs(rel_diff) < 5.0:
            logging.warning("🟡 Расхождение 1-5%. Проверьте PVT-корреляции и Cd.")
        else:
            logging.error("🔴 Расхождение > 5%. Вероятна разница в физических моделях или единицах.")
    else:
        logging.warning("⚠️ Unifloc вернул 0. Сравнение невозможно.")


if __name__ == "__main__":
    # УКАЖИТЕ АБСОЛЮТНЫЙ ПУТЬ К .xlam
    UNIFLOC_ADDIN = r"C:\unifloc_vba-master/UniflocVBA_7.xlam"
    run_comparison(UNIFLOC_ADDIN)
