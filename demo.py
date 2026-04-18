"""
demo_characteristics.py
Пример построения и визуализации характеристик штуцера.
"""

import matplotlib.pyplot as plt
from my_choke import FluidProps
from choke_plot import ChokeCharacteristics


def main():
    # 1. Задаём флюид и геометрию
    fluid = FluidProps(
        fm_gas_fr=0.20, fm_oil_fr=0.70, fm_wat_fr=0.10,
        rho_gas=12.5, rho_oil=820.0, rho_wat=1020.0,
        cv_gas=780.0, cv_oil=2100.0, cv_wat=4180.0,
        heat_capacity_ratio_gas=1.28, polytropic_exponent=1.18
    )

    geometry = {
        "d_up_m": 0.10,
        "d_choke_m": 0.008,  # 8 мм штуцер
        "d_down_m": 0.10,
        "t_up_c": 65.0,
        "k_discharge": 0.826
    }

    # 2. Создаём генератор характеристик
    cc = ChokeCharacteristics(fluid, geometry)

    # 3. Строим inlet-кривую: p_in = f(Q) при p_out = 30 атм
    print("🔄 Строим inlet-кривую...")
    inlet_curve = cc.generate_inlet_curve(
        p_out_fixed=30.0,
        q_min=10.0,
        q_max=250.0,
        n_points=40
    )

    # 4. Строим outlet-кривую: p_out = f(Q) при p_in = 100 атм
    print("🔄 Строим outlet-кривую...")
    outlet_curve = cc.generate_outlet_curve(
        p_in_fixed=100.0,
        q_min=10.0,
        q_max=250.0,
        n_points=40
    )

    # 5. Визуализация
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    # Inlet curve
    arr_in = inlet_curve.to_arrays()
    ax1.plot(arr_in["q_liq"], arr_in["p_in"], 'b-', label='p_in(Q)', linewidth=2)
    if inlet_curve.q_critical_m3day:
        ax1.axvline(
            x=inlet_curve.q_critical_m3day,
            color='red', linestyle='--',
            label=f'Critical Q ≈ {inlet_curve.q_critical_m3day:.1f} м³/сут'
        )
    ax1.set_xlabel("Дебит жидкости, м³/сут")
    ax1.set_ylabel("Давление на входе, атм")
    ax1.set_title(f"Характеристика штуцера: p_out = {30} атм")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    # Outlet curve
    arr_out = outlet_curve.to_arrays()
    ax2.plot(arr_out["q_liq"], arr_out["p_out"], 'g-', label='p_out(Q)', linewidth=2)
    if outlet_curve.q_critical_m3day:
        ax2.axvline(
            x=outlet_curve.q_critical_m3day,
            color='red', linestyle='--',
            label=f'Critical Q ≈ {outlet_curve.q_critical_m3day:.1f} м³/сут'
        )
    ax2.set_xlabel("Дебит жидкости, м³/сут")
    ax2.set_ylabel("Давление на выходе, атм")
    ax2.set_title(f"Характеристика штуцера: p_in = {100} атм")
    ax2.grid(True, alpha=0.3)
    ax2.legend()

    plt.tight_layout()
    plt.show()
    # plt.savefig("choke_characteristics.png", dpi=150)
    # print("✅ График сохранён: choke_characteristics.png")

    # 6. Вывод ключевых параметров
    print(f"\n📊 Ключевые параметры:")
    print(f"   Inlet curve: критический дебит = {inlet_curve.q_critical_m3day} м³/сут")
    print(f"   Outlet curve: критический дебит = {outlet_curve.q_critical_m3day} м³/сут")

    # Пример получения данных для Excel
    print(f"\n📤 Данные для экспорта (первые 5 точек inlet-кривой):")
    for i, pt in enumerate(inlet_curve.points[:5]):
        print(f"   {i + 1}. Q={pt.q_liq_m3day:.1f} м³/сут, "
              f"p_in={pt.p_in_atma:.2f} атм, "
              f"critical={pt.is_critical}")


if __name__ == "__main__":
    main()