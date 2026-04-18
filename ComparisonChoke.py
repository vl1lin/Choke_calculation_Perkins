import matplotlib.pyplot as plt
from my_choke import FluidProps
from choke_plot import ChokeCharacteristics, ChokeGeometry


fluid = FluidProps(
        fm_gas_fr=0.20, fm_oil_fr=0.70, fm_wat_fr=0.10,
        rho_gas=12.5, rho_oil=820.0, rho_wat=1020.0,
        cv_gas=780.0, cv_oil=2100.0, cv_wat=4180.0,
        heat_capacity_ratio_gas=1.28, polytropic_exponent=1.18
    )

geometry = ChokeGeometry(
        d_up_m=0.10,
        d_choke_m=0.008,  # 8 мм штуцер
        d_down_m=0.10,
        t_up_c=65.0,
        k_discharge=0.826,
        calibr_fr=1.0
    )

