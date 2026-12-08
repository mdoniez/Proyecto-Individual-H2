module Cryoevap

# --------- Modules ---------

include("mesh/Mesh_module.jl")
using .Mesh_module
export Mesh, Mesh1D, field_average

include("thermo/thermophysical/Thermophysical.jl")
using .Thermophysical
export init_cp, init_k, init_rho_L, init_h_ig, init_dhvap

include("thermo/init/Antoine.jl")
export antoine, antoine_P

include("thermo/init/init_polyTv.jl")
export init_polyTv!

include("thermo/Thermo.jl")
using .Thermo
export Thermo

include("thermo/EOS/ideal_gas/IdealGas.jl")
using .IdealGasModel
export IdealGas, init_IdealGas

include("thermo/EOS/PR/PengRobinson.jl")
using .PengRobinsonModel
export PengRobinson, init_PengRobinson

include("thermo/mixture/Mixture.jl")
using .Mixture
export Mixture

include("tank/Tank_module.jl")
export Tank, solve_tank_dae!

include("tank/Init_Tank_module.jl")
export init_tank, set_simulation_properties!, set_heat_transfer_params!, set_ortho_para_params!

include("model/Q_utilities.jl")
export Q_VLI

include("model/vapour_1D.jl")
export vapour_model_1D

include("model/vapour_1D_isobaric.jl")
export vapour_model_1D_isobaric

include("model/liquid_1D.jl")
export liquid_model_1D

include("model/dae_system_LV_non_isobaric.jl")
export dae_nonisobaric

include("model/dae_system_LV_isobaric.jl")
export dae_isobaric

include("model/sensitivity.jl")
export sensitivity_BOR, sensitivity_variable

include("plots/Plots_module.jl")
export plot_volume, plot_P, plot_TL, plot_TV, plot_TV_adim, plot_mix, plot_BOG

function __init__()
    get!(ENV, "KMP_DUPLICATE_LIB_OK", "TRUE")
end

end
