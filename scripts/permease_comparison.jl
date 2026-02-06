using StaphylococcusAureus
using COBREXA, AbstractFBCModels
using JSONFBCModels, DataFrames
using HiGHS, CairoMakie, ColorSchemes, Latexify
import AbstractFBCModels as A
import AbstractFBCModels.CanonicalModel as CM
import DifferentiableMetabolism as D
import FastDifferentiation as F
import COBREXA as X
import ConstraintTrees as C

const Ex = F.Node
const flux_zero_tol = 1e-6
const gene_zero_tol = 1e-6

ecfba(m, reaction_isozymes) = enzyme_constrained_flux_balance_analysis( m; reaction_isozymes, gene_product_molar_masses, capacity, optimizer = HiGHS.Optimizer, )

function biomass_sensitivity_for_permease_kcat!(
    model,
    reaction_isozymes;
    permease_multiplier = 1.0,
)

    # scale permease kcats
    for (rid, isos) in reaction_isozymes
        startswith(rid, "PERM") || continue
        for iso in values(isos)
            iso.kcat_forward *= permease_multiplier
            iso.kcat_reverse *= permease_multiplier
        end
    end

    # block ribose uptake
    model.reactions["EX_47013"].upper_bound = 0

    # capacities
    gene_product_molar_masses, membrane_gids =
        enzyme_constraints!(model, reaction_isozymes)

    capacity = [
        ("cytosol", [g for g in A.genes(model) if g ∉ membrane_gids], 200.0),
        ("membrane", membrane_gids, 130.0),
    ]

    # solve EC-FBA
    ec_sol = ecfba(model, reaction_isozymes)

    # prune
    pruned_model, pruned_riso = D.prune_model(
        model,
        ec_sol.fluxes,
        ec_sol.gene_product_amounts,
        reaction_isozymes,
        ec_sol.isozyme_forward_amounts,
        ec_sol.isozyme_reverse_amounts,
        flux_zero_tol,
        gene_zero_tol,
    )

    # active parameters
    parameter_values = Dict(
        Symbol(rid) => iso.kcat_forward
        for (rid, isos) in pruned_riso
        for (iid, iso) in isos
        if ec_sol.isozyme_forward_amounts[rid][iid] > 1e-8 ||
           ec_sol.isozyme_reverse_amounts[rid][iid] > 1e-8
    )

    parameters = collect(keys(parameter_values))
    rid_pid = Dict(rid => Ex(Symbol(rid)) for rid in keys(pruned_riso))

    parameter_isozymes = Dict(
        rid => Dict(
            iid => X.IsozymeT{Ex}(
                gene_product_stoichiometry = iso.gene_product_stoichiometry,
                kcat_forward = rid_pid[rid],
                kcat_reverse = nothing,
            )
            for (iid, iso) in isos
        )
        for (rid, isos) in pruned_riso
    )

    # differentiation model
    pkm = X.enzyme_constrained_flux_balance_constraints(
        pruned_model;
        reaction_isozymes = parameter_isozymes,
        gene_product_molar_masses,
        capacity,
    )

    sol = D.optimized_values(
        pkm,
        parameter_values;
        objective = pkm.objective.value,
        optimizer = HiGHS.Optimizer,
    )

    kkt, vids = D.differentiate_prepare_kkt(
        pkm, pkm.objective.value, parameters
    )

    sens = D.differentiate_solution(
        kkt,
        sol.primal_values,
        sol.equality_dual_values,
        sol.inequality_dual_values,
        parameter_values;
        scale = true,
    )

    biomass_idx = findall(
        x -> first(x) == :fluxes && last(x) == :biomass,
        vids,
    )

    return (
        sensitivities = sens[biomass_idx, :][:],
        parameters = parameters,
        model = pruned_model,
    )
end

# baseline model
model, base_riso = build_model()
gene_product_molar_masses, membrane_gids = enzyme_constraints!(model,base_riso)
capacity = [
    ("cytosol", [g for g in A.genes(model) if g ∉ membrane_gids], 200.0),
    ("membrane", membrane_gids, 130.0)
];

# 60 / h
res_60 = biomass_sensitivity_for_permease_kcat!(
    deepcopy(model),
    deepcopy(base_riso);
    permease_multiplier = 1.0,
)

# 120 / h
res_120 = biomass_sensitivity_for_permease_kcat!(
    deepcopy(model),
    deepcopy(base_riso);
    permease_multiplier = 2.0,
)

sens_60 = Dict(string.(res_60.parameters) .=> res_60.sensitivities)
sens_120 = Dict(string.(res_120.parameters) .=> res_120.sensitivities)


# plotting 
inch = 96
pt = 4/3
cm = inch / 2.54

top60  = partialsortperm(res_60.sensitivities, 1:20; rev=true)
top120 = partialsortperm(res_120.sensitivities, 1:20; rev=true)

params = unique(vcat(
    string.(res_60.parameters[top60]),
    string.(res_120.parameters[top120]),
))


ys60  = get.(Ref(sens_60),  params, 0.0)
ys120 = get.(Ref(sens_120), params, 0.0)

maxsens = max.(ys60, ys120)
order   = sortperm(maxsens; rev = true)

order = order[1:min(20, length(order))]

params_s = params[order]
ys60_s   = ys60[order]
ys120_s  = ys120[order]

# labelling 
escher_model = change_reaction_names(pruned_model)

xticklabels = nice_xticklabel.(Ref(model), data.xs)



f = Figure(size = (900, 450));

ax = Axis(
    f[1,1],
    xlabel = "Reaction",
    ylabel = "Sensitivity of biomass",
    xticks = (1:length(params_s), params_s),
    xticklabelrotation = -π/3,
    xgridvisible = false,
    ygridvisible = false,
);

barplot!(
    ax,
    repeat(1:length(params_s), 2),
    vcat(ys60_s, ys120_s),
    dodge = vcat(
        fill(1, length(params_s)),
        fill(2, length(params_s)),
    ),
    color = vcat(
        fill(Makie.wong_colors()[2], length(params_s)),
        fill(Makie.wong_colors()[6], length(params_s)),
    ),
)

Legend(
    f[1,1],
    [
        PolyElement(color = Makie.wong_colors()[2]),
        PolyElement(color = Makie.wong_colors()[6]),
    ],
    ["60 / h", "120 / h"],
    tellwidth = false,
    tellheight = false,
    halign = :right,
    valign = :top,
)

f
