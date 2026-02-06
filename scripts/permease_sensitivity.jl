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

model, reaction_isozymes = build_model()
gene_product_molar_masses, membrane_gids = enzyme_constraints!(model, reaction_isozymes)

# double permease kcats
for (rid, isos) in reaction_isozymes
    for (iid,iso) in isos
        startswith(rid, "PERM") || continue
        reaction_isozymes[rid][iid].kcat_forward *= 2
        reaction_isozymes[rid][iid].kcat_reverse *= 2
    end
end

# block ribose uptake 
model.reactions["EX_47013"].upper_bound = 0;

# set capacity 
capacity = [
    ("cytosol", [g for g in A.genes(model) if g ∉ membrane_gids], 200.0),
    ("membrane", membrane_gids, 130.0)
];

# function to solve ecfba with different reaction_isozymes riso
ecfba(m, reaction_isozymes) = enzyme_constrained_flux_balance_analysis(
    m;
    reaction_isozymes,
    gene_product_molar_masses,
    capacity,
    optimizer = HiGHS.Optimizer,
)

# solve ecfba
ec_sol = ecfba(model, reaction_isozymes)

# show atp producing reactions 
C.pretty(
    C.ifilter_leaves(ec_sol.fluxes) do ix, x
        abs(x) > 1e-5 && 
            haskey(model.reactions[string(last(ix))].stoichiometry,"CHEBI:30616") && 
            ((model.reactions[string(last(ix))].stoichiometry["CHEBI:30616"] > 0 && x > 1e-5) || 
            (model.reactions[string(last(ix))].stoichiometry["CHEBI:30616"] < 0 && x < -1e-5))
    end; 
    format_label = x -> (string(last(x)),A.reaction_name(model, string(last(x)))),
)

# pruning and re-solving 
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

pruned_sol = ecfba(pruned_model, pruned_riso)

# flux changes
delta_flux = Dict(
    r => (v, abs(ec_sol.fluxes[r]))
    for (r, v) in pruned_sol.fluxes
    if abs(abs(v) - abs(ec_sol.fluxes[r])) > 1e-5
)

# parameters 
parameter_values = Dict(
    Symbol(rid) => iso.kcat_forward
    for (rid, isos) in pruned_riso
    for (iso_id, iso) in isos
    if ec_sol.isozyme_forward_amounts[rid][iso_id] > 1e-8 ||
       ec_sol.isozyme_reverse_amounts[rid][iso_id] > 1e-8
)

parameters = collect(keys(parameter_values))

# parameter isozymes
rid_pid = Dict(rid => Ex(Symbol(rid)) for rid in keys(pruned_riso))

parameter_isozymes = Dict(
    rid => Dict(
        iso_id => X.IsozymeT{Ex}(
            gene_product_stoichiometry = iso.gene_product_stoichiometry,
            kcat_forward = rid_pid[rid],
            kcat_reverse = nothing,
        )
        for (iso_id, iso) in isos
    )
    for (rid, isos) in pruned_riso
)

# differentiation 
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
