function nice_xticklabel(model, r)
    rstr = string(r)

    # enzyme / non-reaction parameter
    if isnothing(tryparse(Int, rstr))
        return A.reaction_name(model, rstr)
    end

    rxn = model.reactions[rstr]
    ann = rxn.annotations

    # prefer BiGG ID if present
    if haskey(ann, "BiGG") && !isempty(ann["BiGG"])
        return "$rstr: $(ann["BiGG"][1])"
    end

    # fallback: short reaction name
    name = A.reaction_name(model, rstr)
    if isnothing(name)
        return "" 
    else
        return length(name) > 15 ? rstr : "$rstr: $name"
    end
end
