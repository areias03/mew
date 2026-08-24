use mew::sbml::read_sbml;
use mew::traits::BiologicalModel;

fn main() {
    let path = std::env::args().nth(1).expect("usage: inspect <model.xml>");
    let model = read_sbml(&path).expect("should parse");
    println!("id                 {:?}", model.id);
    println!("compartments       {}", model.compartments.len());
    println!("species            {}", model.species.len());
    println!("reactions          {}", model.reactions.len());
    println!("gene products      {}", model.gene_products.len());
    println!("parameters         {}", model.parameters.len());
    println!("objective dir      {:?}", model.objective_direction);
    for (reaction, coefficient) in model.objective() {
        println!("objective          {} x{}", reaction.id, coefficient);
    }
    let with_bounds = model
        .reactions
        .iter()
        .filter(|r| r.lower_bound.is_some() && r.upper_bound.is_some())
        .count();
    println!("reactions w/ bounds {with_bounds}");
    let with_gpr = model
        .reactions
        .iter()
        .filter(|r| r.gene_association.is_some())
        .count();
    println!("reactions w/ GPR   {with_gpr}");
    let annotated_species = model
        .species
        .iter()
        .filter(|s| !s.annotations.is_empty())
        .count();
    let annotated_reactions = model
        .reactions
        .iter()
        .filter(|r| !r.annotations.is_empty())
        .count();
    println!("annotated species  {annotated_species}");
    println!("annotated rxns     {annotated_reactions}");
    let with_formula = model.species.iter().filter(|s| s.formula.is_some()).count();
    println!("species w/ formula {with_formula}");

    for id in [
        "R_ATPM",
        "R_EX_glc__D_e",
        "R_BIOMASS_Ecoli_core_w_GAM",
        "R_PGI",
        "R_GLCpts",
    ] {
        if let Some(r) = model.get_reaction_by_id(id) {
            println!("\n{id}");
            println!("  bounds     {:?}", r.bounds());
            println!("  reversible {}", r.reversible);
            println!("  obj coeff  {}", r.objective_coefficient);
            println!("  genes      {:?}", r.genes());
            println!("  annots     {:?}", r.annotations);
        }
    }
    if let Some(s) = model.get_species_by_id("M_g6p_c") {
        println!(
            "\nM_g6p_c charge={:?} formula={:?} annots={}",
            s.charge,
            s.formula,
            s.annotations.len()
        );
        println!(
            "  first annots {:?}",
            &s.annotations.iter().take(3).collect::<Vec<_>>()
        );
    }
}
