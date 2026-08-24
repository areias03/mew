//! Validation against a real BiGG model rather than a hand-written fixture.
//!
//! `e_coli_core` is the standard benchmark GEM. Its published dimensions and
//! several of its distinctive bound values are well known, which makes it a
//! ground truth a purpose-built fixture cannot be: a fixture only proves the
//! parser agrees with itself.

use mew::model::ObjectiveDirection;
use mew::sbml::{read_sbml, write_sbml_string};
use mew::traits::BiologicalModel;

const FIXTURE: &str = "tests/fixtures/e_coli_core_bigg.xml";

#[test]
fn matches_the_published_dimensions_of_e_coli_core() {
    let model = read_sbml(FIXTURE).expect("BiGG model should parse");

    assert_eq!(model.id.as_deref(), Some("e_coli_core"));
    assert_eq!(model.species.len(), 72);
    assert_eq!(model.reactions.len(), 95);
    assert_eq!(model.gene_products.len(), 137);
    assert_eq!(model.compartments.len(), 2);
}

#[test]
fn resolves_every_flux_bound_in_a_real_model() {
    let model = read_sbml(FIXTURE).expect("BiGG model should parse");

    // BiGG always writes both bounds, so none may be left unresolved. A silent
    // fallback here would look like a working parse while quietly changing the
    // feasible space.
    let unresolved: Vec<&str> = model
        .reactions
        .iter()
        .filter(|r| r.lower_bound.is_none() || r.upper_bound.is_none())
        .map(|r| r.id.as_str())
        .collect();
    assert!(unresolved.is_empty(), "unresolved bounds: {unresolved:?}");

    // ATP maintenance carries a non-default lower bound, so it proves bounds
    // come from the referenced parameter and not from a reversibility guess.
    let atpm = model.get_reaction_by_id("R_ATPM").unwrap();
    assert_eq!(atpm.bounds(), (8.39, 1000.0));

    // The glucose uptake limit that makes this model's growth rate reproducible.
    let uptake = model.get_reaction_by_id("R_EX_glc__D_e").unwrap();
    assert_eq!(uptake.bounds(), (-10.0, 1000.0));

    let pgi = model.get_reaction_by_id("R_PGI").unwrap();
    assert_eq!(pgi.bounds(), (-1000.0, 1000.0));
}

#[test]
fn finds_the_biomass_objective() {
    let model = read_sbml(FIXTURE).expect("BiGG model should parse");

    assert_eq!(model.objective_direction, ObjectiveDirection::Maximize);
    let objective = model.objective();
    assert_eq!(objective.len(), 1);
    assert_eq!(objective[0].0.id, "R_BIOMASS_Ecoli_core_w_GAM");
    assert_eq!(objective[0].1, 1.0);
}

#[test]
fn parses_real_gene_associations() {
    let model = read_sbml(FIXTURE).expect("BiGG model should parse");

    // Exchanges, biomass and ATPM have no genes; everything else should.
    let with_gpr = model
        .reactions
        .iter()
        .filter(|r| r.gene_association.is_some())
        .count();
    assert_eq!(with_gpr, 69);

    // A single-gene association.
    assert_eq!(
        model.get_reaction_by_id("R_PGI").unwrap().genes(),
        ["G_b4025"]
    );

    // The PTS system: a real nested and/or over eight genes.
    let glcpts = model.get_reaction_by_id("R_GLCpts").unwrap();
    assert_eq!(glcpts.genes().len(), 8);
    assert!(glcpts.genes().contains(&"G_b2417".to_string()));

    // Every gene named by a GPR must exist in listOfGeneProducts, or the
    // proteomics and transcriptomics layers would have nothing to bind to.
    for reaction in &model.reactions {
        for gene in reaction.genes() {
            assert!(
                model.get_gene_product_by_id(&gene).is_some(),
                "{} references undeclared gene {gene}",
                reaction.id
            );
        }
    }
}

#[test]
fn captures_cross_references_needed_for_omics_id_mapping() {
    let model = read_sbml(FIXTURE).expect("BiGG model should parse");

    // Every metabolite must carry a formula and at least one cross-reference,
    // since momm resolves external metabolomics identifiers through these.
    for species in &model.species {
        assert!(species.formula.is_some(), "{} has no formula", species.id);
        assert!(
            !species.annotations.is_empty(),
            "{} has no annotations",
            species.id
        );
    }

    let g6p = model.get_species_by_id("M_g6p_c").unwrap();
    assert_eq!(g6p.charge, Some(-2));
    assert_eq!(g6p.formula.as_deref(), Some("C6H11O9P"));
    assert!(
        g6p.annotations
            .contains(&("bigg.metabolite".to_string(), "g6p".to_string()))
    );
    assert!(
        g6p.annotations
            .contains(&("chebi".to_string(), "CHEBI:61548".to_string()))
    );

    // MetaNetX is momm's hub namespace, so it must survive parsing.
    assert!(model.species.iter().all(|s| {
        s.annotations
            .iter()
            .any(|(namespace, _)| namespace == "metanetx.chemical")
    }));
}

/// The Phase 0 exit criterion, on a real model: everything momm consumes must
/// survive a write and re-read.
#[test]
fn round_trips_a_real_bigg_model() {
    let original = read_sbml(FIXTURE).expect("BiGG model should parse");

    let path = std::env::temp_dir().join("mew_roundtrip_e_coli_core_bigg.xml");
    let path = path.to_str().unwrap();
    std::fs::write(path, write_sbml_string(&original)).expect("should write");
    let reparsed = read_sbml(path).expect("written model should parse");

    assert_eq!(reparsed.species.len(), original.species.len());
    assert_eq!(reparsed.reactions.len(), original.reactions.len());
    assert_eq!(reparsed.gene_products.len(), original.gene_products.len());
    assert_eq!(reparsed.objective_direction, original.objective_direction);

    for reaction in &original.reactions {
        let other = reparsed.get_reaction_by_id(&reaction.id).unwrap();
        assert_eq!(other.bounds(), reaction.bounds(), "{} bounds", reaction.id);
        assert_eq!(
            other.objective_coefficient, reaction.objective_coefficient,
            "{} objective",
            reaction.id
        );
        assert_eq!(
            other.gene_association, reaction.gene_association,
            "{} GPR",
            reaction.id
        );
        assert_eq!(
            other.annotations, reaction.annotations,
            "{} annotations",
            reaction.id
        );
        assert_eq!(
            other.reactants.len(),
            reaction.reactants.len(),
            "{} reactants",
            reaction.id
        );
        assert_eq!(
            other.products.len(),
            reaction.products.len(),
            "{} products",
            reaction.id
        );
    }

    for species in &original.species {
        let other = reparsed.get_species_by_id(&species.id).unwrap();
        assert_eq!(other.charge, species.charge, "{} charge", species.id);
        assert_eq!(other.formula, species.formula, "{} formula", species.id);
        assert_eq!(
            other.annotations, species.annotations,
            "{} annotations",
            species.id
        );
    }

    std::fs::remove_file(path).ok();
}
