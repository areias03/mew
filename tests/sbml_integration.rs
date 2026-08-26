use mew::model::{Gpr, ObjectiveDirection};
use mew::sbml::{read_sbml, write_sbml_string};
use mew::traits::BiologicalModel;

#[test]
fn parses_ecoli_core_sbml_fixture() {
    let model = read_sbml("tests/fixtures/ecoli_core.xml").expect("fixture should parse");

    assert_eq!(model.id.as_deref(), Some("ecoli_core"));
    assert_eq!(model.name.as_deref(), Some("E. coli core model"));
    assert_eq!(model.compartments.len(), 2);
    assert_eq!(model.species.len(), 7);
    assert_eq!(model.reactions.len(), 3);

    assert!(model.get_species_by_id("glc__D_e").is_some());
    assert!(model.get_species_by_id("g6p_c").is_some());
    assert!(model.get_reaction_by_id("GLCpts").is_some());
    assert!(model.get_reaction_by_id("PGI").is_some());

    let glcpts = model
        .get_reaction_by_id("GLCpts")
        .expect("GLCpts should exist");
    assert_eq!(glcpts.reactants.len(), 2);
    assert_eq!(glcpts.products.len(), 3);
    assert!(!glcpts.reversible);
}

#[test]
fn a_model_without_fbc_falls_back_to_reversibility_bounds() {
    let model = read_sbml("tests/fixtures/ecoli_core.xml").expect("fixture should parse");

    let glcpts = model.get_reaction_by_id("GLCpts").unwrap();
    assert_eq!(glcpts.lower_bound, None);
    assert_eq!(glcpts.bounds(), (0.0, 1000.0));

    let pgi = model.get_reaction_by_id("PGI").unwrap();
    assert_eq!(pgi.bounds(), (-1000.0, 1000.0));

    assert!(model.objective().is_empty());
    assert!(model.gene_products.is_empty());
}

#[test]
fn parses_fbc_flux_bounds_through_parameter_references() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    // The uptake bound is a reaction-specific parameter, not a shared default.
    let exchange = model.get_reaction_by_id("EX_glc__D_e").unwrap();
    assert_eq!(exchange.bounds(), (-10.0, 1000.0));

    let glcpts = model.get_reaction_by_id("GLCpts").unwrap();
    assert_eq!(glcpts.bounds(), (0.0, 1000.0));

    let pgi = model.get_reaction_by_id("PGI").unwrap();
    assert_eq!(pgi.bounds(), (-1000.0, 1000.0));
}

#[test]
fn parses_the_active_objective_not_merely_the_first() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    // The fixture declares `obj_alt` (minimize PGI) first, but marks `obj` active.
    assert_eq!(model.objective_direction, ObjectiveDirection::Maximize);

    let objective = model.objective();
    assert_eq!(objective.len(), 1);
    assert_eq!(objective[0].0.id, "BIOMASS");
    assert_eq!(objective[0].1, 1.0);

    assert_eq!(
        model
            .get_reaction_by_id("PGI")
            .unwrap()
            .objective_coefficient,
        0.0
    );
}

#[test]
fn parses_nested_gene_product_associations() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    // GLCpts is `(b2417 and b1101) or b2415` — one complex, one isozyme.
    let glcpts = model.get_reaction_by_id("GLCpts").unwrap();
    assert_eq!(
        glcpts.gene_association,
        Some(Gpr::Or(vec![
            Gpr::And(vec![
                Gpr::Gene("G_b2417".to_string()),
                Gpr::Gene("G_b1101".to_string()),
            ]),
            Gpr::Gene("G_b2415".to_string()),
        ]))
    );
    assert_eq!(glcpts.genes(), vec!["G_b2417", "G_b1101", "G_b2415"]);

    // A bare geneProductRef with no boolean wrapper is a valid association.
    let pgi = model.get_reaction_by_id("PGI").unwrap();
    assert_eq!(pgi.gene_association, Some(Gpr::Gene("G_b4025".to_string())));

    // A reaction with no association keeps `None`, distinct from an empty GPR.
    assert_eq!(
        model
            .get_reaction_by_id("BIOMASS")
            .unwrap()
            .gene_association,
        None
    );
}

#[test]
fn parses_gene_products() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    assert_eq!(model.gene_products.len(), 4);
    let crr = model.get_gene_product_by_id("G_b2417").unwrap();
    assert_eq!(crr.label.as_deref(), Some("b2417"));
    assert_eq!(crr.name.as_deref(), Some("crr"));

    assert_eq!(
        model.list_of_genes(),
        vec!["G_b2417", "G_b1101", "G_b2415", "G_b4025"]
    );
}

#[test]
fn parses_species_charge_and_formula() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    let g6p = model.get_species_by_id("g6p_c").unwrap();
    assert_eq!(g6p.charge, Some(-2));
    assert_eq!(g6p.formula.as_deref(), Some("C6H11O9P"));

    let glucose = model.get_species_by_id("glc__D_e").unwrap();
    assert_eq!(glucose.charge, Some(0));
    assert_eq!(glucose.formula.as_deref(), Some("C6H12O6"));
}

#[test]
fn captures_identity_annotations_but_not_other_qualifiers() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    // `bqbiol:is` is identity and usable for cross-referencing; `bqbiol:isPartOf`
    // points at a pathway and must not be mistaken for the metabolite's own id.
    let glucose = model.get_species_by_id("glc__D_e").unwrap();
    assert_eq!(
        glucose.annotations,
        vec![
            ("bigg.metabolite".to_string(), "glc__D".to_string()),
            ("kegg.compound".to_string(), "C00031".to_string()),
            ("chebi".to_string(), "CHEBI:17234".to_string()),
        ]
    );

    let glcpts = model.get_reaction_by_id("GLCpts").unwrap();
    assert_eq!(
        glcpts.annotations,
        vec![("bigg.reaction".to_string(), "GLCpts".to_string())]
    );

    // Species without an annotation block stay empty rather than inheriting one.
    assert!(
        model
            .get_species_by_id("g6p_c")
            .unwrap()
            .annotations
            .is_empty()
    );
}

/// The Phase 0 exit criterion: a model must survive a write/read cycle with its
/// FBC intact, because momm consumes the re-read model, not the original.
#[test]
fn round_trips_fbc_through_write_and_read() {
    let original = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");

    let path = std::env::temp_dir().join("mew_roundtrip_ecoli_core_fbc.xml");
    let path = path.to_str().unwrap();
    std::fs::write(path, write_sbml_string(&original)).expect("should write");
    let reparsed = read_sbml(path).expect("written model should parse");

    assert_eq!(reparsed.id, original.id);
    assert_eq!(reparsed.name, original.name);
    assert_eq!(reparsed.compartments.len(), original.compartments.len());
    assert_eq!(reparsed.species.len(), original.species.len());
    assert_eq!(reparsed.reactions.len(), original.reactions.len());
    assert_eq!(reparsed.gene_products.len(), original.gene_products.len());
    assert_eq!(reparsed.objective_direction, original.objective_direction);

    for reaction in &original.reactions {
        let other = reparsed
            .get_reaction_by_id(&reaction.id)
            .unwrap_or_else(|| panic!("{} should survive the round trip", reaction.id));
        assert_eq!(other.bounds(), reaction.bounds(), "{} bounds", reaction.id);
        assert_eq!(
            other.objective_coefficient, reaction.objective_coefficient,
            "{} objective coefficient",
            reaction.id
        );
        assert_eq!(
            other.gene_association, reaction.gene_association,
            "{} GPR",
            reaction.id
        );
        assert_eq!(other.reversible, reaction.reversible, "{}", reaction.id);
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
        assert_eq!(other.compartment, species.compartment, "{}", species.id);
    }

    std::fs::remove_file(path).ok();
}

/// Writing is deterministic: momm depends on byte-stable model artefacts.
#[test]
fn writing_is_byte_stable_across_calls() {
    let model = read_sbml("tests/fixtures/ecoli_core_fbc.xml").expect("fixture should parse");
    assert_eq!(write_sbml_string(&model), write_sbml_string(&model));
}
