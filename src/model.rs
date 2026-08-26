//! Core data structures for a metabolic model.
//!
//! These mirror SBML Level 3 core plus the Flux Balance Constraints (`fbc`)
//! package. FBC is what makes a model *simulatable* rather than merely
//! descriptive: [`Reaction`] carries flux bounds, an objective coefficient and a
//! gene-protein-reaction association, and [`Species`] carries charge and formula.

/// Direction of the active objective (`fbc:type` on `fbc:objective`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ObjectiveDirection {
    #[default]
    Maximize,
    Minimize,
}

/// A gene-protein-reaction association: a boolean expression over gene product ids.
///
/// Parsed from `fbc:geneProductAssociation`. Evaluation is deliberately *not*
/// provided here, because different consumers need different semirings over the
/// same tree: boolean for gene knockouts, `min`/`max` for homology evidence
/// scores, `min`/`sum` for expression mapping. The tree is the shared data; the
/// algebra belongs to the caller.
#[derive(Debug, Clone, PartialEq)]
pub enum Gpr {
    Gene(String),
    And(Vec<Gpr>),
    Or(Vec<Gpr>),
}

impl Gpr {
    /// Every gene product id referenced in the tree, in traversal order, deduplicated.
    pub fn genes(&self) -> Vec<String> {
        let mut out = Vec::new();
        self.collect_genes(&mut out);
        out.dedup();
        out
    }

    fn collect_genes(&self, out: &mut Vec<String>) {
        match self {
            Gpr::Gene(id) => {
                if !out.contains(id) {
                    out.push(id.clone());
                }
            }
            Gpr::And(children) | Gpr::Or(children) => {
                for child in children {
                    child.collect_genes(out);
                }
            }
        }
    }

    /// Rewrite every gene id through `f`, preserving the tree shape.
    ///
    /// Used when merging models into a community, where gene ids from different
    /// members must be namespaced so that two MAGs carrying the same locus tag do
    /// not collide.
    pub fn map_genes(&self, f: &impl Fn(&str) -> String) -> Gpr {
        match self {
            Gpr::Gene(id) => Gpr::Gene(f(id)),
            Gpr::And(children) => Gpr::And(children.iter().map(|c| c.map_genes(f)).collect()),
            Gpr::Or(children) => Gpr::Or(children.iter().map(|c| c.map_genes(f)).collect()),
        }
    }
}

/// A gene product (`fbc:geneProduct`).
#[derive(Debug, Clone, Default)]
pub struct GeneProduct {
    /// `fbc:id`, the id referenced by [`Gpr::Gene`].
    pub id: String,
    /// `fbc:label`, usually the locus tag.
    pub label: Option<String>,
    pub name: Option<String>,
    /// MIRIAM cross-references as `(namespace, id)` pairs.
    pub annotations: Vec<(String, String)>,
}

#[derive(Debug, Clone, Default)]
pub struct Compartment {
    pub id: String,
    pub name: Option<String>,
    pub size: Option<f64>,
    pub spatial_dimensions: Option<i32>,
}

#[derive(Debug, Clone, Default)]
pub struct Species {
    pub id: String,
    pub name: Option<String>,
    pub compartment: String,
    pub boundary_condition: bool,
    pub has_only_substance_units: bool,
    pub initial_concentration: Option<f64>,
    pub initial_amount: Option<f64>,
    /// `fbc:charge`.
    pub charge: Option<i32>,
    /// `fbc:chemicalFormula`.
    pub formula: Option<String>,
    /// MIRIAM cross-references as `(namespace, id)` pairs, e.g.
    /// `("bigg.metabolite", "g6p")`. Needed to map external omics identifiers
    /// onto model metabolites.
    pub annotations: Vec<(String, String)>,
}

#[derive(Debug, Clone, Default)]
pub struct Parameter {
    pub id: String,
    pub name: Option<String>,
    pub value: Option<f64>,
    pub constant: bool,
}

#[derive(Debug, Clone, Default)]
pub struct SpeciesReference {
    pub species: String,
    pub stoichiometry: Option<f64>,
    pub role: String, // "reactant", "product"
}

#[derive(Debug, Clone, Default)]
pub struct Reaction {
    pub id: String,
    pub name: Option<String>,
    pub reactants: Vec<SpeciesReference>,
    pub products: Vec<SpeciesReference>,
    pub reversible: bool,
    pub fast: bool,
    /// Resolved value of `fbc:lowerFluxBound`. `None` when the model declares no
    /// FBC bound; see [`Reaction::bounds`] for the fallback.
    pub lower_bound: Option<f64>,
    /// Resolved value of `fbc:upperFluxBound`.
    pub upper_bound: Option<f64>,
    /// Coefficient in the active objective; `0.0` for reactions outside it.
    pub objective_coefficient: f64,
    /// Parsed `fbc:geneProductAssociation`.
    pub gene_association: Option<Gpr>,
    /// MIRIAM cross-references as `(namespace, id)` pairs.
    pub annotations: Vec<(String, String)>,
}

/// Default flux bound magnitude used when a model declares no FBC bounds.
pub const DEFAULT_BOUND: f64 = 1000.0;

impl Reaction {
    /// Effective flux bounds.
    ///
    /// Falls back to the usual convention when FBC bounds are absent:
    /// `(-1000, 1000)` for a reversible reaction and `(0, 1000)` for an
    /// irreversible one. Bounds that *are* declared always win, including
    /// declared bounds that disagree with the `reversible` attribute — SBML
    /// treats `reversible` as advisory and the bounds as authoritative.
    pub fn bounds(&self) -> (f64, f64) {
        let lower = self
            .lower_bound
            .unwrap_or(if self.reversible { -DEFAULT_BOUND } else { 0.0 });
        let upper = self.upper_bound.unwrap_or(DEFAULT_BOUND);
        (lower, upper)
    }

    /// Gene product ids referenced by this reaction's GPR, empty if it has none.
    pub fn genes(&self) -> Vec<String> {
        self.gene_association
            .as_ref()
            .map(Gpr::genes)
            .unwrap_or_default()
    }
}

#[derive(Debug, Clone, Default)]
pub struct Model {
    pub id: Option<String>,
    pub name: Option<String>,
    pub compartments: Vec<Compartment>,
    pub species: Vec<Species>,
    pub parameters: Vec<Parameter>,
    pub reactions: Vec<Reaction>,
    /// `fbc:listOfGeneProducts`.
    pub gene_products: Vec<GeneProduct>,
    /// Direction of the active objective.
    pub objective_direction: ObjectiveDirection,
}

impl Model {
    pub fn new() -> Self {
        Model::default()
    }

    pub fn set_id(&mut self, id: &str) {
        self.id = Some(id.to_string());
    }

    pub fn set_name(&mut self, name: &str) {
        self.name = Some(name.to_string());
    }

    /// Reactions with a non-zero objective coefficient, paired with that coefficient.
    pub fn objective(&self) -> Vec<(&Reaction, f64)> {
        self.reactions
            .iter()
            .filter(|r| r.objective_coefficient != 0.0)
            .map(|r| (r, r.objective_coefficient))
            .collect()
    }
}

impl crate::traits::BiologicalModel for Model {
    fn list_of_species(&self) -> Vec<String> {
        self.species.iter().map(|s| s.id.clone()).collect()
    }

    fn list_of_reactions(&self) -> Vec<String> {
        self.reactions.iter().map(|r| r.id.clone()).collect()
    }

    fn list_of_compartments(&self) -> Vec<String> {
        self.compartments.iter().map(|c| c.id.clone()).collect()
    }

    fn list_of_genes(&self) -> Vec<String> {
        self.gene_products.iter().map(|g| g.id.clone()).collect()
    }

    fn get_species(&self) -> &Vec<Species> {
        &self.species
    }

    fn get_reactions(&self) -> &Vec<Reaction> {
        &self.reactions
    }

    fn get_compartments(&self) -> &Vec<Compartment> {
        &self.compartments
    }

    fn get_gene_products(&self) -> &Vec<GeneProduct> {
        &self.gene_products
    }

    fn get_species_by_id(&self, species_id: &str) -> Option<&Species> {
        self.species.iter().find(|s| s.id == species_id)
    }

    fn get_reaction_by_id(&self, reaction_id: &str) -> Option<&Reaction> {
        self.reactions.iter().find(|r| r.id == reaction_id)
    }

    fn get_gene_product_by_id(&self, gene_id: &str) -> Option<&GeneProduct> {
        self.gene_products.iter().find(|g| g.id == gene_id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::traits::*;

    #[test]
    fn test_model_creation() {
        let mut model = Model::new();
        model.set_id("test_model");
        model.set_name("Test Model");

        assert_eq!(model.id, Some("test_model".to_string()));
        assert_eq!(model.name, Some("Test Model".to_string()));
    }

    #[test]
    fn test_list_of_species() {
        let mut model = Model::new();
        model.species.push(Species {
            id: "s1".to_string(),
            name: Some("Species 1".to_string()),
            compartment: "c1".to_string(),
            initial_concentration: Some(1.0),
            ..Default::default()
        });
        model.species.push(Species {
            id: "s2".to_string(),
            name: Some("Species 2".to_string()),
            compartment: "c1".to_string(),
            initial_concentration: Some(2.0),
            ..Default::default()
        });

        let species_ids = model.list_of_species();
        assert_eq!(species_ids, vec!["s1".to_string(), "s2".to_string()]);
    }

    #[test]
    fn test_get_species_by_id() {
        let mut model = Model::new();
        model.species.push(Species {
            id: "s1".to_string(),
            name: Some("Species 1".to_string()),
            compartment: "c1".to_string(),
            initial_concentration: Some(1.0),
            ..Default::default()
        });

        let species = model.get_species_by_id("s1").unwrap();
        assert_eq!(species.id, "s1");
        assert_eq!(species.name, Some("Species 1".to_string()));
    }

    #[test]
    fn bounds_fall_back_to_reversibility_when_fbc_is_absent() {
        let irreversible = Reaction {
            id: "R1".to_string(),
            reversible: false,
            ..Default::default()
        };
        assert_eq!(irreversible.bounds(), (0.0, 1000.0));

        let reversible = Reaction {
            id: "R2".to_string(),
            reversible: true,
            ..Default::default()
        };
        assert_eq!(reversible.bounds(), (-1000.0, 1000.0));
    }

    #[test]
    fn declared_bounds_win_over_the_reversible_attribute() {
        // SBML treats `reversible` as advisory; a declared FBC bound is authoritative.
        let reaction = Reaction {
            id: "R1".to_string(),
            reversible: true,
            lower_bound: Some(0.0),
            upper_bound: Some(10.0),
            ..Default::default()
        };
        assert_eq!(reaction.bounds(), (0.0, 10.0));
    }

    #[test]
    fn gpr_collects_genes_without_duplicates() {
        // (g1 and g2) or (g1 and g3)
        let gpr = Gpr::Or(vec![
            Gpr::And(vec![
                Gpr::Gene("g1".to_string()),
                Gpr::Gene("g2".to_string()),
            ]),
            Gpr::And(vec![
                Gpr::Gene("g1".to_string()),
                Gpr::Gene("g3".to_string()),
            ]),
        ]);

        assert_eq!(gpr.genes(), vec!["g1", "g2", "g3"]);
    }

    #[test]
    fn gpr_map_genes_preserves_tree_shape() {
        let gpr = Gpr::Or(vec![
            Gpr::And(vec![
                Gpr::Gene("g1".to_string()),
                Gpr::Gene("g2".to_string()),
            ]),
            Gpr::Gene("g3".to_string()),
        ]);

        let renamed = gpr.map_genes(&|g| format!("{g}__ecoli"));

        assert_eq!(
            renamed,
            Gpr::Or(vec![
                Gpr::And(vec![
                    Gpr::Gene("g1__ecoli".to_string()),
                    Gpr::Gene("g2__ecoli".to_string()),
                ]),
                Gpr::Gene("g3__ecoli".to_string()),
            ])
        );
    }

    #[test]
    fn objective_returns_only_non_zero_coefficients() {
        let mut model = Model::new();
        model.reactions.push(Reaction {
            id: "BIOMASS".to_string(),
            objective_coefficient: 1.0,
            ..Default::default()
        });
        model.reactions.push(Reaction {
            id: "PGI".to_string(),
            ..Default::default()
        });

        let objective = model.objective();
        assert_eq!(objective.len(), 1);
        assert_eq!(objective[0].0.id, "BIOMASS");
        assert_eq!(objective[0].1, 1.0);
    }
}
