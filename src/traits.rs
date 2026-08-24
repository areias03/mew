use crate::model::*;

/// Shared read access over anything that behaves like a metabolic network,
/// so callers can work uniformly across a single [`Model`] and a merged
/// [`crate::community::Community`].
pub trait BiologicalModel {
    fn list_of_species(&self) -> Vec<String>;
    fn list_of_reactions(&self) -> Vec<String>;
    fn list_of_compartments(&self) -> Vec<String>;
    fn list_of_genes(&self) -> Vec<String>;
    fn get_species(&self) -> &Vec<Species>;
    fn get_reactions(&self) -> &Vec<Reaction>;
    fn get_compartments(&self) -> &Vec<Compartment>;
    fn get_gene_products(&self) -> &Vec<GeneProduct>;
    fn get_species_by_id(&self, species_id: &str) -> Option<&Species>;
    fn get_reaction_by_id(&self, reaction_id: &str) -> Option<&Reaction>;
    fn get_gene_product_by_id(&self, gene_id: &str) -> Option<&GeneProduct>;
}
