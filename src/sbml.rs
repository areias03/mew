//! SBML Level 3 reading and writing, including the Flux Balance Constraints
//! (`fbc`) package.
//!
//! # Why FBC matters
//!
//! Core SBML describes *what reactions exist*. FBC adds what makes a model
//! simulatable: flux bounds, an objective, and gene-protein-reaction
//! associations. Without GPRs in particular there is no path from a gene-level
//! measurement (a protein, a transcript) to a reaction, so any downstream
//! omics integration is impossible.
//!
//! # Parsing strategy
//!
//! References are resolved in a **second pass**. Flux bounds point at parameter
//! ids and flux objectives point at reaction ids, and SBML does not guarantee
//! that the referent is declared before the reference. Collecting raw ids during
//! the walk and resolving afterwards keeps the parser independent of element
//! order.

use crate::model::{
    Compartment, GeneProduct, Gpr, Model, ObjectiveDirection, Parameter, Reaction, Species,
    SpeciesReference,
};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io;
use thiserror::Error;
use xml::reader::{EventReader, XmlEvent};

#[derive(Debug, Error)]
pub enum SBMLError {
    #[error("IO error: {0}")]
    IoError(#[from] io::Error),
    #[error("XML parsing error: {0}")]
    XmlError(String),
    #[error("Invalid SBML: {0}")]
    InvalidSbml(String),
}

/// Reads an SBML file and parses it into a [`Model`].
pub fn read_sbml(filepath: &str) -> Result<Model, SBMLError> {
    let content = fs::read_to_string(filepath)?;
    parse_sbml(&content)
}

/// Serialises a [`Model`] to SBML Level 3 Version 1 with the `fbc` package
/// (version 2) and writes it to `filepath`.
pub fn write_sbml(model: &Model, filepath: &str) -> Result<(), SBMLError> {
    fs::write(filepath, write_sbml_string(model))?;
    Ok(())
}

/// Unresolved references collected during the walk, resolved in [`resolve_references`].
#[derive(Default)]
struct PendingRefs {
    /// Parallel to `model.reactions`: `(lowerFluxBound, upperFluxBound)` parameter ids.
    bound_refs: Vec<(Option<String>, Option<String>)>,
    /// `fbc:activeObjective` on `fbc:listOfObjectives`.
    active_objective: Option<String>,
    /// `(objective id, reaction id, coefficient)` from every `fbc:fluxObjective`.
    flux_objectives: Vec<(String, String, f64)>,
    /// `(objective id, direction)` from every `fbc:objective`.
    objective_directions: Vec<(String, ObjectiveDirection)>,
}

/// Which entity is currently open, so nested annotations can be routed to it.
enum OpenEntity {
    Species,
    Reaction,
    GeneProduct,
    None,
}

fn parse_sbml(xml_content: &str) -> Result<Model, SBMLError> {
    let mut model = Model::new();
    let parser = EventReader::from_str(xml_content);

    let mut current_element: Vec<String> = Vec::new();
    let mut attr_map: HashMap<String, String> = HashMap::new();
    let mut pending = PendingRefs::default();

    let mut current_reaction: Option<Reaction> = None;
    let mut current_species: Option<Species> = None;
    let mut current_gene_product: Option<GeneProduct> = None;
    let mut current_objective: Option<String> = None;
    let mut open_entity = OpenEntity::None;

    // Gene product association state. `gpr_stack` holds partially-filled and/or
    // frames; `gpr_root` receives the finished tree.
    let mut in_gpr = false;
    let mut gpr_stack: Vec<Gpr> = Vec::new();
    let mut gpr_root: Option<Gpr> = None;

    // Annotation state.
    let mut in_annotation = false;
    let mut qualifier: Option<String> = None;

    for event in parser {
        match event.map_err(|e| SBMLError::XmlError(e.to_string()))? {
            XmlEvent::StartElement {
                name, attributes, ..
            } => {
                current_element.push(name.local_name.clone());
                attr_map.clear();
                for attr in attributes {
                    attr_map.insert(attr.name.local_name.clone(), attr.value.clone());
                }
                let local = name.local_name.as_str();

                // --- gene product associations (arbitrarily nested) ---------------
                if in_gpr {
                    match local {
                        "and" => gpr_stack.push(Gpr::And(Vec::new())),
                        "or" => gpr_stack.push(Gpr::Or(Vec::new())),
                        "geneProductRef" => {
                            if let Some(gene) = attr_map.get("geneProduct") {
                                attach_gpr(Gpr::Gene(gene.clone()), &mut gpr_stack, &mut gpr_root);
                            }
                        }
                        _ => {}
                    }
                    continue;
                }
                if local == "geneProductAssociation" {
                    in_gpr = true;
                    gpr_stack.clear();
                    gpr_root = None;
                    continue;
                }

                // --- MIRIAM annotations ------------------------------------------
                if local == "annotation" {
                    in_annotation = true;
                    continue;
                }
                if in_annotation {
                    // A qualifier is a direct child of rdf:Description.
                    if current_element.len() >= 2
                        && current_element[current_element.len() - 2] == "Description"
                    {
                        qualifier = Some(local.to_string());
                    }
                    if local == "li"
                        && qualifier.as_deref() == Some("is")
                        && let Some(cv) = attr_map.get("resource").and_then(|r| parse_miriam(r))
                    {
                        match open_entity {
                            OpenEntity::Species => {
                                if let Some(s) = current_species.as_mut() {
                                    s.annotations.push(cv);
                                }
                            }
                            OpenEntity::Reaction => {
                                if let Some(r) = current_reaction.as_mut() {
                                    r.annotations.push(cv);
                                }
                            }
                            OpenEntity::GeneProduct => {
                                if let Some(g) = current_gene_product.as_mut() {
                                    g.annotations.push(cv);
                                }
                            }
                            OpenEntity::None => {}
                        }
                    }
                    continue;
                }

                // --- structural elements ------------------------------------------
                match current_element.join("/").as_str() {
                    "sbml/model" => {
                        model.id = attr_map.get("id").cloned();
                        model.name = attr_map.get("name").cloned();
                    }
                    "sbml/model/listOfCompartments/compartment" => {
                        model.compartments.push(Compartment {
                            id: attr_map.get("id").cloned().unwrap_or_default(),
                            name: attr_map.get("name").cloned(),
                            size: attr_map.get("size").and_then(|s| s.parse().ok()),
                            spatial_dimensions: attr_map
                                .get("spatialDimensions")
                                .and_then(|s| s.parse().ok()),
                        });
                    }
                    "sbml/model/listOfSpecies/species" => {
                        current_species = Some(Species {
                            id: attr_map.get("id").cloned().unwrap_or_default(),
                            name: attr_map.get("name").cloned(),
                            compartment: attr_map.get("compartment").cloned().unwrap_or_default(),
                            boundary_condition: attr_bool(&attr_map, "boundaryCondition", false),
                            has_only_substance_units: attr_bool(
                                &attr_map,
                                "hasOnlySubstanceUnits",
                                false,
                            ),
                            initial_concentration: attr_map
                                .get("initialConcentration")
                                .and_then(|s| s.parse().ok()),
                            initial_amount: attr_map
                                .get("initialAmount")
                                .and_then(|s| s.parse().ok()),
                            charge: attr_map.get("charge").and_then(|s| s.parse().ok()),
                            formula: attr_map.get("chemicalFormula").cloned(),
                            annotations: Vec::new(),
                        });
                        open_entity = OpenEntity::Species;
                    }
                    "sbml/model/listOfParameters/parameter" => {
                        model.parameters.push(Parameter {
                            id: attr_map.get("id").cloned().unwrap_or_default(),
                            name: attr_map.get("name").cloned(),
                            value: attr_map.get("value").and_then(|s| s.parse().ok()),
                            constant: attr_bool(&attr_map, "constant", true),
                        });
                    }
                    "sbml/model/listOfGeneProducts/geneProduct" => {
                        current_gene_product = Some(GeneProduct {
                            id: attr_map.get("id").cloned().unwrap_or_default(),
                            label: attr_map.get("label").cloned(),
                            name: attr_map.get("name").cloned(),
                            annotations: Vec::new(),
                        });
                        open_entity = OpenEntity::GeneProduct;
                    }
                    "sbml/model/listOfObjectives" => {
                        pending.active_objective = attr_map.get("activeObjective").cloned();
                    }
                    "sbml/model/listOfObjectives/objective" => {
                        let id = attr_map.get("id").cloned().unwrap_or_default();
                        let direction = match attr_map.get("type").map(String::as_str) {
                            Some("minimize") => ObjectiveDirection::Minimize,
                            _ => ObjectiveDirection::Maximize,
                        };
                        pending.objective_directions.push((id.clone(), direction));
                        current_objective = Some(id);
                    }
                    "sbml/model/listOfObjectives/objective/listOfFluxObjectives/fluxObjective" => {
                        if let (Some(objective), Some(reaction)) =
                            (current_objective.clone(), attr_map.get("reaction"))
                        {
                            let coefficient = attr_map
                                .get("coefficient")
                                .and_then(|s| s.parse().ok())
                                .unwrap_or(0.0);
                            pending.flux_objectives.push((
                                objective,
                                reaction.clone(),
                                coefficient,
                            ));
                        }
                    }
                    "sbml/model/listOfReactions/reaction" => {
                        current_reaction = Some(Reaction {
                            id: attr_map.get("id").cloned().unwrap_or_default(),
                            name: attr_map.get("name").cloned(),
                            reversible: attr_bool(&attr_map, "reversible", false),
                            fast: attr_bool(&attr_map, "fast", false),
                            ..Default::default()
                        });
                        pending.bound_refs.push((
                            attr_map.get("lowerFluxBound").cloned(),
                            attr_map.get("upperFluxBound").cloned(),
                        ));
                        open_entity = OpenEntity::Reaction;
                    }
                    "sbml/model/listOfReactions/reaction/listOfReactants/speciesReference" => {
                        if let Some(reaction) = current_reaction.as_mut() {
                            reaction.reactants.push(SpeciesReference {
                                species: attr_map.get("species").cloned().unwrap_or_default(),
                                stoichiometry: attr_map
                                    .get("stoichiometry")
                                    .and_then(|s| s.parse().ok()),
                                role: "reactant".to_string(),
                            });
                        }
                    }
                    "sbml/model/listOfReactions/reaction/listOfProducts/speciesReference" => {
                        if let Some(reaction) = current_reaction.as_mut() {
                            reaction.products.push(SpeciesReference {
                                species: attr_map.get("species").cloned().unwrap_or_default(),
                                stoichiometry: attr_map
                                    .get("stoichiometry")
                                    .and_then(|s| s.parse().ok()),
                                role: "product".to_string(),
                            });
                        }
                    }
                    _ => {}
                }
            }

            XmlEvent::EndElement { name } => {
                let local = name.local_name.clone();

                if in_gpr {
                    match local.as_str() {
                        "and" | "or" => {
                            if let Some(node) = gpr_stack.pop() {
                                attach_gpr(node, &mut gpr_stack, &mut gpr_root);
                            }
                        }
                        "geneProductAssociation" => {
                            in_gpr = false;
                            if let Some(reaction) = current_reaction.as_mut() {
                                reaction.gene_association = gpr_root.take();
                            }
                        }
                        _ => {}
                    }
                } else if local == "annotation" {
                    in_annotation = false;
                    qualifier = None;
                }

                if current_element.last() == Some(&local) {
                    current_element.pop();

                    match local.as_str() {
                        "reaction" => {
                            if let Some(reaction) = current_reaction.take() {
                                model.reactions.push(reaction);
                            }
                            open_entity = OpenEntity::None;
                        }
                        "species" => {
                            if let Some(species) = current_species.take() {
                                model.species.push(species);
                            }
                            open_entity = OpenEntity::None;
                        }
                        "geneProduct" => {
                            if let Some(gene_product) = current_gene_product.take() {
                                model.gene_products.push(gene_product);
                            }
                            open_entity = OpenEntity::None;
                        }
                        "objective" => current_objective = None,
                        _ => {}
                    }
                }
            }
            _ => {}
        }
    }

    resolve_references(&mut model, pending);
    Ok(model)
}

/// Second pass: resolve flux-bound parameter references and objective coefficients.
fn resolve_references(model: &mut Model, pending: PendingRefs) {
    let parameter_values: HashMap<&str, f64> = model
        .parameters
        .iter()
        .filter_map(|p| p.value.map(|v| (p.id.as_str(), v)))
        .collect();

    let resolved: Vec<(Option<f64>, Option<f64>)> = pending
        .bound_refs
        .iter()
        .map(|(lower, upper)| {
            (
                lower
                    .as_deref()
                    .and_then(|id| parameter_values.get(id).copied()),
                upper
                    .as_deref()
                    .and_then(|id| parameter_values.get(id).copied()),
            )
        })
        .collect();

    for (reaction, (lower, upper)) in model.reactions.iter_mut().zip(resolved) {
        reaction.lower_bound = lower;
        reaction.upper_bound = upper;
    }

    // Only the active objective contributes coefficients. When no objective is
    // marked active, fall back to the first one declared.
    let active = pending.active_objective.or_else(|| {
        pending
            .objective_directions
            .first()
            .map(|(id, _)| id.clone())
    });
    let Some(active) = active else { return };

    if let Some((_, direction)) = pending
        .objective_directions
        .iter()
        .find(|(id, _)| *id == active)
    {
        model.objective_direction = *direction;
    }

    let coefficients: HashMap<&str, f64> = pending
        .flux_objectives
        .iter()
        .filter(|(objective, _, _)| *objective == active)
        .map(|(_, reaction, coefficient)| (reaction.as_str(), *coefficient))
        .collect();

    for reaction in model.reactions.iter_mut() {
        if let Some(coefficient) = coefficients.get(reaction.id.as_str()) {
            reaction.objective_coefficient = *coefficient;
        }
    }
}

/// Push a finished GPR node into its parent frame, or make it the root.
fn attach_gpr(node: Gpr, stack: &mut [Gpr], root: &mut Option<Gpr>) {
    match stack.last_mut() {
        Some(Gpr::And(children) | Gpr::Or(children)) => children.push(node),
        Some(Gpr::Gene(_)) => unreachable!("a Gene node is never pushed as a frame"),
        None => *root = Some(node),
    }
}

fn attr_bool(attrs: &HashMap<String, String>, key: &str, default: bool) -> bool {
    attrs.get(key).map(|v| v == "true").unwrap_or(default)
}

/// Split a MIRIAM identifiers.org URI into `(namespace, id)`.
///
/// Handles both the path form (`http://identifiers.org/bigg.reaction/PGI`) and
/// the colon form (`https://identifiers.org/kegg.compound:C00031`). Ids that
/// themselves contain a colon are preserved, so `chebi/CHEBI:17234` yields
/// `("chebi", "CHEBI:17234")`. Non-identifiers.org resources are skipped.
fn parse_miriam(resource: &str) -> Option<(String, String)> {
    let rest = resource
        .split_once("identifiers.org/")
        .map(|(_, rest)| rest)?;

    if let Some((namespace, id)) = rest.split_once('/') {
        if namespace.is_empty() || id.is_empty() {
            return None;
        }
        return Some((namespace.to_string(), id.to_string()));
    }
    let (namespace, id) = rest.split_once(':')?;
    if namespace.is_empty() || id.is_empty() {
        return None;
    }
    Some((namespace.to_string(), id.to_string()))
}

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------

/// Serialises a [`Model`] to an SBML L3V1 + `fbc` v2 document.
pub fn write_sbml_string(model: &Model) -> String {
    let mut out = String::new();
    let bound_parameters = collect_bound_parameters(model);

    out.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    out.push_str(
        "<sbml xmlns=\"http://www.sbml.org/sbml/level3/version1/core\" \
         xmlns:fbc=\"http://www.sbml.org/sbml/level3/version1/fbc/version2\" \
         level=\"3\" version=\"1\" fbc:required=\"false\">\n",
    );

    let _ = write!(out, "  <model");
    if let Some(id) = &model.id {
        let _ = write!(out, " id=\"{}\"", escape(id));
    }
    if let Some(name) = &model.name {
        let _ = write!(out, " name=\"{}\"", escape(name));
    }
    out.push_str(" fbc:strict=\"true\">\n");

    write_compartments(&mut out, model);
    write_species(&mut out, model);
    write_parameters(&mut out, model, &bound_parameters);
    write_gene_products(&mut out, model);
    write_objectives(&mut out, model);
    write_reactions(&mut out, model, &bound_parameters);

    out.push_str("  </model>\n</sbml>\n");
    out
}

/// Distinct flux-bound values, mapped to deterministic parameter ids.
///
/// SBML expresses flux bounds as references to parameters, so every distinct
/// bound value in the model needs a parameter to point at. Ids are derived from
/// the value itself and emitted in sorted order, which keeps the output stable
/// across runs.
fn collect_bound_parameters(model: &Model) -> Vec<(String, f64)> {
    let mut values: Vec<f64> = Vec::new();
    for reaction in &model.reactions {
        let (lower, upper) = reaction.bounds();
        for value in [lower, upper] {
            if !values.contains(&value) {
                values.push(value);
            }
        }
    }
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    values
        .into_iter()
        .map(|value| (bound_parameter_id(value), value))
        .collect()
}

fn bound_parameter_id(value: f64) -> String {
    let mut token = format!("{value}");
    token = token.replace('-', "minus_").replace('.', "_");
    format!("fb_{token}")
}

fn write_compartments(out: &mut String, model: &Model) {
    if model.compartments.is_empty() {
        return;
    }
    out.push_str("    <listOfCompartments>\n");
    for compartment in &model.compartments {
        let _ = write!(out, "      <compartment id=\"{}\"", escape(&compartment.id));
        if let Some(name) = &compartment.name {
            let _ = write!(out, " name=\"{}\"", escape(name));
        }
        if let Some(size) = compartment.size {
            let _ = write!(out, " size=\"{size}\"");
        }
        if let Some(dimensions) = compartment.spatial_dimensions {
            let _ = write!(out, " spatialDimensions=\"{dimensions}\"");
        }
        out.push_str(" constant=\"true\"/>\n");
    }
    out.push_str("    </listOfCompartments>\n");
}

fn write_species(out: &mut String, model: &Model) {
    if model.species.is_empty() {
        return;
    }
    out.push_str("    <listOfSpecies>\n");
    for species in &model.species {
        let _ = write!(
            out,
            "      <species metaid=\"meta_{}\" id=\"{}\" compartment=\"{}\"",
            escape(&species.id),
            escape(&species.id),
            escape(&species.compartment)
        );
        if let Some(name) = &species.name {
            let _ = write!(out, " name=\"{}\"", escape(name));
        }
        let _ = write!(
            out,
            " boundaryCondition=\"{}\" hasOnlySubstanceUnits=\"{}\" constant=\"false\"",
            species.boundary_condition, species.has_only_substance_units
        );
        if let Some(amount) = species.initial_amount {
            let _ = write!(out, " initialAmount=\"{amount}\"");
        }
        if let Some(concentration) = species.initial_concentration {
            let _ = write!(out, " initialConcentration=\"{concentration}\"");
        }
        if let Some(charge) = species.charge {
            let _ = write!(out, " fbc:charge=\"{charge}\"");
        }
        if let Some(formula) = &species.formula {
            let _ = write!(out, " fbc:chemicalFormula=\"{}\"", escape(formula));
        }
        if species.annotations.is_empty() {
            out.push_str("/>\n");
        } else {
            out.push_str(">\n");
            write_annotation(out, &species.id, &species.annotations, 8);
            out.push_str("      </species>\n");
        }
    }
    out.push_str("    </listOfSpecies>\n");
}

fn write_parameters(out: &mut String, model: &Model, bound_parameters: &[(String, f64)]) {
    if model.parameters.is_empty() && bound_parameters.is_empty() {
        return;
    }
    out.push_str("    <listOfParameters>\n");
    for (id, value) in bound_parameters {
        let _ = writeln!(
            out,
            "      <parameter id=\"{}\" value=\"{value}\" constant=\"true\"/>",
            escape(id)
        );
    }
    // Preserve any non-bound parameters the model already carried.
    for parameter in &model.parameters {
        if bound_parameters.iter().any(|(id, _)| *id == parameter.id) {
            continue;
        }
        let _ = write!(out, "      <parameter id=\"{}\"", escape(&parameter.id));
        if let Some(name) = &parameter.name {
            let _ = write!(out, " name=\"{}\"", escape(name));
        }
        if let Some(value) = parameter.value {
            let _ = write!(out, " value=\"{value}\"");
        }
        let _ = writeln!(out, " constant=\"{}\"/>", parameter.constant);
    }
    out.push_str("    </listOfParameters>\n");
}

fn write_gene_products(out: &mut String, model: &Model) {
    if model.gene_products.is_empty() {
        return;
    }
    out.push_str("    <fbc:listOfGeneProducts>\n");
    for gene_product in &model.gene_products {
        let _ = write!(
            out,
            "      <fbc:geneProduct metaid=\"meta_{}\" fbc:id=\"{}\"",
            escape(&gene_product.id),
            escape(&gene_product.id)
        );
        if let Some(label) = &gene_product.label {
            let _ = write!(out, " fbc:label=\"{}\"", escape(label));
        }
        if let Some(name) = &gene_product.name {
            let _ = write!(out, " fbc:name=\"{}\"", escape(name));
        }
        if gene_product.annotations.is_empty() {
            out.push_str("/>\n");
        } else {
            out.push_str(">\n");
            write_annotation(out, &gene_product.id, &gene_product.annotations, 8);
            out.push_str("      </fbc:geneProduct>\n");
        }
    }
    out.push_str("    </fbc:listOfGeneProducts>\n");
}

fn write_objectives(out: &mut String, model: &Model) {
    let objective = model.objective();
    let direction = match model.objective_direction {
        ObjectiveDirection::Maximize => "maximize",
        ObjectiveDirection::Minimize => "minimize",
    };
    out.push_str("    <fbc:listOfObjectives fbc:activeObjective=\"obj\">\n");
    let _ = writeln!(
        out,
        "      <fbc:objective fbc:id=\"obj\" fbc:type=\"{direction}\">"
    );
    if !objective.is_empty() {
        out.push_str("        <fbc:listOfFluxObjectives>\n");
        for (reaction, coefficient) in objective {
            let _ = writeln!(
                out,
                "          <fbc:fluxObjective fbc:reaction=\"{}\" fbc:coefficient=\"{coefficient}\"/>",
                escape(&reaction.id)
            );
        }
        out.push_str("        </fbc:listOfFluxObjectives>\n");
    }
    out.push_str("      </fbc:objective>\n    </fbc:listOfObjectives>\n");
}

fn write_reactions(out: &mut String, model: &Model, bound_parameters: &[(String, f64)]) {
    if model.reactions.is_empty() {
        return;
    }
    let parameter_for = |value: f64| -> String {
        bound_parameters
            .iter()
            .find(|(_, v)| *v == value)
            .map(|(id, _)| id.clone())
            .unwrap_or_else(|| bound_parameter_id(value))
    };

    out.push_str("    <listOfReactions>\n");
    for reaction in &model.reactions {
        let (lower, upper) = reaction.bounds();
        let _ = write!(
            out,
            "      <reaction metaid=\"meta_{}\" id=\"{}\"",
            escape(&reaction.id),
            escape(&reaction.id)
        );
        if let Some(name) = &reaction.name {
            let _ = write!(out, " name=\"{}\"", escape(name));
        }
        let _ = writeln!(
            out,
            " reversible=\"{}\" fast=\"{}\" fbc:lowerFluxBound=\"{}\" fbc:upperFluxBound=\"{}\">",
            reaction.reversible,
            reaction.fast,
            escape(&parameter_for(lower)),
            escape(&parameter_for(upper))
        );

        if !reaction.annotations.is_empty() {
            write_annotation(out, &reaction.id, &reaction.annotations, 8);
        }
        write_species_references(out, "listOfReactants", &reaction.reactants);
        write_species_references(out, "listOfProducts", &reaction.products);
        if let Some(gpr) = &reaction.gene_association {
            out.push_str("        <fbc:geneProductAssociation>\n");
            write_gpr(out, gpr, 10);
            out.push_str("        </fbc:geneProductAssociation>\n");
        }
        out.push_str("      </reaction>\n");
    }
    out.push_str("    </listOfReactions>\n");
}

fn write_species_references(out: &mut String, tag: &str, refs: &[SpeciesReference]) {
    if refs.is_empty() {
        return;
    }
    let _ = writeln!(out, "        <{tag}>");
    for species_ref in refs {
        let _ = write!(
            out,
            "          <speciesReference species=\"{}\"",
            escape(&species_ref.species)
        );
        if let Some(stoichiometry) = species_ref.stoichiometry {
            let _ = write!(out, " stoichiometry=\"{stoichiometry}\"");
        }
        out.push_str(" constant=\"true\"/>\n");
    }
    let _ = writeln!(out, "        </{tag}>");
}

fn write_gpr(out: &mut String, gpr: &Gpr, indent: usize) {
    let pad = " ".repeat(indent);
    match gpr {
        Gpr::Gene(id) => {
            let _ = writeln!(
                out,
                "{pad}<fbc:geneProductRef fbc:geneProduct=\"{}\"/>",
                escape(id)
            );
        }
        Gpr::And(children) | Gpr::Or(children) => {
            let tag = if matches!(gpr, Gpr::And(_)) {
                "fbc:and"
            } else {
                "fbc:or"
            };
            let _ = writeln!(out, "{pad}<{tag}>");
            for child in children {
                write_gpr(out, child, indent + 2);
            }
            let _ = writeln!(out, "{pad}</{tag}>");
        }
    }
}

fn write_annotation(out: &mut String, id: &str, annotations: &[(String, String)], indent: usize) {
    let pad = " ".repeat(indent);
    let _ = writeln!(out, "{pad}<annotation>");
    let _ = writeln!(
        out,
        "{pad}  <rdf:RDF xmlns:rdf=\"http://www.w3.org/1999/02/22-rdf-syntax-ns#\" \
         xmlns:bqbiol=\"http://biomodels.net/biology-qualifiers/\">"
    );
    let _ = writeln!(
        out,
        "{pad}    <rdf:Description rdf:about=\"#meta_{}\">",
        escape(id)
    );
    let _ = writeln!(out, "{pad}      <bqbiol:is>");
    let _ = writeln!(out, "{pad}        <rdf:Bag>");
    for (namespace, value) in annotations {
        let _ = writeln!(
            out,
            "{pad}          <rdf:li rdf:resource=\"https://identifiers.org/{}/{}\"/>",
            escape(namespace),
            escape(value)
        );
    }
    let _ = writeln!(out, "{pad}        </rdf:Bag>");
    let _ = writeln!(out, "{pad}      </bqbiol:is>");
    let _ = writeln!(out, "{pad}    </rdf:Description>");
    let _ = writeln!(out, "{pad}  </rdf:RDF>");
    let _ = writeln!(out, "{pad}</annotation>");
}

fn escape(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::traits::*;

    #[test]
    fn test_parse_sbml() {
        let sbml = r#"<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="test_model" name="Test Model">
    <listOfCompartments>
      <compartment id="c1" name="cytoplasm" size="1.0"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="s1" name="Species1" compartment="c1" initialAmount="10.0"/>
      <species id="s2" name="Species2" compartment="c1" initialConcentration="5.0"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="p1" name="k1" value="0.5" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" name="Reaction1" reversible="false" fast="false">
        <listOfReactants>
          <speciesReference species="s1" stoichiometry="1.0"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="s2" stoichiometry="1.0"/>
        </listOfProducts>
      </reaction>
    </listOfReactions>
  </model>
</sbml>"#;

        let model = parse_sbml(sbml).unwrap();

        assert_eq!(model.id, Some("test_model".to_string()));
        assert_eq!(model.name, Some("Test Model".to_string()));
        assert_eq!(model.compartments.len(), 1);
        assert_eq!(model.species.len(), 2);
        assert_eq!(model.parameters.len(), 1);
        assert_eq!(model.reactions.len(), 1);

        assert_eq!(model.compartments[0].id, "c1");
        assert_eq!(model.species[0].id, "s1");
        assert_eq!(model.species[0].initial_amount, Some(10.0));
        assert_eq!(model.reactions[0].reactants.len(), 1);
        assert_eq!(model.reactions[0].products.len(), 1);

        assert_eq!(model.get_species_by_id("s1").unwrap().id, "s1");
        assert_eq!(model.get_reaction_by_id("r1").unwrap().id, "r1");
        assert_eq!(
            model.list_of_species(),
            vec!["s1".to_string(), "s2".to_string()]
        );
        assert_eq!(model.list_of_reactions(), vec!["r1".to_string()]);
        assert_eq!(model.list_of_compartments(), vec!["c1".to_string()]);
    }

    /// Bounds and objectives are resolved in a second pass, so a reaction may
    /// legally reference a parameter that appears later in the document.
    #[test]
    fn resolves_references_declared_after_the_reaction_that_uses_them() {
        let sbml = r#"<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2"
      level="3" version="1">
  <model id="forward_refs">
    <listOfReactions>
      <reaction id="R1" reversible="false" fbc:lowerFluxBound="lb" fbc:upperFluxBound="ub"/>
    </listOfReactions>
    <fbc:listOfObjectives fbc:activeObjective="obj">
      <fbc:objective fbc:id="obj" fbc:type="maximize">
        <fbc:listOfFluxObjectives>
          <fbc:fluxObjective fbc:reaction="R1" fbc:coefficient="2.5"/>
        </fbc:listOfFluxObjectives>
      </fbc:objective>
    </fbc:listOfObjectives>
    <listOfParameters>
      <parameter id="lb" value="-5" constant="true"/>
      <parameter id="ub" value="42" constant="true"/>
    </listOfParameters>
  </model>
</sbml>"#;

        let model = parse_sbml(sbml).unwrap();
        let reaction = model.get_reaction_by_id("R1").unwrap();
        assert_eq!(reaction.bounds(), (-5.0, 42.0));
        assert_eq!(reaction.objective_coefficient, 2.5);
    }

    /// A bound naming a parameter that does not exist must stay `None` and fall
    /// back to the reversibility default, not silently become zero.
    #[test]
    fn an_unresolvable_bound_reference_falls_back_rather_than_defaulting_to_zero() {
        let sbml = r#"<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2"
      level="3" version="1">
  <model id="dangling">
    <listOfReactions>
      <reaction id="R1" reversible="true" fbc:lowerFluxBound="nope" fbc:upperFluxBound="nope"/>
    </listOfReactions>
  </model>
</sbml>"#;

        let model = parse_sbml(sbml).unwrap();
        let reaction = model.get_reaction_by_id("R1").unwrap();
        assert_eq!(reaction.lower_bound, None);
        assert_eq!(reaction.bounds(), (-1000.0, 1000.0));
    }

    #[test]
    fn parses_miriam_path_and_colon_uri_forms() {
        assert_eq!(
            parse_miriam("http://identifiers.org/bigg.reaction/PGI"),
            Some(("bigg.reaction".to_string(), "PGI".to_string()))
        );
        assert_eq!(
            parse_miriam("https://identifiers.org/kegg.compound:C00031"),
            Some(("kegg.compound".to_string(), "C00031".to_string()))
        );
        // An id containing a colon must survive intact.
        assert_eq!(
            parse_miriam("http://identifiers.org/chebi/CHEBI:17234"),
            Some(("chebi".to_string(), "CHEBI:17234".to_string()))
        );
        // Non-MIRIAM resources are skipped rather than mangled.
        assert_eq!(parse_miriam("http://example.org/some/thing"), None);
        assert_eq!(parse_miriam("http://identifiers.org/"), None);
    }

    #[test]
    fn bound_parameter_ids_are_legal_sbml_identifiers() {
        // SBML SIds may not contain `-` or `.`, so negative and fractional
        // bounds need escaping.
        assert_eq!(bound_parameter_id(-1000.0), "fb_minus_1000");
        assert_eq!(bound_parameter_id(0.0), "fb_0");
        assert_eq!(bound_parameter_id(1000.0), "fb_1000");
        assert_eq!(bound_parameter_id(-8.39), "fb_minus_8_39");
    }

    #[test]
    fn writing_escapes_xml_metacharacters_in_names() {
        let mut model = Model::new();
        model.set_id("m");
        model.reactions.push(Reaction {
            id: "R1".to_string(),
            name: Some(r#"A & B <"quoted">"#.to_string()),
            ..Default::default()
        });

        let xml = write_sbml_string(&model);
        assert!(xml.contains("A &amp; B &lt;&quot;quoted&quot;&gt;"));

        // ...and it must survive the round trip unescaped.
        let reparsed = parse_sbml(&xml).unwrap();
        assert_eq!(
            reparsed.get_reaction_by_id("R1").unwrap().name.as_deref(),
            Some(r#"A & B <"quoted">"#)
        );
    }
}
