#![allow(dead_code)] // Legacy differential-parser helpers are retained during the port.

use crabwurcs_core::{
    AnomericSymbol, CarbonPosition, Linkage, Modification, Monosaccharide, Probability,
    RepeatCount, ResidueGraph, ResidueKind, RingClosure, UndefinedLinkage, UndefinedParent,
    classify_residue, classify_residue_configuration, residue_from_kind,
};
use petgraph::visit::EdgeRef;
use std::collections::HashMap;
use thiserror::Error;

/// A regular expression compiled once, where it is used (compiling one costs more than parsing a glycan).
macro_rules! cached_regex {
    ($pattern:expr, $what:expr) => {{
        static RE: std::sync::LazyLock<regex::Regex> =
            std::sync::LazyLock::new(|| regex::Regex::new($pattern).expect($what));
        &*RE
    }};
}

#[derive(Debug, Error)]
pub enum IupacError {
    #[error(transparent)]
    Core(#[from] crabwurcs_core::CoreError),

    #[error("unsupported or unrecognized IUPAC token: {0}")]
    UnsupportedToken(String),

    #[error("residue {residue} cannot be represented in {format} without losing information")]
    UnrepresentableInFormat {
        residue: String,
        format: &'static str,
    },
}

pub type IupacResult<T> = Result<T, IupacError>;

fn parse_iupac_condensed_legacy(input: &str) -> IupacResult<ResidueGraph> {
    let cleaned = input
        .replace(['\u{00c2}', '\u{00a0}'], "")
        .replace(' ', "")
        .trim()
        .to_string();
    if cleaned.is_empty() {
        return Err(IupacError::UnsupportedToken("empty input".into()));
    }
    // Step 1: glycan token list (glycowork min_process_glycans)
    let flat_for_tokens = cleaned.replace(['[', ']'], "").replace(')', "(");
    let tokens: Vec<String> = flat_for_tokens
        .split('(')
        .filter(|s| !s.is_empty())
        .map(|s| s.to_string())
        .collect();

    // Step 2: create nodes and track anomeric info from linkages
    let mut graph = ResidueGraph::new();
    let mut node_indices: Vec<petgraph::graph::NodeIndex> = Vec::new();
    let mut last_node: Option<petgraph::graph::NodeIndex> = None;
    // Linkage positions for each non-reducing residue (child_pos, parent_pos)
    let mut residue_linkages: Vec<Option<(CarbonPosition, CarbonPosition)>> = Vec::new();

    for token in &tokens {
        let is_res = !token.is_empty()
            && token.starts_with(|c: char| c.is_alphabetic())
            && !token.contains('-')
            && !token.contains(|c: char| c.is_ascii_digit());
        let is_linkage = !token.is_empty()
            && token.contains('-')
            && token.starts_with(|c: char| c.is_alphabetic());

        if is_linkage {
            let anom = match token.chars().next() {
                Some('a') | Some('A') => Some(AnomericSymbol::Alpha),
                Some('b') | Some('B') => Some(AnomericSymbol::Beta),
                _ => None,
            };
            // Parse carbon positions: e.g. "a1-2" -> child_pos=1, parent_pos=2
            let linkage_pos = parse_linkage_positions(token);

            // Apply anomer to the last residue
            if let (Some(anom), Some(node)) = (anom, last_node)
                && let Some(res) = graph.inner_mut().node_weight_mut(node)
            {
                res.anomeric_symbol = anom;
                let is_sialic = res.skeleton_code.contains("21122");
                if !is_sialic {
                    res.anomeric_prefix = anomeric_prefix(anom);
                }
            }
            // Store linkage position for the last residue
            if last_node.is_some() {
                residue_linkages.push(linkage_pos);
            }
        } else if is_res {
            let residue = make_residue_from_name(token);
            let node = graph.add_residue(residue);
            node_indices.push(node);
            last_node = Some(node);
        } else {
            // skip
        }
    }

    let n = node_indices.len();
    if n == 0 {
        return Ok(graph);
    }

    // Step 3: build right-to-left token stream directly
    // Walk the original string character by character, matching residue tokens
    let mut rtokens: Vec<String> = Vec::new();
    let chars: Vec<char> = cleaned.chars().collect();
    let mut ci = 0;
    let mut residue_idx: usize = 1; // 1-based, matches node_indices order

    while ci < chars.len() {
        if chars[ci] == '[' || chars[ci] == ']' {
            rtokens.push(chars[ci].to_string());
            ci += 1;
            continue;
        }
        if chars[ci] == '(' {
            ci += 1;
            while ci < chars.len() && chars[ci] != ')' {
                ci += 1;
            }
            if ci < chars.len() {
                ci += 1;
            }
            continue;
        }
        if chars[ci].is_alphabetic() {
            // Read the full residue name
            while ci < chars.len() && chars[ci].is_alphabetic() {
                ci += 1;
            }
            // This residue corresponds to the next unprocessed residue in token order
            if residue_idx <= n {
                rtokens.push(residue_idx.to_string());
                residue_idx += 1;
            }
        } else {
            ci += 1;
        }
    }

    // Step 4: process right-to-left with stack
    let mut stack: Vec<usize> = Vec::new();
    let mut current_node: Option<usize> = None;
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];

    for token in rtokens.iter().rev() {
        if token == "]" {
            if let Some(cn) = current_node {
                stack.push(cn);
            }
        } else if token == "[" {
            current_node = stack.pop();
        } else if let Ok(idx) = token.parse::<usize>()
            && idx > 0
            && idx <= n
        {
            let z = idx - 1;
            if let Some(p) = current_node {
                adj[p].push(z);
            }
            current_node = Some(z);
        }
    }

    // Step 5: add edges in BFS order from root for consistent WURCS output
    let root_idx = node_indices.len() - 1; // last residue = root
    let mut bfs_queue: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    let mut bfs_visited: std::collections::HashSet<usize> = std::collections::HashSet::new();
    bfs_queue.push_back(root_idx);
    bfs_visited.insert(root_idx);

    while let Some(parent) = bfs_queue.pop_front() {
        let mut children: Vec<usize> = adj[parent].clone();
        children.sort(); // consistent order
        for &child in &children {
            if !bfs_visited.contains(&child) {
                bfs_visited.insert(child);
                bfs_queue.push_back(child);
            }
            let linkage = if child < residue_linkages.len() {
                residue_linkages[child]
                    .unwrap_or((CarbonPosition(1), CarbonPosition(parent as u8 + 2)))
            } else {
                (CarbonPosition(1), CarbonPosition(parent as u8 + 2))
            };
            graph.add_linkage(
                node_indices[parent],
                node_indices[child],
                Linkage::new(linkage.1, linkage.0),
            );
        }
    }

    // Step 6: root = last residue (reducing end)
    if let Some(&last) = node_indices.last() {
        graph.set_root(last);
        if let Some(res) = graph.inner_mut().node_weight_mut(last) {
            res.anomeric_symbol = AnomericSymbol::Unknown;
            res.anomeric_prefix = "u".to_string();
            res.anomeric_position = 0;
        }
    }

    Ok(graph)
}

#[derive(Debug, Clone)]
enum CondensedToken {
    Residue(String),
    Linkage(String),
    BranchStart,
    BranchEnd,
}

/// Parse the tree structure of IUPAC condensed notation.  Walking the token
/// stream from the reducing end makes branches unambiguous: a branch always
/// attaches to the residue immediately to the right of its closing bracket.
pub fn parse_iupac_condensed(input: &str) -> IupacResult<ResidueGraph> {
    let cleaned = input
        .replace(['\u{00c2}', '\u{00a0}'], "")
        .replace(' ', "")
        .trim()
        .to_string();
    if cleaned.is_empty() {
        return Err(IupacError::UnsupportedToken("empty input".into()));
    }
    if let Some(accession) = glytoucan_accession(&cleaned) {
        return Err(accession_error(&accession, "IUPAC"));
    }
    if let Some(mut graph) = parse_condensed_fragments(&cleaned)? {
        graph.set_source_iupac(input.trim().to_string());
        return Ok(graph);
    }
    if let Some(mut graph) = parse_condensed_closure(&cleaned)? {
        graph.set_source_iupac(input.trim().to_string());
        return Ok(graph);
    }
    if let Some(mut graph) = parse_composition_notation(&cleaned, |name| name.to_string())? {
        graph.set_source_iupac(input.trim().to_string());
        return Ok(graph);
    }
    // Some providers label GLYCAM's compact, parenthesis-free spelling as
    // "IUPAC". Accept it here as an interoperable condensed dialect.
    let glycam_link = cached_regex!(
        r"[DL]?[A-Z0-9][A-Za-z0-9]*(?:p|f)(?:\[[^]]+\])?[ab?][0-9?]+-",
        "GLYCAM-like condensed regex"
    );
    if !cleaned.contains('(') && glycam_link.is_match(&cleaned) {
        let mut graph = parse_glycam(&cleaned)?;
        graph.set_source_iupac(input.trim().to_string());
        return Ok(graph);
    }

    let tokens = tokenize_condensed(&cleaned)?;
    let (mut graph, _) = assemble_condensed_tokens(tokens)?;
    graph.set_source_iupac(input.trim().to_string());
    Ok(graph)
}

type AnchorMap = HashMap<usize, Vec<petgraph::graph::NodeIndex>>;

#[derive(Debug)]
struct CondensedLinkage {
    anomer: AnomericSymbol,
    child_positions: Vec<CarbonPosition>,
    parent_positions: Vec<CarbonPosition>,
    probability: Option<Probability>,
    map_code: Option<String>,
    child_modification_position: Option<u8>,
    parent_modification_position: Option<u8>,
}

fn assemble_condensed_tokens(
    tokens: Vec<CondensedToken>,
) -> IupacResult<(ResidueGraph, AnchorMap)> {
    let mut graph = ResidueGraph::new();
    let mut anchors: AnchorMap = HashMap::new();
    let mut acceptor = None;
    let mut branch_acceptors = Vec::new();
    let mut pending_linkage: Option<CondensedLinkage> = None;

    for token in tokens.into_iter().rev() {
        match token {
            CondensedToken::BranchEnd => branch_acceptors.push(acceptor),
            CondensedToken::BranchStart => {
                acceptor = branch_acceptors.pop().ok_or_else(|| {
                    IupacError::UnsupportedToken("unbalanced branch brackets".into())
                })?;
                pending_linkage = None;
            }
            CondensedToken::Linkage(text) => {
                pending_linkage = Some(parse_condensed_linkage(&text)?);
            }
            CondensedToken::Residue(name) => {
                let (anchor_ids, name) = extract_anchor_prefix(&name);
                let override_anomer = pending_linkage.as_ref().map(|link| link.anomer);
                let residue = make_residue_from_name_with_anomeric(&name, override_anomer);
                let donor = graph.add_residue(residue);
                for anchor_id in anchor_ids {
                    anchors.entry(anchor_id).or_default().push(donor);
                }
                if let Some(parent) = acceptor {
                    let parsed = pending_linkage.take().ok_or_else(|| {
                        IupacError::UnsupportedToken(format!(
                            "missing linkage after residue {name}"
                        ))
                    })?;
                    let mut linkage =
                        Linkage::with_alternatives(parsed.parent_positions, parsed.child_positions);
                    linkage.parent_probability = parsed.probability;
                    linkage.map_code = parsed.map_code;
                    linkage.parent_modification_position = parsed.parent_modification_position;
                    linkage.child_modification_position = parsed.child_modification_position;
                    if linkage.parent_modification_position.is_some() {
                        linkage.parent_direction = Some("n".into());
                    }
                    if linkage.child_modification_position.is_some() {
                        linkage.child_direction = Some("n".into());
                    }
                    graph.add_linkage(parent, donor, linkage);
                    acceptor = Some(donor);
                } else {
                    graph.set_root(donor);
                    // `GlcNAc(b1-` declares the reducing-end anomer (and with
                    // it the ring form) without naming an aglycone.
                    let declared = pending_linkage.take().filter(|link| {
                        link.parent_positions.iter().all(|position| position.0 == 0)
                            && link.map_code.is_none()
                    });
                    if let Some(root) = graph.residue_mut(donor) {
                        match declared {
                            Some(link) => {
                                root.anomeric_symbol = link.anomer;
                                let declared_position = link
                                    .child_positions
                                    .first()
                                    .map(|position| position.0)
                                    .unwrap_or(0);
                                if declared_position > 0 {
                                    root.anomeric_position = declared_position;
                                } else if root.anomeric_position == 0 {
                                    root.anomeric_position = 1;
                                }
                            }
                            None => {
                                root.anomeric_symbol = AnomericSymbol::Unknown;
                                root.anomeric_prefix = unknown_anomeric_prefix(root);
                                root.anomeric_position = 0;
                            }
                        }
                    }
                    acceptor = Some(donor);
                }
            }
        }
    }

    if !branch_acceptors.is_empty() {
        return Err(IupacError::UnsupportedToken(
            "unbalanced branch brackets".into(),
        ));
    }
    if graph.node_count() == 0 {
        return Err(IupacError::UnsupportedToken("no residues".into()));
    }
    Ok((graph, anchors))
}

fn extract_anchor_prefix(value: &str) -> (Vec<usize>, String) {
    let mut ids = Vec::new();
    let mut remaining = value;
    loop {
        let digit_count = remaining
            .chars()
            .take_while(|character| character.is_ascii_digit())
            .count();
        if digit_count == 0 || remaining.as_bytes().get(digit_count) != Some(&b'$') {
            break;
        }
        if let Ok(id) = remaining[..digit_count].parse() {
            ids.push(id);
        }
        remaining = &remaining[digit_count + 1..];
        remaining = remaining.strip_prefix('|').unwrap_or(remaining);
    }
    (ids, remaining.to_string())
}

fn parse_condensed_fragments(input: &str) -> IupacResult<Option<ResidueGraph>> {
    if !input.contains("$,") {
        return Ok(None);
    }
    let mut pieces: Vec<&str> = input.split("$,").collect();
    let main = pieces.pop().unwrap_or_default();
    if main.is_empty() || pieces.is_empty() {
        return Err(IupacError::UnsupportedToken(
            "invalid fragment separator".into(),
        ));
    }
    let (mut graph, anchors) = assemble_condensed_tokens(tokenize_condensed(main)?)?;

    for fragment in pieces {
        let (fragment_notation, anchor_id) = fragment.rsplit_once('=').ok_or_else(|| {
            IupacError::UnsupportedToken(format!("fragment is missing anchor id: {fragment}"))
        })?;
        let anchor_id: usize = anchor_id.parse().map_err(|_| {
            IupacError::UnsupportedToken(format!("invalid fragment anchor id: {anchor_id}"))
        })?;
        let linkage_start = fragment_notation.rfind('(').ok_or_else(|| {
            IupacError::UnsupportedToken(format!(
                "fragment is missing linkage: {fragment_notation}"
            ))
        })?;
        let linkage_text = fragment_notation[linkage_start + 1..]
            .strip_suffix(')')
            .ok_or_else(|| {
                IupacError::UnsupportedToken(format!(
                    "fragment linkage is not closed: {fragment_notation}"
                ))
            })?;
        let parsed = parse_condensed_linkage(linkage_text)?;
        if parsed.probability.is_some() || parsed.map_code.is_some() {
            return Err(IupacError::UnsupportedToken(
                "probability or MAP bridge on an undefined fragment linkage".into(),
            ));
        }
        let body = &fragment_notation[..linkage_start];
        let (fragment_graph, _) = assemble_condensed_tokens(tokenize_condensed(body)?)?;
        let fragment_root = fragment_graph
            .root()
            .ok_or_else(|| IupacError::UnsupportedToken("fragment has no root residue".into()))?;
        let node_map = append_residue_graph(&mut graph, &fragment_graph);
        let child = node_map[&fragment_root];
        if let Some(residue) = graph.residue_mut(child) {
            residue.anomeric_symbol = parsed.anomer;
            residue.anomeric_prefix = anomeric_prefix(parsed.anomer);
            residue.anomeric_position = parsed
                .child_positions
                .first()
                .map(|position| position.0)
                .unwrap_or(0);
        }
        let parent_nodes = anchors.get(&anchor_id).ok_or_else(|| {
            IupacError::UnsupportedToken(format!(
                "fragment anchor {anchor_id} has no candidate parents"
            ))
        })?;
        graph.add_undefined_linkage(UndefinedLinkage {
            child,
            child_positions: parsed.child_positions,
            parents: parent_nodes
                .iter()
                .copied()
                .map(|residue| UndefinedParent {
                    residue,
                    positions: parsed.parent_positions.clone(),
                })
                .collect(),
        });
    }
    Ok(Some(graph))
}

fn append_residue_graph(
    target: &mut ResidueGraph,
    source: &ResidueGraph,
) -> HashMap<petgraph::graph::NodeIndex, petgraph::graph::NodeIndex> {
    let mut node_map = HashMap::new();
    for node in source.inner().node_indices() {
        if let Some(residue) = source.residue(node) {
            node_map.insert(node, target.add_residue(residue.clone()));
        }
    }
    for edge in source.inner().edge_references() {
        target.add_linkage(
            node_map[&edge.source()],
            node_map[&edge.target()],
            edge.weight().clone(),
        );
    }
    node_map
}

fn parse_condensed_closure(input: &str) -> IupacResult<Option<ResidueGraph>> {
    let repeat = input.starts_with('[') && input.contains("-]");
    // A cycle opens with its acceptor position(s) (`4)Glc(b1-4)Glc(b1-`).
    // A trailing `(b1-` alone is the anomer of the reducing end, and a
    // residue name may itself begin with a digit (`6dAlt`).
    let cyclic = !repeat
        && cached_regex!(r"^[0-9?/|]+\)", "cycle acceptor regex").is_match(input)
        && input.ends_with('-');
    if !repeat && !cyclic {
        return Ok(None);
    }

    let prefix_offset = usize::from(repeat);
    let prefix_end = input.find(')').ok_or_else(|| {
        IupacError::UnsupportedToken("missing repeat/cycle acceptor boundary".into())
    })?;
    let acceptor_positions = parse_position_alternatives(&input[prefix_offset..prefix_end]);
    let linkage_start = input.rfind('(').ok_or_else(|| {
        IupacError::UnsupportedToken("missing repeat/cycle donor boundary".into())
    })?;
    if linkage_start <= prefix_end {
        return Err(IupacError::UnsupportedToken(
            "empty repeat/cycle body".into(),
        ));
    }
    let body = &input[prefix_end + 1..linkage_start];
    let suffix = &input[linkage_start + 1..];
    let (donor_notation, repeat_count) = if repeat {
        let (donor, count) = suffix
            .split_once("-]")
            .ok_or_else(|| IupacError::UnsupportedToken("invalid repeat terminator".into()))?;
        (
            donor,
            Some(RepeatCount::parse(count).ok_or_else(|| {
                IupacError::UnsupportedToken(format!("invalid repeat count {count}"))
            })?),
        )
    } else {
        (suffix.strip_suffix('-').unwrap_or(suffix), None)
    };
    let normalized = donor_notation.replace('α', "a").replace('β', "b");
    let anomer = match normalized.chars().next() {
        Some('a' | 'A') => AnomericSymbol::Alpha,
        Some('b' | 'B') => AnomericSymbol::Beta,
        _ => AnomericSymbol::Unknown,
    };
    let donor_positions = parse_position_alternatives(&normalized[1..]);

    let mut graph = parse_iupac_condensed(body)?;
    let root = graph.root().ok_or_else(|| {
        IupacError::UnsupportedToken("repeat/cycle has no reducing-side residue".into())
    })?;
    let terminal = graph
        .inner()
        .node_indices()
        .filter(|node| {
            graph
                .inner()
                .edges_directed(*node, petgraph::Direction::Outgoing)
                .next()
                .is_none()
        })
        .max_by_key(|node| node.index())
        .ok_or_else(|| {
            IupacError::UnsupportedToken("repeat/cycle has no terminal residue".into())
        })?;
    if let Some(residue) = graph.residue_mut(root) {
        residue.anomeric_symbol = anomer;
        residue.anomeric_prefix = anomeric_prefix(anomer);
        residue.anomeric_position = donor_positions
            .first()
            .map(|position| position.0)
            .unwrap_or(0);
    }
    let mut linkage = Linkage::with_alternatives(acceptor_positions, donor_positions);
    linkage.repeat = repeat_count;
    linkage.cyclic = cyclic;
    graph.add_linkage(terminal, root, linkage);
    Ok(Some(graph))
}

fn parse_position_alternatives(value: &str) -> Vec<CarbonPosition> {
    value
        .split(['/', '|'])
        .map(|alternative| {
            CarbonPosition(
                alternative
                    .chars()
                    .filter(char::is_ascii_digit)
                    .collect::<String>()
                    .parse()
                    .unwrap_or(0),
            )
        })
        .collect()
}

fn parse_composition_notation<F>(
    input: &str,
    normalize_name: F,
) -> IupacResult<Option<ResidueGraph>>
where
    F: Fn(&str) -> String,
{
    if !input.starts_with('{') {
        return Ok(None);
    }

    let mut graph = ResidueGraph::new();
    let mut remaining = input;
    while !remaining.is_empty() {
        let body_end = remaining
            .find('}')
            .ok_or_else(|| IupacError::UnsupportedToken("unclosed composition residue".into()))?;
        if !remaining.starts_with('{') || body_end == 1 {
            return Err(IupacError::UnsupportedToken(format!(
                "invalid composition near {remaining}"
            )));
        }
        let name = normalize_name(&remaining[1..body_end]);
        remaining = &remaining[body_end + 1..];
        let count_end = remaining
            .find(|character: char| !character.is_ascii_digit())
            .unwrap_or(remaining.len());
        if count_end == 0 {
            return Err(IupacError::UnsupportedToken(format!(
                "missing composition count for {name}"
            )));
        }
        let count: usize = remaining[..count_end].parse().map_err(|_| {
            IupacError::UnsupportedToken(format!("invalid composition count for {name}"))
        })?;
        for _ in 0..count {
            graph.add_residue(make_residue_from_name_with_anomeric(&name, None));
        }
        remaining = &remaining[count_end..];
        if let Some(rest) = remaining.strip_prefix(',') {
            remaining = rest;
        } else if !remaining.is_empty() {
            return Err(IupacError::UnsupportedToken(format!(
                "invalid composition separator near {remaining}"
            )));
        }
    }
    graph.set_composition(true);
    Ok(Some(graph))
}

fn write_composition_with<F>(graph: &ResidueGraph, render: F) -> String
where
    F: Fn(&Monosaccharide) -> String,
{
    let mut groups: Vec<(String, usize)> = Vec::new();
    for residue in graph.inner().node_weights() {
        let notation = render(residue);
        if let Some((_, count)) = groups.iter_mut().find(|(name, _)| *name == notation) {
            *count += 1;
        } else {
            groups.push((notation, 1));
        }
    }
    groups
        .into_iter()
        .map(|(name, count)| format!("{{{name}}}{count}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn tokenize_condensed(input: &str) -> IupacResult<Vec<CondensedToken>> {
    let chars: Vec<char> = input.chars().collect();
    let mut tokens = Vec::new();
    let mut text = String::new();
    let mut i = 0;
    let flush_residue = |text: &mut String, tokens: &mut Vec<CondensedToken>| {
        if !text.is_empty() {
            tokens.push(CondensedToken::Residue(std::mem::take(text)));
        }
    };
    let reducing_end = cached_regex!(r"^[abo?αβ][0-9?]+-$", "reducing-end anomer regex");

    while i < chars.len() {
        match chars[i] {
            '(' => {
                let start = i + 1;
                let mut depth = 1usize;
                i += 1;
                while i < chars.len() && depth > 0 {
                    match chars[i] {
                        '(' => depth += 1,
                        ')' => depth -= 1,
                        _ => {}
                    }
                    i += 1;
                }
                if depth != 0 {
                    // `GlcNAc(b1-` ends with the reducing-end anomer, whose
                    // parenthesis stays open because no aglycone follows.
                    let tail: String = chars[start..].iter().collect();
                    if reducing_end.is_match(&tail) {
                        flush_residue(&mut text, &mut tokens);
                        tokens.push(CondensedToken::Linkage(tail));
                        break;
                    }
                    return Err(IupacError::UnsupportedToken(
                        "unclosed linkage parenthesis".into(),
                    ));
                }
                let parenthetical: String = chars[start..i - 1].iter().collect();
                if parenthetical.contains('%') && !parenthetical.contains('-') {
                    // Probability annotations on substituents are part of
                    // the residue name: `GlcA6(?%)Me`, not a linkage token.
                    text.push('(');
                    text.push_str(&parenthetical);
                    text.push(')');
                } else {
                    flush_residue(&mut text, &mut tokens);
                    tokens.push(CondensedToken::Linkage(parenthetical));
                }
                continue;
            }
            '[' => {
                flush_residue(&mut text, &mut tokens);
                tokens.push(CondensedToken::BranchStart);
            }
            ']' => {
                flush_residue(&mut text, &mut tokens);
                tokens.push(CondensedToken::BranchEnd);
            }
            c => text.push(c),
        }
        i += 1;
    }
    flush_residue(&mut text, &mut tokens);
    Ok(tokens)
}

fn parse_condensed_linkage(text: &str) -> IupacResult<CondensedLinkage> {
    let normalized = text.replace('α', "a").replace('β', "b");
    let anomer = match normalized.chars().next() {
        Some('a' | 'A') => AnomericSymbol::Alpha,
        Some('b' | 'B') => AnomericSymbol::Beta,
        Some('o' | 'O') => AnomericSymbol::OpenChain,
        _ => AnomericSymbol::Unknown,
    };
    let (donor, remainder) = normalized
        .split_once('-')
        .ok_or_else(|| IupacError::UnsupportedToken(format!("invalid linkage ({text})")))?;
    let (bridge, acceptor) = if let Some((bridge, acceptor)) = remainder.rsplit_once('-') {
        (Some(bridge), acceptor)
    } else {
        (None, remainder)
    };
    let (probability, acceptor) = if let Some(end) = acceptor.find('%') {
        (
            Probability::parse_iupac_percent(&acceptor[..=end]),
            &acceptor[end + 1..],
        )
    } else {
        (None, acceptor)
    };
    let (map_code, child_modification_position, parent_modification_position) =
        if let Some(bridge) = bridge {
            parse_iupac_bridge(bridge).ok_or_else(|| {
                IupacError::UnsupportedToken(format!("unsupported bridge in linkage ({text})"))
            })?
        } else {
            (None, None, None)
        };
    Ok(CondensedLinkage {
        anomer,
        child_positions: parse_position_alternatives(donor),
        parent_positions: parse_position_alternatives(acceptor),
        probability,
        map_code,
        child_modification_position,
        parent_modification_position,
    })
}

fn bridge_templates() -> &'static [(&'static str, &'static str)] {
    &[
        ("*O*", "Anhydro"),
        ("*OC^XO*/3CO/6=O/3C", "Py"),
        ("*OC^SO*/3CO/6=O/3C", "(S)Py"),
        ("*OC^RO*/3CO/6=O/3C", "(R)Py"),
        ("*1OC^X*2/3CO/5=O/3C", "Py"),
        ("*1OC^RO*2/3CO/6=O/3C", "(R)Py"),
        ("*1OC^SO*2/3CO/6=O/3C", "(S)Py"),
        ("*S*", "SH"),
        ("*N*", "N"),
        ("*OSO*/3=O/3=O", "S"),
        ("*NS*/3=O/3=O", "NS"),
        ("*OCCCCO*/6=O/3=O", "Suc"),
        ("*OPO*/3O/3=O", "P"),
        ("*1OP^X*2/3O/3=O", "P"),
        ("*OPOPO*/5O/5=O/3O/3=O", "PyrP"),
        ("*OP^XOP^XOP^X*/7O/7=O/5O/5=O/3O/3=O", "Tri-P"),
        ("*1NCCOP^XO*2/6O/6=O", "PEtn"),
        ("*NCCOP^XOP^X*/8O/8=O/6O/6=O", "PPEtn"),
    ]
}

fn iupac_bridge_name(map_code: &str) -> Option<&'static str> {
    bridge_templates()
        .iter()
        .find_map(|(map, name)| (*map == map_code).then_some(*name))
}

fn parse_iupac_bridge(bridge: &str) -> Option<(Option<String>, Option<u8>, Option<u8>)> {
    for (map, name) in bridge_templates() {
        let Some(name_start) = bridge.find(name) else {
            continue;
        };
        let name_end = name_start + name.len();
        let child_position = match &bridge[..name_start] {
            "" | "?" => Some(None),
            value => value.parse().ok().map(Some),
        };
        let parent_position = match &bridge[name_end..] {
            "" | "?" => Some(None),
            value => value.parse().ok().map(Some),
        };
        let (Some(child_position), Some(parent_position)) = (child_position, parent_position)
        else {
            continue;
        };
        return Some((Some((*map).to_string()), child_position, parent_position));
    }
    None
}

/// Parse linkage positions from e.g. "a1-2" → (child_pos=1, parent_pos=2)
fn parse_linkage_positions(s: &str) -> Option<(CarbonPosition, CarbonPosition)> {
    let parts: Vec<&str> = s.split('-').collect();
    if parts.len() >= 2 {
        let child = parts[0]
            .chars()
            .filter(|c| c.is_ascii_digit())
            .collect::<String>();
        let parent = parts[parts.len() - 1]
            .chars()
            .filter(|c| c.is_ascii_digit())
            .collect::<String>();
        if let (Ok(cp), Ok(pp)) = (child.parse::<u8>(), parent.parse::<u8>()) {
            return Some((CarbonPosition(cp), CarbonPosition(pp)));
        }
    }
    None
}

struct ParsedIUPAC {
    residues: Vec<Monosaccharide>,
    parent_map: HashMap<usize, usize>, // child_idx -> parent_idx
    linkages: Vec<LinkageInfo>,
}

#[derive(Debug, Clone)]
struct LinkageInfo {
    anomeric: AnomericSymbol,
    child_pos: CarbonPosition,
    parent_pos: CarbonPosition,
}

/// Parses IUPAC condensed notation using direct GlycoShape-aware approach
/// Parses IUPAC condensed notation processing from LEFT to RIGHT (non-reducing to reducing end)
/// This matches GlycanFormatConverter's approach
fn parse_iupac_left_to_right(input: &str) -> IupacResult<ParsedIUPAC> {
    let mut residues: Vec<Monosaccharide> = Vec::new();
    let mut linkages: Vec<LinkageInfo> = Vec::new();
    let mut family: HashMap<usize, usize> = HashMap::new(); // child -> parent

    // Clean the input
    let cleaned = input
        .replace(['\u{00c2}', '\u{00a0}'], "")
        .replace(' ', "")
        .trim()
        .to_string();

    // Tokenize using GlycanFormatConverter approach
    let notations = glycanformatconverter_parse_notation(&cleaned);

    println!("DEBUG: Parsed notations (left to right): {:?}", notations);

    // Process each notation to create residues
    for notation in &notations {
        let residue = make_residue_from_notation(notation)?;
        residues.push(residue);

        // Extract linkage info from notation
        let linkage_info = extract_linkage_from_notation(notation);
        linkages.push(linkage_info);
    }

    // Build family relationships
    // In IUPAC: A-B-C means A connects to B, B connects to C (reducing end)
    // Process from reducing end backwards
    let num_residues = residues.len();

    // The reducing end is the last residue (no parent)
    // Others connect towards the reducing end
    for i in 0..num_residues - 1 {
        // Each residue (except the last) connects to the next residue towards reducing end
        family.insert(i, i + 1);
    }

    println!("DEBUG: Family map: {:?}", family);

    Ok(ParsedIUPAC {
        residues,
        parent_map: family,
        linkages,
    })
}

#[derive(Debug, Clone)]
enum Token {
    BranchStart,
    BranchEnd,
    Residue(String, LinkageInfo),
}

/// GlycanFormatConverter-style tokenizer (parseNotation function)
/// Processes the IUPAC string and extracts individual residue notations
fn glycanformatconverter_parse_notation(input: &str) -> Vec<String> {
    let mut ret = Vec::new();
    let mut node = String::new();

    let mut is_linkage = false;
    let mut is_sub = false;
    let mut is_donor_side = false;
    let mut is_acceptor_side = false;
    let mut is_bridge = false;
    let mut is_bisecting = false;

    let chars: Vec<char> = input.chars().collect();

    for (i, item) in chars.iter().enumerate() {
        // Handle bisecting case
        if is_bisecting && is_left_block_bracket(*item) {
            ret.push(node.clone());
            is_linkage = false;
            is_acceptor_side = false;
            is_bisecting = false;
            node.clear();
        }

        node.push(*item);

        // End of input
        if i == chars.len() - 1 {
            ret.push(node.clone());
            break;
        }

        if is_left_side_bracket(*item) {
            is_linkage = true;
            continue;
        }

        if is_linkage {
            if !is_donor_side && !is_acceptor_side && !is_bridge {
                if is_integer(*item) || is_anomeric_state(*item) {
                    is_donor_side = true;
                    continue;
                }
                if is_alphabet(*item) {
                    is_linkage = false;
                    continue;
                }
            }

            if is_donor_side {
                // Target to acceptor side
                if is_hyphen(*item) {
                    is_acceptor_side = true;
                    is_donor_side = false;
                    continue;
                }
            }

            // Parse acceptor side position
            if is_bridge && is_hyphen(*item) {
                is_bridge = false;
                is_acceptor_side = true;
                continue;
            }

            if is_acceptor_side {
                // Parse cross-linked substituent
                if is_alphabet(*item) {
                    if is_anomeric_state(*item) {
                        continue;
                    }
                    is_acceptor_side = false;
                    is_donor_side = false;
                    is_bridge = true;
                    continue;
                }
                // End linkage
                if is_right_side_bracket(*item) {
                    // Check bisecting
                    if i + 2 < chars.len()
                        && is_right_block_bracket(chars[i + 1])
                        && is_left_block_bracket(chars[i + 2])
                    {
                        is_bisecting = true;
                        continue;
                    }
                    ret.push(node.clone());
                    is_linkage = false;
                    is_acceptor_side = false;
                    node.clear();
                    continue;
                }
                continue;
            }
        }

        // Parse child of substituent
        if !is_linkage && node.is_empty() && is_integer(*item) {
            is_sub = true;
        }

        // Add substituent to list
        if is_sub && *item == ')' {
            ret.push(node.clone());
            node.clear();
            is_sub = false;
            is_linkage = false;
        }
    }

    ret
}

/// Check if a node has a child (following GlycanFormatConverter logic)
fn have_child_gfc(node_idx: usize, node_index: &HashMap<usize, String>) -> bool {
    if node_idx == 0 {
        return false; // Leaf end
    }

    let notation = node_index.get(&node_idx).map(|s| s.as_str()).unwrap_or("");

    // Has child if it doesn't start with '['
    !notation.starts_with('[')
}

/// Check if this is the start of a branch (notation starts with ']')
fn is_start_of_branch_gfc(notation: &str) -> bool {
    if notation.is_empty() {
        return false;
    }
    let first_char = notation.chars().next().unwrap();
    first_char == ']'
}

/// Pick all children in a branch (following GlycanFormatConverter logic)
fn pick_children_gfc(
    branch_idx: usize,
    reversed_nodes: &[usize],
    node_index: &HashMap<usize, String>,
) -> Vec<usize> {
    let mut children = Vec::new();
    let mut count = 0i32;
    let mut is_child = false;

    let branch_notation = node_index
        .get(&branch_idx)
        .map(|s| s.as_str())
        .unwrap_or("");

    if is_start_of_branch_gfc(branch_notation) {
        count = -1;
    }

    // Find the position of the branch in reversed_nodes
    let branch_pos = reversed_nodes
        .iter()
        .position(|&n| n == branch_idx)
        .unwrap_or(0);

    for (_i, &node) in reversed_nodes.iter().enumerate().skip(branch_pos + 1) {
        if is_child {
            children.push(node);
        }

        let notation = node_index.get(&node).map(|s| s.as_str()).unwrap_or("");

        // Control the count based on bracket patterns
        if count == 0 && !is_bisecting_gfc(notation, node_index) {
            if is_start_of_branch_gfc(notation) {
                break;
            }
            if notation.starts_with('[') {
                break;
            }
            if have_child_gfc(node, node_index) {
                break;
            }
        }

        if is_start_of_branch_gfc(notation) {
            count -= 1;
        }
        if notation.starts_with('[') {
            count += 1;
        }
        if is_bisecting_gfc(notation, node_index) {
            count -= 1;
        }

        if count == 0 {
            if is_bisecting_gfc(notation, node_index) || notation.starts_with('[') {
                is_child = true;
            }
            continue;
        }

        is_child = false;
    }

    children
}

/// Check if this is a bisecting pattern
fn is_bisecting_gfc(notation: &str, node_index: &HashMap<usize, String>) -> bool {
    // Find the current position in node_index
    let current_idx = node_index
        .iter()
        .find(|(_, n)| n.as_str() == notation)
        .map(|(i, _)| *i)
        .unwrap_or(0);

    if current_idx == 0 {
        return false;
    }

    if !notation.ends_with(']') {
        return false;
    }

    // Check if the next notation starts with '['
    let next_idx = current_idx + 1;
    if let Some(next_notation) = node_index.get(&next_idx) {
        return next_notation.starts_with('[');
    }

    false
}

// Helper functions for character classification
fn is_left_side_bracket(c: char) -> bool {
    c == '('
}

fn is_right_side_bracket(c: char) -> bool {
    c == ')'
}

fn is_left_block_bracket(c: char) -> bool {
    c == '['
}

fn is_right_block_bracket(c: char) -> bool {
    c == ']'
}

fn is_integer(c: char) -> bool {
    c.is_ascii_digit()
}

fn is_anomeric_state(c: char) -> bool {
    matches!(c, '\u{03B1}' | '\u{03B2}' | 'a' | 'b' | 'A' | 'B' | '?')
}

fn is_alphabet(c: char) -> bool {
    c.is_ascii_alphabetic()
}

fn is_hyphen(c: char) -> bool {
    c == '-'
}

/// Extract linkage info from notation
fn extract_linkage_from_notation(notation: &str) -> LinkageInfo {
    // Extract linkage part from notation like "Gal(a1-3)"
    let linkage_str = extract_linkage_string_from_notation(notation);

    if linkage_str.is_empty() {
        return LinkageInfo {
            anomeric: AnomericSymbol::Unknown,
            child_pos: CarbonPosition(1),
            parent_pos: CarbonPosition(1),
        };
    }

    parse_linkage_info(&linkage_str)
}

/// Extract linkage string from notation like "Gal(a1-3)" -> "a1-3"
fn extract_linkage_string_from_notation(notation: &str) -> String {
    // Pattern: Residue(anomeric-position-position)
    let re = cached_regex!(r"\(([abαβ?][\d?]-[\d?/]+)\)", "regex");
    if let Some(caps) = re.captures(notation)
        && let Some(linkage) = caps.get(1)
    {
        return linkage.as_str().to_string();
    }
    String::new()
}

/// Old tokenizer (kept for reference)
fn tokenize_with_brackets(input: &str) -> Vec<Token> {
    let mut tokens = Vec::new();
    let chars: Vec<char> = input.chars().collect();
    let mut i = 0;

    while i < chars.len() {
        match chars[i] {
            '[' => {
                tokens.push(Token::BranchStart);
                i += 1;
            }
            ']' => {
                tokens.push(Token::BranchEnd);
                i += 1;
            }
            '(' => {
                // Check if there's a residue name before the linkage (e.g., "Fuc(a1-2)")
                let linkage_start = i;
                let prev_residue_end = i;
                let mut prev_residue_start = 0;

                // Look for the start of the previous residue
                let mut found_prev_residue = false;
                for j in (0..i).rev() {
                    if matches!(chars[j], '(' | '[' | ']' | ')') {
                        prev_residue_start = j + 1;
                        found_prev_residue = true;
                        break;
                    }
                    // Stop if we hit a non-alphanumeric character
                    if !chars[j].is_alphanumeric() {
                        break;
                    }
                }

                // If we didn't find a delimiter, check if there's text at the beginning
                if !found_prev_residue && prev_residue_end > 0 {
                    prev_residue_start = 0;
                    found_prev_residue = true;
                }

                let prev_residue_name =
                    if found_prev_residue && prev_residue_start < prev_residue_end {
                        chars[prev_residue_start..prev_residue_end]
                            .iter()
                            .collect::<String>()
                    } else {
                        String::new()
                    };

                // Extract the linkage
                i += 1;
                let mut depth = 1;
                while i < chars.len() && depth > 0 {
                    match chars[i] {
                        '(' => depth += 1,
                        ')' => depth -= 1,
                        _ => {}
                    }
                    i += 1;
                }
                let linkage_end = i;

                // Extract the residue name after the linkage
                let next_residue_start = i;
                while i < chars.len() && (chars[i].is_alphabetic() || chars[i].is_ascii_digit()) {
                    i += 1;
                }
                let next_residue_end = i;
                let next_residue_name = chars[next_residue_start..next_residue_end]
                    .iter()
                    .collect::<String>();

                let linkage_str = chars[linkage_start + 1..linkage_end - 1]
                    .iter()
                    .collect::<String>();

                if !prev_residue_name.is_empty() {
                    // Pattern: Residue(linkage)Residue - the linkage belongs to the previous residue
                    println!(
                        "DEBUG: Found residue '{}' with linkage '{}'",
                        prev_residue_name, linkage_str
                    );
                    let linkage_info = parse_linkage_info(&linkage_str);
                    println!("DEBUG: Parsed linkage anomeric={:?}", linkage_info.anomeric);
                    tokens.push(Token::Residue(prev_residue_name, linkage_info));

                    // Add the next residue if it exists and won't be processed by another linkage
                    if !next_residue_name.is_empty() {
                        // Check if there's another linkage after this residue
                        let has_following_linkage = i < chars.len() && chars[i..].contains(&'(');
                        if !has_following_linkage {
                            // This is the reducing end
                            println!(
                                "DEBUG: Adding residue '{}' without linkage (reducing end)",
                                next_residue_name
                            );
                            let linkage_info = LinkageInfo {
                                anomeric: AnomericSymbol::Unknown,
                                child_pos: CarbonPosition(1),
                                parent_pos: CarbonPosition(1),
                            };
                            tokens.push(Token::Residue(next_residue_name, linkage_info));
                        }
                    }
                } else {
                    // Pattern: (linkage)Residue - the linkage belongs to the next residue
                    println!(
                        "DEBUG: Found residue '{}' with linkage '{}'",
                        next_residue_name, linkage_str
                    );
                    let linkage_info = parse_linkage_info(&linkage_str);
                    println!("DEBUG: Parsed linkage anomeric={:?}", linkage_info.anomeric);
                    tokens.push(Token::Residue(next_residue_name, linkage_info));
                }
            }
            c if c.is_alphabetic() => {
                // Extract a residue name (may include digits, letters, etc.)
                let start = i;
                while i < chars.len() && (chars[i].is_alphabetic() || chars[i].is_ascii_digit()) {
                    i += 1;
                }
                let residue_name = chars[start..i].iter().collect::<String>();

                // Check if the next character is '(' - if so, this residue has a linkage
                // and will be processed in the '(' case above
                if i < chars.len() && chars[i] == '(' {
                    continue; // Skip - will be processed in '(' case
                }

                // This residue has no linkage (likely the reducing end)
                println!(
                    "DEBUG: Found residue '{}' without linkage (reducing end?)",
                    residue_name
                );
                let linkage_info = LinkageInfo {
                    anomeric: AnomericSymbol::Unknown,
                    child_pos: CarbonPosition(1),
                    parent_pos: CarbonPosition(1),
                };
                tokens.push(Token::Residue(residue_name, linkage_info));
            }
            _ => {
                // Skip other characters
                i += 1;
            }
        }
    }

    tokens
}

fn parse_linkage_info(s: &str) -> LinkageInfo {
    let parts: Vec<&str> = s.split('-').collect();
    if parts.len() >= 2 {
        let anomeric = extract_anomeric_symbol(parts[0]);
        let child_pos = extract_last_number(parts[0]).unwrap_or(1);
        let parent_pos = extract_last_number(parts[parts.len() - 1]).unwrap_or(1);
        LinkageInfo {
            anomeric,
            child_pos: CarbonPosition(child_pos),
            parent_pos: CarbonPosition(parent_pos),
        }
    } else {
        LinkageInfo {
            anomeric: AnomericSymbol::Unknown,
            child_pos: CarbonPosition(1),
            parent_pos: CarbonPosition(1),
        }
    }
}

fn extract_anomeric_symbol(s: &str) -> AnomericSymbol {
    for c in s.chars() {
        match c {
            '\u{03B1}' | 'a' | 'A' => return AnomericSymbol::Alpha,
            '\u{03B2}' | 'b' | 'B' => return AnomericSymbol::Beta,
            'o' | 'O' => return AnomericSymbol::OpenChain,
            _ => continue,
        }
    }
    AnomericSymbol::Unknown
}

fn extract_last_number(s: &str) -> Option<u8> {
    let mut digits = String::new();
    for c in s.chars().rev() {
        if c.is_ascii_digit() {
            digits.push(c);
        } else if c == '?' {
            return Some(0);
        } else {
            break;
        }
    }
    digits.chars().rev().collect::<String>().parse().ok()
}

fn anomeric_prefix(sym: AnomericSymbol) -> String {
    match sym {
        AnomericSymbol::Alpha => "a".into(),
        AnomericSymbol::Beta => "b".into(),
        AnomericSymbol::OpenChain => "o".into(),
        AnomericSymbol::Unknown => "u".into(),
    }
}

/// Open/unknown ketoses and ulosonic acids have distinct WURCS carbon
/// descriptors.  Reducing-end normalization must retain that chemistry.
fn unknown_anomeric_prefix(residue: &Monosaccharide) -> String {
    if residue.anomeric_prefix.starts_with("Aa")
        || residue.anomeric_prefix.starts_with("AU")
        || residue.anomeric_prefix.starts_with("AO")
    {
        "AUd".into()
    } else if residue.anomeric_prefix.starts_with('h') {
        "hU".into()
    } else {
        "u".into()
    }
}

fn make_residue_from_notation(notation: &str) -> IupacResult<Monosaccharide> {
    Ok(make_residue_from_name_with_anomeric(notation, None))
}

fn make_residue_from_name(name: &str) -> Monosaccharide {
    make_residue_from_name_with_anomeric(name, None)
}

fn make_residue_from_name_with_anomeric(
    name: &str,
    anomeric_override: Option<AnomericSymbol>,
) -> Monosaccharide {
    let base = strip_common_prefixes(name);
    let is_d = name.starts_with("D-") || name.starts_with("d-");
    let is_l = name.starts_with("L-") || name.starts_with("l-");

    // A ring letter may follow the three-letter stem of a derived name
    // (`GulpN`, `GlcpNAc`, `Neup5Ac`, `GalfNAc`); read the name without it.
    let (stem_ring, stem_base) = split_stem_ring(&base);
    let registry_match = (!base.starts_with("Hex2NAc4NAc6d"))
        .then(|| registry_kind_prefix(&stem_base))
        .flatten();
    if let Some((kind, matched_len)) = registry_match {
        let base = stem_base;
        let mut residue = if kind.unique_residue().is_some() {
            residue_from_kind(kind).expect("valid static residue registry entry")
        } else {
            let carrier = match kind {
                ResidueKind::Sia => ResidueKind::NulO,
                ResidueKind::Unknown | ResidueKind::Assigned => ResidueKind::Hex,
                _ => unreachable!("only display-only registry entries omit WURCS"),
            };
            let mut residue =
                residue_from_kind(carrier).expect("valid display carrier registry entry");
            residue.residue_kind = Some(kind);
            residue
        };
        apply_explicit_configuration(&mut residue, kind, is_d, is_l);
        // `registry_kind_prefix` deliberately returns the dictionary name
        // length so aliases and modification suffixes can be handled below.
        // A trailing `p`/`f` is nevertheless part of the IUPAC residue name
        // (for example `Araf`, `Galf`, and `Fruf`) and must select the WURCS
        // ring closure rather than being treated as an unknown modification.
        let ring_suffix_len = base[matched_len..]
            .chars()
            .next()
            .filter(|character| matches!(character, 'p' | 'f'))
            .map(char::len_utf8)
            .unwrap_or(0);
        apply_ring_suffix(&mut residue, &base[..matched_len + ring_suffix_len]);
        if let Some(ring) = stem_ring {
            apply_ring_suffix(&mut residue, ring.encode_utf8(&mut [0; 4]));
        }
        if let Some(symbol) = anomeric_override {
            residue.anomeric_symbol = symbol;
            if residue.anomeric_prefix.starts_with('h') {
                residue.anomeric_prefix = "ha".into();
            } else if residue.anomeric_prefix.starts_with('A') {
                residue.anomeric_prefix = "Aad".into();
            } else {
                residue.anomeric_prefix = "a".into();
            }
        }
        // Parse the complete IUPAC name so context-sensitive substitutions
        // (notably Bac[2Ac,4Ac]) retain their N-acetyl rather than being
        // mistaken for ordinary O-acetyl groups.
        merge_extra_modifications(&mut residue, &base);
        // The kind hint names the registry entry the text started from.
        // Once the name adds substituents (`GalfNAc`) or the configuration is
        // inverted, the residue is named by its chemistry instead.
        if residue
            .residue_kind
            .is_some_and(|kind| kind.unique_residue().is_some())
        {
            let mut probe = residue.clone();
            probe.residue_kind = None;
            if let Some(kind) = classify_residue(&probe) {
                residue.residue_kind = Some(kind);
            }
        }
        return residue;
    }

    let is_sialic_acid =
        base.starts_with("Neu") || base.starts_with("Sia") || base.starts_with("Kdn");
    let is_ulosonic_acid = is_sialic_acid || base.starts_with("Kdo") || base.starts_with("KDO");
    let is_ketose = base.starts_with("Fru")
        || base.starts_with("Psi")
        || base.starts_with("Sor")
        || base.starts_with("Tag");

    if let Some((skeleton, default_anomeric_sym)) = lookup_skeleton(&base, is_d, is_l) {
        let anomeric_symbol = match anomeric_override {
            Some(AnomericSymbol::Alpha) => AnomericSymbol::Alpha,
            Some(AnomericSymbol::Beta) => AnomericSymbol::Beta,
            Some(AnomericSymbol::OpenChain) => AnomericSymbol::OpenChain,
            Some(AnomericSymbol::Unknown) | None => match default_anomeric_sym {
                'a' => AnomericSymbol::Alpha,
                'b' => AnomericSymbol::Beta,
                _ => AnomericSymbol::Unknown,
            },
        };

        let anomeric_position = if is_ulosonic_acid || is_ketose {
            2u8
        } else if base.len() > 2 {
            1u8
        } else {
            0u8
        };

        // The WURCS terminal `m` in residues such as Fuc/Rha denotes a
        // deoxy backbone, not a furanose ring. IUPAC `p`/`f` notation (or
        // the common condensed default) determines ring size instead.
        let ring = if name.starts_with("aldehyde-") || name.starts_with("keto-") {
            RingClosure::Open
        } else if base.ends_with('f') {
            RingClosure::Furanose
        } else {
            RingClosure::Pyranose
        };
        let backbone_len = skeleton.chars().filter(char::is_ascii_digit).count() as u8;
        let mods = extract_name_modifications(name);

        let ring_end = if base.starts_with("Fuc") || base.starts_with("Rha") {
            Some(5)
        } else if is_ulosonic_acid {
            Some(6)
        } else if is_ketose {
            Some(5)
        } else {
            if ring == RingClosure::Pyranose {
                Some(5)
            } else if ring == RingClosure::Furanose {
                Some(4)
            } else {
                None
            }
        };

        let ring_start = if is_ulosonic_acid || is_ketose {
            Some(2)
        } else {
            Some(1)
        };

        // The leading WURCS skeleton descriptor is not the IUPAC anomer.
        // Ordinary cyclic aldoses in this dictionary use `a`; alpha/beta is
        // encoded separately after the anomeric position (`-1a` / `-1b`).
        let anomeric_prefix = if is_ulosonic_acid {
            "Aad".to_string()
        } else if is_ketose {
            if anomeric_override.is_some() {
                "ha".to_string()
            } else {
                "hU".to_string()
            }
        } else {
            "a".to_string()
        };

        Monosaccharide::new(
            backbone_len,
            skeleton.to_string(),
            vec![],
            ring,
            ring_start,
            ring_end,
            anomeric_position,
            anomeric_symbol,
            anomeric_prefix,
            mods,
        )
    } else {
        let guessed_len = base.chars().filter(|c| c.is_alphabetic()).count() as u8;
        let skeleton = "x".repeat(guessed_len as usize) + "h";
        let anomeric_symbol = anomeric_override.unwrap_or(AnomericSymbol::Unknown);
        Monosaccharide::new(
            guessed_len.max(4),
            skeleton,
            vec![],
            RingClosure::Pyranose,
            Some(1),
            Some(5),
            1,
            anomeric_symbol,
            anomeric_prefix(anomeric_symbol),
            vec![],
        )
        .with_display_name(base)
    }
}

/// Split a ring letter that follows a three-letter stem out of a residue
/// name: `GulpN` → (`p`, `GulN`), `Galf` → (`f`, `Gal`). Names without one
/// are returned unchanged.
fn split_stem_ring(name: &str) -> (Option<char>, String) {
    let bytes = name.as_bytes();
    if bytes.len() >= 4
        && bytes[0].is_ascii_uppercase()
        && bytes[1].is_ascii_lowercase()
        && bytes[2].is_ascii_lowercase()
        && matches!(bytes[3], b'p' | b'f')
        && bytes.get(4).is_none_or(|next| !next.is_ascii_lowercase())
    {
        (
            Some(bytes[3] as char),
            format!("{}{}", &name[..3], &name[4..]),
        )
    } else {
        (None, name.to_string())
    }
}

/// Every registry name and alias with its kind, longest first (built once).
fn registry_names_longest_first() -> &'static [(ResidueKind, &'static str)] {
    static NAMES: std::sync::OnceLock<Vec<(ResidueKind, &'static str)>> =
        std::sync::OnceLock::new();
    NAMES.get_or_init(|| {
        let mut candidates = Vec::new();
        for kind in ResidueKind::ALL {
            candidates.push((*kind, kind.canonical_name()));
            candidates.extend(kind.aliases().iter().map(|alias| (*kind, *alias)));
        }
        candidates.sort_by_key(|(_, candidate)| std::cmp::Reverse(candidate.len()));
        candidates
    })
}

fn registry_kind_prefix(name: &str) -> Option<(ResidueKind, usize)> {
    registry_names_longest_first()
        .iter()
        .find_map(|&(kind, candidate)| {
            // `get` rather than slicing: the name may hold non-ASCII text ("α"), and a
            // registry name is ASCII, so a match always ends on a character boundary.
            if !name.get(..candidate.len())?.eq_ignore_ascii_case(candidate) {
                return None;
            }
            let suffix = &name[candidate.len()..];
            (suffix.is_empty()
                || suffix.starts_with(|character: char| {
                    character.is_ascii_digit() || matches!(character, 'p' | 'f' | '[')
                }))
            .then_some((kind, candidate.len()))
        })
}

/// The default absolute configuration of a residue name is the one of its
/// registry UniqueRES (SNFG: L for Ara, Fuc, Ido, IdoA, Rha, Alt, AltA, Sor
/// and Api and the names derived from them, D for the others).
fn default_is_l(kind: ResidueKind) -> bool {
    kind.default_configuration() == Some('L')
}

fn apply_explicit_configuration(
    residue: &mut Monosaccharide,
    kind: ResidueKind,
    is_d: bool,
    is_l: bool,
) {
    if kind.is_generic() || (!is_d && !is_l) || is_l == default_is_l(kind) {
        return;
    }
    residue.skeleton_code = residue
        .skeleton_code
        .chars()
        .map(|character| match character {
            '1' => '2',
            '2' => '1',
            other => other,
        })
        .collect();
    // The semantic hint describes the default SNFG identity. An explicitly
    // inverted configuration must be classified from its chemistry.
    residue.residue_kind = None;
}

fn apply_ring_suffix(residue: &mut Monosaccharide, matched_name: &str) {
    if matched_name.ends_with('f') {
        residue.ring = RingClosure::Furanose;
        residue.ring_end = residue.ring_start.map(|start| start + 3);
    } else if matched_name.ends_with('p') {
        residue.ring = RingClosure::Pyranose;
        residue.ring_end = residue.ring_start.map(|start| start + 4);
    }
}

fn merge_extra_modifications(residue: &mut Monosaccharide, name: &str) {
    if name.is_empty() {
        return;
    }
    let extra = extract_name_modifications(name);
    for mut modification in extra {
        if let Some(existing) = residue.modifications.iter_mut().find(|existing| {
            existing.position == modification.position
                && existing.descriptor == "N"
                && (modification.descriptor.starts_with("NCC")
                    || modification.descriptor == "OCC/3=O")
        }) {
            // Bacillosamine's UniqueRES uses bare N at positions 2/4 (as do
            // Pse, Leg and Neu at 5/7).  An explicit Ac suffix at an amino
            // position acetylates that nitrogen: it is an N-acetyl group.
            if modification.descriptor == "OCC/3=O" {
                modification.descriptor = "NCC/3=O".into();
            }
            *existing = modification;
        } else if !residue.modifications.iter().any(|existing| {
            existing.position == modification.position
                && existing.descriptor == modification.descriptor
        }) {
            residue.modifications.push(modification);
        }
    }
}

fn strip_common_prefixes(name: &str) -> String {
    let prefixes = ["aldehyde-", "keto-", "d-", "l-", "D-", "L-"];
    for prefix in &prefixes {
        if let Some(stripped) = name.strip_prefix(prefix) {
            return stripped.to_string();
        }
    }
    name.to_string()
}

fn lookup_skeleton(base: &str, is_d: bool, is_l: bool) -> Option<(&str, char)> {
    if base.starts_with("Glc") {
        if base.contains("A") && !base.contains("NAc") {
            Some(("2122Ah", 'b'))
        } else {
            Some(("2122h", 'b'))
        }
    } else if base.starts_with("Man") {
        Some((if is_l { "2211h" } else { "1122h" }, 'a'))
    } else if base.starts_with("Gal") {
        if base.contains("A") && !base.contains("NAc") {
            // GlycanFormatConverter's authoritative GalA descriptor is
            // a2112A (SNFGNodeDescriptor.GALA).
            Some(("2112Ah", 'a'))
        } else {
            Some(("2112h", 'a'))
        }
    } else if base.starts_with("Ido") {
        if base.contains("A") && !base.contains("NAc") {
            Some(("2121Ah", 'a'))
        } else {
            Some(("2122h", 'a'))
        }
    } else if base.starts_with("Fuc") {
        Some((if is_d { "2112m" } else { "1221m" }, 'a'))
    } else if base.starts_with("Neu") || base.starts_with("Sia") {
        Some(("21122h", 'a'))
    } else if base.starts_with("Xyl") {
        Some(("212h", 'b'))
    } else if base.starts_with("Rib") {
        if base.contains('f') {
            Some(("222h", 'a'))
        } else {
            Some(("212h", 'a'))
        }
    } else if base.starts_with("Ara") {
        Some((if is_d { "122h" } else { "211h" }, 'a'))
    } else if base.starts_with("Lyx") {
        // GlycanFormatConverter BaseTypeDictionary: D-Lyx=112, L-Lyx=221.
        Some((if is_d { "112h" } else { "221h" }, 'b'))
    } else if base.starts_with("Kdn") {
        Some(("21122h", 'a'))
    } else if base.starts_with("Kdo") || base.starts_with("KDO") {
        Some(("1122h", 'a'))
    } else if base.starts_with("Bac") {
        Some(("2122m", 'a'))
    } else if base.starts_with("Hex2NAc4NAc6d") {
        Some(("xxxxm", 'a'))
    } else if base.starts_with("Fru") {
        Some(("122h", 'b'))
    } else if base.starts_with("Psi") {
        Some(("222h", 'b'))
    } else if base.starts_with("Sor") {
        Some(("121h", 'b'))
    } else if base.starts_with("Tag") {
        Some(("112h", 'b'))
    } else if base.starts_with("Qui") {
        Some(("2122m", 'a'))
    } else if base.starts_with("Alt") {
        Some(("2111h", 'a'))
    } else if base.starts_with("All") {
        Some(("2222h", 'a'))
    } else if base.starts_with("Gul") {
        Some((if is_l { "1121h" } else { "2122h" }, 'a'))
    } else if base.starts_with("Tal") {
        Some((if is_l { "2221h" } else { "2112h" }, 'a'))
    } else if base.starts_with("Rha") {
        Some((if is_d { "1122m" } else { "2211m" }, 'a'))
    } else {
        None
    }
}

fn extract_name_modifications(name: &str) -> Vec<Modification> {
    let mut mods = Vec::new();
    let name_lower = name.to_lowercase();
    let base_lower = strip_common_prefixes(name).to_lowercase();

    // `NAc` after a position number is an extra acetamido group at that
    // carbon (`dHexNAc4NAc`); a bare `NAc` is the 2-acetamido of the name.
    let positional_nac = cached_regex!(r"([0-9]+)(?:\(([^)]+)\))?NAc", "positional N-acetyl regex");
    let bare_nac = cached_regex!(r"(?i)(?:^|[^0-9)])nac", "N-acetyl regex");
    if bare_nac.is_match(name) || name_lower.contains("nacetyl") {
        mods.push(Modification {
            position: CarbonPosition(2),
            descriptor: "NCC/3=O".into(),
            probability: None,
        });
    }
    for captures in positional_nac.captures_iter(name) {
        if let Ok(position) = captures[1].parse::<u8>()
            && position > 0
        {
            mods.push(Modification {
                position: CarbonPosition(position),
                descriptor: "NCC/3=O".into(),
                probability: captures
                    .get(2)
                    .and_then(|value| parse_substituent_probability(value.as_str())),
            });
        }
    }
    if name_lower.contains("ngc") || name_lower.contains("nglycolyl") {
        mods.push(Modification {
            position: CarbonPosition(2),
            descriptor: "NCCO/3=O".into(),
            probability: None,
        });
    }

    let is_sialic_acid = base_lower.starts_with("neu") || base_lower.starts_with("sia");
    let is_bacillosamine = base_lower.contains("bac");
    if is_sialic_acid {
        if name_lower.contains("5ac") || name_lower.contains("nac") {
            mods.push(Modification {
                position: CarbonPosition(5),
                descriptor: "NCC/3=O".into(),
                probability: None,
            });
        }
        if name_lower.contains("5gc") || name_lower.contains("ngc") {
            mods.push(Modification {
                position: CarbonPosition(5),
                descriptor: "NCCO/3=O".into(),
                probability: None,
            });
        }
    }

    // O-acetyl substituents such as Neu5Ac9Ac and Rha2Ac.  Do not treat
    // the `NAc` part of amino sugars as an O-acetyl substituent.
    let acetyl_re = cached_regex!(r"([0-9]+)(?:\(([^)]+)\))?Ac", "acetyl regex");
    for captures in acetyl_re.captures_iter(name) {
        let position = captures[1].parse::<u8>().unwrap_or(0);
        if position > 0 && !(is_sialic_acid && position == 5) {
            mods.push(Modification {
                position: CarbonPosition(position),
                descriptor: if is_bacillosamine {
                    "NCC/3=O".into()
                } else {
                    "OCC/3=O".into()
                },
                probability: captures
                    .get(2)
                    .and_then(|value| parse_substituent_probability(value.as_str())),
            });
        }
    }

    // A phosphate (`Man6P`, `GlcNAc1P`); `PCho` is phosphocholine.
    let phosphate_re = cached_regex!(r"([0-9]+)(?:\(([^)]+)\))?P([A-Za-z]?)", "phosphate regex");
    for captures in phosphate_re.captures_iter(name) {
        if captures
            .get(3)
            .is_some_and(|next| !next.as_str().is_empty())
        {
            continue;
        }
        if let Ok(position) = captures[1].parse::<u8>()
            && position > 0
        {
            mods.push(Modification {
                position: CarbonPosition(position),
                descriptor: "OPO/3O/3=O".into(),
                probability: captures
                    .get(2)
                    .and_then(|value| parse_substituent_probability(value.as_str())),
            });
        }
    }

    let pcho_re = cached_regex!(r"([0-9]+)(?:\(([^)]+)\))?PCho", "phosphocholine regex");
    for captures in pcho_re.captures_iter(name) {
        if let Ok(position) = captures[1].parse::<u8>() {
            mods.push(Modification {
                position: CarbonPosition(position),
                descriptor: "OP^XOCCNC/7C/7C/3O/3=O".into(),
                probability: captures
                    .get(2)
                    .and_then(|value| parse_substituent_probability(value.as_str())),
            });
        }
    }

    // IUPAC sources use both grouped (`2,3Me2`) and sequential
    // (`2Me3Me`) methyl notation. Expand every listed carbon; matching only
    // the final number would silently lose earlier methyl groups. Keep the
    // grouped expression separate so the trailing count in `Me2` cannot be
    // mistaken for the next position in a sequential expression.
    let grouped_methyl_re = cached_regex!(
        r"([0-9]+(?:,[0-9]+)+)(?:\(([^)]+)\))?Me[0-9]*",
        "grouped methyl regex"
    );
    let sequential_methyl_re = cached_regex!(r"([0-9]+)(?:\(([^)]+)\))?Me", "methyl regex");
    for captures in grouped_methyl_re
        .captures_iter(name)
        .chain(sequential_methyl_re.captures_iter(name))
    {
        let probability = captures
            .get(2)
            .and_then(|value| parse_substituent_probability(value.as_str()));
        for position in captures[1]
            .split(',')
            .filter_map(|value| value.parse::<u8>().ok())
        {
            mods.push(Modification {
                position: CarbonPosition(position),
                descriptor: "OC".into(),
                probability,
            });
        }
    }

    let bytes = name.as_bytes();
    let mut i = 0;

    while i < bytes.len() {
        if i + 1 < bytes.len() && bytes[i] == b'N' && bytes[i + 1] == b'S' {
            let after_ns = &name[i + 2..];
            if !after_ns.is_empty() && after_ns.starts_with(|c: char| c.is_ascii_digit()) {
                mods.push(Modification {
                    position: CarbonPosition(2),
                    descriptor: "NSO/3=O/3=O".into(),
                    probability: None,
                });

                let mut j = i + 2;
                while j < bytes.len() && bytes[j].is_ascii_digit() {
                    j += 1;
                }
                if j < bytes.len() && bytes[j] == b'S' {
                    let pos_str = &name[i + 2..j];
                    if let Ok(pos) = pos_str.parse::<u8>()
                        && pos > 0
                        && !mods
                            .iter()
                            .any(|m| m.position.0 == pos && m.descriptor.contains("OSO"))
                    {
                        mods.push(Modification {
                            position: CarbonPosition(pos),
                            descriptor: "OSO/3=O/3=O".into(),
                            probability: None,
                        });
                    }
                }
                i = j + 1;
                continue;
            } else {
                mods.push(Modification {
                    position: CarbonPosition(2),
                    descriptor: "NSO/3=O/3=O".into(),
                    probability: None,
                });
                i += 2;
                continue;
            }
        }

        // `6S` is an O-sulfate wherever it follows (`GlcNAc6S`, `GlcN6S`);
        // the N-sulfate is `NS` (`GlcNS6S`), read above.
        if i + 1 < bytes.len() && bytes[i].is_ascii_digit() && bytes[i + 1] == b'S' {
            let pos = bytes[i] - b'0';
            if pos > 0
                && !mods
                    .iter()
                    .any(|m| m.position.0 == pos && m.descriptor.contains("OSO"))
            {
                mods.push(Modification {
                    position: CarbonPosition(pos),
                    descriptor: "OSO/3=O/3=O".into(),
                    probability: None,
                });
            }
            i += 2;
            continue;
        }

        if i + 1 < bytes.len() && bytes[i].is_ascii_digit() && bytes[i + 1] == b's' {
            let pos = bytes[i] - b'0';
            if pos > 0
                && !mods
                    .iter()
                    .any(|m| m.position.0 == pos && m.descriptor.contains("OSO"))
            {
                mods.push(Modification {
                    position: CarbonPosition(pos),
                    descriptor: "OSO/3=O/3=O".into(),
                    probability: None,
                });
            }
            i += 2;
            continue;
        }

        i += 1;
    }

    mods
}

fn parse_substituent_probability(value: &str) -> Option<Probability> {
    // Substituent probabilities use `6(50%,80%)Ac`, whereas glycosidic
    // linkage probabilities use `1-50,80%4`.
    let normalized = value
        .split(',')
        .map(|part| part.trim().trim_end_matches('%'))
        .collect::<Vec<_>>()
        .join(",");
    Probability::parse_iupac_percent(&format!("{normalized}%"))
}

pub fn write_iupac_condensed(graph: &ResidueGraph) -> IupacResult<String> {
    write_iupac_condensed_impl(graph, true)
}

/// Serialize a graph to canonical IUPAC condensed without reusing a
/// preserved source string from parsing.
pub fn write_iupac_condensed_canonical(graph: &ResidueGraph) -> IupacResult<String> {
    write_iupac_condensed_impl(graph, false)
}

fn write_iupac_condensed_impl(graph: &ResidueGraph, preserve_source: bool) -> IupacResult<String> {
    if preserve_source && let Some(source) = graph.source_iupac() {
        return Ok(source.to_string());
    }
    let inner = graph.inner();
    if inner.node_count() == 0 {
        return Ok(String::new());
    }
    if graph.is_composition() {
        return Ok(write_composition_with(graph, residue_to_iupac_name));
    }
    if !graph.undefined_modifications().is_empty() {
        return Err(IupacError::UnrepresentableInFormat {
            residue: "undefined substituent fragment".into(),
            format: "IUPAC",
        });
    }
    if let Some(modification) = graph
        .inner()
        .node_weights()
        .flat_map(|residue| {
            let registry_modifications = classify_residue_configuration(residue)
                .and_then(|(kind, _)| residue_from_kind(kind).ok())
                .map(|template| template.modifications)
                .unwrap_or_default();
            residue.modifications.iter().filter(move |modification| {
                !iupac_modification_is_representable(&modification.descriptor)
                    && !registry_modifications.iter().any(|registered| {
                        registered.position == modification.position
                            && registered.descriptor == modification.descriptor
                    })
            })
        })
        .next()
    {
        return Err(IupacError::UnrepresentableInFormat {
            residue: format!("WURCS MAP {}", modification.descriptor),
            format: "IUPAC",
        });
    }
    if let Some(map_code) = inner
        .edge_weights()
        .filter_map(|linkage| linkage.map_code.as_deref())
        .find(|map_code| iupac_bridge_name(map_code).is_none())
    {
        return Err(IupacError::UnrepresentableInFormat {
            residue: format!("WURCS MAP bridge {map_code}"),
            format: "IUPAC",
        });
    }
    if let Some(residue) = inner
        .node_weights()
        .find(|residue| !residue_has_iupac_name(residue))
    {
        return Err(IupacError::UnrepresentableInFormat {
            residue: format!("{} (no IUPAC condensed name)", unique_residue_text(residue)),
            format: "IUPAC",
        });
    }

    let root = graph
        .root()
        .unwrap_or_else(|| petgraph::graph::NodeIndex::from(0u32));

    let reducing_end = reducing_end_suffix(inner, root);
    if inner.node_count() == 1 {
        if let Some(res) = inner.node_weight(root) {
            return Ok(format!("{}{reducing_end}", residue_to_iupac_name(res)));
        }
        return Ok(String::new());
    }

    let mut anchor_labels: HashMap<petgraph::graph::NodeIndex, String> = HashMap::new();
    for (index, undefined) in graph.undefined_linkages().iter().enumerate() {
        for parent in &undefined.parents {
            anchor_labels
                .entry(parent.residue)
                .or_default()
                .push_str(&format!("{}$", index + 1));
        }
    }
    let mut result = serialize_iupac_tree_with_labels(inner, root, &anchor_labels);
    result.push_str(&reducing_end);
    for (index, undefined) in graph.undefined_linkages().iter().enumerate().rev() {
        let fragment = serialize_iupac_tree(inner, undefined.child);
        let residue = inner.node_weight(undefined.child);
        let anomer = residue
            .map(|value| value.anomeric_symbol.to_char())
            .unwrap_or('x');
        let donor = undefined
            .child_positions
            .iter()
            .map(|position| display_position(*position))
            .collect::<Vec<_>>()
            .join("/");
        let mut acceptors = Vec::new();
        for parent in &undefined.parents {
            for position in &parent.positions {
                let position = display_position(*position);
                if !acceptors.contains(&position) {
                    acceptors.push(position);
                }
            }
        }
        result = format!(
            "{}({}{}-{})={}\u{24},{result}",
            fragment,
            anomer,
            donor,
            acceptors.join("/"),
            index + 1
        );
    }
    if let Some(edge) = inner.edge_references().find(|edge| {
        edge.target() == root && (edge.weight().repeat.is_some() || edge.weight().cyclic)
    }) {
        let linkage = edge.weight();
        let acceptor = linkage
            .parent_positions()
            .map(|position| position.0.to_string())
            .collect::<Vec<_>>()
            .join("/");
        let donor = linkage
            .child_positions()
            .map(|position| position.0.to_string())
            .collect::<Vec<_>>()
            .join("/");
        let anomer = inner
            .node_weight(root)
            .map(|residue| residue.anomeric_symbol.to_char())
            .unwrap_or('x');
        result = if let Some(repeat) = &linkage.repeat {
            format!(
                "[{}){}({}{}-]{}",
                acceptor,
                result,
                anomer,
                donor,
                repeat.to_wurcs()
            )
        } else {
            format!("{}){}({}{}-", acceptor, result, anomer, donor)
        };
    }
    Ok(result)
}

/// `(a1-`, `(b2-` or `(?1-` when the reducing end is a ring form whose
/// anomeric carbon WURCS declares (`a2122h-1a_1-5`); empty for an open or
/// unspecified reducing end (`u2122h`) and for the closing residue of a
/// repeat or cycle, whose anomer belongs to the closing linkage.
fn reducing_end_suffix(
    inner: &petgraph::graph::Graph<Monosaccharide, Linkage>,
    root: petgraph::graph::NodeIndex,
) -> String {
    if inner
        .edges_directed(root, petgraph::Direction::Incoming)
        .any(|edge| edge.weight().repeat.is_some() || edge.weight().cyclic)
    {
        return String::new();
    }
    let Some(residue) = inner.node_weight(root) else {
        return String::new();
    };
    if residue.anomeric_position == 0 || residue.display_name.is_some() {
        return String::new();
    }
    let anomer = match residue.anomeric_symbol {
        AnomericSymbol::Alpha => 'a',
        AnomericSymbol::Beta => 'b',
        AnomericSymbol::Unknown => '?',
        AnomericSymbol::OpenChain => return String::new(),
    };
    format!("({anomer}{}-", residue.anomeric_position)
}

fn iupac_modification_is_representable(descriptor: &str) -> bool {
    descriptor == "N"
        || descriptor == "OC"
        || descriptor == "OCC/3=O"
        || descriptor == "OPO/3O/3=O"
        || descriptor.contains("NC")
        || descriptor.contains("NSO")
        || descriptor.contains("OSO")
        || descriptor.contains("P^XOCCNC")
}

fn serialize_iupac_tree(
    inner: &petgraph::graph::Graph<Monosaccharide, Linkage>,
    root: petgraph::graph::NodeIndex,
) -> String {
    serialize_iupac_tree_with_labels(inner, root, &HashMap::new())
}

fn serialize_iupac_tree_with_labels(
    inner: &petgraph::graph::Graph<Monosaccharide, Linkage>,
    root: petgraph::graph::NodeIndex,
    labels: &HashMap<petgraph::graph::NodeIndex, String>,
) -> String {
    let mut visited = std::collections::HashSet::new();
    serialize_iupac_subtree(inner, root, &mut visited, labels)
}

fn serialize_iupac_subtree(
    inner: &petgraph::graph::Graph<Monosaccharide, Linkage>,
    node: petgraph::graph::NodeIndex,
    visited: &mut std::collections::HashSet<petgraph::graph::NodeIndex>,
    labels: &HashMap<petgraph::graph::NodeIndex, String>,
) -> String {
    if !visited.insert(node) {
        return String::new();
    }

    let mut children: Vec<_> = inner
        .edges_directed(node, petgraph::Direction::Outgoing)
        .map(|edge| (edge.target(), edge.weight().clone()))
        .filter(|(_, linkage)| linkage.repeat.is_none() && !linkage.cyclic)
        .filter(|(child, _)| !visited.contains(child))
        .collect();
    children.sort_by_key(|(_, linkage)| (linkage.parent_position.0, linkage.child_position.0));

    let child_text = |child, linkage: &Linkage, visited: &mut std::collections::HashSet<_>| {
        let subtree = serialize_iupac_subtree(inner, child, visited, labels);
        let anomer = inner
            .node_weight(child)
            .map(|residue| match residue.anomeric_symbol {
                AnomericSymbol::Unknown => '?',
                symbol => symbol.to_char(),
            })
            .unwrap_or('x');
        let child_positions = linkage
            .child_positions()
            .map(display_position)
            .collect::<Vec<_>>()
            .join("/");
        let parent_positions = linkage
            .parent_positions()
            .map(display_position)
            .collect::<Vec<_>>()
            .join("/");
        let probability = linkage
            .parent_probability
            .map(Probability::to_iupac_percent)
            .unwrap_or_default();
        let middle = if let Some(map_code) = linkage.map_code.as_deref() {
            let name = iupac_bridge_name(map_code).unwrap_or("");
            let child_modification_position = linkage
                .child_modification_position
                .map(|position| position.to_string())
                .unwrap_or_default();
            let parent_modification_position = linkage
                .parent_modification_position
                .map(|position| position.to_string())
                .unwrap_or_default();
            format!("-{child_modification_position}{name}{parent_modification_position}-")
        } else {
            "-".to_string()
        };
        format!(
            "{}({}{}{}{}{})",
            subtree, anomer, child_positions, middle, probability, parent_positions
        )
    };

    let mut result = String::new();
    if let Some((main_child, linkage)) = children.first() {
        result.push_str(&child_text(*main_child, linkage, visited));
        for (branch_child, branch_linkage) in children.iter().skip(1) {
            result.push('[');
            result.push_str(&child_text(*branch_child, branch_linkage, visited));
            result.push(']');
        }
    }
    if let Some(residue) = inner.node_weight(node) {
        if let Some(label) = labels.get(&node) {
            result.push_str(label);
        }
        result.push_str(&residue_to_iupac_name(residue));
    }
    result
}

fn display_position(position: CarbonPosition) -> String {
    if position.0 == 0 {
        "?".to_string()
    } else {
        position.0.to_string()
    }
}

/// IUPAC condensed name of one residue.
///
/// Registry residues are named by their SNFG name, with `D-`/`L-` when the
/// absolute configuration differs from the name's default (`D-Fuc`, `L-Man`,
/// `D-Araf`) and the ring letter when the ring differs from the default
/// pyranose (`Araf`, `Galf`, `Fruf`). Substituents that are not part of the
/// name follow it (`Neu5Ac9Ac`, `GlcNAc6PCho`, `Bac2Ac4Ac`, `dHexNAc4NAc`).
fn residue_to_iupac_name(residue: &Monosaccharide) -> String {
    if let Some(name) = residue.display_name.as_deref() {
        return name.to_string();
    }
    match classify_residue_configuration(residue) {
        Some((kind, inverted)) if kind.unique_residue().is_some() => {
            registry_residue_name(residue, kind, inverted)
        }
        _ => legacy_residue_name(residue),
    }
}

/// Whether the residue has an IUPAC condensed name: one that reads back as
/// the same residue. A registry residue (or its enantiomer) without
/// substituents beyond its own has one. Other names are guessed from the
/// skeleton (`Neu5Ac`, `Kdn`, `Res4`) or carry substituents the notation may
/// not spell, and are read back: a name that reads back as another residue
/// (an undetermined centre `x` written as if known, a heptose written
/// `GalA`, a skeleton with no name written `Res4`, a 4-amino group left out
/// of `Fuc`) would lose information silently.
fn residue_has_iupac_name(residue: &Monosaccharide) -> bool {
    if residue.display_name.is_some() {
        return true;
    }
    if let Some((kind, _)) = classify_residue_configuration(residue)
        && kind.unique_residue().is_some()
    {
        let template = residue_from_kind(kind)
            .map(|template| template.modifications)
            .unwrap_or_default();
        let only_own = residue.modifications.iter().all(|modification| {
            template
                .iter()
                .any(|required| is_named_modification(required, modification))
        });
        if only_own {
            return true;
        }
    }
    let name = residue_to_iupac_name(residue);
    let text = match residue.anomeric_symbol {
        _ if residue.anomeric_position == 0 => name,
        AnomericSymbol::OpenChain => name,
        AnomericSymbol::Alpha => format!("{name}(a{}-", residue.anomeric_position),
        AnomericSymbol::Beta => format!("{name}(b{}-", residue.anomeric_position),
        AnomericSymbol::Unknown => format!("{name}(?{}-", residue.anomeric_position),
    };
    let Ok(graph) = parse_iupac_condensed(&text) else {
        return false;
    };
    let Some(parsed) = graph.root().and_then(|root| graph.residue(root)) else {
        return false;
    };
    unique_residue_text(parsed) == unique_residue_text(residue)
}

/// The WURCS UniqueRES of one residue (`a2122h-1b_1-5`).
fn unique_residue_text(residue: &Monosaccharide) -> String {
    let mut graph = ResidueGraph::new();
    let node = graph.add_residue(residue.clone());
    graph.set_root(node);
    crabwurcs_core::write_wurcs(&graph)
        .ok()
        .and_then(|wurcs| {
            let start = wurcs.find('[')? + 1;
            let end = wurcs[start..].find(']')? + start;
            Some(wurcs[start..end].to_string())
        })
        .unwrap_or_else(|| residue.skeleton_code.clone())
}

/// Whether `actual` is the modification the registry entry's own name
/// carries at that position (the `NAc` of GlcNAc, the `N` of GlcN).
fn is_named_modification(required: &Modification, actual: &Modification) -> bool {
    if required.position != actual.position {
        return false;
    }
    if required.descriptor.starts_with("NCCO") {
        return actual.descriptor.starts_with("NCCO");
    }
    if required.descriptor.starts_with("NCC") {
        return actual.descriptor.starts_with("NCC") && !actual.descriptor.starts_with("NCCO");
    }
    required.descriptor == actual.descriptor
}

/// Byte offset at which a ring letter belongs in a residue name: after a
/// three-letter stem (`Gal|f`, `Gal|fNAc`, `Neu|p5Ac`), else at the end.
fn ring_letter_offset(name: &str) -> usize {
    let bytes = name.as_bytes();
    let has_stem = bytes.len() >= 3
        && bytes[0].is_ascii_uppercase()
        && bytes[1].is_ascii_lowercase()
        && bytes[2].is_ascii_lowercase();
    if has_stem && (bytes.len() == 3 || !bytes[3].is_ascii_lowercase()) {
        3
    } else {
        name.len()
    }
}

fn registry_residue_name(residue: &Monosaccharide, kind: ResidueKind, inverted: bool) -> String {
    let template = residue_from_kind(kind)
        .map(|template| template.modifications)
        .unwrap_or_default();
    let mut name = kind.canonical_name().to_string();

    // The registry identifies an N-sulfated hexosamine as its underlying
    // HexN family. Preserve the chemically specific `NS` suffix in text
    // notations instead of degrading GlcNS to GlcN.
    let named_n_sulfate = name.ends_with('N')
        && residue.modifications.iter().any(|modification| {
            modification.descriptor.contains("NSO")
                && template.iter().any(|required| {
                    required.position == modification.position && required.descriptor == "N"
                })
        });
    if named_n_sulfate {
        name.push('S');
    }

    let ring = match (residue.ring, kind.default_is_furanose()) {
        (RingClosure::Furanose, Some(false)) => Some('f'),
        (RingClosure::Pyranose, Some(true)) => Some('p'),
        _ => None,
    };
    if let Some(ring) = ring {
        name.insert(ring_letter_offset(&name), ring);
    }

    for modification in &residue.modifications {
        if template
            .iter()
            .any(|required| is_named_modification(required, modification))
            || (named_n_sulfate && modification.descriptor.contains("NSO"))
        {
            continue;
        }
        // An acyl group on one of the name's own amino groups is written
        // without the N (Bac2Ac4Ac, Pse5Ac7Ac); any other N-acetyl is an extra
        // acetamido group (dHexNAc4NAc).
        let on_named_amine = template.iter().any(|required| {
            required.position == modification.position && required.descriptor == "N"
        });
        let substituent = if on_named_amine && modification.descriptor.starts_with("NCCO") {
            Some("Gc")
        } else if on_named_amine && modification.descriptor.starts_with("NCC") {
            Some("Ac")
        } else if modification.descriptor == "NCC/3=O" {
            Some("NAc")
        } else if modification.descriptor == "OC" {
            Some("Me")
        } else if modification.descriptor == "OCC/3=O" {
            Some("Ac")
        } else if modification.descriptor.contains("OSO") {
            Some("S")
        } else if modification.descriptor.contains("P^XOCCNC") {
            Some("PCho")
        } else if modification.descriptor == "OPO/3O/3=O" {
            Some("P")
        } else {
            None
        };
        if let Some(substituent) = substituent {
            push_substituent(&mut name, modification, substituent);
        }
    }

    if inverted && let Some(default) = kind.default_configuration() {
        let configuration = if default == 'L' { "D-" } else { "L-" };
        name.insert_str(0, configuration);
    }
    name
}

fn push_substituent(name: &mut String, modification: &Modification, substituent: &str) {
    name.push_str(&modification.position.0.to_string());
    if let Some(probability) = modification.probability {
        let annotation = probability.to_iupac_percent();
        let annotation = annotation
            .split(',')
            .map(|part| {
                if part.ends_with('%') {
                    part.to_string()
                } else {
                    format!("{part}%")
                }
            })
            .collect::<Vec<_>>()
            .join(",");
        name.push('(');
        name.push_str(&annotation);
        name.push(')');
    }
    name.push_str(substituent);
}

/// Names residues that are neither a registry entry nor the enantiomer of
/// one (kept from earlier releases for uncommon skeletons).
fn legacy_residue_name(residue: &Monosaccharide) -> String {
    let skeleton = &residue.skeleton_code;
    let bare = skeleton
        .strip_suffix(['h', 'm', 'x', 'a', 'd'])
        .unwrap_or(skeleton);

    if bare.is_empty() {
        return format!("Sug{}", skeleton.len());
    }

    let bac_n_positions = residue
        .modifications
        .iter()
        .filter(|modification| modification.descriptor.contains("NCC"))
        .map(|modification| modification.position.0)
        .collect::<std::collections::HashSet<_>>();
    let is_bac = skeleton.ends_with('m')
        && bare == "2122"
        && bac_n_positions.contains(&2)
        && bac_n_positions.contains(&4);
    let is_kdo = bare == "1122" && residue.anomeric_prefix.starts_with('A');
    let is_sialic = bare == "21122" && matches!(residue.anomeric_prefix.as_str(), "Aad" | "AUd");
    let has_ngc = residue
        .modifications
        .iter()
        .any(|modification| modification.descriptor.contains("NCCO"));
    let has_nac = residue
        .modifications
        .iter()
        .any(|modification| modification.descriptor.contains("NCC"));

    let registry_name = classify_residue(residue).map(|kind| kind.canonical_name().to_string());
    let mut name = registry_name.unwrap_or_else(|| match bare {
        "21122" if is_sialic && has_ngc => "Neu5Gc".to_string(),
        "21122" if is_sialic && has_nac => "Neu5Ac".to_string(),
        "21122" if is_sialic => "Kdn".to_string(),
        "2122" if is_bac => "Bac".to_string(),
        "1122" if is_kdo => "Kdo".to_string(),
        "2211" if skeleton.ends_with('m') => "Rha".to_string(),
        "2122" if skeleton.ends_with('m') => "Qui".to_string(),
        "2112" if skeleton.ends_with('m') => "Fuc".to_string(),
        "2122" => {
            let mut name = String::from("Glc");
            for m in &residue.modifications {
                if m.descriptor.contains("NSO") {
                    name.push_str("NS");
                } else if m.descriptor == "N" {
                    name.push('N');
                } else if m.descriptor.contains("NCCO") {
                    name.push_str("NGc");
                } else if m.descriptor.contains("NCC") || m.descriptor.contains("NC") {
                    name.push_str("NAc");
                }
            }
            name
        }
        "2112" if residue.ring == RingClosure::Furanose => "Galf".to_string(),
        "2112" => {
            let mut name = String::from("Gal");
            for m in &residue.modifications {
                if m.descriptor.contains("NSO") {
                    name.push_str("NS");
                } else if m.descriptor == "N" {
                    name.push('N');
                } else if m.descriptor.contains("NCCO") {
                    name.push_str("NGc");
                } else if m.descriptor.contains("NCC") || m.descriptor.contains("NC") {
                    name.push_str("NAc");
                }
            }
            name
        }
        "2121A" => "IdoA".to_string(),
        "122" if residue.anomeric_prefix.starts_with('h') => "Fruf".to_string(),
        "222" if residue.anomeric_prefix.starts_with('h') => "Psif".to_string(),
        "222" if residue.ring == RingClosure::Furanose => "Ribf".to_string(),
        "121" if residue.anomeric_prefix.starts_with('h') => "Sorp".to_string(),
        "112" if residue.anomeric_prefix.starts_with('h') => "Tagp".to_string(),
        "221" => "Lyxp".to_string(),
        "211" if residue.ring == RingClosure::Furanose => "Araf".to_string(),
        "211" => "Ara".to_string(),
        "1221" => "Fuc".to_string(),
        "1122" => "Man".to_string(),
        _ if bare.contains("2122") => {
            let mut name = String::from("GlcA");
            if bare.contains('d') {
                name = String::from("IdoA");
            }
            name
        }
        _ if bare.contains("2112") => {
            let mut name = String::from("GalA");
            if bare.contains('d') {
                name = String::from("IdoA");
            }
            name
        }
        _ if bare.contains('d') && bare.len() <= 5 => "Fuc".to_string(),
        _ if bare.contains("d21122") => "Neu5Ac".to_string(),
        _ => format!("Res{}", bare.len()),
    });

    // The registry identifies an N-sulfated hexosamine as its underlying
    // HexN family. Preserve the chemically specific `NS` suffix in text
    // notations instead of degrading GlcNS to GlcN.
    if name.ends_with('N')
        && residue
            .modifications
            .iter()
            .any(|modification| modification.descriptor.contains("NSO"))
    {
        name.push('S');
    }

    for modification in &residue.modifications {
        let already_in_base = (modification.descriptor.contains("NC")
            && (name.contains("NAc") || name.contains("NGc") || name.starts_with("Neu")))
            || (modification.descriptor.contains("NSO") && name.contains("NS"))
            || (modification.descriptor == "N" && name.ends_with('N'));
        if already_in_base {
            continue;
        }
        let substituent = if name.starts_with("Bac") && modification.descriptor.contains("NCC") {
            Some("Ac")
        } else if modification.descriptor == "OC" {
            Some("Me")
        } else if modification.descriptor == "OCC/3=O" {
            Some("Ac")
        } else if modification.descriptor.contains("OSO") {
            Some("S")
        } else if modification.descriptor.contains("P^XOCCNC") {
            Some("PCho")
        } else if modification.descriptor == "OPO/3O/3=O" {
            Some("P")
        } else {
            None
        };
        if let Some(substituent) = substituent {
            name.push_str(&modification.position.0.to_string());
            if let Some(probability) = modification.probability {
                let annotation = probability.to_iupac_percent();
                let annotation = annotation
                    .split(',')
                    .map(|part| {
                        if part.ends_with('%') {
                            part.to_string()
                        } else {
                            format!("{part}%")
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(",");
                name.push('(');
                name.push_str(&annotation);
                name.push(')');
            }
            name.push_str(substituent);
        }
    }
    name
}

pub fn parse_iupac_extended(input: &str) -> IupacResult<ResidueGraph> {
    let mut cleaned = input.replace(' ', "");
    if cleaned.is_empty() {
        return Err(IupacError::UnsupportedToken("empty input".into()));
    }
    if let Some(mut graph) = parse_composition_notation(&cleaned, |name| {
        let (stereo, raw_name) = if let Some(rest) = name.strip_prefix("D-") {
            ("D-", rest)
        } else if let Some(rest) = name.strip_prefix("L-") {
            ("L-", rest)
        } else {
            ("", name)
        };
        format!("{}{}", stereo, normalize_extended_residue(raw_name))
    })? {
        graph.set_source_iupac_extended(input.trim().to_string());
        return Ok(graph);
    }
    let repeat_boundary = cached_regex!(
        r"(?P<anom>[αβ?])-(?:(?P<stereo>[DL])-)?(?P<name>[A-Za-z0-9,]+)-\((?P<donor>[0-9?/]+)(?:→|->)](?P<count>[nN0-9?-]+)$",
        "extended repeat boundary regex"
    );
    cleaned = repeat_boundary
        .replace(&cleaned, |caps: &regex::Captures<'_>| {
            let anomer = match &caps["anom"] {
                "α" => "a",
                "β" => "b",
                _ => "?",
            };
            let stereo = caps
                .name("stereo")
                .map(|value| format!("{}-", value.as_str()))
                .unwrap_or_default();
            format!(
                "{}{}({}{}-]{}",
                stereo,
                normalize_extended_residue(&caps["name"]),
                anomer,
                &caps["donor"],
                &caps["count"]
            )
        })
        .to_string();
    let cyclic_boundary = cached_regex!(
        r"(?P<anom>[αβ?])-(?:(?P<stereo>[DL])-)?(?P<name>[A-Za-z0-9,]+)-\((?P<donor>[0-9?/]+)(?:→|->)$",
        "extended cyclic boundary regex"
    );
    cleaned = cyclic_boundary
        .replace(&cleaned, |caps: &regex::Captures<'_>| {
            let anomer = match &caps["anom"] {
                "α" => "a",
                "β" => "b",
                _ => "?",
            };
            let stereo = caps
                .name("stereo")
                .map(|value| format!("{}-", value.as_str()))
                .unwrap_or_default();
            format!(
                "{}{}({}{}-",
                stereo,
                normalize_extended_residue(&caps["name"]),
                anomer,
                &caps["donor"]
            )
        })
        .to_string();
    let closure_prefix = cached_regex!(
        r"^(?P<open>\[?)(?P<position>[0-9?/]+)\)-",
        "extended closure prefix regex"
    );
    cleaned = closure_prefix
        .replace(&cleaned, "$open$position)")
        .to_string();
    let bridge_linkage = cached_regex!(
        r"(?P<anom>[αβ?])-(?:(?P<stereo>[DL])-)?(?P<name>[^\[\]]+?)-\((?P<donor>[0-9?]+)-(?P<bridge>[0-9?]*(?:Anhydro|\(S\)Py|\(R\)Py|PPEtn|PEtn|PyrP|Tri-P|Suc|NS|SH|Py|P|S|N)[0-9?]*)→(?P<acceptor>[0-9?/]+)\)-?",
        "extended bridge regex"
    );
    cleaned = bridge_linkage
        .replace_all(&cleaned, |caps: &regex::Captures<'_>| {
            let anomer = match &caps["anom"] {
                "α" => "a",
                "β" => "b",
                _ => "?",
            };
            let stereo = caps
                .name("stereo")
                .map(|value| format!("{}-", value.as_str()))
                .unwrap_or_default();
            format!(
                "{}{}({}{}-{}-{})",
                stereo,
                normalize_extended_residue(&caps["name"]),
                anomer,
                &caps["donor"],
                &caps["bridge"],
                &caps["acceptor"]
            )
        })
        .to_string();
    let residue_linkage = cached_regex!(
        r"(?P<anom>[αβ?])-(?:(?P<stereo>[DL])-)?(?P<name>[^\[\]]+?)-\((?P<donor>[0-9?]+)(?:→|->|-)(?P<acceptor>(?:[?0-9.,]+%)?[0-9?/]+)\)-?",
        "extended IUPAC regex"
    );
    let condensed = residue_linkage
        .replace_all(&cleaned, |caps: &regex::Captures<'_>| {
            let anomer = match &caps["anom"] {
                "α" => "a",
                "β" => "b",
                _ => "?",
            };
            let name = normalize_extended_residue(&caps["name"]);
            let stereo = caps
                .name("stereo")
                .map(|value| format!("{}-", value.as_str()))
                .unwrap_or_default();
            format!(
                "{}{}({}{}-{})",
                stereo, name, anomer, &caps["donor"], &caps["acceptor"]
            )
        })
        .replace("]-", "]")
        .replace("-[", "[");
    let root_re = cached_regex!(
        r"(?:(?P<stereo>[DL])-)?(?P<name>[A-Za-z0-9,]+)$",
        "extended root regex"
    );
    let condensed = root_re.replace(&condensed, |caps: &regex::Captures<'_>| {
        let stereo = caps
            .name("stereo")
            .map(|value| format!("{}-", value.as_str()))
            .unwrap_or_default();
        format!("{}{}", stereo, normalize_extended_residue(&caps["name"]))
    });
    let mut graph = parse_iupac_condensed(&condensed)?;
    graph.set_source_iupac_extended(input.trim().to_string());
    Ok(graph)
}

pub fn write_iupac_extended(graph: &ResidueGraph) -> IupacResult<String> {
    if let Some(source) = graph.source_iupac_extended() {
        return Ok(source.to_string());
    }
    if graph.is_composition() {
        return Ok(write_composition_with(graph, |residue| {
            let condensed = residue_to_iupac_name(residue);
            extended_name_with_stereo(&condensed)
        }));
    }
    let condensed = write_iupac_condensed(graph)?;
    let bridge_linked = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)\((?P<anom>[abx?])(?P<donor>[0-9?/]+)-(?P<bridge>[0-9?]*(?:Anhydro|\(S\)Py|\(R\)Py|PPEtn|PEtn|PyrP|Tri-P|Suc|NS|SH|Py|P|S|N)[0-9?]*)-(?P<acceptor>[0-9?/]+)\)",
        "condensed bridge regex"
    );
    let condensed = bridge_linked
        .replace_all(&condensed, |caps: &regex::Captures<'_>| {
            let greek = match &caps["anom"] {
                "a" => "α",
                "b" => "β",
                _ => "?",
            };
            format!(
                "{}-{}-({}-{}→{})-",
                greek,
                extended_name_with_stereo(&caps["name"]),
                &caps["donor"],
                &caps["bridge"],
                &caps["acceptor"]
            )
        })
        .to_string();
    let linked = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)\((?P<anom>[abx?])(?P<donor>[0-9?/]+)-(?P<acceptor>(?:[?0-9.,]+%)?[0-9?/]+)\)",
        "condensed IUPAC regex"
    );
    let mut extended = linked
        .replace_all(&condensed, |caps: &regex::Captures<'_>| {
            let greek = match &caps["anom"] {
                "a" => "α",
                "b" => "β",
                _ => "?",
            };
            format!(
                "{}-{}-( {}→{} )-",
                greek,
                extended_name_with_stereo(&caps["name"]),
                &caps["donor"],
                &caps["acceptor"]
            )
            .replace(' ', "")
        })
        .to_string();
    let repeat_root = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)\((?P<anom>[abx?])(?P<donor>[0-9?/]+)-](?P<count>[nN0-9?-]+)$",
        "condensed repeat root regex"
    );
    extended = repeat_root
        .replace(&extended, |caps: &regex::Captures<'_>| {
            let greek = match &caps["anom"] {
                "a" => "α",
                "b" => "β",
                _ => "?",
            };
            format!(
                "{}-{}-({}→]{}",
                greek,
                extended_name_with_stereo(&caps["name"]),
                &caps["donor"],
                &caps["count"]
            )
        })
        .to_string();
    let cyclic_root = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)\((?P<anom>[abx?])(?P<donor>[0-9?/]+)-$",
        "condensed cyclic root regex"
    );
    extended = cyclic_root
        .replace(&extended, |caps: &regex::Captures<'_>| {
            let greek = match &caps["anom"] {
                "a" => "α",
                "b" => "β",
                _ => "?",
            };
            format!(
                "{}-{}-({}→",
                greek,
                extended_name_with_stereo(&caps["name"]),
                &caps["donor"]
            )
        })
        .to_string();
    let closure_prefix = cached_regex!(
        r"^(?P<open>\[?)(?P<position>[0-9?/]+)\)",
        "condensed closure prefix regex"
    );
    extended = closure_prefix
        .replace(&extended, "$open$position)-")
        .to_string();
    extended = extended.replace("-[", "[");

    // The reducing-end residue has no anomer/linkage in condensed notation.
    let root = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)$",
        "condensed root regex"
    );
    extended = root
        .replace(&extended, |caps: &regex::Captures<'_>| {
            extended_name_with_stereo(&caps["name"])
        })
        .to_string();
    Ok(extended)
}

fn normalize_extended_residue(name: &str) -> String {
    let mut result = name.to_string();
    for (from, to) in [
        ("Neup5Ac", "Neu5Ac"),
        ("Neup5Gc", "Neu5Gc"),
        ("GlcpNAc", "GlcNAc"),
        ("GalpNAc", "GalNAc"),
        ("ManpNAc", "ManNAc"),
        ("Glcp", "Glc"),
        ("Galp", "Gal"),
        ("Manp", "Man"),
        ("Fucp", "Fuc"),
        ("Xylp", "Xyl"),
        ("Rhap", "Rha"),
        ("Araf", "Araf"),
        ("Ribf", "Ribf"),
        ("IdopA", "IdoA"),
    ] {
        result = result.replace(from, to);
    }

    // GlycoShape's extended notation writes sulfates as, for example,
    // `GlcN2S`, `GlcN2,6S2`, `GlcN2,3,6S3`, or `Gal3,6S2`. Position 2 is an
    // N-sulfate for an amino sugar; all other positions are O-sulfates.
    // Expand the grouped count notation into the condensed suffix consumed
    // by `extract_name_modifications`.
    let n_sulfate_re = cached_regex!(
        r"^(?P<base>[A-Za-z]+)N(?P<positions>[0-9]+(?:,[0-9]+)*)S[0-9]*$",
        "extended N-sulfate regex"
    );
    if let Some(captures) = n_sulfate_re.captures(&result) {
        let positions = captures["positions"]
            .split(',')
            .filter_map(|position| position.parse::<u8>().ok())
            .collect::<Vec<_>>();
        if positions.contains(&2) {
            let o_sulfates = positions
                .into_iter()
                .filter(|position| *position != 2)
                .map(|position| format!("{position}S"))
                .collect::<String>();
            return format!("{}NS{o_sulfates}", &captures["base"]);
        }
    }

    let o_sulfate_re = cached_regex!(
        r"^(?P<base>[A-Za-z]+)(?P<positions>[0-9]+(?:,[0-9]+)*)S[0-9]*$",
        "extended O-sulfate regex"
    );
    if let Some(captures) = o_sulfate_re.captures(&result) {
        let suffix = captures["positions"]
            .split(',')
            .filter(|position| !position.is_empty())
            .map(|position| format!("{position}S"))
            .collect::<String>();
        return format!("{}{suffix}", &captures["base"]);
    }
    result
}

/// One IUPAC condensed residue name taken apart: `D-Araf` is configuration
/// `D`, core `Ara`, ring `f`; `Neu5Ac9Ac` is core `Neu5Ac`, substituents
/// `9Ac`; `GlcNS6S` is core `GlcNS`, substituents `6S`.
struct ResidueText {
    configuration: Option<char>,
    core: String,
    ring: Option<char>,
    substituents: String,
    /// Registry entry of the core, when the core is one.
    kind: Option<ResidueKind>,
    /// Registry entry the core's three-letter stem belongs to (`Glc` for
    /// `GlcNS`), used for the default configuration of unregistered cores.
    family: Option<ResidueKind>,
}

impl ResidueText {
    fn parse(name: &str) -> Self {
        let (configuration, rest) = if let Some(rest) = name.strip_prefix("D-") {
            (Some('D'), rest)
        } else if let Some(rest) = name.strip_prefix("L-") {
            (Some('L'), rest)
        } else {
            (None, name)
        };
        // A ring letter after a three-letter stem: `Galf`, `Neup5Ac`, `GalfNAc`.
        let (mut ring, text) = split_stem_ring(rest);
        let substituent = cached_regex!(
            r"^[0-9]+(?:\([^)]*\))?(?:PCho|NAc|Ac|Me|S)",
            "substituent regex"
        );
        let (kind, mut core, mut remainder) = match registry_kind_prefix(&text) {
            Some((kind, length)) => (
                Some(kind),
                text[..length].to_string(),
                text[length..].to_string(),
            ),
            None => {
                // Unregistered core (`GlcNS`): it ends where the first
                // numbered substituent begins.
                let split = (0..=text.len())
                    .filter(|index| text.is_char_boundary(*index))
                    .find(|index| {
                        *index > 0
                            && (*index == text.len() || substituent.is_match(&text[*index..]))
                    })
                    .unwrap_or(text.len());
                (None, text[..split].to_string(), text[split..].to_string())
            }
        };
        if ring.is_none()
            && let Some(letter) = remainder.chars().next().filter(|c| matches!(c, 'p' | 'f'))
        {
            ring = Some(letter);
            remainder.remove(0);
        }
        // `GlcNS` is the hexosamine with its N-sulfate, not GlcN + O-sulfate.
        if kind.is_some_and(|kind| kind.canonical_name().ends_with('N'))
            && remainder.starts_with('S')
            && !remainder.starts_with("S,")
        {
            core.push('S');
            remainder.remove(0);
        }
        let family = kind.or_else(|| {
            text.get(..3)
                .and_then(registry_kind_prefix)
                .map(|(kind, _)| kind)
        });
        Self {
            configuration,
            core,
            ring,
            substituents: remainder,
            kind,
            family,
        }
    }

    fn is_generic(&self) -> bool {
        self.kind.is_some_and(ResidueKind::is_generic)
    }

    /// Written configuration letter: the explicit one, else the default of
    /// the residue name; none for generic or unknown names.
    fn configuration_letter(&self) -> Option<char> {
        if self.is_generic() {
            return None;
        }
        self.configuration
            .or_else(|| self.family.and_then(ResidueKind::default_configuration))
    }

    /// Core with its ring letter (the name's default ring unless stated,
    /// pyranose for all but Api): `Galf`, `GlcpNAc`, `Apif`.
    fn core_with_ring(&self) -> String {
        let mut core = self.core.clone();
        if !self.is_generic() {
            let default = match self.kind.and_then(ResidueKind::default_is_furanose) {
                Some(true) => 'f',
                _ => 'p',
            };
            core.insert(ring_letter_offset(&core), self.ring.unwrap_or(default));
        }
        core
    }
}

fn extended_residue_name(name: &str) -> String {
    let text = ResidueText::parse(name);
    if text.kind.is_none() && text.family.is_none() {
        return name.to_string();
    }
    format!("{}{}", text.core_with_ring(), text.substituents)
}

fn extended_name_with_stereo(name: &str) -> String {
    let text = ResidueText::parse(name);
    if text.kind.is_none() && text.family.is_none() {
        return name.to_string();
    }
    let extended = format!("{}{}", text.core_with_ring(), text.substituents);
    match text.configuration_letter() {
        Some(letter) => format!("{letter}-{extended}"),
        None => extended,
    }
}

/// IUPAC substituent suffix (`9Ac`, `2Me3Me`, `6PCho`) as a GLYCAM list
/// (`[9A]`, `[2Me,3Me]`, `[6PC]`). Bacillosamine keeps `Ac` for its
/// N-acetyl groups (`DBacp[2Ac,4Ac]`). Suffixes GLYCAM has no code for are
/// kept as written so that reading them back fails instead of losing them.
fn glycam_substituent_list(substituents: &str, kind: Option<ResidueKind>) -> String {
    if substituents.is_empty() {
        return String::new();
    }
    let token = cached_regex!(
        r"(?P<position>[0-9]+)(?P<code>PCho|NAc|Ac|Me|S)",
        "substituent token regex"
    );
    let mut items = Vec::new();
    let mut consumed = 0;
    for captures in token.captures_iter(substituents) {
        let whole = captures.get(0).expect("match");
        if whole.start() != consumed {
            return format!("[{substituents}]");
        }
        consumed = whole.end();
        let code = match &captures["code"] {
            "Ac" if kind == Some(ResidueKind::Bac) => "Ac",
            "Ac" => "A",
            "PCho" => "PC",
            other => other,
        };
        items.push(format!("{}{code}", &captures["position"]));
    }
    if consumed != substituents.len() {
        return format!("[{substituents}]");
    }
    format!("[{}]", items.join(","))
}

const GLYCAM_TO_COMMON: &[(&str, &str)] = &[
    ("Glc", "Glc"),
    ("Gal", "Gal"),
    ("Man", "Man"),
    ("Fuc", "Fuc"),
    ("Xyl", "Xyl"),
    ("Ara", "Ara"),
    ("Rha", "Rha"),
    ("Rib", "Rib"),
    ("GlcNAc", "GlcNAc"),
    ("GalNAc", "GalNAc"),
    ("ManNAc", "ManNAc"),
    ("Neup5Ac", "Neu5Ac"),
    ("Neup5Gc", "Neu5Gc"),
    ("Kdn", "KDN"),
    ("GlcA", "GlcA"),
    ("GalA", "GalA"),
    ("IdoA", "IdoA"),
];

fn glycam_to_common(name: &str) -> &str {
    for (glycam, common) in GLYCAM_TO_COMMON {
        if name == *glycam {
            return common;
        }
    }
    name
}

/// GlycoShape's GLYCAM spelling of the 2,4-diacetamido-2,4,6-trideoxyhexose
/// whose stereochemistry is not specified (WURCS `xxxxm_2*NCC/3=O_4*NCC/3=O`).
/// GLYCAM itself has no residue for it; the spelling is read and written so
/// that the GlycoShape name of this residue survives a round trip.
const GLYCOSHAPE_DIACETAMIDO_TRIDEOXYHEXOSE: &str = "[2,4-diacetimido-2,4,6-trideoxyhexose]";

/// A GlyTouCan accession (`G` + five digits + two letters, also written with
/// a hyphen as `G60371D-N`) is a database identifier, not a notation.
fn glytoucan_accession(value: &str) -> Option<String> {
    let compact = value.replace('-', "");
    let accession = cached_regex!(r"^G[0-9]{5}[A-Z]{2}$", "accession regex");
    accession.is_match(&compact).then_some(compact)
}

fn accession_error(accession: &str, format: &str) -> IupacError {
    IupacError::UnsupportedToken(format!(
        "{accession} is a GlyTouCan accession, not a {format} sequence; crabWURCS does not look accessions up"
    ))
}

/// Translate one GLYCAM substituent list (the text inside `[...]` after a
/// residue, for example `9A`, `2Me,3Me`, `6PC` or `2Ac,4Ac`) into the IUPAC
/// condensed suffix read by [`extract_name_modifications`]. Unknown codes are
/// an error: a substituent must never be dropped silently.
fn glycam_substituents_to_iupac(list: &str) -> IupacResult<String> {
    let code = cached_regex!(
        r"^(?P<position>[0-9]+)(?P<code>A|Ac|Me|S|PC)$",
        "GLYCAM substituent regex"
    );
    let mut suffix = String::new();
    for item in list.split(',') {
        let captures = code.captures(item.trim()).ok_or_else(|| {
            IupacError::UnsupportedToken(format!("unsupported GLYCAM substituent [{list}]"))
        })?;
        suffix.push_str(&captures["position"]);
        suffix.push_str(match &captures["code"] {
            "A" | "Ac" => "Ac",
            "Me" => "Me",
            "S" => "S",
            "PC" => "PCho",
            _ => unreachable!("checked by the regex"),
        });
    }
    Ok(suffix)
}

/// Check every substituent list of a GLYCAM sequence before it is rewritten.
/// Branch brackets always hold a linkage (`-`); substituent lists never do.
fn validate_glycam_substituents(sequence: &str) -> IupacResult<()> {
    let bracket = cached_regex!(r"\[([^\[\]]*)\]", "GLYCAM bracket regex");
    for captures in bracket.captures_iter(sequence) {
        let content = &captures[1];
        if !content.contains('-') {
            glycam_substituents_to_iupac(content)?;
        }
    }
    Ok(())
}

pub fn parse_glycam(input: &str) -> IupacResult<ResidueGraph> {
    let mut cleaned = input.replace(' ', "");
    if cleaned.is_empty() {
        return Err(IupacError::UnsupportedToken("empty input".into()));
    }
    if let Some(mut graph) = parse_composition_notation(&cleaned, normalize_glycam_residue)? {
        graph.set_source_glycam(input.trim().to_string());
        return Ok(graph);
    }
    cleaned = cleaned.replace(GLYCOSHAPE_DIACETAMIDO_TRIDEOXYHEXOSE, "DHex2NAc4NAc6d");
    validate_glycam_substituents(&cleaned)?;
    // GlycoShape uses `aNone-OH`/`bNone-OH` when its source record omitted
    // the reducing-end carbon number. Accept that spelling and infer the
    // conventional anomeric carbon from the parsed residue below.
    let reducing_end = cached_regex!(
        r"(?P<anom>[ab?])(?P<position>[0-9?]+|None)-OH$",
        "GLYCAM reducing-end regex"
    )
    .captures(&cleaned)
    .map(|captures| {
        let symbol = match &captures["anom"] {
            "a" => AnomericSymbol::Alpha,
            "b" => AnomericSymbol::Beta,
            _ => AnomericSymbol::Unknown,
        };
        let infer_position = &captures["position"] == "None";
        let position = captures["position"].parse::<u8>().unwrap_or(0);
        (
            captures.get(0).unwrap().start(),
            symbol,
            position,
            infer_position,
        )
    });
    if let Some((start, _, _, _)) = reducing_end {
        cleaned.truncate(start);
    }
    if let Some(accession) = glytoucan_accession(&cleaned) {
        return Err(accession_error(&accession, "GLYCAM"));
    }
    let cleaned = cleaned.as_str();
    let bridge_linked = cached_regex!(
        r"(?P<name>[DL]?[A-Z0-9][A-Za-z0-9-]*?(?:\[[0-9A-Za-z,]+\])?)(?P<anom>[ab?])(?P<donor>[0-9?]+)-(?P<bridge>[0-9?]*(?:Anhydro|\(S\)Py|\(R\)Py|PPEtn|PEtn|PyrP|Tri-P|Suc|NS|SH|Py|P|S|N)[0-9?]*)-(?P<acceptor>[0-9?/]+)",
        "GLYCAM bridge linkage regex"
    );
    let cleaned = bridge_linked
        .replace_all(cleaned, |caps: &regex::Captures<'_>| {
            format!(
                "{}({}{}-{}-{})",
                normalize_glycam_residue(&caps["name"]),
                &caps["anom"],
                &caps["donor"],
                &caps["bridge"],
                &caps["acceptor"]
            )
        })
        .to_string();
    let linked = cached_regex!(
        r"(?P<name>[DL]?[A-Z0-9][A-Za-z0-9-]*?(?:\[[0-9A-Za-z,]+\])?)(?P<anom>[ab?])(?P<donor>[0-9?]+)-(?P<acceptor>[0-9?/]+)",
        "GLYCAM linkage regex"
    );
    let mut condensed = linked
        .replace_all(&cleaned, |caps: &regex::Captures<'_>| {
            format!(
                "{}({}{}-{})",
                normalize_glycam_residue(&caps["name"]),
                &caps["anom"],
                &caps["donor"],
                &caps["acceptor"]
            )
        })
        .to_string();
    let root = cached_regex!(
        r"(?P<name>[DL]?[A-Z0-9][A-Za-z0-9-]*(?:\[[0-9A-Za-z,]+\])?)$",
        "GLYCAM root regex"
    );
    condensed = root
        .replace(&condensed, |caps: &regex::Captures<'_>| {
            normalize_glycam_residue(&caps["name"])
        })
        .to_string();
    let mut graph = parse_iupac_condensed(&condensed)?;
    if let (Some(root), Some((_, symbol, position, infer_position))) = (graph.root(), reducing_end)
        && let Some(residue) = graph.residue_mut(root)
    {
        let position = if infer_position
            && (residue.anomeric_prefix.starts_with('A')
                || residue.anomeric_prefix.starts_with('h'))
        {
            2
        } else if infer_position {
            1
        } else {
            position
        };
        residue.anomeric_symbol = symbol;
        residue.anomeric_position = position;
        if symbol != AnomericSymbol::Unknown {
            if residue.anomeric_prefix == "AUd" {
                residue.anomeric_prefix = "Aad".into();
            } else if residue.anomeric_prefix == "hU" {
                residue.anomeric_prefix = "ha".into();
            } else {
                residue.anomeric_prefix = "a".into();
            }
        }
    }
    graph.set_source_glycam(input.trim().to_string());
    Ok(graph)
}

/// The stereo-unspecified 2,4-diacetamido-2,4,6-trideoxyhexose, which
/// GlycoShape's GLYCAM names spell [`GLYCOSHAPE_DIACETAMIDO_TRIDEOXYHEXOSE`].
fn is_glycoshape_diacetamido_trideoxyhexose(residue: &Monosaccharide) -> bool {
    let mut modifications = residue
        .modifications
        .iter()
        .map(|modification| (modification.position.0, modification.descriptor.as_str()))
        .collect::<Vec<_>>();
    modifications.sort_unstable();
    residue.skeleton_code == "xxxxm"
        && !residue.anomeric_prefix.starts_with(['A', 'h'])
        && modifications == [(2, "NCC/3=O"), (4, "NCC/3=O")]
}

pub fn write_glycam(graph: &ResidueGraph) -> IupacResult<String> {
    let unrepresentable = graph
        .inner()
        .node_weights()
        .find(|residue| residue.display_name.is_some())
        .or_else(|| {
            graph.inner().node_weights().find(|residue| {
                classify_residue(residue).is_some_and(ResidueKind::is_generic)
                    && !is_glycoshape_diacetamido_trideoxyhexose(residue)
            })
        });
    if let Some(residue) = unrepresentable {
        let name = residue
            .display_name
            .clone()
            .or_else(|| classify_residue(residue).map(|kind| kind.canonical_name().to_string()))
            .unwrap_or_else(|| "unknown".into());
        return Err(IupacError::UnrepresentableInFormat {
            residue: name,
            format: "GLYCAM",
        });
    }
    if let Some(source) = graph.source_glycam() {
        return Ok(source.to_string());
    }
    if graph.is_composition() {
        return Ok(write_composition_with(graph, |residue| {
            glycam_residue_name(&residue_to_iupac_name(residue))
        }));
    }
    let mut condensed = write_iupac_condensed(graph)?;
    // The reducing-end anomer (`GlcNAc(b1-`) is GLYCAM's `DGlcpNAcb1-OH`.
    let closure = cached_regex!(r"^\[?[0-9?/|]+\)", "closure prefix regex");
    let mut reducing_end = String::new();
    if !closure.is_match(&condensed)
        && let Some(captures) = cached_regex!(
            r"\((?P<anom>[abx?])(?P<donor>[0-9?]+)-$",
            "reducing-end anomer regex"
        )
        .captures(&condensed)
    {
        let anomer = match &captures["anom"] {
            "a" => "a",
            "b" => "b",
            _ => "?",
        };
        reducing_end = format!("{anomer}{}-OH", &captures["donor"]);
        let start = captures.get(0).expect("match").start();
        condensed.truncate(start);
    }
    let bridge_linked = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)\((?P<anom>[abx?])(?P<donor>[0-9?/]+)-(?P<bridge>[0-9?]*(?:Anhydro|\(S\)Py|\(R\)Py|PPEtn|PEtn|PyrP|Tri-P|Suc|NS|SH|Py|P|S|N)[0-9?]*)-(?P<acceptor>[0-9?/]+)\)",
        "condensed bridge to GLYCAM regex"
    );
    let linked = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)\((?P<anom>[abx?])(?P<donor>[0-9?/]+)-(?P<acceptor>[0-9?/]+)\)",
        "condensed to GLYCAM regex"
    );
    let root = cached_regex!(
        r"(?P<name>(?:[DL]-)?[A-Za-z0-9][A-Za-z0-9,-]*)$",
        "condensed GLYCAM root regex"
    );
    let with_root = root
        .replace(&condensed, |caps: &regex::Captures<'_>| {
            glycam_residue_name(&caps["name"])
        })
        .to_string();
    let with_bridges = bridge_linked
        .replace_all(&with_root, |caps: &regex::Captures<'_>| {
            format!(
                "{}{}{}-{}-{}",
                glycam_residue_name(&caps["name"]),
                &caps["anom"],
                &caps["donor"],
                &caps["bridge"],
                &caps["acceptor"]
            )
        })
        .to_string();
    let glycam = linked
        .replace_all(&with_bridges, |caps: &regex::Captures<'_>| {
            format!(
                "{}{}{}-{}",
                glycam_residue_name(&caps["name"]),
                &caps["anom"],
                &caps["donor"],
                &caps["acceptor"]
            )
        })
        .to_string();
    Ok(format!("{glycam}{reducing_end}"))
}

fn normalize_glycam_residue(value: &str) -> String {
    let (stereo, raw) = if let Some(rest) = value.strip_prefix('D') {
        (Some("D"), rest)
    } else if let Some(rest) = value.strip_prefix('L') {
        (Some("L"), rest)
    } else {
        (None, value)
    };
    let mut name = raw.to_string();
    let mut suffix = String::new();
    if let Some(start) = name.find('[')
        && let Some(end) = name.rfind(']')
    {
        // Lists were validated by `validate_glycam_substituents`; GLYCAM
        // codes (`9A`, `6PC`, `2Me,3Me`) become IUPAC suffixes (`9Ac`, ...).
        suffix = glycam_substituents_to_iupac(&name[start + 1..end])
            .unwrap_or_else(|_| name[start + 1..end].replace(',', ""));
        name.truncate(start);
    }
    for (from, to) in [
        ("Neup5Ac", "Neu5Ac"),
        ("Neup5Gc", "Neu5Gc"),
        ("GlcpNAc", "GlcNAc"),
        ("GalpNAc", "GalNAc"),
        ("ManpNAc", "ManNAc"),
        ("Glcp", "Glc"),
        ("Galp", "Gal"),
        ("Manp", "Man"),
        ("Fucp", "Fuc"),
        ("Xylp", "Xyl"),
        ("Rhap", "Rha"),
        ("IdopA", "IdoA"),
        ("Gulp", "Gul"),
        ("Talp", "Tal"),
        ("Allp", "All"),
        ("KDOp", "KDO"),
    ] {
        name = name.replace(from, to);
    }
    name.push_str(&suffix);
    match stereo {
        Some(stereo) => format!("{}-{}", stereo, name),
        None => name,
    }
}

/// GLYCAM residue for one IUPAC condensed residue name: configuration
/// letter, ring letter and a bracketed substituent list
/// (`Neu5Ac9Ac` → `DNeup5Ac[9A]`, `D-Araf` → `DAraf`, `Rha2Me3Me` →
/// `LRhap[2Me,3Me]`).
fn glycam_residue_name(value: &str) -> String {
    let text = ResidueText::parse(value);
    if text.kind == Some(ResidueKind::DHexNAc) && text.substituents == "4NAc" {
        return GLYCOSHAPE_DIACETAMIDO_TRIDEOXYHEXOSE.to_string();
    }
    if text.kind.is_none() && text.family.is_none() {
        return value.to_string();
    }
    let configuration = text
        .configuration_letter()
        .map(String::from)
        .unwrap_or_default();
    format!(
        "{configuration}{}{}",
        text.core_with_ring(),
        glycam_substituent_list(&text.substituents, text.kind)
    )
}

fn parse_iupac_like(input: &str, _is_glycam: bool) -> IupacResult<ResidueGraph> {
    let cleaned = input.replace(' ', "").trim().to_string();
    if cleaned.is_empty() {
        return Err(IupacError::UnsupportedToken("empty input".into()));
    }

    let standard = translate_glycam_to_iupac_style(&cleaned);
    parse_iupac_condensed(&standard)
}

fn translate_glycam_to_iupac_style(input: &str) -> String {
    let mut result = String::new();
    let chars: Vec<char> = input.chars().collect();
    let mut i = 0;

    while i < chars.len() {
        if chars[i] == '[' || chars[i] == ']' {
            result.push(chars[i]);
            i += 1;
            continue;
        }

        if chars[i] == 'D' || chars[i] == 'L' {
            i += 1;
        }

        let name_start = i;
        while i < chars.len() && chars[i] != 'a' && chars[i] != 'b' && chars[i] != '?' {
            i += 1;
        }

        if i > name_start {
            let name = chars[name_start..i].iter().collect::<String>();
            let name = name.trim_end_matches(['p', 'f']).to_string();
            let common = glycam_to_common(&name);
            result.push_str(common);
        }

        if i < chars.len() && (chars[i] == 'a' || chars[i] == 'b') {
            let anomer = chars[i];
            i += 1;

            let pos_start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '-') {
                i += 1;
            }

            if i > pos_start {
                let linkage: String = chars[pos_start..i].iter().collect();
                if linkage.contains('-') {
                    let parts: Vec<&str> = linkage.split('-').collect();
                    if parts.len() == 2
                        && let (Ok(child_pos), Ok(parent_position)) =
                            (parts[0].parse::<u8>(), parts[1].parse::<u8>())
                    {
                        result.push_str(&format!("({}{}-{})", anomer, child_pos, parent_position));
                    }
                } else {
                    let child_pos = linkage.parse::<u8>().unwrap_or(1);
                    result.push_str(&format!("({}{}-?)", anomer, child_pos));
                }
            }
        }
    }

    result
}

fn write_iupac_or_glycam(graph: &ResidueGraph, is_glycam: bool) -> IupacResult<String> {
    let inner = graph.inner();
    if inner.node_count() == 0 {
        return Ok(String::new());
    }

    let root = graph
        .root()
        .unwrap_or_else(|| petgraph::graph::NodeIndex::from(0u32));

    if inner.node_count() == 1 {
        if let Some(res) = inner.node_weight(root) {
            let name = residue_to_iupac_name(res);
            if is_glycam {
                let anom = res.anomeric_symbol.to_char();
                let ring = match res.ring {
                    RingClosure::Pyranose => 'p',
                    RingClosure::Furanose => 'f',
                    RingClosure::Open | RingClosure::Unknown => '?',
                };
                return Ok(format!("D{}{}{}", name, ring, anom));
            }
            return Ok(name);
        }
        return Ok(String::new());
    }

    let result = serialize_iupac_tree(inner, root);
    if !is_glycam {
        return Ok(result);
    }

    let mut glycam = String::new();
    let chars: Vec<char> = result.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        if chars[i] == '[' || chars[i] == ']' {
            glycam.push(chars[i]);
            glycam.push(if is_glycam && i + 1 < chars.len() {
                'D'
            } else {
                ' '
            });
            i += 1;
            continue;
        }
        if chars[i] == '(' {
            let paren_start = i;
            while i < chars.len() && chars[i] != ')' {
                i += 1;
            }
            if i < chars.len() {
                i += 1;
            }
            let inner: String = chars[paren_start + 1..i - 1].iter().collect();
            let parts: Vec<&str> = inner.split('-').collect();
            if parts.len() == 2 {
                let anom = parts[0].chars().next().unwrap_or('?');
                let child_pos = parts[0].trim_start_matches(|c: char| !c.is_ascii_digit());
                let parent_pos = parts[1];
                glycam.push_str(&format!("{}{}{}-{}", anom, child_pos, "p", parent_pos));
            }
            continue;
        }
        if is_glycam && glycam.ends_with(']') {
            glycam.push('D');
        }
        glycam.push(chars[i]);
        i += 1;
    }

    Ok(glycam)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crabwurcs_core::parse_wurcs;

    fn make_glcnac() -> Monosaccharide {
        Monosaccharide::new(
            4,
            "2122h".into(),
            vec![],
            RingClosure::Pyranose,
            Some(1),
            Some(5),
            1,
            AnomericSymbol::Beta,
            String::from("x"),
            vec![Modification {
                position: CarbonPosition(2),
                descriptor: "NCC/3=O".into(),
                probability: None,
            }],
        )
    }

    fn make_gal() -> Monosaccharide {
        Monosaccharide::new(
            4,
            "2112h".into(),
            vec![],
            RingClosure::Pyranose,
            Some(1),
            Some(5),
            1,
            AnomericSymbol::Alpha,
            String::from("x"),
            vec![],
        )
    }

    #[test]
    fn test_simple_iupac_writer() {
        let mut graph = ResidueGraph::new();
        graph.add_residue(make_glcnac());
        let iupac = write_iupac_condensed(&graph).unwrap();
        assert!(iupac.contains("GlcNAc"), "Got: {}", iupac);
    }

    #[test]
    fn test_disaccharide_iupac_writer() {
        let mut graph = ResidueGraph::new();
        let gal_idx = graph.add_residue(make_gal());
        let glcnac_idx = graph.add_residue(make_glcnac());
        graph.add_linkage(
            gal_idx,
            glcnac_idx,
            Linkage::new(CarbonPosition(4), CarbonPosition(1)),
        );
        let iupac = write_iupac_condensed(&graph).unwrap();
        assert!(!iupac.is_empty(), "Empty output");
        assert!(
            iupac.contains("Gal") || iupac.contains("GlcNAc"),
            "Got: {}",
            iupac
        );
    }

    #[test]
    fn test_from_wurcs_to_iupac() {
        let wurcs = "WURCS=2.0/4,4,3/[a2122h-1b_1-5][a2112h-1b_1-5][a2122h-1a_1-5_2*NCC/3=O][Aad21122h-2a_2-6_5*NCC/3=O]/1-2-3-4/a4-b1_b4-c1_c4-d1";
        let graph = parse_wurcs(wurcs).unwrap();
        let iupac = write_iupac_condensed(&graph).unwrap();
        assert!(!iupac.is_empty(), "Failed: {:?}", iupac);
    }

    #[test]
    fn test_parse_simple_iupac() {
        let graph = parse_iupac_condensed("GlcNAc(b1-4)GlcNAc").unwrap();
        assert_eq!(graph.node_count(), 2);
    }

    #[test]
    fn test_parse_single_residue() {
        let graph = parse_iupac_condensed("GlcNAc").unwrap();
        assert_eq!(graph.node_count(), 1);
    }

    #[test]
    fn glycoshape_notation_only_residues_have_faithful_wurcs() {
        let kdo = parse_iupac_condensed("D-KDOp").unwrap();
        assert_eq!(
            crabwurcs_core::write_wurcs(&kdo).unwrap(),
            "WURCS=2.0/1,1,0/[AUd1122h]/1/"
        );

        let generic =
            parse_glycam("DGalpb1-4DGalpa1-3[2,4-diacetimido-2,4,6-trideoxyhexose]").unwrap();
        let generic_wurcs = crabwurcs_core::write_wurcs(&generic).unwrap();
        assert!(generic_wurcs.contains("[uxxxxm_2*NCC/3=O_4*NCC/3=O]"));

        let bac = parse_glycam("DBacp[2Ac,4Ac]").unwrap();
        assert_eq!(write_iupac_condensed(&bac).unwrap(), "Bac2Ac4Ac");

        // Accessions are identifiers, not notations: they are not resolved.
        for accession in ["G60371D-N", "G60371DN"] {
            assert!(matches!(
                parse_iupac_condensed(accession),
                Err(IupacError::UnsupportedToken(message)) if message.contains("GlyTouCan accession")
            ));
        }
        for accession in ["G50508SG", "G77147GI", "G60371DNaNone-OH"] {
            assert!(matches!(
                parse_glycam(accession),
                Err(IupacError::UnsupportedToken(message)) if message.contains("GlyTouCan accession")
            ));
        }
    }

    #[test]
    fn glycoshape_reducing_end_variants_write_canonical_wurcs() {
        let galnac = parse_glycam("DGalpNAcb1-4DGlcpAb1-3DGalpNAca1-OH").unwrap();
        assert_eq!(
            crabwurcs_core::write_wurcs(&galnac).unwrap(),
            "WURCS=2.0/3,3,2/[a2112h-1a_1-5_2*NCC/3=O][a2122A-1b_1-5][a2112h-1b_1-5_2*NCC/3=O]/1-2-3/a3-b1_b4-c1"
        );

        for (suffix, expected) in [
            ("aNone-OH", AnomericSymbol::Alpha),
            ("bNone-OH", AnomericSymbol::Beta),
        ] {
            let graph = parse_glycam(&format!(
                "DNeup5Aca2-3[DGalpNAcb1-4]DGalpb1-4DGlcpNAcb1-2DManpa1-3[DManpa1-6]DManpb1-4DGlcpNAcb1-4[LFucpa1-6]DGlcpNAc{suffix}"
            ))
            .unwrap();
            let root = graph.root().unwrap();
            let residue = graph.residue(root).unwrap();
            assert_eq!(residue.anomeric_position, 1);
            assert_eq!(residue.anomeric_symbol, expected);

            let wurcs = crabwurcs_core::write_wurcs(&graph).unwrap();
            assert!(
                wurcs.contains(&format!("[a2122h-1{}_1-5_2*NCC/3=O]", expected.to_char())),
                "{wurcs}"
            );
        }
    }

    #[test]
    fn uncommon_furanoses_and_ketoses_keep_their_iupac_names() {
        for name in ["Psif", "Ribf", "Sorp", "Tagp", "Lyxp", "Galf"] {
            let graph = parse_iupac_condensed(name).unwrap();
            assert_eq!(write_iupac_condensed(&graph).unwrap(), name);
        }
    }

    #[test]
    fn stereoprefixed_neu5gc_keeps_its_n_glycolyl_substituent() {
        for graph in [
            parse_iupac_extended("α-D-Neup5Gc-(2→3)-D-Galp").unwrap(),
            parse_glycam("DNeup5Gca2-3DGalp").unwrap(),
        ] {
            let wurcs = crabwurcs_core::write_wurcs(&graph).unwrap();
            assert!(wurcs.contains("5*NCCO/3=O"), "{wurcs}");
            assert_eq!(write_iupac_condensed(&graph).unwrap(), "Neu5Gc(a2-3)Gal");
        }
    }

    #[test]
    fn glycoshape_extended_n_sulfate_counts_preserve_n_sulfation() {
        let graph =
            parse_iupac_extended("α-D-GlcpN2,3,6S3-(1→4)-α-L-IdopA2S-(1→4)-D-GlcN2,6S2").unwrap();
        assert_eq!(
            write_iupac_condensed_canonical(&graph).unwrap(),
            "GlcNS3S6S(a1-4)IdoA2S(a1-4)GlcNS6S"
        );
    }

    #[test]
    fn test_parse_long_chain() {
        let iupac = "Fuc(a1-2)Gal(a1-3)Gal(b1-3)GalNAc";
        let graph = parse_iupac_condensed(iupac).unwrap();
        assert_eq!(graph.node_count(), 4);
        assert!(
            graph.edge_count() >= 3,
            "Expected >=3 edges, got {}",
            graph.edge_count()
        );
    }

    #[test]
    fn test_roundtrip_wurcs_iupac_wurcs() {
        let wurcs = "WURCS=2.0/1,1,0/[a2122h-1b_1-5]/1/";
        let graph = parse_wurcs(wurcs).unwrap();
        let iupac = write_iupac_condensed(&graph).unwrap();
        assert!(!iupac.is_empty());
        let reparse = parse_iupac_condensed(&iupac).unwrap();
        assert!(reparse.node_count() > 0);
    }

    #[test]
    fn test_anomeric_symbols() {
        let iupac = "Fuc(a1-2)Gal(a1-3)Gal(b1-3)GalNAc";
        let graph = parse_iupac_condensed(iupac).expect("Failed to parse");

        let inner = graph.inner();
        println!("\n=== Anomeric Symbols ===");
        for node in inner.node_indices() {
            if let Some(res) = inner.node_weight(node) {
                println!(
                    "Node {}: skeleton={}, anomeric={:?}, prefix={}",
                    node.index(),
                    res.skeleton_code,
                    res.anomeric_symbol,
                    res.anomeric_prefix
                );
            }
        }

        assert_eq!(graph.node_count(), 4);
    }

    #[test]
    fn debug_glycoshape_gs00002() {
        let iupac = "Fuc(a1-2)Gal(a1-3)Gal(b1-3)GalNAc";
        let graph = parse_iupac_condensed(iupac).expect("Failed to parse IUPAC");

        println!("\n=== Debugging GS00002: {} ===", iupac);
        println!("Node count: {}", graph.node_count());
        println!("Edge count: {}", graph.edge_count());

        let inner = graph.inner();
        println!("\n--- Residues (by node index) ---");
        for node in inner.node_indices() {
            if let Some(res) = inner.node_weight(node) {
                println!(
                    "Node {}: skeleton={}, anomeric={:?}, mods={:?}",
                    node.index(),
                    res.skeleton_code,
                    res.anomeric_symbol,
                    res.modifications
                );
            }
        }

        println!("\n--- Edges ---");
        for edge in inner.edge_indices() {
            if let Some((src, dst)) = inner.edge_endpoints(edge)
                && let Some(link) = inner.edge_weight(edge)
            {
                println!(
                    "Edge: {} -> {} (parent_pos={}, child_pos={})",
                    src.index(),
                    dst.index(),
                    link.parent_position.0,
                    link.child_position.0
                );
            }
        }

        println!("\n--- Root ---");
        if let Some(root) = graph.root() {
            println!("Root node: {}", root.index());
        }

        let wurcs = crabwurcs_core::write_wurcs(&graph).expect("Failed to write WURCS");
        println!("\nGenerated WURCS: {}", wurcs);

        let expected = "WURCS=2.0/4,4,3/[u2112h_2*NCC/3=O][a2112h-1b_1-5][a2112h-1a_1-5][a1221m-1a_1-5]/1-2-3-4/a3-b1_b3-c1_c2-d1";
        println!("Expected WURCS: {}", expected);
    }

    #[test]
    fn every_snfg_registry_residue_roundtrips_text_notations() {
        for kind in ResidueKind::ALL {
            let Some(_) = kind.unique_residue() else {
                continue;
            };
            let name = kind.canonical_name();
            let graph = parse_iupac_condensed(name)
                .unwrap_or_else(|error| panic!("failed to parse {name} ({kind:?}): {error}"));
            let wurcs = crabwurcs_core::write_wurcs(&graph).unwrap();
            let reparsed = crabwurcs_core::parse_wurcs(&wurcs).unwrap();
            assert_eq!(
                write_iupac_condensed(&reparsed).unwrap(),
                name,
                "{kind:?}: {wurcs}"
            );

            let extended = write_iupac_extended(&graph).unwrap();
            let extended_graph = parse_iupac_extended(&extended).unwrap();
            assert_eq!(
                write_iupac_condensed(&extended_graph).unwrap(),
                name,
                "{kind:?}: {extended}"
            );

            if !kind.is_generic() {
                let glycam = write_glycam(&graph).unwrap();
                let glycam_graph = parse_glycam(&glycam).unwrap();
                assert_eq!(
                    write_iupac_condensed(&glycam_graph).unwrap(),
                    name,
                    "{kind:?}: {glycam}"
                );
            }
        }
    }

    #[test]
    fn generic_nodes_work_in_chains_and_compositions() {
        let linked = "HexNAc(?1-?)Hex";
        let graph = parse_iupac_condensed(linked).unwrap();
        let wurcs = crabwurcs_core::write_wurcs(&graph).unwrap();
        let reparsed = crabwurcs_core::parse_wurcs(&wurcs).unwrap();
        assert_eq!(write_iupac_condensed(&reparsed).unwrap(), linked);
        let extended = write_iupac_extended(&graph).unwrap();
        assert_eq!(extended, "?-HexNAc-(1→?)-Hex");
        assert_eq!(
            write_iupac_condensed(&parse_iupac_extended(&extended).unwrap()).unwrap(),
            linked
        );
        assert!(matches!(
            write_glycam(&graph),
            Err(IupacError::UnrepresentableInFormat {
                residue,
                format: "GLYCAM"
            }) if residue == "Hex"
        ));

        let composition = "{Hex}3,{HexNAc}2,{dHex}1";
        let graph = parse_iupac_condensed(composition).unwrap();
        assert!(graph.is_composition());
        let wurcs = crabwurcs_core::write_wurcs(&graph).unwrap();
        let reparsed = crabwurcs_core::parse_wurcs(&wurcs).unwrap();
        assert_eq!(
            write_iupac_condensed(&reparsed).unwrap(),
            "{HexNAc}2,{Hex}3,{dHex}1"
        );
    }

    #[test]
    fn arbitrary_names_draw_but_do_not_serialize_lossily() {
        let graph = parse_iupac_condensed("Foo(?1-?)Hex").unwrap();
        let foo = graph
            .inner()
            .node_weights()
            .find(|residue| residue.display_name.as_deref() == Some("Foo"))
            .unwrap();
        assert_eq!(foo.residue_kind, None);
        assert!(matches!(
            crabwurcs_core::write_wurcs(&graph),
            Err(crabwurcs_core::CoreError::UnrepresentableResidue(name)) if name == "Foo"
        ));
        assert!(matches!(
            write_glycam(&graph),
            Err(IupacError::UnrepresentableInFormat { residue, .. }) if residue == "Foo"
        ));
        let extended = write_iupac_extended(&graph).unwrap();
        assert_eq!(extended, "?-Foo-(1→?)-Hex");
        assert_eq!(
            write_iupac_condensed(&parse_iupac_extended(&extended).unwrap()).unwrap(),
            "Foo(?1-?)Hex"
        );
    }

    #[test]
    fn arbitrary_wurcs_map_chemistry_has_a_typed_iupac_error() {
        let graph =
            crabwurcs_core::parse_wurcs("WURCS=2.0/1,1,0/[a2122h-1a_1-5_3*C=O]/1/").unwrap();
        assert!(matches!(
            write_iupac_condensed_canonical(&graph),
            Err(IupacError::UnrepresentableInFormat {
                format: "IUPAC",
                ..
            })
        ));
    }

    #[test]
    fn phosphates_and_o_sulfates_after_an_amine_round_trip() {
        for (wurcs, iupac) in [
            (
                "WURCS=2.0/1,1,0/[a1122h-1a_1-5_6*OPO/3O/3=O]/1/",
                "Man6P(a1-",
            ),
            (
                "WURCS=2.0/1,1,0/[a2122h-1a_1-5_1*OPO/3O/3=O_2*NCC/3=O]/1/",
                "GlcNAc1P(a1-",
            ),
            (
                "WURCS=2.0/2,2,1/[a1122h-1a_1-5_6*OPO/3O/3=O][a1122h-1a_1-5]/1-2/a2-b1",
                "Man(a1-2)Man6P(a1-",
            ),
            (
                "WURCS=2.0/1,1,0/[a2122h-1a_1-5_2*N_6*OSO/3=O/3=O]/1/",
                "GlcN6S(a1-",
            ),
        ] {
            let graph = crabwurcs_core::parse_wurcs(wurcs).unwrap();
            assert_eq!(write_iupac_condensed(&graph).unwrap(), iupac, "{wurcs}");
            assert_eq!(
                crabwurcs_core::write_wurcs(&parse_iupac_condensed(iupac).unwrap()).unwrap(),
                wurcs,
                "{iupac}"
            );
        }
    }

    #[test]
    fn residues_without_an_iupac_name_are_an_error_not_a_guess() {
        for (wurcs, guessed) in [
            // Undetermined C2 (a 2-seleno sugar read from coordinates).
            ("WURCS=2.0/1,1,0/[ax221m-1a_1-5_1*OC]/1/", "Res41Me"),
            // A C-fucoside read as a ketose.
            ("WURCS=2.0/1,1,0/[ma1121dh-2x_2-6]/1/", "Res7"),
            // A heptose without a registry name.
            ("WURCS=2.0/1,1,0/[a21122h-1b_1-5]/1/", "GalA"),
            // Undetermined C9 of a sialic acid.
            ("WURCS=2.0/1,1,0/[Aad21122x-2a_2-6_5*NCC/3=O]/1/", "Neu5Ac"),
            // An undetermined C6 written as the known hydroxymethyl.
            ("WURCS=2.0/1,1,0/[a1122x-1a_1-5_1*OC]/1/", "Man1Me"),
            // A 4-amino group the condensed notation does not spell.
            ("WURCS=2.0/1,1,0/[a1221m-1a_1-5_4*N]/1/", "Fuc"),
        ] {
            let graph = crabwurcs_core::parse_wurcs(wurcs).unwrap();
            match write_iupac_condensed(&graph) {
                Err(IupacError::UnrepresentableInFormat { residue, format }) => {
                    assert_eq!(format, "IUPAC");
                    assert!(residue.contains("no IUPAC condensed name"), "{residue}");
                }
                other => panic!("{wurcs} was written {other:?} (formerly {guessed})"),
            }
        }
        // Names outside the registry that read back as the same residue are
        // written, and so are generic residues.
        for (wurcs, iupac) in [
            ("WURCS=2.0/1,1,0/[a1221h-1b_1-5]/1/", "L-Gal(b1-"),
            (
                "WURCS=2.0/1,1,0/[Aad21122h-2a_2-6_5*NCC/3=O]/1/",
                "Neu5Ac(a2-",
            ),
            ("WURCS=2.0/1,1,0/[axxxxh-1x_1-5]/1/", "Hex(?1-"),
        ] {
            let graph = crabwurcs_core::parse_wurcs(wurcs).unwrap();
            assert_eq!(write_iupac_condensed(&graph).unwrap(), iupac, "{wurcs}");
        }
    }

    #[test]
    fn display_only_snfg_categories_are_not_guessed_as_wurcs_or_glycam() {
        for name in ["Sia", "Unknown", "Assigned"] {
            let graph = parse_iupac_condensed(name).unwrap();
            assert_eq!(write_iupac_condensed(&graph).unwrap(), name);
            assert!(matches!(
                crabwurcs_core::write_wurcs(&graph),
                Err(crabwurcs_core::CoreError::UnrepresentableResidue(residue))
                    if residue == name
            ));
            assert!(matches!(
                write_glycam(&graph),
                Err(IupacError::UnrepresentableInFormat { residue, .. })
                    if residue == name
            ));
        }
    }

    #[test]
    fn canonical_condensed_writer_does_not_reuse_the_source_alias() {
        let graph = parse_iupac_condensed("Glucose").unwrap();
        assert_eq!(write_iupac_condensed(&graph).unwrap(), "Glucose");
        assert_eq!(write_iupac_condensed_canonical(&graph).unwrap(), "Glc");
    }
}
