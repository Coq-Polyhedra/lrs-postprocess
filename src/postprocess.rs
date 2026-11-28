use std::cmp::Ordering;
use std::collections::VecDeque;
use anyhow::{anyhow, bail, Context, Result};
use rug::{ops::DivRounding, Complete, Integer};
use std::collections::{hash_map::Entry, BTreeMap, HashMap};
use std::fs::{self, File};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{BufRead, BufReader};

use crate::certificate::{GraphLabel, Inequality, Root, SimplexGraph, VertexCoords, VertexItem};
use crate::numerics::{parse_q, Q};

#[derive(Debug, Clone)]
pub struct HRep {
    /// Matrix rows for A x <= b.
    pub a: Vec<Vec<Q>>,
    pub b: Vec<Q>,
    pub d: usize,
}

fn parse_rational_parts(s: &str) -> Result<(Integer, Integer)> {
    let value = parse_q(s)?;
    Ok((value.numer().clone(), value.denom().clone()))
}

fn vertex_coords_from_strings(v: &[String]) -> Result<VertexCoords> {
    let mut nums = Vec::<Integer>::with_capacity(v.len());
    let mut dens = Vec::<Integer>::with_capacity(v.len());

    for s in v {
        let (num, den) = parse_rational_parts(s)
            .with_context(|| format!("failed to parse vertex coordinate `{s}`"))?;
        nums.push(num);
        dens.push(den);
    }

    let lcm = dens
        .iter()
        .fold(Integer::from(1), |acc, den| acc.lcm_ref(den).complete());

    let cleared = nums
        .iter()
        .zip(&dens)
        .map(|(num, den)| {
            let mut value = num.clone();
            value *= (&lcm / den).complete();
            value
        })
        .collect();

    Ok(VertexCoords {
        num: cleared,
        den: lcm,
    })
}

fn vertex_coords_from_common_denominator(
    denominator: &str,
    numerators: &[&str],
) -> Result<VertexCoords> {
    let denominator = Integer::parse(denominator.trim())
        .ok()
        .map(Integer::from)
        .context("invalid common vertex denominator")?;

    if denominator <= 0 {
        bail!("common vertex denominator must be positive, got {denominator}");
    }

    let numerators = numerators
        .iter()
        .enumerate()
        .map(|(j, numerator)| {
            Integer::parse(numerator.trim())
                .ok()
                .map(Integer::from)
                .with_context(|| format!("invalid common vertex numerator {j}: `{numerator}`"))
        })
        .collect::<Result<Vec<_>>>()?;

    Ok(VertexCoords {
        num: numerators,
        den: denominator,
    })
}

fn sorted_unique(mut v: Vec<usize>) -> Vec<usize> {
    v.sort_unstable();
    v.dedup();
    v
}
fn sorted_subset(a: &[usize], b: &[usize]) -> bool {
    let mut i = 0;
    let mut j = 0;

    while i < a.len() && j < b.len() {
        if a[i] == b[j] {
            i += 1;
            j += 1;
        } else if a[i] > b[j] {
            j += 1;
        } else {
            return false;
        }
    }

    i == a.len()
}


/// Parse an lrs-style matrix between begin/end.
pub fn parse_lrs_matrix(path: &str) -> Result<Vec<Vec<Q>>> {
    let text = fs::read_to_string(path)?;
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('*'));

    while let Some(line) = lines.next() {
        if line.eq_ignore_ascii_case("begin") {
            let header = lines.next().context("missing matrix header after begin")?;
            let h: Vec<_> = header.split_whitespace().collect();

            if h.len() < 2 {
                bail!("bad matrix header `{header}`");
            }

            let rows: usize = h[0].parse()?;
            let cols: usize = h[1].parse()?;

            let mut mat = Vec::with_capacity(rows);

            for r in 0..rows {
                let row_line = lines.next().with_context(|| format!("missing matrix row {r}"))?;
                let toks: Vec<_> = row_line.split_whitespace().collect();

                if toks.len() != cols {
                    bail!("row {r}: expected {cols} columns, got {}", toks.len());
                }

                let row = toks
                    .iter()
                    .map(|t| parse_q(t))
                    .collect::<Result<Vec<_>>>()?;

                mat.push(row);
            }

            return Ok(mat);
        }
    }

    bail!("no begin/end matrix found in `{path}`")
}

/// lrs H-rep row: beta + alpha*x >= 0.
/// Convert to A x <= b by A = -alpha, b = beta.
pub fn parse_lrs_hrep(path: &str) -> Result<HRep> {
    let mat = parse_lrs_matrix(path)?;

    if mat.is_empty() {
        bail!("empty H-representation");
    }

    let cols = mat[0].len();

    if cols < 2 {
        bail!("H-representation must have at least 2 columns");
    }

    let d = cols - 1;

    let mut a = Vec::with_capacity(mat.len());
    let mut b = Vec::with_capacity(mat.len());

    for (r, row) in mat.into_iter().enumerate() {
        if row.len() != cols {
            bail!("inconsistent row length at H row {r}");
        }

        let beta = row[0].clone();
        let normal: Vec<Q> = row[1..].iter().map(|x| -x.clone()).collect();

        b.push(beta);
        a.push(normal);
    }

    Ok(HRep { a, b, d })
}

fn strip_star(tok: &str) -> &str {
    tok.trim_end_matches('*')
}

fn parse_lrs_index_1based(tok: &str) -> Result<usize> {
    let t = strip_star(tok);
    let value = t
        .parse::<usize>()
        .with_context(|| format!("bad lrs index `{tok}`"))?;

    if value == 0 {
        bail!("lrs indices are expected to be 1-based, got 0");
    }

    Ok(value - 1)
}

fn is_index_token(tok: &str) -> bool {
    let t = strip_star(tok);
    !t.is_empty() && t.chars().all(|c| c.is_ascii_digit())
}

fn is_vertex_or_ray_row(line: &str, d: usize) -> bool {
    let toks: Vec<&str> = line.split_whitespace().collect();

    if toks.len() != d + 1 {
        return false;
    }

    toks.first() == Some(&"1") || toks.first() == Some(&"0")
}

/// Parse lrs output produced with H-representation input and directly build
/// the vertex items and global simplex labels.
///
/// allbases
/// incidence
/// printcobasis 1
///
/// For a line like:
///
/// V#1 R#0 B#1 h=0 facets  12 14 15 16 : 9 10 11 13 I#8 det= 8
///  1  0  0  0  1
///
/// - 12 14 15 16 are the cobasis facets and define a simplex.
/// - 9 10 11 13 are additional incident inequalities.
/// - all are converted from 1-based to 0-based.
///
/// This is deliberately a streaming operation.  In particular, it does not
/// retain the `.ext` text or a record containing the (usually very large)
/// complete incidence list for every basis.  Only the d-element simplex and a
/// provisional owner id survive each iteration.
pub fn parse_lrs_ext_items(
    path: &str,
    d: usize,
    m_ineq: usize,
) -> Result<(Vec<VertexItem>, Vec<GraphLabel>)> {
    let file = File::open(path).with_context(|| format!("failed to open `{path}`"))?;
    let mut lines = BufReader::new(file).lines();

    let mut items = Vec::<VertexItem>::new();
    let mut incident_to_id = BTreeMap::<Vec<usize>, usize>::new();
    let mut labels = Vec::<GraphLabel>::new();

    while let Some(line) = lines.next() {
        let line = line?;
        let line = line.trim();

        if !(line.starts_with("V#") && line.contains(" facets ")) {
            continue;
        }

        let toks: Vec<&str> = line.split_whitespace().collect();

        let facets_pos = toks
            .iter()
            .position(|&t| t == "facets")
            .ok_or_else(|| anyhow!("line has `facets` text but could not locate token: `{line}`"))?;

        let mut cobasis = Vec::new();
        let mut additional = Vec::new();

        let mut p = facets_pos + 1;
        let mut after_colon = false;

        while p < toks.len() {
            let tok = toks[p];

            if tok == ":" {
                after_colon = true;
                p += 1;
                continue;
            }

            if tok.starts_with("I#")
                || tok.starts_with("det=")
                || tok.starts_with("in_det=")
                || tok.starts_with("h=")
                || tok.starts_with("V#")
                || tok.starts_with("R#")
                || tok.starts_with("B#")
            {
                break;
            }

            if is_index_token(tok) {
                let idx = parse_lrs_index_1based(tok)?;

                if idx >= m_ineq {
                    bail!(
                        "facet index {} out of range 1..={} in line `{}`",
                        idx + 1,
                        m_ineq,
                        line
                    );
                }

                if after_colon {
                    additional.push(idx);
                } else {
                    cobasis.push(idx);
                }

                p += 1;
                continue;
            }

            break;
        }

        if cobasis.len() != d {
            bail!(
                "cobasis has {} facets, expected d={d}, in line `{}`",
                cobasis.len(),
                line
            );
        }
        cobasis.sort_unstable();
        if cobasis.windows(2).any(|pair| pair[0] == pair[1]) {
            bail!("cobasis contains duplicate row indices: {cobasis:?}");
        }

        // Pair this cobasis/incidence line with the next output row. A
        // `*vertexcommon` line is data, despite using lrs's usual comment
        // prefix, so recognize it before skipping other `*` lines.
        let (vline, common_denominator) = loop {
            let vline = lines
                .next()
                .transpose()?
                .with_context(|| format!("missing vertex/ray row after `{line}`"))?;
            let trimmed = vline.trim();
            let vtoks = trimmed.split_whitespace().collect::<Vec<_>>();

            if vtoks.first() == Some(&"*vertexcommon") {
                if vtoks.len() != d + 2 {
                    bail!(
                        "common-denominator vertex row has {} values after its tag, expected {} (denominator plus {d} numerators): `{}`",
                        vtoks.len().saturating_sub(1),
                        d + 1,
                        trimmed
                    );
                }
                break (vline, true);
            }

            if trimmed.is_empty()
                || trimmed.starts_with('*')
                || trimmed.eq_ignore_ascii_case("begin")
                || trimmed.eq_ignore_ascii_case("end")
            {
                continue;
            }

            if !is_vertex_or_ray_row(trimmed, d) {
                bail!(
                    "expected vertex/ray row immediately after cobasis line, got `{}` after `{}`",
                    trimmed,
                    line
                );
            }
            break (vline, false);
        };

        let vtoks = vline.split_whitespace().collect::<Vec<_>>();
        if !common_denominator && vtoks[0] == "0" {
            continue;
        }

        let mut incident = cobasis.clone();
        incident.extend(additional.iter().copied());
        incident = sorted_unique(incident);

        let owner = if let Some(&id) = incident_to_id.get(&incident) {
            id
        } else {
            let vertex = if common_denominator {
                vertex_coords_from_common_denominator(vtoks[1], &vtoks[2..])?
            } else {
                let coordinates = vtoks[1..]
                    .iter()
                    .map(|value| (*value).to_string())
                    .collect::<Vec<_>>();
                vertex_coords_from_strings(&coordinates)?
            };
            let id = items.len();
            items.push(VertexItem {
                incident: incident.clone(),
                vertex,
                flag: (Vec::new(), Vec::new()),
            });
            incident_to_id.insert(incident, id);
            id
        };

        labels.push(GraphLabel {
            simplex: cobasis,
            owner,
        });
    }

    // Canonicalize item ordering for the certificate: items are sorted
    // lexicographically by their incident inequality lists. This makes the
    // Coq-side item array searchable by its first component.
    let mut indexed_items = items.into_iter().enumerate().collect::<Vec<_>>();
    indexed_items.sort_unstable_by(|(_, a), (_, b)| a.incident.cmp(&b.incident));

    let mut old_to_new = vec![usize::MAX; indexed_items.len()];
    let mut items = Vec::with_capacity(indexed_items.len());
    for (new_id, (old_id, item)) in indexed_items.into_iter().enumerate() {
        old_to_new[old_id] = new_id;
        items.push(item);
    }

    for label in &mut labels {
        label.owner = old_to_new[label.owner];
        if !sorted_subset(&label.simplex, &items[label.owner].incident) {
            bail!(
                "simplex {:?} is not contained in incident list of owner item {}: {:?}",
                label.simplex,
                label.owner,
                items[label.owner].incident
            );
        }
    }

    // Canonicalize graph node numbering by lexicographic order of global simplices.
    labels.sort_unstable_by(|a, b| a.simplex.cmp(&b.simplex).then(a.owner.cmp(&b.owner)));

    Ok((items, labels))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct RidgeFingerprint {
    xor: u64,
    sum: u64,
}

impl RidgeFingerprint {
    fn remove(self, value_fingerprint: (u64, u64)) -> Self {
        let (x, y) = value_fingerprint;
        Self {
            xor: self.xor ^ x,
            sum: self.sum.wrapping_sub(y),
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct RidgeRef {
    node: usize,
    removed_pos: usize,
}

#[derive(Debug)]
struct RidgeGroup {
    first: RidgeRef,
    paired: bool,
}

/// Normally a fingerprint identifies a single ridge, so keep that group
/// inline. The vector is used only if distinct ridges have the same two-word
/// fingerprint. Exact comparison below makes such collisions harmless.
#[derive(Debug)]
struct RidgeBucket {
    first: RidgeGroup,
    collisions: Vec<RidgeGroup>,
}

/// Ridge fingerprints have already been mixed. Avoid applying SipHash to both
/// words on every incidence; exact key equality and `same_ridge` still handle
/// all collisions.
#[derive(Default)]
struct RidgeKeyHasher(u64);

impl Hasher for RidgeKeyHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.0 ^= u64::from(byte);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }

    fn write_u64(&mut self, value: u64) {
        self.0 = (self.0 ^ value)
            .wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .rotate_left(27);
    }
}

type RidgeMap = HashMap<
    RidgeFingerprint,
    RidgeBucket,
    BuildHasherDefault<RidgeKeyHasher>,
>;

fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

fn fingerprint_value(value: usize) -> (u64, u64) {
    let value = value as u64;
    (
        mix64(value),
        mix64(value ^ 0xd6e8_feb8_6659_fd93),
    )
}

fn simplex_fingerprint(
    simplex: &[usize],
    value_fingerprints: &[(u64, u64)],
) -> RidgeFingerprint {
    let mut fingerprint = RidgeFingerprint { xor: 0, sum: 0 };
    for &value in simplex {
        let (x, y) = value_fingerprints[value];
        fingerprint.xor ^= x;
        fingerprint.sum = fingerprint.sum.wrapping_add(y);
    }
    fingerprint
}

fn same_ridge(lbl: &[GraphLabel], a: RidgeRef, b: RidgeRef) -> bool {
    let sa = &lbl[a.node].simplex;
    let sb = &lbl[b.node].simplex;

    if sa.len() != sb.len()
        || a.removed_pos >= sa.len()
        || b.removed_pos >= sb.len()
    {
        return false;
    }

    // Both simplices are sorted. Compare the two views without allocating the
    // vectors obtained by deleting the indicated positions.
    for k in 0..sa.len().saturating_sub(1) {
        let ia = k + if k >= a.removed_pos { 1 } else { 0 };
        let ib = k + if k >= b.removed_pos { 1 } else { 0 };
        if sa[ia] != sb[ib] {
            return false;
        }
    }
    true
}

fn materialize_ridge(lbl: &[GraphLabel], ridge: RidgeRef) -> Vec<usize> {
    lbl[ridge.node]
        .simplex
        .iter()
        .enumerate()
        .filter_map(|(pos, &value)| (pos != ridge.removed_pos).then_some(value))
        .collect()
}

pub fn build_simplex_graph(lbl: Vec<GraphLabel>) -> Result<SimplexGraph> {
    // A ridge occurrence is represented only by its simplex and the position
    // to skip. Its two-word fingerprint is obtained in O(1) after computing
    // one fingerprint per simplex. Matching views are compared exactly, so
    // fingerprint collisions can affect performance but never correctness.
    let ridge_incidence_count = lbl
        .iter()
        .fold(0usize, |count, label| count.saturating_add(label.simplex.len()));
    let mut ridge_map = RidgeMap::with_capacity_and_hasher(
        ridge_incidence_count / 2,
        BuildHasherDefault::default(),
    );

    // Row indices are dense in lrs certificates. Hash every possible row only
    // once instead of running the mixing function for every occurrence.
    let value_fingerprints = lbl
        .iter()
        .flat_map(|label| label.simplex.iter().copied())
        .max()
        .map(|max_value| (0..=max_value).map(fingerprint_value).collect::<Vec<_>>())
        .unwrap_or_default();

    let mut g = lbl
        .iter()
        .map(|label| vec![usize::MAX; label.simplex.len()])
        .collect::<Vec<_>>();

    for (node, label) in lbl.iter().enumerate() {
        let sigma = &label.simplex;
        let simplex_fingerprint = simplex_fingerprint(sigma, &value_fingerprints);

        for removed_pos in 0..sigma.len() {
            let current = RidgeRef { node, removed_pos };
            let fingerprint =
                simplex_fingerprint.remove(value_fingerprints[sigma[removed_pos]]);

            let bucket = match ridge_map.entry(fingerprint) {
                Entry::Vacant(entry) => {
                    entry.insert(RidgeBucket {
                        first: RidgeGroup {
                            first: current,
                            paired: false,
                        },
                        collisions: Vec::new(),
                    });
                    continue;
                }
                Entry::Occupied(entry) => entry.into_mut(),
            };

            let group = if same_ridge(&lbl, bucket.first.first, current) {
                &mut bucket.first
            } else if let Some(pos) = bucket
                .collisions
                .iter()
                .position(|group| same_ridge(&lbl, group.first, current))
            {
                &mut bucket.collisions[pos]
            } else {
                bucket.collisions.push(RidgeGroup {
                    first: current,
                    paired: false,
                });
                continue;
            };

            if group.paired {
                bail!(
                    "ridge {:?} has at least 3 incident simplex occurrences, expected exactly 2",
                    materialize_ridge(&lbl, current)
                );
            }

            let first = group.first;
            if first.node == current.node {
                bail!(
                    "ridge {:?} is paired with two occurrences of the same graph node {}",
                    materialize_ridge(&lbl, current),
                    current.node
                );
            }

            group.paired = true;
            g[first.node][first.removed_pos] = current.node;
            g[current.node][current.removed_pos] = first.node;
        }
    }

    for bucket in ridge_map.values() {
        for group in std::iter::once(&bucket.first).chain(bucket.collisions.iter()) {
            if !group.paired {
                bail!(
                    "ridge {:?} has 1 incident simplex occurrence, expected exactly 2",
                    materialize_ridge(&lbl, group.first)
                );
            }
        }
    }

    for (node, adj) in g.iter().enumerate() {
        for (r, &other) in adj.iter().enumerate() {
            if other == usize::MAX {
                bail!("missing graph neighbor for node {node}, ridge position {r}");
            }
        }
    }

    Ok(SimplexGraph { g, lbl })
}


pub fn build_item_neighbors_and_lifts(
    graph: &SimplexGraph,
    item_count: usize,
) -> Result<(Vec<Vec<usize>>, Vec<Vec<(usize, usize)>>)> {
    if graph.g.len() != graph.lbl.len() {
        bail!(
            "simplex graph adjacency has length {}, but labels have length {}",
            graph.g.len(),
            graph.lbl.len()
        );
    }

    // For each directed owner edge v -> w, retain the lexicographically
    // smallest oriented simplex-graph edge (s,t) mapping to it.
    let mut lifts = (0..item_count)
        .map(|_| BTreeMap::<usize, (usize, usize)>::new())
        .collect::<Vec<_>>();

    for (s, adj) in graph.g.iter().enumerate() {
        let v = graph.lbl[s].owner;
        if v >= item_count {
            bail!("graph label {s} has owner {v}, out of range 0..{item_count}");
        }

        for &t in adj {
            if t >= graph.lbl.len() {
                bail!(
                    "graph adjacency[{s}] contains node {t}, out of range 0..{}",
                    graph.lbl.len()
                );
            }
            let w = graph.lbl[t].owner;
            if w >= item_count {
                bail!("graph label {t} has owner {w}, out of range 0..{item_count}");
            }
            if v == w {
                continue;
            }

            lifts[v]
                .entry(w)
                .and_modify(|old| {
                    if (s, t) < *old {
                        *old = (s, t);
                    }
                })
                .or_insert((s, t));
        }
    }

    let mut neighbors = Vec::with_capacity(item_count);
    let mut geom_edge_lifts = Vec::with_capacity(item_count);
    for map in lifts {
        let mut ns = Vec::with_capacity(map.len());
        let mut es = Vec::with_capacity(map.len());
        for (w, edge) in map {
            ns.push(w);
            es.push(edge);
        }
        neighbors.push(ns);
        geom_edge_lifts.push(es);
    }

    Ok((neighbors, geom_edge_lifts))
}

/// Build a complete flag above every candidate point.
///
/// For an item `v`, the returned pair contains local positions
/// `p_0, ..., p_{d-1}` in `I(v)` and global witness-item indices
/// `z_0, ..., z_{d-1}`. At level `k`, `z_k` is active on the global
/// inequalities `I(v)[p_0], ..., I(v)[p_{k-1}]` and inactive on
/// `I(v)[p_k]`.
///
/// The construction uses the geometric edges incident to `v`. At every
/// level, it picks one edge in the current face and considers only the active
/// inequalities which do not contain that edge. Among them, it chooses one
/// retaining the largest subset of the current edges. This cuts out a facet
/// of the current face, while the picked edge supplies the strictness
/// witness. Repeating this operation yields both a saturated face flag and a
/// flag-compatible basis of edge directions at `v`.
///
/// Witnesses are item indices, so this construction is intended for bounded
/// polytopes. For an unbounded face, a ray rather than another vertex may be
/// needed as a strictness witness, and rays are not represented in `items`.
pub fn build_vertex_flags(
    items: &[VertexItem],
    neighbors: &[Vec<usize>],
    d: usize,
) -> Result<Vec<(Vec<usize>, Vec<usize>)>> {
    if neighbors.len() != items.len() {
        bail!(
            "geometric graph has {} rows, but there are {} vertex items",
            neighbors.len(),
            items.len()
        );
    }

    let mut flags = Vec::with_capacity(items.len());
    let mut live_neighbors = Vec::new();
    let mut candidates = Vec::new();
    let mut missing_counts = Vec::new();

    for (owner, item) in items.iter().enumerate() {
        if item.incident.len() < d {
            bail!(
                "item {owner} has only {} active inequalities, fewer than dimension {d}",
                item.incident.len()
            );
        }

        live_neighbors.clear();
        live_neighbors.extend_from_slice(&neighbors[owner]);
        for &neighbor in &live_neighbors {
            if neighbor == owner {
                bail!("geometric neighbor list of item {owner} contains itself");
            }
            if neighbor >= items.len() {
                bail!(
                    "neighbors[{owner}] contains item {neighbor}, but there are only {} items",
                    items.len()
                );
            }
        }

        // Reused at every level. Only the inequalities missing at the chosen
        // witness edge are candidates for the next facet; no all-edge
        // missing-incidence relation is materialized.
        let mut inequality_flag = Vec::with_capacity(d);
        let mut witness_flag = Vec::with_capacity(d);

        for level in 0..d {
            let &witness = live_neighbors.first().ok_or_else(|| {
                anyhow!(
                    "cannot build a length-{d} flag for item {owner}: no incident geometric edge remains before level {level}; point-index witnesses require a bounded polytope"
                )
            })?;
            let witness_item = &items[witness];

            // Compute the local positions of I(v) \ I(witness). Both active
            // sets are sorted, so this is a single merge scan.
            candidates.clear();
            let mut i = 0usize;
            let mut j = 0usize;
            while i < item.incident.len() {
                if j == witness_item.incident.len() {
                    candidates.extend(i..item.incident.len());
                    break;
                }
                if item.incident[i] < witness_item.incident[j] {
                    candidates.push(i);
                    i += 1;
                } else if item.incident[i] > witness_item.incident[j] {
                    j += 1;
                } else {
                    i += 1;
                    j += 1;
                }
            }
            if candidates.is_empty() {
                bail!(
                    "cannot separate item {owner} from its geometric neighbor {witness} at flag level {level}: I({owner}) is contained in I({witness})"
                );
            }

            let best_position = if candidates.len() == 1 || live_neighbors.len() == 1 {
                candidates[0]
            } else {
                // Count, among the live edges, those excluded by each
                // candidate. The chosen witness contributes one to every
                // count and therefore needs no incidence probes.
                missing_counts.clear();
                missing_counts.resize(candidates.len(), 1usize);
                for &neighbor in &live_neighbors[1..] {
                    let neighbor_incident = &items[neighbor].incident;
                    for (candidate_index, &incident_position) in candidates.iter().enumerate() {
                        let inequality = item.incident[incident_position];
                        if neighbor_incident.binary_search(&inequality).is_err() {
                            missing_counts[candidate_index] += 1;
                        }
                    }
                }

                // Every candidate excludes the chosen witness. If a candidate
                // cut were not a facet, a containing facet which also excludes
                // the witness would remove a strict subset of its live edges.
                // A cardinality minimum is therefore a facet cut. Candidates
                // follow I(v)'s sorted order, so the first minimum breaks ties
                // by global inequality index.
                let best_candidate = missing_counts
                    .iter()
                    .enumerate()
                    .min_by_key(|(_, count)| **count)
                    .map(|(candidate_index, _)| candidate_index)
                    .context("internal error: chosen witness yields no candidate inequality")?;
                candidates[best_candidate]
            };
            let best_inequality = item.incident[best_position];

            // Store the position in I(v), not the corresponding global row.
            inequality_flag.push(best_position);
            witness_flag.push(witness);

            // Descend to the selected facet. The remaining neighbors are
            // exactly the incident edges contained in its hyperplane.
            live_neighbors.retain(|&neighbor| {
                items[neighbor]
                    .incident
                    .binary_search(&best_inequality)
                    .is_ok()
            });
        }

        if !live_neighbors.is_empty() {
            bail!(
                "length-{d} flag for item {owner} still contains {} incident geometric edges",
                live_neighbors.len()
            );
        }

        flags.push((inequality_flag, witness_flag));
    }

    Ok(flags)
}

/// Orders two vertices lexicographically by their rational coordinates. The
/// denominators are positive, so the comparison cross-multiplies.
fn compare_coords(a: &VertexCoords, b: &VertexCoords) -> Ordering {
    for (x, y) in a.num.iter().zip(&b.num) {
        let lhs = (x * &b.den).complete();
        let rhs = (y * &a.den).complete();
        match lhs.cmp(&rhs) {
            Ordering::Equal => continue,
            other => return other,
        }
    }
    a.num.len().cmp(&b.num.len())
}

/// The distance certificate: the source is the vertex at `source_position`
/// in the lexicographic order of vertex coordinates (a numbering independent
/// of the enumeration order and of the facet numbering), and the distances
/// are the BFS distances from it in the geometric graph. Every vertex must be
/// reachable.
pub fn build_distance_certificate(
    items: &[VertexItem],
    neighbors: &[Vec<usize>],
    source_position: usize,
) -> Result<(usize, Vec<usize>)> {
    let n = items.len();
    if source_position >= n {
        bail!("--source={source_position} is out of range; there are {n} vertices");
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| compare_coords(&items[a].vertex, &items[b].vertex));
    let source = order[source_position];

    let mut distances = vec![usize::MAX; n];
    distances[source] = 0;
    let mut queue = VecDeque::from([source]);
    while let Some(u) = queue.pop_front() {
        for &v in &neighbors[u] {
            if distances[v] == usize::MAX {
                distances[v] = distances[u] + 1;
                queue.push_back(v);
            }
        }
    }
    if let Some(v) = distances.iter().position(|&d| d == usize::MAX) {
        bail!("vertex {v} is not reachable from the source vertex {source}");
    }
    Ok((source, distances))
}

pub fn choose_default_k0(items: &[VertexItem], graph: &SimplexGraph) -> Result<usize> {
    let mut counts = vec![0usize; items.len()];

    for (node, label) in graph.lbl.iter().enumerate() {
        if label.owner >= items.len() {
            bail!(
                "graph.lbl[{node}].owner={} out of range 0..{}",
                label.owner,
                items.len()
            );
        }
        counts[label.owner] += 1;
    }

    counts
        .iter()
        .enumerate()
        .filter(|(_, &count)| count > 0)
        .min_by_key(|(_, &count)| count)
        .map(|(k, _)| k)
        .ok_or_else(|| anyhow!("cannot choose k0: no vertex item owns a simplex"))
}

fn dot_integer(a: &[Integer], x: &[Integer]) -> Integer {
    let mut result = Integer::new();
    for (ai, xi) in a.iter().zip(x) {
        result += ai * xi;
    }
    result
}

fn make_primitive(vector: &mut [Integer]) {
    let gcd = vector.iter().fold(Integer::new(), |g, x| g.gcd(x));
    if gcd > 1 {
        for x in vector {
            *x /= &gcd;
        }
    }
}

/// Use the root vertex flag in reverse witness order. Each h_j is a positive
/// multiple of v* - w_j and is nonnegative on every incident normal. The
/// common zeros of successive h_j cut out a complete flag of normal faces.
/// A ray is in layer j when h_j is the first form positive on it.
fn root_layers(
    inequalities: &[Inequality],
    items: &[VertexItem],
    root: &VertexItem,
) -> Result<(Vec<Vec<Integer>>, Vec<Option<usize>>)> {
    let d = root.vertex.num.len();
    let mut sep_vectors = Vec::with_capacity(d);
    let mut layer = vec![None; root.incident.len()];
    let mut previous = vec![Integer::new(); d];
    let mut previous_values = vec![Integer::new(); root.incident.len()];

    for (j, &w) in root.flag.1.iter().rev().enumerate() {
        let witness = &items[w].vertex;
        let mut h: Vec<Integer> = root
            .vertex
            .num
            .iter()
            .zip(&witness.num)
            .map(|(v_num, w_num)| (v_num * &witness.den).complete() - w_num * &root.vertex.den)
            .collect();
        make_primitive(&mut h);

        // f_j = h - scale * previous must be nonpositive on all earlier
        // layers. On their common zero face f_j agrees with h.
        let mut scale = Integer::new();
        for (i, &row) in root.incident.iter().enumerate() {
            let value = dot_integer(&inequalities[row].a, &h);
            if value < 0 {
                bail!("root flag witness {w} violates incident inequality {row}");
            }
            if previous_values[i] > 0 {
                scale = scale.max((&value).div_ceil(&previous_values[i]).complete());
            } else if value > 0 {
                layer[i] = Some(j);
            }
            previous_values[i] += value;
        }

        let mut f = h.clone();
        for k in 0..d {
            f[k] -= &scale * &previous[k];
            previous[k] += &h[k];
        }
        make_primitive(&mut f);
        sep_vectors.push(f);
    }
    Ok((sep_vectors, layer))
}

pub fn root_certificate(
    inequalities: &[Inequality],
    items: &[VertexItem],
    graph: &SimplexGraph,
    k0: usize,
) -> Result<Root> {
    let item = items.get(k0).context("root vertex index out of bounds")?;
    let (sep_vectors, layers) = root_layers(inequalities, items, item)?;
    let d = sep_vectors.len();
    let mut selected = None;
    let mut sep_indices = Vec::new();
    let mut positions = vec![None; d];

    // A maximal simplex hitting every layer induces a maximal simplex on
    // each face of the flag. It is unique: at each step its boundary ridge
    // has exactly one incident maximal simplex in the next face.
    for (id, facet) in graph.lbl.iter().enumerate().filter(|(_, f)| f.owner == k0) {
        positions.fill(None);
        for (pos, row) in facet.simplex.iter().enumerate() {
            let i = item
                .incident
                .binary_search(row)
                .map_err(|_| anyhow!("simplex {id} contains nonincident inequality {row}"))?;
            if let Some(j) = layers[i] {
                positions[j] = Some(pos);
            }
        }
        if let Some(j) = positions.iter().position(Option::is_none) {
            sep_indices.push(j);
        } else {
            if selected.is_some() {
                bail!("multiple simplices of vertex {k0} meet all root flag layers");
            }
            selected = Some((id, positions.iter().flatten().copied().collect()));
        }
    }
    let (root_index, perm) = selected
        .with_context(|| format!("no simplex of vertex {k0} meets all root flag layers"))?;
    // f_j is positive exactly on layer j. The incident rows are already
    // sorted by global inequality index.
    let sep_normal_sets = (0..d)
        .map(|j| {
            item.incident
                .iter()
                .zip(&layers)
                .filter_map(|(&row, &layer)| (layer != Some(j)).then_some(row))
                .collect()
        })
        .collect();
    Ok(Root {
        root_index,
        perm,
        sep_vectors,
        sep_normal_sets,
        sep_indices,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn temporary_ext_path(name: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "lrs-postprocess-{name}-{}-{}.ext",
            std::process::id(),
            std::thread::current().name().unwrap_or("test")
        ))
    }

    #[test]
    fn parses_consecutive_common_denominator_vertices() {
        let path = temporary_ext_path("vertexcommon");
        let ext = "\
V#1 R#0 B#1 h=0 facets  1 2 I#2 det= 1
*vertexcommon 3 1 -2
V#2 R#0 B#2 h=1 facets  3 4 I#2 det= 1
*vertexcommon 5 6 7
";
        fs::write(&path, ext).unwrap();

        let (items, labels) = parse_lrs_ext_items(path.to_str().unwrap(), 2, 4).unwrap();
        let _ = fs::remove_file(&path);

        assert_eq!(items.len(), 2);
        assert_eq!(labels.len(), 2);
        assert!(items
            .iter()
            .all(|item| item.flag == (Vec::new(), Vec::new())));
        assert_eq!(items[0].vertex.den, 3);
        assert_eq!(
            items[0].vertex.num,
            vec![Integer::from(1), Integer::from(-2)]
        );
        assert_eq!(items[1].vertex.den, 5);
        assert_eq!(
            items[1].vertex.num,
            vec![Integer::from(6), Integer::from(7)]
        );
    }

    fn test_item(incident: Vec<usize>, x: i32, y: i32) -> VertexItem {
        VertexItem {
            incident,
            vertex: VertexCoords {
                num: vec![Integer::from(x), Integer::from(y)],
                den: Integer::from(1),
            },
            flag: (Vec::new(), Vec::new()),
        }
    }

    #[test]
    fn root_certificate_orders_rays_and_separates_a_sibling_on_the_boundary() {
        // The ray (1,1) subdivides the normal cone at (0,0). The two
        // witnesses are (0,-1/2) and (-1/3,0), in stored flag order.
        // Row 0 is inactive, and row 4 is incident but occurs in no simplex.
        let inequalities = [
            ([1, 1], 1),
            ([0, 1], 0),
            ([1, 0], 0),
            ([1, 1], 0),
            ([2, 1], 0),
        ]
        .map(|(a, b)| Inequality {
            a: a.map(Integer::from).to_vec(),
            b: Integer::from(b),
        });
        let mut items = vec![
            test_item(vec![1, 2, 3, 4], 0, 0),
            test_item(vec![2], 0, -1),
            test_item(vec![1], -1, 0),
        ];
        items[0].flag = (vec![0, 1], vec![1, 2]);
        items[1].vertex.den = Integer::from(2);
        items[2].vertex.den = Integer::from(3);
        let graph = SimplexGraph {
            g: Vec::new(),
            lbl: vec![
                GraphLabel {
                    simplex: vec![2, 3],
                    owner: 0,
                },
                GraphLabel {
                    simplex: vec![1, 3],
                    owner: 0,
                },
            ],
        };

        let root = root_certificate(&inequalities, &items, &graph, 0).unwrap();
        assert_eq!(root.root_index, 1);
        assert_eq!(root.perm, vec![1, 0]);
        assert_eq!(root.sep_normal_sets, vec![vec![1], vec![2, 3, 4]]);
        assert_eq!(root.sep_indices, vec![1]);
        assert_eq!(
            root.sep_vectors,
            vec![
                vec![Integer::from(1), Integer::from(0)],
                vec![Integer::from(-1), Integer::from(1)],
            ]
        );
    }

    #[test]
    fn vertex_flags_use_local_active_positions_and_avoid_nonfacet_cuts() {
        // Vertices of a square. Inequality 4 is redundant and its equality
        // set meets the square only at vertex 0. Selecting it first would
        // jump directly from the square to a point.
        let items = vec![
            test_item(vec![0, 2, 4], 0, 0),
            test_item(vec![0, 3], 0, 1),
            test_item(vec![1, 2], 1, 0),
            test_item(vec![1, 3], 1, 1),
        ];
        let neighbors = vec![vec![1, 2], vec![0, 3], vec![0, 3], vec![1, 2]];

        let flags = build_vertex_flags(&items, &neighbors, 2).unwrap();

        // The global defining rows at vertex 0 are [0, 2], but the encoded
        // flag contains their local positions in I(0)=[0, 2, 4].
        assert_eq!(flags[0].0, vec![1, 0]);
        assert_eq!(flags[0].1, vec![1, 2]);
        assert!(!flags[0].0.contains(&2));

        for (owner, (local_inequalities, witnesses)) in flags.iter().enumerate() {
            assert_eq!(local_inequalities.len(), 2);
            assert_eq!(witnesses.len(), 2);
            for level in 0..2 {
                let global_inequality = items[owner].incident[local_inequalities[level]];
                let witness = &items[witnesses[level]];
                for &previous_local in &local_inequalities[..level] {
                    let previous_global = items[owner].incident[previous_local];
                    assert!(witness.incident.binary_search(&previous_global).is_ok());
                }
                assert!(witness.incident.binary_search(&global_inequality).is_err());
            }
        }
    }

    #[test]
    fn vertex_flags_report_missing_point_witnesses() {
        let items = vec![test_item(vec![0], 0, 0)];
        let error = build_vertex_flags(&items, &[Vec::new()], 1).unwrap_err();
        assert!(error
            .to_string()
            .contains("point-index witnesses require a bounded polytope"));
    }

    #[test]
    fn vertex_flags_reject_a_neighbor_with_no_missing_active_inequality() {
        let items = vec![
            test_item(vec![0], 0, 0),
            test_item(vec![0, 1], 1, 0),
        ];
        let error = build_vertex_flags(&items, &[vec![1], vec![0]], 1).unwrap_err();
        assert!(error
            .to_string()
            .contains("I(0) is contained in I(1)"));
    }

    #[test]
    fn vertex_flags_reject_invalid_geometric_neighbors() {
        let items = vec![test_item(vec![0], 0, 0)];

        let self_loop = build_vertex_flags(&items, &[vec![0]], 1).unwrap_err();
        assert!(self_loop.to_string().contains("contains itself"));

        let out_of_range = build_vertex_flags(&items, &[vec![1]], 1).unwrap_err();
        assert!(out_of_range
            .to_string()
            .contains("there are only 1 items"));
    }
}

fn integer_inequality_from_q_row(a: &[Q], b: &Q) -> Result<Inequality> {
    let lcm = a
        .iter()
        .chain(std::iter::once(b))
        .fold(Integer::from(1), |acc, value| {
            acc.lcm_ref(value.denom()).complete()
        });

    let clear = |value: &Q| {
        let mut integer = value.numer().clone();
        integer *= (&lcm / value.denom()).complete();
        integer
    };
    let coeffs = a.iter().map(|value| clear(value)).collect();
    let rhs = clear(b);

    Ok(Inequality { a: coeffs, b: rhs })
}

pub fn certificate_inequalities(h: &HRep) -> Result<Vec<Inequality>> {
    h.a.iter()
        .zip(&h.b)
        .enumerate()
        .map(|(i, (a, b))| {
            integer_inequality_from_q_row(a, b)
                .with_context(|| format!("failed to clear denominators of inequality {i}"))
        })
        .collect()
}
