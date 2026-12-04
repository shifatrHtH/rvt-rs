use super::{Input, Position, Surface, Uv, cross, difference, dot};
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

const PARAMETER_PAD: f64 = 1e-7;

pub(super) struct StoredEdge {
    pub(super) edge: usize,
    pub(super) side: u8,
    pub(super) other: usize,
    pub(super) loop_index: usize,
    pub(super) uv: Vec<Uv>,
    pub(super) prepared: Option<Vec<Uv>>,
}

type Corner = (Uv, Position);
type Ring = Vec<Corner>;
type EdgeCurves = BTreeMap<usize, Ring>;

fn length(vector: Position) -> f64 {
    dot(vector, vector).sqrt()
}

fn chart_distance(a: Uv, b: Uv) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn inverse_basis(relative: Position, [x, y, z]: [Position; 3]) -> Result<Position> {
    let k = cross(y, z);
    let determinant = dot(x, k);
    ensure!(determinant.abs() > 1e-12, "singular authored frame");
    Ok([
        dot(relative, k),
        dot(relative, cross(z, x)),
        dot(relative, cross(x, y)),
    ]
    .map(|coordinate| coordinate / determinant))
}

fn wrap_to(value: f64, near: f64) -> f64 {
    value + TAU * ((near - value) / TAU).round()
}

fn inverse_plane(point: Position, origin: Position, a: Position, b: Position) -> Result<Uv> {
    let x = difference(point, origin);
    let aa = dot(a, a);
    let bb = dot(b, b);
    let ab = dot(a, b);
    let ax = dot(a, x);
    let bx = dot(b, x);
    let det = aa * bb - ab * ab;
    ensure!(det > 1e-16, "plane has a singular parameter chart");
    Ok([(bb * ax - ab * bx) / det, (aa * bx - ab * ax) / det])
}

impl Surface {
    pub(super) fn inverse(&self, point: Position, near: Uv) -> Result<Uv> {
        match self {
            Self::Plane {
                uv_origin,
                position,
                u_axis,
                v_axis,
            } => {
                let offset = inverse_plane(point, *position, *u_axis, *v_axis)?;
                Ok(std::array::from_fn(|i| uv_origin[i] + offset[i]))
            }
            Self::Cylinder { origin, axes, .. } => {
                let [x, y, z] = inverse_basis(difference(point, *origin), *axes)?;
                Ok([wrap_to(y.atan2(x), near[0]), z])
            }
        }
    }
}

struct Station {
    a: Uv,
    b: Uv,
    p: Position,
}

fn from_prepared(
    a: &Surface,
    ea: &StoredEdge,
    b: &Surface,
    eb: &StoredEdge,
) -> Result<Vec<Station>> {
    const PREPARED_MATCH_FT: f64 = 1e-7;
    let agrees = |p, q| length(difference(p, q)) <= PREPARED_MATCH_FT;
    ensure!(
        ea.uv.len() == eb.uv.len(),
        "stored trim station count mismatch"
    );
    for (&u, &v) in ea.uv.iter().zip(&eb.uv) {
        ensure!(
            agrees(a.evaluate(u)?, b.evaluate(v)?),
            "stored positions disagree"
        );
    }
    let convert = |own: &Surface,
                   edge: &StoredEdge,
                   peer: &Surface,
                   other: &StoredEdge|
     -> Result<Vec<Station>> {
        let chain = edge
            .prepared
            .as_ref()
            .context("edge needs a prepared cylinder side")?;
        if let Some(second) = other.prepared.as_ref() {
            ensure!(
                chain.len() == second.len(),
                "prepared trim station count mismatch"
            );
        }
        let mut out = Vec::<Station>::new();
        for (i, &u) in chain.iter().enumerate() {
            let p = own.evaluate(u)?;
            let v = if let Some(second) = other.prepared.as_ref() {
                second[i]
            } else {
                ensure!(
                    matches!(peer, Surface::Plane { .. }),
                    "missing prepared neighbor"
                );
                peer.inverse(p, other.uv[0])?
            };
            ensure!(agrees(p, peer.evaluate(v)?), "prepared surfaces disagree");
            if i == 0 || i + 1 == chain.len() {
                let j = if i == 0 { 0 } else { edge.uv.len() - 1 };
                ensure!(
                    agrees(p, own.evaluate(edge.uv[j])?),
                    "prepared endpoint leaves its stored corner"
                );
            }
            if out.last().is_none_or(|old| !agrees(old.p, p)) {
                out.push(Station { a: u, b: v, p });
            }
        }
        ensure!(out.len() >= 2, "collapsed prepared trim");
        Ok(out)
    };
    if ea.prepared.is_some() {
        convert(a, ea, b, eb)
    } else if eb.prepared.is_some() {
        let mut result = convert(b, eb, a, ea)?;
        for item in &mut result {
            std::mem::swap(&mut item.a, &mut item.b);
        }
        Ok(result)
    } else {
        ensure!(
            matches!(a, Surface::Plane { .. }) && matches!(b, Surface::Plane { .. }),
            "unsupported prepared face pair"
        );
        ea.uv
            .iter()
            .zip(&eb.uv)
            .map(|(&a_uv, &b_uv)| {
                Ok(Station {
                    a: a_uv,
                    b: b_uv,
                    p: a.evaluate(a_uv)?,
                })
            })
            .collect()
    }
}

fn oriented_ring<'a>(edges: &'a [usize], curves: &'a EdgeCurves, reverse: bool) -> Option<Ring> {
    let mut ring = curves.get(edges.first()?)?.clone();
    if reverse {
        ring.reverse();
    }
    for edge in &edges[1..] {
        let points = curves.get(edge)?;
        let last = ring.last()?;
        let start = chart_distance(last.0, points.first()?.0) <= PARAMETER_PAD;
        let end = chart_distance(last.0, points.last()?.0) <= PARAMETER_PAD;
        if start == end {
            return None;
        }
        if start && last.1 == points.first()?.1 {
            ring.extend(points.iter().copied().skip(1));
        } else if end && last.1 == points.last()?.1 {
            ring.extend(points.iter().rev().copied().skip(1));
        } else {
            return None;
        }
    }
    let [first, last] = [ring.first()?, ring.last()?];
    if first.1 != last.1 || chart_distance(first.0, last.0) > PARAMETER_PAD {
        return None;
    }
    ring.pop();
    Some(ring)
}

fn root(parents: &mut [usize], mut i: usize) -> usize {
    while parents[i] != i {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    i
}

pub(super) fn build(inputs: &mut [Input]) -> Result<()> {
    let mut incidence = BTreeMap::<usize, Vec<(usize, usize)>>::new();
    let mut lookup = BTreeSet::new();
    for (i, face) in inputs.iter().enumerate() {
        let source = face.source_face;
        ensure!(lookup.insert(source), "repeated face record on one body");
        for (j, edge) in face.edges.iter().enumerate() {
            incidence.entry(edge.edge).or_default().push((i, j));
        }
    }
    ensure!(incidence.len() <= 1024, "solid trim edge budget");
    let mut curves = Vec::new();
    let mut witnessed_cylinder_pair = false;
    for (id, pair) in incidence {
        let [(i, a), (j, b)] = pair.as_slice() else {
            anyhow::bail!("stored trim edge does not have exactly two incident faces");
        };
        let (face, peer) = (&inputs[*i], &inputs[*j]);
        let (ea, eb) = (&face.edges[*a], &peer.edges[*b]);
        ensure!(
            i != j
                && ea.other == peer.source_face
                && eb.other == face.source_face
                && ea.side != eb.side,
            "nonreciprocal stored face incidence"
        );
        witnessed_cylinder_pair |=
            ea.prepared.as_ref().is_some_and(|u| u.len() > 2) && eb.prepared.is_some();
        let stations = from_prepared(&face.surface, ea, &peer.surface, eb)
            .with_context(|| format!("trim sides {:?} {:?}", ea.side, eb.side))?;
        curves.push((id, *i, *j, stations));
    }
    ensure!(witnessed_cylinder_pair, "no sample-backed cylinder pair");
    let tolerance = inputs
        .iter()
        .map(|input| input.boundary_tolerance_ft)
        .fold(0.0_f64, f64::max);
    let corners: Vec<_> = curves
        .iter()
        .flat_map(|c| [c.3[0].p, c.3[c.3.len() - 1].p])
        .collect();
    let mut parents: Vec<_> = (0..corners.len()).collect();
    let slots = curves
        .iter()
        .enumerate()
        .map(|(i, (id, _, _, _))| (*id, i))
        .collect::<BTreeMap<_, _>>();
    for input in inputs.iter() {
        let mut loops = BTreeMap::<usize, Vec<usize>>::new();
        for edge in &input.edges {
            loops
                .entry(edge.loop_index)
                .or_default()
                .push(slots[&edge.edge]);
        }
        for loop_edges in loops.values() {
            for (&a, &b) in loop_edges
                .iter()
                .zip(loop_edges.iter().cycle().skip(1))
                .take(loop_edges.len())
            {
                let links = [(0, 0), (0, 1), (1, 0), (1, 1)]
                    .into_iter()
                    .filter(|&(u, v)| {
                        length(difference(corners[2 * a + u], corners[2 * b + v])) <= tolerance
                    })
                    .collect::<Vec<_>>();
                ensure!(
                    links.len() == 1
                        || (loop_edges.len() == 2
                            && links.len() == 2
                            && links[0].0 != links[1].0
                            && links[0].1 != links[1].1),
                    "ambiguous prepared corner incidence"
                );
                for (u, v) in links {
                    let x = root(&mut parents, 2 * a + u);
                    let y = root(&mut parents, 2 * b + v);
                    parents[x.max(y)] = x.min(y);
                }
            }
        }
    }
    let mut groups = BTreeMap::<usize, Vec<Position>>::new();
    for (index, &corner) in corners.iter().enumerate() {
        let group = groups.entry(root(&mut parents, index)).or_default();
        ensure!(
            group
                .iter()
                .all(|&other| length(difference(corner, other)) <= tolerance),
            "connected corners disagree beyond the surface tolerance"
        );
        group.push(corner);
    }
    let mut by_face = vec![EdgeCurves::new(); inputs.len()];
    for (i, (edge, a, b, mut stations)) in curves.into_iter().enumerate() {
        stations[0].p = corners[root(&mut parents, 2 * i)];
        stations.last_mut().unwrap().p = corners[root(&mut parents, 2 * i + 1)];
        by_face[a].insert(edge, stations.iter().map(|s| (s.a, s.p)).collect());
        by_face[b].insert(edge, stations.into_iter().map(|s| (s.b, s.p)).collect());
    }
    for (face, curves) in inputs.iter_mut().zip(by_face) {
        let mut loops = BTreeMap::<usize, Vec<usize>>::new();
        for edge in &face.edges {
            loops.entry(edge.loop_index).or_default().push(edge.edge);
        }
        face.rings.clear();
        for ids in loops.into_values() {
            let forward = oriented_ring(&ids, &curves, false);
            let backward = oriented_ring(&ids, &curves, true);
            let ring = match (forward, backward) {
                (Some(ring), None) | (None, Some(ring)) => ring,
                (Some(first), Some(second)) if ids.len() == 2 && first.len() == second.len() => {
                    let opposite = second
                        .iter()
                        .position(|p| *p == first[0])
                        .context("loop reversals disagree")?;
                    ensure!(
                        first.iter().enumerate().all(
                            |(i, p)| *p == second[(opposite + second.len() - i) % second.len()]
                        ),
                        "two edge loop allows inequivalent traversals"
                    );
                    first
                }
                _ => anyhow::bail!("stored trim loop has no unique assembly"),
            };
            face.rings.push(ring);
        }
    }
    Ok(())
}
