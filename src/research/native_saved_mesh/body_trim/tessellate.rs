use anyhow::{Context, Result, ensure};
use spade::{ConstrainedDelaunayTriangulation, HasPosition, Point2, Triangulation};
use std::collections::{BTreeMap, BTreeSet};

pub type Uv = [f64; 2];
pub type Position = [f64; 3];

const MAX_POINTS: usize = 20_000;
const FACET_ERROR_FT: f64 = 0.0008;
const SAMPLES: [[f64; 3]; 7] = [
    [1.0 / 3.0; 3],
    [0.6, 0.2, 0.2],
    [0.2, 0.6, 0.2],
    [0.2, 0.2, 0.6],
    [0.5, 0.5, 0.0],
    [0.5, 0.0, 0.5],
    [0.0, 0.5, 0.5],
];

#[derive(Clone, Copy)]
pub struct BoundaryVertex {
    pub uv: Uv,
    pub position: Position,
}

pub struct FaceMesh {
    pub uv: Vec<Uv>,
    pub positions: Vec<Position>,
    pub triangles: Vec<[u32; 3]>,
}

pub struct Chart<'a> {
    pub rings: &'a [Vec<BoundaryVertex>],
    pub winding: f64,
    pub boundary_tolerance_ft: f64,
    pub cylinder_radius: Option<f64>,
}

#[derive(Clone, Copy)]
struct IndexedPoint {
    xy: Uv,
    index: usize,
}

impl HasPosition for IndexedPoint {
    type Scalar = f64;

    fn position(&self) -> Point2<f64> {
        Point2::new(self.xy[0], self.xy[1])
    }
}

type Edge = [usize; 2];

fn validate_touch(center: Uv, legs: [[Uv; 2]; 2]) -> Result<()> {
    let mut rays = legs
        .into_iter()
        .enumerate()
        .flat_map(|(ring, neighbors)| {
            neighbors.map(move |p| {
                let delta = [p[0] - center[0], p[1] - center[1]];
                (delta[1].atan2(delta[0]), ring, delta)
            })
        })
        .collect::<Vec<_>>();
    rays.sort_by(|a, b| a.0.total_cmp(&b.0));
    for index in 0..rays.len() {
        let a = rays[index].2;
        let b = rays[(index + 1) % rays.len()].2;
        let cross = a[0] * b[1] - a[1] * b[0];
        let dot = a[0] * b[0] + a[1] * b[1];
        ensure!(
            dot <= 0.0 || cross.abs() > 1e-12 * a[0].hypot(a[1]) * b[0].hypot(b[1]),
            "trim edges overlap at a common vertex"
        );
    }
    ensure!(
        rays[0].1 == rays[1].1 || rays[1].1 == rays[2].1,
        "trim loops cross at a common vertex"
    );
    Ok(())
}

fn edge_key(a: usize, b: usize) -> Edge {
    [a.min(b), a.max(b)]
}

fn triangle_edges([a, b, c]: [usize; 3]) -> [Edge; 3] {
    [edge_key(a, b), edge_key(b, c), edge_key(c, a)]
}

fn key(point: Uv) -> [u64; 2] {
    point.map(|n| if n == 0.0 { 0 } else { n.to_bits() })
}

fn distance<const N: usize>(a: [f64; N], b: [f64; N]) -> f64 {
    a.into_iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

pub fn difference(a: Position, b: Position) -> Position {
    std::array::from_fn(|i| a[i] - b[i])
}

pub fn cross(a: Position, b: Position) -> Position {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn dot(a: Position, b: Position) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn blend<const N: usize>(vertices: [[f64; N]; 3], weight: [f64; 3]) -> [f64; N] {
    std::array::from_fn(|axis| vertices.iter().zip(weight).map(|(p, w)| w * p[axis]).sum())
}

fn assert_boundary(triangles: &[[usize; 3]], constraints: &BTreeSet<Edge>) -> Result<()> {
    let mut uses = BTreeMap::<Edge, u8>::new();
    for &triangle in triangles {
        for edge in triangle_edges(triangle) {
            let count = uses.entry(edge).or_default();
            *count += 1;
            ensure!(*count <= 2, "nonmanifold chart triangulation");
        }
    }
    ensure!(
        uses.values().filter(|&&count| count == 1).count() == constraints.len()
            && constraints.iter().all(|edge| uses.get(edge) == Some(&1)),
        "triangulation changed stored boundary segments"
    );
    Ok(())
}

fn triangulate(
    points: &[Uv],
    constraints: &BTreeSet<Edge>,
    normalize_small: bool,
) -> Result<Vec<[usize; 3]>> {
    let mut mesh = ConstrainedDelaunayTriangulation::<IndexedPoint>::new();
    let handles = points
        .iter()
        .enumerate()
        .map(|(index, &xy)| {
            let p = Point2::new(xy[0], xy[1]);
            let p = if normalize_small {
                spade::mitigate_underflow(p)
            } else {
                p
            };
            mesh.insert(IndexedPoint {
                xy: [p.x, p.y],
                index,
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    for [a, b] in constraints {
        ensure!(
            !mesh.try_add_constraint(handles[*a], handles[*b]).is_empty(),
            "crossing stored chart constraints"
        );
    }
    ensure!(
        mesh.num_vertices() == points.len() && mesh.num_constraints() == constraints.len(),
        "triangulator changed the chart inputs"
    );

    // Constraints fill by parity from the exterior. The walk works for holes,
    // nested islands and disconnected outer rings without testing every face
    // against every segment.
    let mut neighbors = vec![Vec::new(); mesh.num_all_faces()];
    for edge in mesh.undirected_edges() {
        let directed = edge.as_directed();
        let left = directed.face().fix().index();
        let right = directed.rev().face().fix().index();
        let crosses_trim = edge.is_constraint_edge();
        neighbors[left].push((right, crosses_trim));
        neighbors[right].push((left, crosses_trim));
    }
    let outside = mesh.outer_face().fix().index();
    let mut inside = vec![None; neighbors.len()];
    inside[outside] = Some(false);
    let mut pending = vec![outside];
    while let Some(face) = pending.pop() {
        let status = inside[face].context("missing trim parity")?;
        for &(other, crosses_trim) in &neighbors[face] {
            let expected = status ^ crosses_trim;
            if let Some(current) = inside[other] {
                ensure!(current == expected, "inconsistent stored trim parity");
            } else {
                inside[other] = Some(expected);
                pending.push(other);
            }
        }
    }
    ensure!(inside.iter().all(Option::is_some), "disconnected chart");
    let triangles: Vec<_> = mesh
        .inner_faces()
        .filter(|face| inside[face.fix().index()] == Some(true))
        .map(|face| face.vertices().map(|vertex| vertex.data().index))
        .collect();
    ensure!(!triangles.is_empty(), "empty stored trim");
    assert_boundary(&triangles, constraints)?;
    Ok(triangles)
}

fn facet_metrics(
    uv: [Uv; 3],
    xyz: [Position; 3],
    winding: f64,
    evaluate: &impl Fn(Uv) -> Result<Position>,
    normal: &impl Fn(Uv) -> Result<Position>,
) -> Result<(f64, f64)> {
    let geometric = cross(difference(xyz[1], xyz[0]), difference(xyz[2], xyz[0]));
    let size = dot(geometric, geometric).sqrt();
    let mut worst = 0.0_f64;
    let mut cosine = 1.0_f64;
    for weight in SAMPLES {
        let at = blend(uv, weight);
        let exact = evaluate(at)?;
        let smooth = normal(at)?;
        worst = worst.max(distance(exact, blend(xyz, weight)));
        let orientation = if size > 1e-15 {
            dot(geometric, smooth) * winding / size
        } else {
            -1.0
        };
        ensure!(orientation.is_finite(), "non-finite reconstructed facet");
        cosine = cosine.min(orientation);
    }
    Ok((worst, cosine))
}

/// For the cylindrical chart, the interpolation error over a facet is
/// bounded by R * range(u)^2 / 8 plus the worst displacement of its vertices
/// from the analytic chart. Split in the mesh so a trim constraint stays fixed.
fn cylinder_facets(
    chart: &Chart<'_>,
    radius: f64,
    constraints: &BTreeSet<Edge>,
    mut uv: Vec<Uv>,
    mut positions: Vec<Position>,
    evaluate: &impl Fn(Uv) -> Result<Position>,
    normal: &impl Fn(Uv) -> Result<Position>,
) -> Result<FaceMesh> {
    const CHORD_BOUND: f64 = 0.001;
    let max_span = (8.0 * (CHORD_BOUND - chart.boundary_tolerance_ft) / radius).sqrt();
    let mut triangles = triangulate(&uv, constraints, true)?;
    let mut work = 0;
    loop {
        work += triangles.len();
        ensure!(
            work <= 2_000_000 && uv.len() <= MAX_POINTS,
            "bounded cylinder refinement exhausted"
        );
        let span = |a: usize, b: usize| (uv[a][0] - uv[b][0]).abs();
        let mut widest = None;
        for &triangle in &triangles {
            for edge in triangle_edges(triangle) {
                let d = span(edge[0], edge[1]);
                if d > max_span && widest.is_none_or(|(old, _)| d > old) {
                    widest = Some((d, edge));
                }
            }
        }
        let Some((_, edge)) = widest else { break };
        ensure!(
            !constraints.contains(&edge),
            "prepared trim exceeds cylinder chord bound"
        );
        let mut uses = Vec::with_capacity(2);
        for (i, &[a, b, c]) in triangles.iter().enumerate() {
            for (u, v, w) in [(a, b, c), (b, c, a), (c, a, b)] {
                if edge_key(u, v) == edge {
                    uses.push((i, u, v, w));
                }
            }
        }
        ensure!(
            uses.len() == 2 && uses[0].1 == uses[1].2 && uses[0].2 == uses[1].1,
            "cylinder interior edge has invalid incidence"
        );
        let middle = std::array::from_fn(|i| (uv[edge[0]][i] + uv[edge[1]][i]) * 0.5);
        let next = uv.len();
        uv.push(middle);
        positions.push(evaluate(middle)?);
        for (i, a, b, c) in uses {
            triangles[i] = [a, next, c];
            triangles.push([next, b, c]);
        }
    }
    assert_boundary(&triangles, constraints)?;
    for triangle in &mut triangles {
        if chart.winding < 0. {
            triangle.swap(1, 2);
        }
        let coords = triangle.map(|i| uv[i]);
        let pos = triangle.map(|i| positions[i]);
        let angular = coords
            .iter()
            .map(|u| u[0])
            .fold(f64::NEG_INFINITY, f64::max)
            - coords.iter().map(|u| u[0]).fold(f64::INFINITY, f64::min);
        let support = coords
            .into_iter()
            .zip(pos)
            .try_fold(0.0_f64, |gap, (u, p)| {
                Ok::<_, anyhow::Error>(gap.max(distance(evaluate(u)?, p)))
            })?;
        let error = radius * angular * angular / 8. + support;
        let (_, cosine) = facet_metrics(coords, pos, chart.winding, evaluate, normal)?;
        ensure!(
            error <= CHORD_BOUND && cosine > 0.02,
            "cylinder facet leaves its support or winds backward"
        );
    }
    Ok(FaceMesh {
        uv,
        positions,
        triangles: triangles.into_iter().map(|t| t.map(|i| i as u32)).collect(),
    })
}

pub fn tessellate(
    chart: Chart<'_>,
    evaluate: impl Fn(Uv) -> Result<Position>,
    normal: impl Fn(Uv) -> Result<Position>,
) -> Result<FaceMesh> {
    ensure!(chart.winding.abs() == 1.0, "invalid chart winding");
    let origin = chart
        .rings
        .first()
        .and_then(|ring| ring.first())
        .context("empty stored loops")?
        .uv;
    let origin = if chart.cylinder_radius.is_some() {
        [0., 0.]
    } else {
        origin
    };
    let from_uv = |p: Uv| std::array::from_fn(|i| p[i] - origin[i]);
    let num_boundary = chart.rings.iter().map(Vec::len).sum::<usize>();
    ensure!(num_boundary <= MAX_POINTS, "stored trim point budget");

    let mut points = Vec::with_capacity(num_boundary);
    let mut uv = Vec::with_capacity(num_boundary);
    let mut positions = Vec::with_capacity(num_boundary);
    let mut boundary_vertices = BTreeMap::new();
    let mut boundary_incidence = Vec::<Vec<[usize; 2]>>::new();
    let mut constraints = BTreeSet::new();
    for ring in chart.rings {
        ensure!(ring.len() >= 3, "short stored trim cycle");
        let mut ring_indices = Vec::with_capacity(ring.len());
        let mut ring_seen = BTreeSet::new();
        for vertex in ring {
            let xy = from_uv(vertex.uv);
            ensure!(xy.iter().all(|x| x.is_finite()), "invalid trim vertex");
            ensure!(
                distance(evaluate(vertex.uv)?, vertex.position) <= chart.boundary_tolerance_ft,
                "stored boundary departs from its support"
            );
            let index = *boundary_vertices.entry(key(xy)).or_insert_with(|| {
                let index = points.len();
                points.push(xy);
                uv.push(vertex.uv);
                positions.push(vertex.position);
                boundary_incidence.push(Vec::new());
                index
            });
            ensure!(ring_seen.insert(index), "repeated vertex in one trim cycle");
            ensure!(
                uv[index] == vertex.uv && positions[index] == vertex.position,
                "common chart vertex has inconsistent source placement"
            );
            ring_indices.push(index);
        }
        let len = ring_indices.len();
        for (i, &vertex) in ring_indices.iter().enumerate() {
            let before = ring_indices[(i + len - 1) % len];
            let after = ring_indices[(i + 1) % len];
            boundary_incidence[vertex].push([before, after]);
            ensure!(
                constraints.insert(edge_key(vertex, after)),
                "coincident trim edges"
            );
        }
    }
    for (index, incidence) in boundary_incidence.iter().enumerate() {
        if incidence.len() > 1 {
            let [a, b] = incidence.as_slice() else {
                anyhow::bail!("more than two trim loops meet at one vertex");
            };
            validate_touch(points[index], [a.map(|i| points[i]), b.map(|i| points[i])])?;
        }
    }
    if let Some(radius) = chart.cylinder_radius {
        return cylinder_facets(
            &chart,
            radius,
            &constraints,
            uv,
            positions,
            &evaluate,
            &normal,
        );
    }
    let mut triangles = triangulate(&points, &constraints, false)?;
    for triangle in &mut triangles {
        if chart.winding < 0.0 {
            triangle.swap(1, 2);
        }
        let (error, cosine) = facet_metrics(
            triangle.map(|i| uv[i]),
            triangle.map(|i| positions[i]),
            chart.winding,
            &evaluate,
            &normal,
        )?;
        ensure!(
            error <= FACET_ERROR_FT && cosine > 0.02,
            "invalid planar facet"
        );
    }
    Ok(FaceMesh {
        uv,
        positions,
        triangles: triangles.into_iter().map(|t| t.map(|i| i as u32)).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plane([u, v]: Uv) -> Result<Position> {
        Ok([u, v, 0.0])
    }

    fn flat_ring(points: &[Uv]) -> Vec<BoundaryVertex> {
        points
            .iter()
            .map(|&uv| BoundaryVertex {
                uv,
                position: plane(uv).unwrap(),
            })
            .collect()
    }

    fn run_plane(rings: &[Vec<BoundaryVertex>]) -> Result<FaceMesh> {
        tessellate(
            Chart {
                rings,
                winding: 1.0,
                boundary_tolerance_ft: 1e-8,
                cylinder_radius: None,
            },
            plane,
            |_| Ok([0.0, 0.0, 1.0]),
        )
    }

    #[test]
    fn exact_boundary_and_nested_even_odd_fill() {
        let outer = flat_ring(&[[0.0, 0.0], [2.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        let hole = flat_ring(&[[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]]);
        let island = flat_ring(&[[1.5, 1.5], [2.5, 1.5], [2.5, 2.5], [1.5, 2.5]]);
        let result = run_plane(&[outer, hole, island]).unwrap();
        let area: f64 = result
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| result.positions[i as usize]);
                cross(difference(b, a), difference(c, a))[2] * 0.5
            })
            .sum();
        assert!((area - 13.0).abs() < 1e-12);
        assert!(result.triangles.iter().any(|t| t.contains(&1)));
    }

    #[test]
    fn rejects_crossing_trims() {
        let a = flat_ring(&[[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0]]);
        let b = flat_ring(&[[1.0, 1.0], [4.0, 1.0], [4.0, 4.0], [1.0, 4.0]]);
        assert!(run_plane(&[a, b]).is_err());
    }

    #[test]
    fn preserves_holes_touching_at_exactly_one_vertex() {
        let outer = flat_ring(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        let a = flat_ring(&[[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]]);
        let b = flat_ring(&[[2.0, 2.0], [3.0, 2.0], [3.0, 3.0], [2.0, 3.0]]);
        let result = run_plane(&[outer, a, b]).unwrap();
        let area: f64 = result
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| result.positions[i as usize]);
                cross(difference(b, a), difference(c, a))[2] * 0.5
            })
            .sum();
        assert!((area - 14.0).abs() < 1e-12);
        assert_eq!(result.uv.len(), 11);
    }

    #[test]
    fn rejects_alternating_tangents_at_a_common_vertex() {
        assert!(
            validate_touch(
                [0.0; 2],
                [[[-1.0, 0.0], [1.0, 0.0]], [[0.0, -1.0], [0.0, 1.0]]]
            )
            .is_err()
        );
    }

    #[test]
    fn rejects_boundary_on_the_wrong_surface() {
        let mut ring = flat_ring(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
        ring[1].position[2] = 0.001;
        assert!(run_plane(&[ring]).is_err());
    }
}
