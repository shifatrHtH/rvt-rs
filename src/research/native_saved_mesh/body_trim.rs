mod plan;
mod tessellate;

use super::{
    CylinderFrame, EdgeSide, PointerIndex, Primitive, face_loops, loop_edges, other_face, point,
    ring_segments_recorded,
};
use crate::native_parameters::ObjectGraph;
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};
use tessellate::{BoundaryVertex, Chart, Position, Uv, cross, difference, dot};

#[cfg(test)]
const IDENTITY: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
];
enum Surface {
    Plane {
        uv_origin: Uv,
        position: Position,
        u_axis: Position,
        v_axis: Position,
    },
    Cylinder {
        origin: Position,
        axes: [Position; 3],
        radius: f64,
    },
}

fn affine(origin: Position, axes: [Position; 3], position: Position) -> Position {
    std::array::from_fn(|i| {
        origin[i] + axes[0][i] * position[0] + axes[1][i] * position[1] + axes[2][i] * position[2]
    })
}

impl Surface {
    fn evaluate(&self, [u, v]: Uv) -> Result<Position> {
        let (sin, cos) = u.sin_cos();
        let point = match self {
            Self::Plane {
                uv_origin,
                position,
                u_axis,
                v_axis,
            } => affine(
                *position,
                [*u_axis, *v_axis, [0.0; 3]],
                [u - uv_origin[0], v - uv_origin[1], 0.0],
            ),
            Self::Cylinder {
                origin,
                axes,
                radius,
            } => affine(*origin, *axes, [radius * cos, radius * sin, v]),
        };
        ensure!(
            point.iter().all(|p| p.is_finite()),
            "non-finite source surface point"
        );
        Ok(point)
    }

    fn normal(&self, [u, v]: Uv) -> Result<Position> {
        const STEP: f64 = 0.00002;
        let du = difference(self.evaluate([u + STEP, v])?, self.evaluate([u - STEP, v])?);
        let dv = difference(self.evaluate([u, v + STEP])?, self.evaluate([u, v - STEP])?);
        let normal = cross(du, dv);
        let size = dot(normal, normal).sqrt();
        ensure!(size > 1e-22, "singular chart normal");
        Ok(normal.map(|n| n / size))
    }
}

type Ring = Vec<(Uv, Position)>;

struct Input {
    source_face: usize,
    surface: Surface,
    edges: Vec<plan::StoredEdge>,
    rings: Vec<Ring>,
    boundary_tolerance_ft: f64,
}

fn read_face(
    g: &ObjectGraph,
    lookup: &PointerIndex<'_>,
    fi: usize,
    tolerance: f64,
) -> Result<Input> {
    let fields = &g.objects[fi].fields;
    ensure!(
        fields["m_faceRegions"]
            .as_array()
            .is_some_and(|regions| regions.is_empty()),
        "face uses a separate region encoding"
    );
    let si = lookup
        .resolve(fi, &fields["m_pSurf"])?
        .context("missing face surface")?;
    let obj = &g.objects[si];
    let surface = match obj.class_name.as_str() {
        "Plane" => Surface::Plane {
            uv_origin: [0.0; 2],
            position: point::<3>(&obj.fields["m_origin"])?,
            u_axis: point::<3>(&obj.fields["m_xVec"])?,
            v_axis: point::<3>(&obj.fields["m_yVec"])?,
        },
        "CylSurf" => {
            let frame = CylinderFrame::read(obj)?;
            Surface::Cylinder {
                origin: frame.center,
                axes: [frame.x_vec, frame.y_vec, frame.z_vec],
                radius: frame.radius,
            }
        }
        _ => anyhow::bail!("body combines unsupported analytic surface types"),
    };
    let mut edges = Vec::new();
    let mut stations = 0usize;
    for li in face_loops(g, lookup, fi)? {
        let refs = loop_edges(g, lookup, fi, li)?;
        let mut prepared = if matches!(surface, Surface::Cylinder { .. }) {
            let available = 4096usize.saturating_sub(stations);
            let segments =
                ring_segments_recorded(g, lookup, fi, li, EdgeSide::Cylinder, available, None)?;
            ensure!(
                refs.len() == segments.len(),
                "trim edge enumeration mismatch"
            );
            Some(segments.into_iter())
        } else {
            None
        };
        for (index, side) in refs {
            let data = &g.objects[index].fields;
            let ends = data["m_firstAndLastEdgePnts"]
                .as_array()
                .context("stored edge endpoints")?;
            let interior = data["m_interiorEdgePnts"]
                .as_array()
                .context("stored edge interior samples")?;
            ensure!(ends.len() == 2 && side < 2, "invalid stored edge incidence");
            stations += interior.len() + 2;
            ensure!(stations <= 4096, "stored face station budget");
            let uv = std::iter::once(&ends[0])
                .chain(interior)
                .chain(std::iter::once(&ends[1]))
                .map(|value| point::<2>(&value["uv"][side]))
                .collect::<Result<Vec<_>>>()?;
            let other = other_face(g, lookup, index, fi)?.context("missing opposite face")?;
            edges.push(plan::StoredEdge {
                edge: index,
                side: side as u8,
                other,
                loop_index: li,
                uv,
                prepared: prepared.as_mut().and_then(Iterator::next),
            });
        }
    }
    Ok(Input {
        source_face: fi,
        surface,
        edges,
        rings: Vec::new(),
        boundary_tolerance_ft: tolerance,
    })
}

fn source_winding(face: &Input, previous: &Primitive) -> Result<f64> {
    let num_ring_points = face.rings.iter().map(Vec::len).sum::<usize>();
    ensure!(num_ring_points > 0, "missing reconstructed trim");
    let center: Uv = std::array::from_fn(|axis| {
        face.rings
            .iter()
            .flatten()
            .map(|(uv, _)| uv[axis])
            .sum::<f64>()
            / num_ring_points as f64
    });
    let original_uv: Vec<_> = previous
        .vertices
        .iter()
        .map(|&p| {
            let uv = face.surface.inverse(p, center).ok()?;
            let d = difference(p, face.surface.evaluate(uv).ok()?);
            (dot(d, d) < 1e-16).then_some(uv)
        })
        .collect();
    let mut positive = 0usize;
    let mut negative = 0usize;
    for indices in &previous.triangles {
        let i = indices.map(|i| i as usize);
        let [Some(a), Some(b), Some(c)] = i.map(|index| original_uv[index]) else {
            continue;
        };
        let [p, q, r] = i.map(|index| previous.vertices[index]);
        let n = cross(difference(q, p), difference(r, p));
        if dot(n, n) <= 1e-24 {
            continue;
        }
        let at = std::array::from_fn(|i| (a[i] + b[i] + c[i]) / 3.0);
        if dot(n, face.surface.normal(at)?) > 0.0 {
            positive += 1;
        } else {
            negative += 1;
        }
    }
    ensure!(
        (positive + negative) * 10 >= previous.triangles.len() * 9
            && positive.max(negative) * 100 > (positive + negative) * 99,
        "source winding is ambiguous in the authored chart"
    );
    Ok(if positive > negative { 1.0 } else { -1.0 })
}

type Cell = [i64; 3];

#[derive(Default)]
struct PositionIndex {
    cells: BTreeMap<Cell, Vec<usize>>,
    points: Vec<Position>,
}

impl PositionIndex {
    fn key(&mut self, p: Position) -> Result<usize> {
        const WELD: f64 = 1e-10;
        ensure!(
            p.iter().all(|c| c.is_finite() && c.abs() < 1e8),
            "coordinate outside topology audit range"
        );
        let [a, b, c] = p.map(|x| (x / WELD).floor() as i64);
        let mut near = None;
        for i in a - 1..=a + 1 {
            for j in b - 1..=b + 1 {
                for k in c - 1..=c + 1 {
                    if let Some(candidates) = self.cells.get(&[i, j, k]) {
                        for &candidate in candidates {
                            let d = difference(self.points[candidate], p);
                            if dot(d, d) <= WELD * WELD {
                                ensure!(
                                    near.replace(candidate).is_none(),
                                    "ambiguous radius topology weld"
                                );
                            }
                        }
                    }
                }
            }
        }
        Ok(near.unwrap_or_else(|| {
            let index = self.points.len();
            self.points.push(p);
            self.cells.entry([a, b, c]).or_default().push(index);
            index
        }))
    }
}

pub(super) fn rigid_placement(matrix: [[f64; 4]; 4]) -> bool {
    if !matrix.iter().flatten().all(|v| v.is_finite()) {
        return false;
    }
    let axes: [Position; 3] = std::array::from_fn(|i| std::array::from_fn(|j| matrix[j][i]));
    (0..3).all(|i| {
        (0..=i).all(|j| {
            let want = if i == j { 1. } else { 0. };
            (dot(axes[i], axes[j]) - want).abs() <= 1e-10
        })
    })
}

fn closed<'a>(
    geometry: impl Iterator<Item = (&'a [Position], &'a [[u32; 3]])>,
    exact: bool,
) -> Result<bool> {
    let mut positions = PositionIndex::default();
    let mut exact_positions = BTreeMap::new();
    let mut uses = BTreeMap::<[usize; 2], (u32, i32)>::new();
    for (points, triangles) in geometry {
        let mapped = points
            .iter()
            .copied()
            .map(|p| {
                if exact {
                    let next = exact_positions.len();
                    let key = p.map(|v| if v == 0. { 0 } else { v.to_bits() });
                    Ok(*exact_positions.entry(key).or_insert(next))
                } else {
                    positions.key(p)
                }
            })
            .collect::<Result<Vec<_>>>()?;
        for indices in triangles {
            let t = indices.map(|i| mapped[i as usize]);
            if t[0] == t[1] || t[1] == t[2] || t[2] == t[0] {
                return Ok(false);
            }
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                let usage = uses.entry([a.min(b), a.max(b)]).or_default();
                usage.0 += 1;
                usage.1 += if a < b { 1 } else { -1 };
            }
        }
    }
    Ok(!uses.is_empty() && uses.into_values().all(|value| value == (2, 0)))
}

pub(super) fn try_rebuild(
    graph: &ObjectGraph,
    lookup: &PointerIndex<'_>,
    by_face: &BTreeMap<usize, usize>,
    primitives: &mut [Primitive],
) -> Result<Option<(usize, usize)>> {
    if primitives.len() < 2 || primitives.len() > 128 {
        return Ok(None);
    }
    let mut types = BTreeSet::new();
    let mut multiple_cylinder_loops = false;
    for &fi in by_face.keys() {
        let si = lookup
            .resolve(fi, &graph.objects[fi].fields["m_pSurf"])?
            .context("missing face surface")?;
        let class = graph.objects[si].class_name.as_str();
        types.insert(class);
        if class == "CylSurf" {
            multiple_cylinder_loops |= face_loops(graph, lookup, fi)?.len() > 1;
        }
    }
    if !types.iter().copied().eq(["CylSurf", "Plane"])
        || !multiple_cylinder_loops
        || closed(
            primitives
                .iter()
                .map(|p| (p.vertices.as_slice(), p.triangles.as_slice())),
            false,
        )?
    {
        return Ok(None);
    }
    let mut faces = by_face
        .keys()
        .map(|&fi| read_face(graph, lookup, fi, 1.0001e-7))
        .collect::<Result<Vec<_>>>()?;
    plan::build(&mut faces)?;
    let mut replacements = Vec::with_capacity(faces.len());
    for (face, &mesh_index) in faces.iter().zip(by_face.values()) {
        let winding = source_winding(face, &primitives[mesh_index])?;
        let rings: Vec<_> = face
            .rings
            .iter()
            .map(|ring| {
                ring.iter()
                    .map(|&(uv, position)| BoundaryVertex { uv, position })
                    .collect()
            })
            .collect();
        let chart = Chart {
            rings: &rings,
            winding,
            boundary_tolerance_ft: face.boundary_tolerance_ft,
            cylinder_radius: match &face.surface {
                Surface::Cylinder { radius, .. } => Some(*radius),
                _ => None,
            },
        };
        let candidate = tessellate::tessellate(
            chart,
            |uv| face.surface.evaluate(uv),
            |uv| face.surface.normal(uv),
        )?;
        let normals = candidate
            .uv
            .iter()
            .map(|&uv| Ok(face.surface.normal(uv)?.map(|n| n * winding)))
            .collect::<Result<Vec<_>>>()?;
        replacements.push((mesh_index, candidate, normals));
    }
    ensure!(
        closed(
            replacements
                .iter()
                .map(|(_, mesh, _)| (mesh.positions.as_slice(), mesh.triangles.as_slice())),
            true,
        )?,
        "reconstructed geometry is not a closed oriented body"
    );
    let triangles = replacements
        .iter()
        .map(|(_, mesh, _)| mesh.triangles.len())
        .sum();
    let faces = replacements.len();
    for (index, mesh, normals) in replacements {
        primitives[index].vertices = mesh.positions;
        primitives[index].triangles = mesh.triangles;
        primitives[index].normals = normals;
    }
    Ok(Some((faces, triangles)))
}

#[cfg(test)]
mod shared_contract;
