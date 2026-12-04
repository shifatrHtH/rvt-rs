use super::*;
use serde_json::{Value, json};

const X: Position = [1., 0., 0.];
const Y: Position = [0., 1., 0.];
const Z: Position = [0., 0., 1.];
const ANGLE: f64 = 1.;
const RINGS: [&[usize]; 6] = [
    &[0, 3, 2, 1], // bottom
    &[4, 5, 6, 7], // top
    &[0, 1, 5, 4], // radial start
    &[3, 0, 4, 7], // radial end
    &[1, 2, 6, 5], // first cylinder patch
    &[2, 3, 7, 6], // second cylinder patch
];

fn token(index: usize) -> Value {
    json!({"pointer_token": index + 1, "offset": 0})
}

fn corner(index: usize) -> Position {
    let z = (index / 4) as f64;
    if index % 4 == 0 {
        [0., 0., z]
    } else {
        let u = (index % 4 - 1) as f64 * ANGLE / 2.;
        [u.cos(), u.sin(), z]
    }
}

fn uv(face: usize, [x, y, z]: Position) -> Uv {
    match face {
        0 => [x, -y],
        1 => [x, y],
        2 => [x, z],
        3 => [-x * ANGLE.cos() - y * ANGLE.sin(), z],
        _ => [y.atan2(x), z],
    }
}

fn generated_sector() -> ObjectGraph {
    let count = RINGS.len();
    let ring_edges: Vec<Vec<_>> = RINGS
        .iter()
        .map(|ring| {
            ring.iter()
                .copied()
                .zip(ring.iter().copied().cycle().skip(1))
                .take(ring.len())
                .map(|(a, b)| (a.min(b), a.max(b)))
                .collect()
        })
        .collect();
    let mut uses = BTreeMap::<_, Vec<_>>::new();
    for (face, ring) in ring_edges.iter().enumerate() {
        for (slot, &edge) in ring.iter().enumerate() {
            uses.entry(edge).or_default().push((face, slot));
        }
    }
    let indices: BTreeMap<_, _> = uses.keys().copied().zip(3 * count..).collect();
    let mut objects = Vec::new();
    let mut add = |class_name, fields| {
        objects.push(
            json!({"class_tag":1, "class_name":class_name, "token":objects.len()+1,
            "start":0, "fields_end":0, "fields":fields}),
        );
    };
    for face in 0..count {
        add(
            "Face",
            json!({"m_pSurf":token(count+face),"m_pFirstLoop":token(2*count+face),
            "m_faceRegions":[],"m_faceFlags_v9":0,"m_renderStyleId":0}),
        );
    }
    for (origin, x, y) in [
        ([0.; 3], X, [0., -1., 0.]),
        (Z, X, Y),
        ([0.; 3], X, Z),
        ([0.; 3], [-ANGLE.cos(), -ANGLE.sin(), 0.], Z),
    ] {
        add(
            "Plane",
            json!({"m_origin":origin,"m_xVec":x,"m_yVec":y,"m_orientFlag":true}),
        );
    }
    for range in [[0., ANGLE / 2.], [ANGLE / 2., ANGLE]] {
        add(
            "CylSurf",
            json!({"m_center":[0.,0.,0.],"m_xVec":X,"m_yVec":Y,"m_zVec":Z,
            "m_radius":1.,"m_Envelope":{"m_corners":[[range[0],0.],[range[1],1.]]},"m_orientFlag":true}),
        );
    }
    for (face, ring) in ring_edges.iter().enumerate() {
        add(
            "EdgeLoop",
            json!({"m_open":false,"m_pFace":token(face),"m_next":token(indices[&ring[0]]),
            "m_nextLoop":{"pointer_token":0}}),
        );
    }
    for ((a, b), faces) in uses {
        let [(first, first_slot), (second, second_slot)] = faces.as_slice() else {
            panic!("open generated edge")
        };
        let next = |face: usize, slot| {
            ring_edges[face]
                .get(slot + 1)
                .map_or(2 * count + face, |edge| indices[edge])
        };
        let start = corner(a);
        let end = corner(b);
        let sample = |xyz| json!({"uv":[uv(*first,xyz),uv(*second,xyz)]});
        let middle = if a % 4 != 0 && b % 4 != 0 && a / 4 == b / 4 {
            let u0 = uv(4, start)[0];
            let u1 = uv(4, end)[0];
            (1..16)
                .map(|i| {
                    let u = u0 + (u1 - u0) * (i as f64 / 16.);
                    sample([u.cos(), u.sin(), start[2]])
                })
                .collect::<Vec<_>>()
        } else if a == 2 && b == 6 {
            vec![sample([start[0], start[1], 0.5])]
        } else {
            Vec::new()
        };
        add(
            "Edge",
            json!({"m_pFace":[token(*first),token(*second)],
            "m_next":[token(next(*first,*first_slot)),token(next(*second,*second_slot))],
            "m_firstAndLastEdgePnts":[sample(start),sample(end)],"m_interiorEdgePnts":middle}),
        );
    }
    serde_json::from_value(json!({"consumed_bytes":0,"objects":objects,"edges":[]})).unwrap()
}

#[test]
fn generated_plane_cylinder_sector_closes_with_opposite_edge_incidence() -> Result<()> {
    let graph = generated_sector();
    let lookup = PointerIndex::new(&graph);
    let mut faces = (0..RINGS.len())
        .map(|face| read_face(&graph, &lookup, face, 1e-7))
        .collect::<Result<Vec<_>>>()?;
    plan::build(&mut faces)?;
    let mut meshes = Vec::new();
    for face in &faces {
        let rings = face
            .rings
            .iter()
            .map(|ring| {
                ring.iter()
                    .map(|&(uv, position)| BoundaryVertex { uv, position })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let chart = Chart {
            rings: &rings,
            winding: 1.,
            boundary_tolerance_ft: 1e-7,
            cylinder_radius: match face.surface {
                Surface::Cylinder { radius, .. } => Some(radius),
                _ => None,
            },
        };
        meshes.push(tessellate::tessellate(
            chart,
            |uv| face.surface.evaluate(uv),
            |uv| face.surface.normal(uv),
        )?);
    }
    assert!(closed(
        meshes
            .iter()
            .map(|mesh| (mesh.positions.as_slice(), mesh.triangles.as_slice())),
        true
    )?);
    faces[4].edges[0].uv[0][1] += 0.01;
    assert!(plan::build(&mut faces).is_err());
    Ok(())
}
