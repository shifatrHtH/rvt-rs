//! Synthetic partial-turn cylinder with two closed holes and an overlapping-loop refusal.
use rvt::research::native_parameters::ObjectGraph;
use rvt::research::native_saved_mesh::{CylinderTessellationProfile, cylinder_face};
use serde_json::{Value, json};

fn pointer(index: usize) -> Value {
    json!({"pointer_token": index + 1,"offset": 0})
}

fn nil() -> Value {
    json!({"pointer_token": 0})
}

fn rectangle(bottom: [f64; 2], top: [f64; 2]) -> Vec<[f64; 2]> {
    vec![bottom, [top[0], bottom[1]], top, [bottom[0], top[1]]]
}

fn graph(rings: &[Vec<[f64; 2]>]) -> ObjectGraph {
    let mut objects = Vec::new();
    let mut add = |name, fields| {
        let index = objects.len();
        objects.push(json!({
            "class_tag": 1,
            "class_name": name,
            "token": index + 1,
            "start": 0,
            "fields_end": 0,
            "fields": fields,
        }));
    };
    add(
        "Face",
        json!({
            "m_pSurf":pointer(1),
            "m_pFirstLoop":pointer(2),
            "m_faceRegions":[],
            "m_faceFlags_v9":0,
            "m_renderStyleId":0,
        }),
    );
    add(
        "CylSurf",
        json!({
            "m_center":[0.,0.,0.],
            "m_radius":2.,
            "m_xVec":[1.,0.,0.],
            "m_yVec":[0.,1.,0.],
            "m_zVec":[0.,0.,1.],
            "m_Envelope":{"m_corners":[[0.,0.],[1.7,3.]]},
            "m_orientFlag":true,
        }),
    );
    let mut first_edge = 2 + rings.len();
    for (index, ring) in rings.iter().enumerate() {
        add(
            "EdgeLoop",
            json!({
                "m_open":false,
                "m_pFace":pointer(0),
                "m_next":pointer(first_edge),
                "m_nextLoop":if index + 1 < rings.len() {pointer(3+index)} else {nil()},
            }),
        );
        first_edge += ring.len();
    }
    let mut first_edge = 2 + rings.len();
    for (index, ring) in rings.iter().enumerate() {
        for (vertex, &a) in ring.iter().enumerate() {
            let b = ring[(vertex + 1) % ring.len()];
            let next = if vertex + 1 < ring.len() {
                first_edge + vertex + 1
            } else {
                2 + index
            };
            add(
                "Edge",
                json!({
                    "m_pFace":[pointer(0),nil()],
                    "m_next":[pointer(next),nil()],
                    "m_firstAndLastEdgePnts":[{"uv":[a,a]},{"uv":[b,b]}],
                    "m_interiorEdgePnts":[],
                }),
            );
        }
        first_edge += ring.len();
    }
    serde_json::from_value(json!({"consumed_bytes":0,"objects":objects,"edges":[]})).unwrap()
}

fn main() {
    if std::env::args().any(|arg| arg == "--overlap") {
        let rings = [
            rectangle([0., 0.], [1.7, 3.]),
            rectangle([0.2, 0.3], [0.8, 1.5]),
            rectangle([0.5, 0.8], [1.3, 2.0]),
        ];
        let outcome = cylinder_face(&graph(&rings), 0, CylinderTessellationProfile::default());
        match outcome {
            Err(error) => println!(
                "{}",
                json!({"overlappingHolesAccepted":false,"refusal":error.to_string()})
            ),
            Ok(mesh) => {
                let mut uv_area = 0.;
                for face in &mesh.triangles {
                    let [a, b, c] = face.map(|i| {
                        let p = mesh.vertices[i as usize];
                        [p[1].atan2(p[0]), p[2]]
                    });
                    uv_area +=
                        ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs() / 2.;
                }
                println!(
                    "{}",
                    json!({"overlappingHolesAccepted":true,"uvArea":uv_area,
                                      "uvAreaIfBothCutoutsAreRemoved":3.63,"triangles":mesh.triangles.len()})
                );
            }
        }
        return;
    }
    let rings = [
        rectangle([0., 0.], [1.7, 3.]),
        rectangle([0.2, 0.3], [0.5, 1.2]),
        rectangle([0.8, 1.4], [1.3, 2.6]),
    ];
    let result = cylinder_face(&graph(&rings), 0, CylinderTessellationProfile::default());
    if std::env::args().any(|arg| arg == "--base") {
        assert_eq!(
            result.unwrap_err().to_string(),
            "multiple cylinder trim loops unsupported"
        );
        println!("Release refusal reproduced on the synthetic three-loop cylinder");
        return;
    }
    let mesh = result.unwrap();
    let mut area = 0.;
    let mut max_chord_error = 0_f64;
    for face in &mesh.triangles {
        let points = face.map(|index| mesh.vertices[index as usize]);
        let [a, b, c] = points.map(|v| [v[1].atan2(v[0]), v[2]]);
        let center = [(a[0] + b[0] + c[0]) / 3., (a[1] + b[1] + c[1]) / 3.];
        assert!(!(0.2 < center[0] && center[0] < 0.5 && 0.3 < center[1] && center[1] < 1.2));
        assert!(!(0.8 < center[0] && center[0] < 1.3 && 1.4 < center[1] && center[1] < 2.6));
        area += ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs() / 2.;
        let x = points.iter().map(|p| p[0]).sum::<f64>() / 3.;
        let y = points.iter().map(|p| p[1]).sum::<f64>() / 3.;
        max_chord_error = max_chord_error.max(2. - x.hypot(y));
    }
    let expected = 1.7 * 3. - 0.3 * 0.9 - 0.5 * 1.2;
    assert!((area - expected).abs() < 1e-10);
    assert!(max_chord_error <= 0.001);
    println!(
        "{}",
        json!({
            "uvArea":area,
            "expectedUvArea":expected,
            "triangles":mesh.triangles.len(),
            "maxChordErrorFt":max_chord_error,
            "holesPreserved":2,
        })
    );
}
