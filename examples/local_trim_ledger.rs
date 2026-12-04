use anyhow::{Result, ensure};
use rvt::ifc::saved_meshes::SavedMeshRecovery;
use rvt::research::{native_document::Options, native_saved_scene};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let path = std::path::PathBuf::from(args.next().expect("local input"));
    let selected_ids = args
        .map(|s| s.into_string().expect("ASCII ElementId").parse())
        .collect::<Result<BTreeSet<u64>, _>>()?;
    ensure!(
        !selected_ids.is_empty(),
        "requires an explicit owner cohort"
    );
    let options = Options {
        selected_ids,
        max_graph_values: 2_000_000,
        ..Options::default()
    };
    let mut reader =
        rvt::RevitFile::open_with_limits(path, rvt::cli::open_limits(None, None, true))?;
    let mesh_out = std::env::var_os("RVT_LOCAL_TRIM_MESH_OUT").map(std::path::PathBuf::from);
    let recovery = if std::env::var_os("RVT_LOCAL_UNIFIED_SHARED_TRIM").is_some() {
        SavedMeshRecovery::SharedBoundaryWithPreparedTrim
    } else {
        SavedMeshRecovery::SharedBoundary
    };
    native_saved_scene::visit_fine_saved_with_recovery(&mut reader, &options, recovery, |element| {
        ensure!(
            options.selected_ids.contains(&element.id),
            "unexpected owner"
        );
        let primitives = element
            .meshes
            .primitives
            .iter()
            .filter(|primitive| !primitive.hidden && !primitive.filtered);
        let triangles: usize = primitives
            .clone()
            .map(|primitive| primitive.triangles.len())
            .sum();
        let mut mesh_digest = Sha256::new();
        if let Some(output) = &mesh_out {
            ensure!(
                element.meshes.diagnostics.is_empty()
                    && element.meshes.unbounded_faces == 0
                    && triangles > 0
            );
            let mut points = Vec::new();
            let mut indices = Vec::new();
            let mut point_count = 0;
            for primitive in primitives.clone() {
                let start = u32::try_from(point_count)?;
                points.extend(
                    primitive
                        .vertices
                        .iter()
                        .flatten()
                        .flat_map(|v| v.to_le_bytes()),
                );
                indices.extend(
                    primitive
                        .triangles
                        .iter()
                        .flatten()
                        .flat_map(|index| (index + start).to_le_bytes()),
                );
                point_count += primitive.vertices.len();
            }
            std::fs::create_dir_all(output)?;
            std::fs::write(output.join(format!("{}.f64", element.id)), points)?;
            std::fs::write(output.join(format!("{}.u32", element.id)), indices)?;
            let ledger = primitives
                .clone()
                .map(|p| {
                    serde_json::json!({
                        "carrier": p.object_index,
                        "source_owner": p.source_owner_id,
                        "surface_tag": p.face_tag,
                        "vertices": p.vertices.len(),
                        "triangles": p.triangles.len(),
                    })
                })
                .collect::<Vec<_>>();
            std::fs::write(
                output.join(format!("{}.ledger.json", element.id)),
                serde_json::to_vec(&ledger)?,
            )?;
        }
        for primitive in primitives {
            mesh_digest.update(serde_json::to_vec(primitive)?);
        }
        println!(
            "{}",
            serde_json::json!({
                "id": element.id, "status": element.status,
                "diagnostics": element.meshes.diagnostics, "unbounded": element.meshes.unbounded_faces,
                "triangles": triangles, "geometryHash": mesh_digest.finalize().iter().map(|byte| format!("{byte:02x}")).collect::<String>(),
            })
        );
        Ok(())
    })
}
