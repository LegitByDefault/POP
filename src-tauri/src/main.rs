#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::{
    fs,
    io::Write,
    path::PathBuf,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};
use tauri::Manager;

fn decode_base64(input: &str) -> Result<Vec<u8>, String> {
    let mut output = Vec::with_capacity(input.len() * 3 / 4);
    let mut accumulator: u32 = 0;
    let mut bits = 0u32;
    for byte in input.bytes() {
        if byte == b'=' { break; }
        let value = match byte {
            b'A'..=b'Z' => byte - b'A',
            b'a'..=b'z' => byte - b'a' + 26,
            b'0'..=b'9' => byte - b'0' + 52,
            b'+' => 62,
            b'/' => 63,
            b' ' | b'\n' | b'\r' | b'\t' => continue,
            _ => return Err("The uploaded STEP data contains invalid base64.".into()),
        };
        accumulator = (accumulator << 6) | value as u32;
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            output.push(((accumulator >> bits) & 0xff) as u8);
        }
    }
    if output.is_empty() { return Err("The selected STEP file is empty.".into()); }
    Ok(output)
}

#[tauri::command]
fn generate_fluid_mesh(
    app: tauri::AppHandle,
    step_base64: String,
    file_name: String,
    job_json: String,
) -> Result<String, String> {
    let extension = PathBuf::from(&file_name)
        .extension()
        .and_then(|value| value.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if extension != "step" && extension != "stp" {
        return Err("The fluid-domain engine currently requires a STEP/STP solid model.".into());
    }

    let resource_dir = app.path().resource_dir().map_err(|e| format!("Cannot locate Pfft! resources: {e}"))?;
    let candidates = [
        resource_dir.join("resources").join("pop-fluid-domain").join("pop-fluid-domain.exe"),
        resource_dir.join("pop-fluid-domain").join("pop-fluid-domain.exe"),
        resource_dir.join("pop-fluid-domain.exe"),
    ];
    let sidecar = candidates.iter().find(|path| path.is_file())
        .ok_or_else(|| format!("The packaged Windows fluid geometry engine is missing. Checked: {}", candidates.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join("; ")))?;

    let stamp = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default().as_millis();
    let work_dir = std::env::temp_dir().join(format!("pfft-fluid-{}-{stamp}", std::process::id()));
    fs::create_dir_all(&work_dir).map_err(|e| format!("Cannot create fluid-mesh workspace: {e}"))?;
    let result = (|| -> Result<String, String> {
        let source_path = work_dir.join(if extension == "stp" { "source.stp" } else { "source.step" });
        let mut source = fs::File::create(&source_path).map_err(|e| format!("Cannot create temporary STEP file: {e}"))?;
        source.write_all(&decode_base64(&step_base64)?).map_err(|e| format!("Cannot write temporary STEP file: {e}"))?;
        fs::write(work_dir.join("job.json"), job_json).map_err(|e| format!("Cannot write geometry job: {e}"))?;
        let sidecar_dir = sidecar.parent().ok_or_else(|| "The bundled fluid geometry engine has no parent directory.".to_string())?;
        let mut dll_search_paths = vec![
            sidecar_dir.to_path_buf(),
            sidecar_dir.join("bin"),
            sidecar_dir.join("Library").join("bin"),
            sidecar_dir.join("_internal"),
        ];
        if let Some(existing_path) = std::env::var_os("PATH") {
            dll_search_paths.extend(std::env::split_paths(&existing_path));
        }
        let dll_search_path = std::env::join_paths(dll_search_paths)
            .map_err(|e| format!("Cannot configure geometry engine DLL search path: {e}"))?;
        let output = Command::new(sidecar)
            .arg("--job")
            .arg(work_dir.join("job.json"))
            .current_dir(&work_dir)
            .env("PATH", dll_search_path)
            .output()
            .map_err(|e| format!("Could not launch the bundled fluid geometry engine: {e}"))?;
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            let stdout = String::from_utf8_lossy(&output.stdout);
            return Err(format!("Fluid-domain generation failed. {} {}", stdout.trim(), stderr.trim()).trim().to_string());
        }
        let mesh_path = work_dir.join("output").join("fluid-domain.msh");
        fs::read_to_string(&mesh_path).map_err(|e| format!("The geometry engine did not produce a readable Gmsh mesh: {e}"))
    })();
    let _ = fs::remove_dir_all(&work_dir);
    result
}

fn main() {
    tauri::Builder::default()
        .invoke_handler(tauri::generate_handler![generate_fluid_mesh])
        .setup(|app| {
            let decoded = image::load_from_memory(include_bytes!("../icons/pfft-approved.png"))?
                .into_rgba8();
            let (width, height) = decoded.dimensions();
            let icon = tauri::image::Image::new_owned(decoded.into_raw(), width, height);
            let window = app
                .get_webview_window("main")
                .expect("main Pfft! window should exist");
            window.set_icon(icon)?;
            Ok(())
        })
        .run(tauri::generate_context!())
        .expect("error while running POP desktop application");
}
