#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use tauri::Manager;

fn main() {
    tauri::Builder::default()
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
