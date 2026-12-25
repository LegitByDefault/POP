#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

fn main() {
    tauri::Builder::default()
        .setup(|app| {
            let icon = tauri::image::Image::from_bytes(include_bytes!("../icons/pfft-approved.png"))?;
            let window = app
                .get_webview_window("main")
                .expect("main Pfft! window should exist");
            window.set_icon(icon)?;
            Ok(())
        })
        .run(tauri::generate_context!())
        .expect("error while running POP desktop application");
}
