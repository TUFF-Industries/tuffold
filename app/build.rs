//! Build script: on Windows, render `assets/app-icon.svg` into a multi-size
//! `.ico` and embed it in `tuffold-app.exe` (without duplicating the manifest
//! that `gpui-pre`'s `windows-manifest` feature already embeds).

#[cfg(not(windows))]
fn main() {}

#[cfg(windows)]
fn main() {
    use std::path::PathBuf;

    println!("cargo:rerun-if-changed=assets/app-icon.svg");
    println!("cargo:rerun-if-env-changed=TUFFOLD_ICO_OUT");

    let svg = std::fs::read("assets/app-icon.svg").expect("read app-icon.svg");
    let ico = render_ico(&svg, &[16, 32, 48, 64, 128, 256]);

    let out_dir = PathBuf::from(std::env::var_os("OUT_DIR").expect("OUT_DIR set"));
    let ico_path = out_dir.join("tuffold.ico");
    std::fs::write(&ico_path, &ico).expect("write tuffold.ico");

    if let Some(extra) = std::env::var_os("TUFFOLD_ICO_OUT").filter(|v| !v.is_empty()) {
        let extra = PathBuf::from(extra);
        if let Some(parent) = extra.parent() {
            std::fs::create_dir_all(parent).expect("create TUFFOLD_ICO_OUT parent");
        }
        std::fs::write(&extra, &ico).expect("write TUFFOLD_ICO_OUT");
    }

    let rc_path = out_dir.join("tuffold.rc");
    // Only the icon: `gpui-pre` embeds `1 RT_MANIFEST` via `windows-manifest`.
    std::fs::write(&rc_path, "1 ICON \"tuffold.ico\"\n").expect("write tuffold.rc");

    embed_resource::compile_for(
        &rc_path,
        ["tuffold-app"],
        embed_resource::ParamsIncludeDirs([&out_dir]),
    )
    .manifest_required()
    .expect("embed Windows app icon");
}

#[cfg(windows)]
fn render_ico(svg: &[u8], sizes: &[u32]) -> Vec<u8> {
    let options = resvg::usvg::Options::default();
    let tree = resvg::usvg::Tree::from_data(svg, &options).expect("parse app-icon.svg");
    let base = tree.size();

    let mut images: Vec<(u32, Vec<u8>)> = Vec::with_capacity(sizes.len());
    for &size in sizes {
        let mut pixmap = resvg::tiny_skia::Pixmap::new(size, size).expect("allocate icon pixmap");
        let target = f32::from(u16::try_from(size).expect("icon size fits u16"));
        let transform =
            resvg::tiny_skia::Transform::from_scale(target / base.width(), target / base.height());
        resvg::render(&tree, transform, &mut pixmap.as_mut());
        let png = pixmap.encode_png().expect("encode icon png");
        images.push((size, png));
    }

    let count = u16::try_from(images.len()).expect("icon count fits u16");
    let data_start = 6usize + 16 * images.len();
    let total: usize = data_start + images.iter().map(|(_, png)| png.len()).sum::<usize>();
    let mut ico = Vec::with_capacity(total);

    // ICONDIR: reserved (0), type (1 = icon), count.
    ico.extend_from_slice(&0u16.to_le_bytes());
    ico.extend_from_slice(&1u16.to_le_bytes());
    ico.extend_from_slice(&count.to_le_bytes());

    let mut offset = data_start;
    for (size, png) in &images {
        let dim = u8::try_from(*size).unwrap_or(0); // 256px is encoded as 0 in ICO.
        ico.push(dim);
        ico.push(dim);
        ico.push(0); // color count
        ico.push(0); // reserved
        ico.extend_from_slice(&1u16.to_le_bytes()); // planes
        ico.extend_from_slice(&32u16.to_le_bytes()); // bits per pixel
        let len = u32::try_from(png.len()).expect("png fits u32");
        let pos = u32::try_from(offset).expect("offset fits u32");
        ico.extend_from_slice(&len.to_le_bytes());
        ico.extend_from_slice(&pos.to_le_bytes());
        offset += png.len();
    }
    for (_, png) in &images {
        ico.extend_from_slice(png);
    }
    ico
}
