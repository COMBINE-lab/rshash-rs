//! Print the space report of a saved index: `report <index>`.
fn main() {
    let p = std::env::args().nth(1).expect("usage: report <index>");
    let idx = rshash::AnyIndex::load_file(&p).expect("load");
    println!("{}", idx.report());
}
