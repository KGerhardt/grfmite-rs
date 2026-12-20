//! Check detect_sequence against run_file on FASTA files (TIR-Learner parameters):
//!   cargo run --release --example inmem_check -- THREADS MAX_TIR_LEN a.fasta [b.fasta ...]
//! run_file writes the compact format with the file-wide alphabet; detect_sequence runs each record
//! alone with its own. Prints, per file, whether the two give the same lines.
use grf_rs::{detect_sequence, run_file, set_threads, Param};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let threads: usize = a[1].parse().unwrap();
    let p = Param::tir_learner(a[2].parse().unwrap(), threads);
    set_threads(threads);
    let tmp = std::env::temp_dir().join(format!("inmem_check_{}.grf.txt", std::process::id()));
    let mut all_same = true;
    for f in &a[3..] {
        let t = std::time::Instant::now();
        run_file(f, tmp.to_str().unwrap(), &p);
        let file_out = std::fs::read_to_string(&tmp).unwrap();
        let t_file = t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        let mut mem_out = String::new();
        let mut r = needletail::parse_fastx_file(f).unwrap();
        let mut n = 0usize;
        while let Some(rec) = r.next() {
            let rec = rec.unwrap();
            let id = rec.id();
            let name = String::from_utf8_lossy(id.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(b"")).into_owned();
            let seq: Vec<u8> = rec.seq().iter().map(|b| b.to_ascii_uppercase()).collect();
            mem_out += &format!("#{name}\n");
            for h in detect_sequence(&name, &seq, &p) {
                mem_out += &format!("{} {} {} {}\n", h.start + 1, h.end + 1, h.arm, h.tsd_len);
                n += 1;
            }
        }
        let same = mem_out == file_out;
        all_same &= same;
        println!("{}\t{} candidates\t{}\trun_file {:.1} s, detect_sequence {:.1} s",
            std::path::Path::new(f).file_name().unwrap().to_string_lossy(), n, if same { "identical" } else { "DIFFERENT" }, t_file, t.elapsed().as_secs_f64());
    }
    std::fs::remove_file(&tmp).ok();
    std::process::exit(if all_same { 0 } else { 1 });
}
