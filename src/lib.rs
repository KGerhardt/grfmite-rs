// Direct Rust port of GRF grf-main `-c 1` (MITE) detection, aiming for byte-identical
// candidate.fasta vs stock grf-main. Correctness first (byte-wise); 2-bit/SIMD later.
use needletail::parse_fastx_file;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};

// Complexity first suits starts whose arms mostly pass; arms first suits starts whose arms mostly fail.
// Auto checks the arms of the first PROBE candidates and runs complexity next only if they all pass.
#[derive(Clone, Copy, PartialEq)]
pub enum Order { Auto, Arms, Complexity }
const PROBE: usize = 4;

#[derive(Clone)]
pub struct Param {
    pub seed: i32,
    pub seed_mismatch: i32,
    pub min_stem: i32, // = --min_tr
    pub max_stem: i32,
    pub percent: i32, // = -p
    pub min_space: i32,
    pub max_space: i32,
    pub min_tsd: i32,
    pub max_tsd: i32,
    pub max_mismatch: i32,
    pub min_spacer_len: i32,
    pub max_spacer_len: i32,
    pub emit_cigar: bool, // --rle-cigar: emit stock GRF RLE cigar (byte-identical, general-tool);
                          // default false = emit the integer TIR arm length (TIR-Learner use-case)
    pub threads: usize,   // -t: intra-file parallelism over the end-loop (1 = serial)
    pub legacy_fasta: bool, // --legacy-fasta: emit the old candidate.fasta (header + full
                            // subsequence) for drop-in GRF compat. default false = stream the
                            // compact line format (#seqid header + "start end arm tsd_len" lines)
    pub block: usize,     // --block: start positions per task, each task stealable on its own
    pub order: Order,     // --order: which check runs first on each start (same output, different speed)
    pub block_log: bool,  // --block_log: record tasks that take >= 0.5 s (see take_block_log)
}
impl Default for Param {
    fn default() -> Self {
        Param { seed: 10, seed_mismatch: 1, min_stem: 0, max_stem: i32::MAX, percent: 10,
                min_space: -1, max_space: -1, min_tsd: 2, max_tsd: 10,
                max_mismatch: i32::MAX, min_spacer_len: 0, max_spacer_len: i32::MAX,
                emit_cigar: false, threads: 1, legacy_fasta: false, block: 256, order: Order::Auto, block_log: false }
    }
}

// arm = clamped TIR arm length (= what TIR-Learner's parse_cig recovers); cigar = the stock
// RLE m/M string, present only in --rle-cigar mode (None in the default integer mode).
struct Mite { start: usize, end: usize, arm: u32, tsd_len: u32, cigar: Option<String> }

// 2-bit base code with complement == XOR 0b11 (A=00 C=01 G=10 T=11); None = non-ACGT.
#[inline]
fn code(b: u8) -> Option<u32> {
    match b { b'A' => Some(0), b'C' => Some(1), b'G' => Some(2), b'T' => Some(3), _ => None }
}
const INVALID: u32 = u32::MAX; // sentinel: seed window contains a non-ACGT base

// run-length encode an m/M byte string -> e.g. "3m2M"
fn compress(s: &[u8]) -> String {
    if s.is_empty() { return String::new(); }
    let mut prev = s[0];
    let mut num: u32 = 0;
    let mut r = String::new();
    for &ch in s {
        if ch == prev { num += 1; }
        else { r.push_str(&num.to_string()); r.push(prev as char); prev = ch; num = 1; }
    }
    r.push_str(&num.to_string());
    r.push(prev as char);
    r
}

const SNONE: u32 = u32::MAX; // suffix-automaton "no transition" sentinel

// LZ76 complexity for every candidate that shares a start, in one pass.
// The factor count of a prefix doesn't depend on what follows, so the count of seq[..len] is the running count
// when the scan reaches len. Same values as stock GRF's per-candidate count. The suffix automaton is built as the
// scan goes: before base i is added it holds exactly the substrings that end before i, so a factor extends while
// its transition exists.
#[derive(Default)]
struct Sam { len: Vec<i32>, link: Vec<i32>, trans: Vec<u32> }

const MIN_COMPLEXITY: f64 = 0.675;

// lens: candidate lengths, ascending. Calls pass(index) for each candidate whose complexity reaches the minimum.
fn complexity_pass(seq: &[u8], lens: &[usize], a2c: &[u8; 256], alpha: usize, mut pass: impl FnMut(usize)) {
    thread_local! { static SAM: std::cell::RefCell<Sam> = std::cell::RefCell::new(Sam::default()); }
    let Some(&max_len) = lens.last() else { return };
    let denom = |n: usize| n as f64 / ((n as f64).ln() / 4f64.ln());
    let thresh = |n: usize| (MIN_COMPLEXITY * denom(n)).ceil() as u32;
    // the count stops at the threshold, as in the one-candidate version, so rounding can't change a decision
    let ok = |c: u32, n: usize| c.min(thresh(n)) as f64 / denom(n) >= MIN_COMPLEXITY;
    let enough = thresh(max_len);
    SAM.with(|cell| {
        let Sam { len, link, trans } = &mut *cell.borrow_mut();
        len.clear(); link.clear(); trans.clear();
        // state 0 = init. Invariant: after creating state s, trans.len() == (s+1)*alpha.
        len.push(0); link.push(-1);
        trans.resize(alpha, SNONE);
        let (mut last, mut state, mut flen) = (0usize, 0usize, 0i32); // state, length of the current factor
        let (mut c, mut next) = (1u32, 0usize);
        for (i, &ch) in seq[..max_len].iter().enumerate() {
            let a = a2c[ch as usize] as usize;
            if i > 0 {
                let t = trans[state * alpha + a];
                if t != SNONE { state = t as usize; flen += 1; } else { c += 1; state = 0; flen = 0; }
            }
            while next < lens.len() && lens[next] == i + 1 {
                if ok(c, lens[next]) { pass(next); }
                next += 1;
            }
            if next == lens.len() { return; }
            if c >= enough { // the threshold grows with length: every longer candidate passes too
                for k in next..lens.len() { if ok(c, lens[k]) { pass(k); } }
                return;
            }
            // add base i
            let cur = len.len();
            len.push(len[last] + 1);
            link.push(0);
            trans.resize((cur + 1) * alpha, SNONE);
            let mut p = last as i32;
            while p != -1 && trans[p as usize * alpha + a] == SNONE {
                trans[p as usize * alpha + a] = cur as u32;
                p = link[p as usize];
            }
            if p != -1 {
                let q = trans[p as usize * alpha + a] as usize;
                if len[p as usize] + 1 == len[q] {
                    link[cur] = q as i32;
                } else {
                    let clone = len.len();
                    len.push(len[p as usize] + 1);
                    link.push(link[q]);
                    trans.extend_from_within(q * alpha..q * alpha + alpha); // copy q's edges
                    while p != -1 && trans[p as usize * alpha + a] == q as u32 {
                        trans[p as usize * alpha + a] = clone as u32;
                        p = link[p as usize];
                    }
                    link[q] = clone as i32;
                    link[cur] = clone as i32;
                }
            }
            last = cur;
            // a split may have moved the current factor to the shorter half
            while state != 0 && flen <= len[link[state] as usize] { state = link[state] as usize; }
        }
    })
}

// Returns the TSD LENGTH (matched flank size), or 0 if none. The TSD bases are exactly
// seq[start - len .. start]; callers needing the string (legacy fasta) reslice at write
// time, so we don't allocate a String per candidate.
fn detect_tsd(seq: &[u8], start: usize, end: usize, min: i32, max: i32) -> usize {
    let mut i = max;
    while i >= min {
        let iu = i as usize;
        if start < iu || end + iu > seq.len() - 1 { i -= 1; continue; }
        if seq[start - iu..start] == seq[end + 1..end + 1 + iu] {
            return iu;
        }
        i -= 1;
    }
    0
}

// Default fast path: no-indel stem extension returning ONLY the clamped TIR arm length
// (= what stock GRF's cigar would sum to via TIR-Learner's parse_cig). No m/M buffer, no
// cigar string. `e` is the candidate's 2-bit encoding (ACGT->0..3, non-ACGT->4); pairing is
// e[i]^e[j]==0b11 (complement = XOR 0b11; the 4-sentinel can never XOR to 0b11). None = no arm.
fn stem_arm(e: &[u8], p: &Param) -> Option<u32> {
    thread_local! { static POS: std::cell::RefCell<Vec<i32>> = std::cell::RefCell::new(Vec::new()); }
    POS.with(|pc| {
        let pos = &mut *pc.borrow_mut();
        pos.clear();
        let len = e.len();
        let mut error = 0i32;
        let mut last_m = -1i32; // largest i that paired (== rposition of 'm')
        let (mut i, mut j) = (0usize, len - 1);
        while i < j {
            if e[i] ^ e[j] == 0b11 { last_m = i as i32; }
            else {
                error += 1;
                if error > p.max_mismatch { break; }
                pos.push(i as i32);
            }
            i += 1;
            j -= 1;
        }
        let len2 = last_m + 1; // index after last 'm', or 0
        pos.push(len2);
        for idx in (0..pos.len()).rev() {
            if pos[idx] >= p.min_stem && (idx as i32) * 100 <= p.percent * pos[idx] {
                return Some(pos[idx].min(len2) as u32); // clamp == C++ substr clamp == parse_cig value
            }
        }
        None
    })
}

// --rle-cigar path: same arm length, plus the stock GRF RLE m/M cigar (byte-identical output).
fn stem_cigar(e: &[u8], p: &Param) -> Option<(u32, String)> {
    thread_local! {
        static SCRATCH: std::cell::RefCell<(Vec<u8>, Vec<i32>)> =
            std::cell::RefCell::new((Vec::new(), Vec::new()));
    }
    SCRATCH.with(|sc| {
        let mut sc = sc.borrow_mut();
        let (left, pos) = &mut *sc;
        left.clear();
        pos.clear();
        let len = e.len();
        let mut error = 0i32;
        let (mut i, mut j) = (0usize, len - 1);
        while i < j {
            if e[i] ^ e[j] == 0b11 { left.push(b'm'); }
            else {
                error += 1;
                if error > p.max_mismatch { break; }
                left.push(b'M');
                pos.push(i as i32);
            }
            i += 1;
            j -= 1;
        }
        let len2 = left.iter().rposition(|&c| c == b'm').map(|x| x + 1).unwrap_or(0);
        left.truncate(len2);
        pos.push(len2 as i32);
        for idx in (0..pos.len()).rev() {
            if pos[idx] >= p.min_stem && (idx as i32) * 100 <= p.percent * pos[idx] {
                let arm = (pos[idx] as usize).min(left.len()); // C++ substr clamps
                return Some((arm as u32, compress(&left[0..arm])));
            }
        }
        None
    })
}

// Both strands packed 32 bases to a word, so the arms are compared a word at a time instead of a base at a time.
// rc holds the reverse complement of the whole sequence: base end - i pairs with base start + i when the codes match.
struct Packed { fwd: Vec<u64>, rc: Vec<u64>, fwd_n: Vec<u64>, rc_n: Vec<u64>, has_n: bool }

const LOW: u64 = 0x5555_5555_5555_5555; // low bit of each 2-bit base

// 32 bases from position at
#[inline]
fn word(v: &[u64], at: usize) -> u64 {
    let (w, b) = (at / 32, 2 * (at % 32));
    if b == 0 { v[w] } else { v[w] >> b | v[w + 1] << (64 - b) }
}

impl Packed {
    fn new(enc: &[u8]) -> Self {
        let n = enc.len();
        let pack = |at: &dyn Fn(usize) -> u64| {
            let mut v = vec![0u64; n / 32 + 3];
            for i in 0..n { v[i / 32] |= at(i) << (2 * (i % 32)); }
            v
        };
        let base = |c: u8| if c > 3 { 0 } else { c as u64 };
        let bad = |c: u8| (c > 3) as u64;
        Packed {
            fwd: pack(&|i| base(enc[i])), rc: pack(&|i| base(enc[n - 1 - i]) ^ 3 ),
            fwd_n: pack(&|i| bad(enc[i])), rc_n: pack(&|i| bad(enc[n - 1 - i])),
            has_n: enc.iter().any(|&c| c > 3),
        }
    }

    // Same value as stem_arm(enc[start..start + len]) with no max_mismatch: the longest arm that ends at a mismatch
    // (or at the last paired base) and has at most p.percent % mismatches.
    fn arm(&self, n: usize, start: usize, len: usize, p: &Param) -> Option<u32> {
        let (half, rstart) = (len / 2, n - (start + len));
        let words = half.div_ceil(32);
        // low bit set = pair k of word w is a mismatch; pairs past the middle are cleared
        let mism = |w: usize| {
            let x = word(&self.fwd, start + 32 * w) ^ word(&self.rc, rstart + 32 * w);
            let mut m = (x | x >> 1) & LOW;
            if self.has_n { m |= word(&self.fwd_n, start + 32 * w) | word(&self.rc_n, rstart + 32 * w); }
            if 32 * (w + 1) > half { m &= (1u64 << (2 * (half - 32 * w))) - 1; }
            m
        };
        let pct = p.percent as i64;
        // Count mismatches per word; stop once there are too many for any longer arm to qualify.
        let mut errs = 0i64;
        let mut w = 0;
        while w < words {
            errs += mism(w).count_ones() as i64;
            w += 1;
            if errs * 100 > pct * half as i64 { break; }
        }
        // last paired base before position `to`, plus 1
        let last_pair = |to: usize| {
            let mut i = to;
            while i > 0 && mism((i - 1) / 32) >> (2 * ((i - 1) % 32)) & 1 == 1 { i -= 1; }
            i
        };
        if errs * 100 <= pct * half as i64 {
            let l = last_pair(half);
            if l as i64 >= p.min_stem as i64 && errs * 100 <= pct * l as i64 { return Some(l as u32); }
        }
        // From the last word back: the last mismatch with few enough mismatches before it.
        while w > 0 {
            w -= 1;
            let mut m = mism(w);
            let before = errs - m.count_ones() as i64;
            if 32 * w as i64 + 31 < p.min_stem as i64 { return None; }
            if before * 100 > pct * (32 * w as i64 + 31) { errs = before; continue; }
            while m != 0 {
                let b = 63 - m.leading_zeros() as usize;
                m ^= 1u64 << b;
                errs -= 1;
                let pos = 32 * w + b / 2;
                if pos as i64 >= p.min_stem as i64 && errs * 100 <= pct * pos as i64 {
                    // no paired base from here to the middle: the arm ends at the last paired base instead
                    let paired_after = (pos + 1..half).any(|i| mism(i / 32) >> (2 * (i % 32)) & 1 == 0);
                    return Some(if paired_after { pos } else { last_pair(pos) } as u32);
                }
            }
        }
        None
    }
}

// Everything the search reads for one sequence.
struct Index<'a> {
    seq: &'a [u8],
    enc: Vec<u8>,         // per-base 2-bit code (ACGT->0..3) or 4 for non-ACGT
    fcode: Vec<u32>,      // forward code of window [p, p+seed); INVALID if it has a non-ACGT
    offsets: Vec<u32>,    // CSR index: code -> ascending ends whose window's reverse complement has that code
    ends_by_code: Vec<u32>,
    a2c: &'a [u8; 256],
    alpha: usize,
    packed: Packed,
    gc: Vec<u32>,         // G+C bases before each position
    next_lc: Vec<u32>,    // first position >= i that starts a simple repeat (see simple_repeats)
}

// The repeat filter (8 equal bases, or 4 copies of a 2-mer) asks whether the arm contains 8 bases in which each equals
// the one two before it. next[i] = first such 8-base window at or after i, so any arm is checked in one lookup.
fn simple_repeats(seq: &[u8]) -> Vec<u32> {
    let n = seq.len();
    let mut next = vec![u32::MAX - 8; n + 1];
    let mut run = 0; // bases from i on with seq[k] == seq[k + 2]
    for i in (0..n).rev() {
        run = if i + 2 < n && seq[i] == seq[i + 2] { run + 1 } else { 0 };
        next[i] = if run >= 6 { i as u32 } else { next[i + 1] };
    }
    next
}

impl Index<'_> {
    fn has_repeat(&self, from: usize, to: usize) -> bool { self.next_lc[from] as usize + 8 <= to }
    // GC and simple-repeat filters on the two arms of seq[start..end]
    fn arms_ok(&self, start: usize, end: usize, arm: usize) -> bool {
        let bad_gc = |a: usize, b: usize| { let g = ((self.gc[b] - self.gc[a]) as f32 / arm as f32) as f64; g < 0.2 || g > 0.8 };
        !(bad_gc(start, start + arm) || bad_gc(end - arm, end)
            || self.has_repeat(start, start + arm) || self.has_repeat(end - arm, end))
    }
}

impl<'a> Index<'a> {
    fn new(seq: &'a [u8], p: &Param, a2c: &'a [u8; 256], alpha: usize) -> Self {
        let (n, seed) = (seq.len(), p.seed as usize);
        let enc: Vec<u8> = seq.iter().map(|&b| code(b).map(|c| c as u8).unwrap_or(4)).collect();
        let window = |at: &dyn Fn(usize) -> u8, flip: u32| {
            let mut val = 0u32;
            for k in 0..seed { let c = at(k) as u32; if c > 3 { return INVALID; } val |= (c ^ flip) << (2 * k); }
            val
        };
        // Every arm has at least min_stem bases, so a simple repeat in the first min_stem rules out every candidate there.
        let next_lc = simple_repeats(seq);
        let m = p.min_stem.max(0) as usize;
        let dead = |from: usize| from + m <= n && next_lc[from] as usize + 8 <= from + m;
        let fcode: Vec<u32> = (0..=n - seed).map(|s| if dead(s) { INVALID } else { window(&|k| enc[s + k], 0) }).collect();
        let gcode: Vec<u32> = (0..n).map(|e| if e + 1 < seed || (e + 1 >= m && dead(e + 1 - m)) { INVALID } else { window(&|k| enc[e - k], 0b11) }).collect();
        let ncode = 1usize << (2 * seed);
        let mut offsets = vec![0u32; ncode + 1];
        for &c in &gcode { if c != INVALID { offsets[c as usize + 1] += 1; } }
        for i in 0..ncode { offsets[i + 1] += offsets[i]; }
        let mut ends_by_code = vec![0u32; offsets[ncode] as usize];
        let mut cursor = offsets.clone();
        for (end, &c) in gcode.iter().enumerate() {
            if c != INVALID { let cc = c as usize; ends_by_code[cursor[cc] as usize] = end as u32; cursor[cc] += 1; }
        }
        let packed = Packed::new(&enc);
        let mut gc = vec![0u32; n + 1];
        for i in 0..n { gc[i + 1] = gc[i] + (seq[i] == b'G' || seq[i] == b'C') as u32; }
        Index { gc, next_lc, packed, seq, enc, fcode, offsets, ends_by_code, a2c, alpha }
    }
}

// Seed match via a code-keyed join instead of scanning all O(n*spacer_range) pairs. A start and an end match when
// the start's forward code equals the end's RC code except for <= 1 of the inner fields (field 0 must match), so
// each start looks up 1 + 3*(seed-1) codes and keeps the ends within the spacer range.
// Searches the starts in [lo, hi). Ranges only read the index, so they run independently (rayon).
fn detect_range(lo: usize, hi: usize, ix: &Index, p: &Param) -> Vec<Mite> {
    let seed = p.seed as usize;
    let min_off2 = (p.min_space + 2 * p.seed - 1) as usize; // end - start at min spacer
    let max_off2 = (p.max_space + 2 * p.seed - 1) as usize; // end - start at max spacer
    let mut out: Vec<Mite> = Vec::new();
    let mut codes: Vec<u32> = Vec::with_capacity(1 + 3 * (seed - 1));
    let mut cands: Vec<(usize, usize)> = Vec::new(); // (length, TSD length)
    let mut arms: Vec<(u32, Option<String>)> = Vec::new();
    let mut lens: Vec<usize> = Vec::new();
    let mut kept: Vec<usize> = Vec::new();
    for start in lo..hi.min(ix.fcode.len()) {
        let f = ix.fcode[start];
        if f == INVALID { continue; }
        codes.clear();
        codes.push(f);
        for k in 1..seed {
            let sh = 2 * k;
            let cur = (f >> sh) & 3;
            let base = f & !(3u32 << sh);
            for v in 0..4u32 { if v != cur { codes.push(base | (v << sh)); } }
        }
        cands.clear();
        for &c in &codes {
            let bucket = &ix.ends_by_code[ix.offsets[c as usize] as usize..ix.offsets[c as usize + 1] as usize];
            let si = bucket.partition_point(|&x| (x as usize) < start + min_off2);
            for &e in &bucket[si..] {
                let end = e as usize;
                if end > start + max_off2 { break; }
                let tsd_len = detect_tsd(ix.seq, start, end, p.min_tsd, p.max_tsd);
                if tsd_len > 0 { cands.push((end - start + 1, tsd_len)); }
            }
        }
        if cands.is_empty() { continue; }
        cands.sort_unstable();
        let arm_of = |l: usize| {
            let e = &ix.enc[start..start + l]; // max_indel == 0
            let a = if p.emit_cigar { stem_cigar(e, p).map(|(a, c)| (a, Some(c))) }
                else if p.max_mismatch < i32::MAX { stem_arm(e, p).map(|a| (a, None)) }
                else { ix.packed.arm(ix.seq.len(), start, l, p).map(|a| (a, None)) };
            a.filter(|a| ix.arms_ok(start, start + l, a.0 as usize))
        };
        let mite = |(l, tsd): (usize, usize), (arm, cigar): (u32, Option<String>)|
            Mite { start, end: start + l - 1, arm, tsd_len: tsd as u32, cigar };
        arms.clear(); lens.clear(); kept.clear();
        let complexity_first = cands.len() > PROBE && match p.order {
            Order::Arms => false,
            Order::Complexity => true,
            Order::Auto => cands[..PROBE].iter().all(|c| arm_of(c.0).is_some()),
        };
        if !complexity_first {
            cands.retain(|c| match arm_of(c.0) { Some(a) => { arms.push(a); true } None => false });
        }
        lens.extend(cands.iter().map(|c| c.0));
        complexity_pass(&ix.seq[start..], &lens, ix.a2c, ix.alpha, |i| kept.push(i));
        for &i in &kept {
            if complexity_first { if let Some(a) = arm_of(cands[i].0) { out.push(mite(cands[i], a)); } }
            else { out.push(mite(cands[i], std::mem::take(&mut arms[i]))); }
        }
    }
    out
}

// Search one sequence. Output is ordered by end, then start, whatever the thread count.
fn detect(name: &str, seq: &[u8], p: &Param, a2c: &[u8; 256], alpha: usize, keep: impl Fn(&Mite) -> bool + Sync) -> Vec<Mite> {
    let n = seq.len();
    if n < (2 * p.seed + p.max_space + 2 * p.max_tsd) as usize { return Vec::new(); }
    let ix = Index::new(seq, p, a2c, alpha);
    let run = |lo: usize, hi: usize| {
        let t = std::time::Instant::now();
        let mut m = detect_range(lo, hi, &ix, p);
        m.retain(&keep);
        let secs = t.elapsed().as_secs_f64();
        if p.block_log && secs >= 0.5 { BLOCK_LOG.lock().unwrap().push((secs, name.to_string(), lo, hi, m.len())); }
        m
    };
    let block = p.block.max(1);
    let mut mites: Vec<Mite> = if p.threads <= 1 || n <= block { run(0, n) } else {
        // Without max_len rayon runs several neighboring blocks as one unit that can't be stolen from.
        (0..n.div_ceil(block)).into_par_iter().with_max_len(1)
            .flat_map_iter(|b| run(b * block, ((b + 1) * block).min(n))).collect()
    };
    mites.sort_unstable_by_key(|m| (m.end, m.start));
    mites
}

// Slow tasks seen by --block_log: (seconds, seqid, first start, last start + 1, candidates), 0-based.
pub type BlockTime = (f64, String, usize, usize, usize);
static BLOCK_LOG: std::sync::Mutex<Vec<BlockTime>> = std::sync::Mutex::new(Vec::new());
pub fn take_block_log() -> Vec<BlockTime> {
    let mut v = std::mem::take(&mut *BLOCK_LOG.lock().unwrap());
    v.sort_by(|a, b| b.0.total_cmp(&a.0));
    v
}

// Process one input fasta end-to-end and write its candidate.fasta to out_path.
// In --batch mode this is the unit fed to the outer rayon pool; detect's inner
// block-parallelism nests in the same pool, so idle workers steal a dense file's chunks
// (global work-stealing: bulk = inter-file, tail = intra-file).
pub fn run_file(in_path: &str, out_path: &str, p: &Param) {
    // read fasta (uppercased); chrom name = first whitespace token of the header
    let mut chroms: Vec<String> = Vec::new();
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    let mut reader = parse_fastx_file(in_path).expect("open fasta");
    while let Some(rec) = reader.next() {
        let rec = rec.expect("record");
        let id = rec.id();
        let name = id.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(b"");
        chroms.push(String::from_utf8_lossy(name).into_owned());
        seqs.push(rec.seq().iter().map(|b| b.to_ascii_uppercase()).collect());
    }

    // Dense byte->code map over this file's actual alphabet (injective on every byte that
    // appears -> seq_complexity's array transitions are byte-identical to the HashMap version).
    let mut a2c = [0u8; 256];
    let mut alpha = 0usize;
    {
        let mut present = [false; 256];
        for s in &seqs { for &bb in s { present[bb as usize] = true; } }
        for bb in 0..256 { if present[bb] { a2c[bb] = alpha as u8; alpha += 1; } }
    }
    let alpha = alpha.max(1);

    // inline grf-filter (TR len + spacer len): a candidate is emitted iff this holds.
    let passes = |m: &Mite| {
        let (len1, len2) = (m.arm as i32, m.arm as i32); // no-indel: both TR lengths == arm
        let len3 = (m.end as i32) - (m.start as i32) + 1 - len1 - len2;
        len1 >= p.min_stem && len1 <= p.max_stem
            && len2 >= p.min_stem && len2 <= p.max_stem
            && len3 >= p.min_spacer_len && len3 <= p.max_spacer_len
    };

    // Compact format: one "#<seqid>" header line per sequence, then "start end arm tsd_len" lines (1-based).
    // Legacy fasta: per-candidate header + subsequence. Only one sequence's candidates are held at a time.
    let mut w = BufWriter::new(File::create(out_path).expect("create out"));
    for (ci, seq) in seqs.iter().enumerate() {
        if !p.legacy_fasta { writeln!(w, "#{}", chroms[ci]).unwrap(); }
        for m in detect(&chroms[ci], seq, p, &a2c, alpha, passes) {
            if p.legacy_fasta {
                // Reslice TSD (= detect_tsd's match) and element from seq -> byte-identical bytes.
                let tsd = std::str::from_utf8(&seq[m.start - m.tsd_len as usize..m.start]).unwrap();
                let elem = std::str::from_utf8(&seq[m.start..=m.end]).unwrap();
                let arm = m.cigar.unwrap_or_else(|| m.arm.to_string());
                writeln!(w, ">{}:{}:{}:{}:{}\n{}", chroms[ci], m.start + 1, m.end + 1, arm, tsd, elem).unwrap();
            } else {
                writeln!(w, "{} {} {} {}", m.start + 1, m.end + 1, m.arm, m.tsd_len).unwrap();
            }
        }
    }
    w.flush().unwrap();
}

// Size the global rayon pool to `threads` (call once at startup; subsequent calls are no-ops).
pub fn set_threads(threads: usize) {
    rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build_global().ok();
}

// CLI --batch: outer par_iter over files + detect's inner block par_iter share one pool
// -> single global work-stealing pool (bulk = inter-file, tail = intra-file). Writes
// One flat file per input: <outdir>/<basename>.grf.txt (or <basename>.candidate.fasta for
// --legacy-fasta). No per-chunk directory, so batch output costs N inodes, not 2N — meaningful
// on HPC shared filesystems with file-count quotas. Returns elapsed seconds.
pub fn run_batch(paths: &[String], outdir: &str, p: &Param) -> f64 {
    let t0 = std::time::Instant::now();
    paths.par_iter().with_max_len(1).for_each(|ip| {
        let base = std::path::Path::new(ip).file_stem()
            .map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "out".into());
        let out_path = if p.legacy_fasta {
            format!("{}/{}.candidate.fasta", outdir, base)
        } else {
            format!("{}/{}.grf.txt", outdir, base)
        };
        run_file(ip, &out_path, p);
    });
    t0.elapsed().as_secs_f64()
}

// ---- in-memory fragment path (PyO3 orchestrator core) ----
// One candidate in GLOBAL 1-based coords: (seqid, start, stop, tir_arm_len, tsd_len).
// (used only by the `python` feature; kept compiled in both for parity/testing)
#[allow(dead_code)]
type Record = (String, u64, u64, u32, u32);

// Detect on one in-memory sequence (one contig/fragment), returning final length-filtered
// candidates in GLOBAL coords, with stride-ownership dedup: emit iff the candidate's anchor
// (local start) lands in this fragment's owned prefix [0, owned_len) -> overlap-tail dups are
// never emitted. `offset` = fragment's global 0-based start within the parent contig.
#[allow(dead_code)] // used by the `python` feature (PyO3 orchestrator entry)
fn process_fragment(seqid: &str, seq: &[u8], offset: usize, owned_len: usize, p: &Param) -> Vec<Record> {
    // per-fragment dense alphabet (injective over this seq's bytes -> seq_complexity identical)
    let mut a2c = [0u8; 256];
    let mut alpha = 0usize;
    { let mut present = [false; 256];
      for &bb in seq { present[bb as usize] = true; }
      for bb in 0..256 { if present[bb] { a2c[bb] = alpha as u8; alpha += 1; } } }
    let alpha = alpha.max(1);

    let seed = p.seed as usize;
    let nspace = (p.max_space - p.min_space + 1) as usize;
    let mut spacer_vecs: Vec<Vec<Mite>> = (0..nspace).map(|_| Vec::new()).collect();
    for m in detect(seqid, seq, p, &a2c, alpha, |_| true) {
        let spacer = m.end - m.start + 1 - 2 * seed;
        spacer_vecs[spacer - p.min_space as usize].push(m);
    }

    let mut out: Vec<Record> = Vec::new();
    for j in 0..nspace {
        for m in &spacer_vecs[j] {
            let (len1, len2) = (m.arm as i32, m.arm as i32);
            let len3 = (m.end as i32) - (m.start as i32) + 1 - len1 - len2;
            if len1 >= p.min_stem && len1 <= p.max_stem
                && len2 >= p.min_stem && len2 <= p.max_stem
                && len3 >= p.min_spacer_len && len3 <= p.max_spacer_len
                && m.start < owned_len // stride-ownership dedup
            {
                out.push((seqid.to_string(),
                          (offset + m.start + 1) as u64, (offset + m.end + 1) as u64,
                          m.arm, m.tsd_len));
            }
        }
    }
    out
}

#[cfg(feature = "python")]
mod python {
    #![allow(unsafe_op_in_unsafe_fn)] // pyo3 0.22 macro-generated #[no_mangle] vs edition 2024
    use super::{process_fragment, Param, Record};
    use pyo3::prelude::*;

    /// Run GRF -c 1 (MITE) on a batch of in-memory fragments through one rayon work-stealing
    /// pool, with stride-ownership dedup. fragments = [(seqid, sequence_bytes, global_offset,
    /// owned_len), ...]. Returns [(seqid, global_start, global_stop, tir_len, tsd_len), ...].
    #[pyfunction]
    #[pyo3(signature = (fragments, threads=1, max_tir_len=5000))]
    fn do_rusty_grf(py: Python<'_>, fragments: Vec<(String, Vec<u8>, u64, u64)>,
                    threads: usize, max_tir_len: i32) -> PyResult<Vec<Record>> {
        // TIR-Learner's locked `-c 1` params; default integer-arm mode.
        let p = Param { seed: 10, seed_mismatch: 1, min_stem: 10, max_stem: i32::MAX, percent: 20,
                        min_space: 10, max_space: max_tir_len, min_tsd: 2, max_tsd: 10,
                        max_mismatch: i32::MAX, min_spacer_len: 10, max_spacer_len: max_tir_len,
                        emit_cigar: false, threads, legacy_fasta: false, block: 256, order: Order::Auto, block_log: false };
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()
            .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
        let recs = py.allow_threads(|| {
            pool.install(|| {
                use rayon::prelude::*;
                fragments.par_iter().flat_map(|(seqid, seq, off, owned)| {
                    let up: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
                    process_fragment(seqid, &up, *off as usize, *owned as usize, &p)
                }).collect::<Vec<_>>()
            })
        });
        Ok(recs)
    }

    #[pymodule]
    fn grf_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_function(wrap_pyfunction!(do_rusty_grf, m)?)?;
        Ok(())
    }
}
