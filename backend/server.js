/**
 * GenomeAnalyzer backend server.
 *
 * This is a JavaScript port of the logic in dna_analyzer.c (same codon,
 * motif, and virus databases; same Naive / KMP / Rabin-Karp algorithms).
 * It exposes a POST /analyze endpoint that the frontend (index.html) calls,
 * and also serves the frontend itself as static files.
 *
 * Run with: npm install && npm start
 * Then open: http://localhost:3000
 */

const express = require("express");
const cors = require("cors");
const path = require("path");

const app = express();
const PORT = process.env.PORT || 3000;

app.use(cors());
app.use(express.json());
app.use(express.static(path.join(__dirname, "..", "frontend")));

/* ---------------- CODON DATABASE ---------------- */

const codonDB = [
  ["ATA", "I", "Isoleucine", "Nonpolar"], ["ATC", "I", "Isoleucine", "Nonpolar"],
  ["ATT", "I", "Isoleucine", "Nonpolar"], ["ATG", "M", "Methionine", "Start"],
  ["ACA", "T", "Threonine", "Polar"], ["ACC", "T", "Threonine", "Polar"],
  ["ACG", "T", "Threonine", "Polar"], ["ACT", "T", "Threonine", "Polar"],
  ["AAC", "N", "Asparagine", "Polar"], ["AAT", "N", "Asparagine", "Polar"],
  ["AAA", "K", "Lysine", "Basic"], ["AAG", "K", "Lysine", "Basic"],
  ["AGC", "S", "Serine", "Polar"], ["AGT", "S", "Serine", "Polar"],
  ["AGA", "R", "Arginine", "Basic"], ["AGG", "R", "Arginine", "Basic"],
  ["CTA", "L", "Leucine", "Nonpolar"], ["CTC", "L", "Leucine", "Nonpolar"],
  ["CTG", "L", "Leucine", "Nonpolar"], ["CTT", "L", "Leucine", "Nonpolar"],
  ["CCA", "P", "Proline", "Nonpolar"], ["CCC", "P", "Proline", "Nonpolar"],
  ["CCG", "P", "Proline", "Nonpolar"], ["CCT", "P", "Proline", "Nonpolar"],
  ["CAC", "H", "Histidine", "Basic"], ["CAT", "H", "Histidine", "Basic"],
  ["CAA", "Q", "Glutamine", "Polar"], ["CAG", "Q", "Glutamine", "Polar"],
  ["CGA", "R", "Arginine", "Basic"], ["CGC", "R", "Arginine", "Basic"],
  ["CGG", "R", "Arginine", "Basic"], ["CGT", "R", "Arginine", "Basic"],
  ["GTA", "V", "Valine", "Nonpolar"], ["GTC", "V", "Valine", "Nonpolar"],
  ["GTG", "V", "Valine", "Nonpolar"], ["GTT", "V", "Valine", "Nonpolar"],
  ["GCA", "A", "Alanine", "Nonpolar"], ["GCC", "A", "Alanine", "Nonpolar"],
  ["GCG", "A", "Alanine", "Nonpolar"], ["GCT", "A", "Alanine", "Nonpolar"],
  ["GAC", "D", "Aspartic Acid", "Acidic"], ["GAT", "D", "Aspartic Acid", "Acidic"],
  ["GAA", "E", "Glutamic Acid", "Acidic"], ["GAG", "E", "Glutamic Acid", "Acidic"],
  ["GGA", "G", "Glycine", "Nonpolar"], ["GGC", "G", "Glycine", "Nonpolar"],
  ["GGG", "G", "Glycine", "Nonpolar"], ["GGT", "G", "Glycine", "Nonpolar"],
  ["TCA", "S", "Serine", "Polar"], ["TCC", "S", "Serine", "Polar"],
  ["TCG", "S", "Serine", "Polar"], ["TCT", "S", "Serine", "Polar"],
  ["TTC", "F", "Phenylalanine", "Nonpolar"], ["TTT", "F", "Phenylalanine", "Nonpolar"],
  ["TTA", "L", "Leucine", "Nonpolar"], ["TTG", "L", "Leucine", "Nonpolar"],
  ["TAC", "Y", "Tyrosine", "Polar"], ["TAT", "Y", "Tyrosine", "Polar"],
  ["TAA", "*", "Stop", "Stop"], ["TAG", "*", "Stop", "Stop"],
  ["TGC", "C", "Cysteine", "Polar"], ["TGT", "C", "Cysteine", "Polar"],
  ["TGA", "*", "Stop", "Stop"], ["TGG", "W", "Tryptophan", "Nonpolar"],
];

/* ---------------- MOTIF DATABASE ---------------- */

const motifDB = [
  ["TATAAA", "TATA Box (Eukaryotic Promoter)"],
  ["TATAAT", "Pribnow Box (-10 Bacterial Promoter)"],
  ["TTGACA", "-35 Bacterial Promoter Region"],
  ["GGCCAATCT", "CAAT Box (Promoter)"],
  ["GGGCGG", "GC Box (SP1 Binding Site)"],
  ["GATA", "GATA Binding Site"],
  ["CACGTG", "E-box (bHLH Binding Site)"],
  ["TGACGTCA", "CRE (cAMP Response Element)"],
  ["ATTTGCAT", "Octamer Motif (Oct-1 Binding)"],
  ["CCGCGG", "CpG Methylation Site"],
  ["CGCG", "CpG Island"],
  ["AATAAA", "Polyadenylation Signal"],
  ["ATTAAA", "Variant Polyadenylation Signal"],
  ["TTATTT", "AU-rich Element (mRNA Stability)"],
  ["AGGAGG", "Shine-Dalgarno Sequence (Prokaryotes)"],
  ["GAATTC", "EcoRI Restriction Site"],
  ["AAGCTT", "HindIII Restriction Site"],
  ["GGATCC", "BamHI Restriction Site"],
  ["TCTAGA", "XbaI Restriction Site"],
  ["GCGGCCGC", "NotI Restriction Site"],
  ["CCCGGG", "SmaI Restriction Site"],
  ["CTGCAG", "PstI Restriction Site"],
  ["GGTACC", "KpnI Restriction Site"],
  ["ATATAT", "AT-rich Repeat Region"],
  ["GCGCGC", "GC-rich Repeat Region"],
  ["AAAAAA", "Poly-A Region"],
  ["TTTTTT", "Poly-T Region"],
  ["TTTTGGTTTT", "Telomeric Repeat-like Sequence"],
  ["GGGTTAGGG", "Telomere Repeat (Human-like)"],
  ["CACACACA", "Microsatellite Repeat"],
  ["ATGCGT", "Synthetic Binding Motif"],
  ["CGTACG", "Palindrome-like Motif"],
  ["GATC", "Methylation-sensitive Site"],
  ["CTCF", "CTCF Binding Motif"],
];

/* ---------------- VIRUS DATABASE ---------------- */

const virusDB = [
  ["GATTACA", "Example Virus A"],
  ["TTGGCCA", "Example Virus B"],
  ["AACCGGTT", "Example Virus C"],
  ["ATGAAATTTGGG", "Retrovirus Signature"],
  ["CGTACGATCGTA", "Synthetic Viral Pattern"],
  ["ATGTTTGTTTTTCTTGTTTTA", "SARS-like Coronavirus Fragment"],
  ["TTTGGTTTACAGGTAACAAAC", "Influenza A Signature"],
  ["GGGAAATTCCC", "HIV Conserved Region"],
  ["ATGCGTACGTAGCTAGCTA", "Adenovirus Pattern"],
  ["CGGCGGCGGCGG", "HPV GC-rich Region"],
  ["TTATGTTTCTTCTTGCTT", "Dengue Virus Segment"],
  ["ATGAGTCTTCTAACCGAGG", "Zika Virus Fragment"],
  ["GGTTTTGGAGGTTT", "Hepatitis B Signature"],
  ["ATGGAGAGCCTTGTTCTC", "Ebola Virus Fragment"],
  ["TGCATGCAAAATGGGCA", "Rabies Virus Pattern"],
  ["GATC", "Common Viral Repeat Signature"],
  ["CGAT", "Reverse Viral Repeat"],
  ["TCGA", "Complement Viral Pattern"],
  ["TATA", "Viral Promoter-like Sequence"],
  ["ATCGAT", "Synthetic Viral Fragment"],
];

/* ---------------- VALIDATION ---------------- */

function isValidDNA(str) {
  return /^[ATGC]+$/.test(str);
}

/* ---------------- PATTERN MATCHING ---------------- */

function printIndexOnce(sequences, pattern) {
  let out = "";
  sequences.forEach((seq, i) => {
    let indices = [];
    let pos = seq.indexOf(pattern);
    while (pos !== -1) {
      indices.push(pos);
      pos = seq.indexOf(pattern, pos + 1);
    }
    out += `Sequence ${i + 1} : ${indices.length ? indices.join(" ") + " " : "Not Found"}\n`;
  });
  return out;
}

// Naive search (mirrors C's strstr call, timed only)
function naiveSearch(txt, pat) {
  txt.indexOf(pat);
}

// KMP
function computeLPS(pat) {
  const M = pat.length;
  const lps = new Array(M).fill(0);
  let len = 0, i = 1;
  while (i < M) {
    if (pat[i] === pat[len]) { len++; lps[i] = len; i++; }
    else if (len !== 0) { len = lps[len - 1]; }
    else { lps[i] = 0; i++; }
  }
  return lps;
}

function kmpSearch(txt, pat) {
  const M = pat.length, N = txt.length;
  const lps = computeLPS(pat);
  let i = 0, j = 0;
  while (i < N) {
    if (pat[j] === txt[i]) { i++; j++; }
    if (j === M) { j = lps[j - 1]; }
    else if (i < N && pat[j] !== txt[i]) {
      if (j !== 0) j = lps[j - 1];
      else i++;
    }
  }
}

// Rabin-Karp
function rabinKarp(txt, pat) {
  const d = 256, q = 101;
  const M = pat.length, N = txt.length;
  let p = 0, t = 0, h = 1;
  for (let i = 0; i < M - 1; i++) h = (h * d) % q;
  for (let i = 0; i < M; i++) {
    p = (d * p + pat.charCodeAt(i)) % q;
    t = (d * t + txt.charCodeAt(i)) % q;
  }
  for (let i = 0; i <= N - M; i++) {
    if (p === t) {
      for (let j = 0; j < M; j++) {
        if (txt[i + j] !== pat[j]) break;
      }
    }
    if (i < N - M) {
      t = (d * (t - txt.charCodeAt(i) * h) + txt.charCodeAt(i + M)) % q;
      if (t < 0) t += q;
    }
  }
}

function timeIt(fn) {
  const start = process.hrtime.bigint();
  fn();
  const end = process.hrtime.bigint();
  return Number(end - start) / 1e9; // seconds, matching C's clock()/CLOCKS_PER_SEC
}

/* ---------------- BASE COMPOSITION ---------------- */

function calculatePercentage(sequences) {
  let out = "Seq\tLen\tA%\tG%\tT%\tC%\n";
  sequences.forEach((seq, i) => {
    const len = seq.length;
    let A = 0, G = 0, T = 0, C = 0;
    for (const ch of seq) {
      if (ch === "A") A++;
      else if (ch === "G") G++;
      else if (ch === "T") T++;
      else if (ch === "C") C++;
    }
    out += `${i + 1}\t${len}\t${((A * 100) / len).toFixed(2)}\t${((G * 100) / len).toFixed(2)}\t${((T * 100) / len).toFixed(2)}\t${((C * 100) / len).toFixed(2)}\n`;
  });
  return out;
}

/* ---------------- MUTATION ANALYSIS ---------------- */

function mutationAnalyzer(sequences) {
  if (sequences.length < 2) return "";
  const ref = sequences[0];
  let out = "";
  for (let i = 1; i < sequences.length; i++) {
    const seq = sequences[i];
    const minLen = Math.min(ref.length, seq.length);
    let indices = [];
    for (let j = 0; j < minLen; j++) {
      if (ref[j] !== seq[j]) indices.push(j);
    }
    const maxLen = Math.max(ref.length, seq.length);
    for (let j = minLen; j < maxLen; j++) indices.push(j);

    out += `Seq1 vs Seq${i + 1} : `;
    out += indices.length === 0 ? "No mutations" : `${indices.join(" ")} (${indices.length} mutations)`;
    out += "\n";
  }
  return out;
}

/* ---------------- CODON TRANSLATION ---------------- */

function codonTranslator(seq) {
  let protein = "";
  for (let i = 0; i + 2 < seq.length; i += 3) {
    const codon = seq.substring(i, i + 3);
    const entry = codonDB.find(c => c[0] === codon);
    if (entry) {
      protein += entry[1];
      if (entry[1] === "*") break;
    } else {
      protein += "X";
    }
  }
  return `Protein: ${protein}\n`;
}

/* ---------------- MOTIF DETECTION ---------------- */

function motifFinder(seq) {
  let out = "";
  for (const [motif, name] of motifDB) {
    if (seq.includes(motif)) out += `Motif Found: ${motif} (${name})\n`;
  }
  return out;
}

/* ---------------- VIRUS DETECTION ---------------- */

function virusSignatureDetector(seq) {
  let out = "";
  for (const [sig, name] of virusDB) {
    if (seq.includes(sig)) out += `Virus Detected: ${sig} [${name}]\n`;
  }
  return out;
}

/* ---------------- APPROXIMATE MATCH ---------------- */

function suggestSimilarPatternsAll(sequences, pattern) {
  let out = "";
  sequences.forEach((seq, k) => {
    const lenS = seq.length, lenP = pattern.length;
    for (let i = 0; i <= lenS - lenP; i++) {
      let mismatch = 0;
      for (let j = 0; j < lenP; j++) {
        if (seq[i + j] !== pattern[j]) mismatch++;
      }
      if (mismatch > 0 && mismatch <= 3) {
        out += `Seq${k + 1} Index ${i} (${mismatch} mismatches)\n`;
      }
    }
  });
  return out;
}

/* ---------------- MAIN ANALYZE ENDPOINT ---------------- */

app.post("/analyze", (req, res) => {
  try {
    const { sequences, pattern, algorithm } = req.body;

    if (!Array.isArray(sequences) || sequences.length === 0) {
      return res.status(400).json({ success: false, error: "No sequences provided" });
    }
    if (!pattern || typeof pattern !== "string") {
      return res.status(400).json({ success: false, error: "No pattern provided" });
    }

    const seqs = sequences.map(s => String(s).toUpperCase());
    const pat = pattern.toUpperCase();
    const choice = [1, 2, 3, 4].includes(algorithm) ? algorithm : 4;

    for (const s of seqs) {
      if (!isValidDNA(s)) {
        return res.status(400).json({ success: false, error: `Invalid DNA sequence: ${s}` });
      }
    }
    if (!isValidDNA(pat)) {
      return res.status(400).json({ success: false, error: "Invalid pattern" });
    }

    let raw = "";

    // Pattern match
    const patternMatch = printIndexOnce(seqs, pat);
    raw += "------ PATTERN MATCH RESULTS ------\n" + patternMatch;

    // Timing
    const naiveTime = [], kmpTime = [], rkTime = [];
    seqs.forEach(seq => {
      naiveTime.push((choice === 1 || choice === 4) ? timeIt(() => naiveSearch(seq, pat)) : null);
      kmpTime.push((choice === 2 || choice === 4) ? timeIt(() => kmpSearch(seq, pat)) : null);
      rkTime.push((choice === 3 || choice === 4) ? timeIt(() => rabinKarp(seq, pat)) : null);
    });

    let timingTable = "Seq\t\tNaive\t\tKMP\t\tRabin-Karp\n";
    seqs.forEach((_, i) => {
      timingTable += `Seq${i + 1}\t\t`;
      timingTable += naiveTime[i] !== null ? `${naiveTime[i].toFixed(6)}\t` : "-\t\t";
      timingTable += kmpTime[i] !== null ? `${kmpTime[i].toFixed(6)}\t` : "-\t\t";
      timingTable += rkTime[i] !== null ? `${rkTime[i].toFixed(6)}` : "-";
      timingTable += "\n";
    });

    const totalNaive = naiveTime.reduce((a, b) => a + (b || 0), 0);
    const totalKMP = kmpTime.reduce((a, b) => a + (b || 0), 0);
    const totalRK = rkTime.reduce((a, b) => a + (b || 0), 0);

    timingTable += "Total\t\t";
    timingTable += choice === 1 || choice === 4 ? `${totalNaive.toFixed(6)}\t` : "-\t\t";
    timingTable += choice === 2 || choice === 4 ? `${totalKMP.toFixed(6)}\t` : "-\t\t";
    timingTable += choice === 3 || choice === 4 ? `${totalRK.toFixed(6)}` : "-";
    timingTable += "\n";

    raw += "\n------ TIMING TABLE ------\n" + timingTable;

    // Optimal algorithm
    let optimal = "KMP";
    if (choice === 4) {
      if (totalNaive === totalKMP && totalKMP === totalRK) {
        optimal = "KMP";
      } else {
        let min = Infinity;
        if (totalNaive < min) { min = totalNaive; optimal = "Naive"; }
        if (totalKMP < min) { min = totalKMP; optimal = "KMP"; }
        if (totalRK < min) { min = totalRK; optimal = "Rabin-Karp"; }
      }
    } else if (choice === 1) optimal = "Naive";
    else if (choice === 2) optimal = "KMP";
    else if (choice === 3) optimal = "Rabin-Karp";

    raw += `\nOptimal Algorithm: ${optimal}\n`;

    // Base composition
    const baseComposition = calculatePercentage(seqs);
    raw += "\n------ BASE COMPOSITION ------\n" + baseComposition;

    // Mutation analysis
    const mutation = mutationAnalyzer(seqs);
    raw += "\n------ MUTATION ANALYSIS ------\n" + mutation;

    // Codon translation (first sequence only)
    const codon = codonTranslator(seqs[0]);
    raw += "\n------ CODON TRANSLATION ------\n" + codon;

    // Motif detection (first sequence only)
    const motif = motifFinder(seqs[0]);
    raw += "\n------ MOTIF DETECTION ------\n" + motif;

    // Virus detection (first sequence only)
    const virus = virusSignatureDetector(seqs[0]);
    raw += "\n------ VIRUS DETECTION ------\n" + virus;

    // Approximate match (all sequences)
    const approx = suggestSimilarPatternsAll(seqs, pat);
    raw += "\n------ APPROX MATCH ------\n" + approx;

    res.json({
      success: true,
      data: {
        patternMatch,
        timingTable,
        baseComposition,
        mutation,
        codon,
        motif,
        virus,
        approx,
        _raw: raw,
      },
    });
  } catch (err) {
    console.error(err);
    res.status(500).json({ success: false, error: "Internal server error" });
  }
});

app.listen(PORT, () => {
  console.log(`GenomeAnalyzer server running at http://localhost:${PORT}`);
});
