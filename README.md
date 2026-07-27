# GenomeAnalyzer

A DNA genome sequence analysis tool with two parts:

- **`backend/`** — analysis engine + web server
  - `dna_analyzer.c` — standalone command-line C program (works on its own, no web needed)
  - `server.js` — Node.js/Express server that runs the same analysis logic and serves it as a JSON API + serves the web frontend
- **`frontend/`** — `index.html`, a single-page web UI ("GenomeAnalyzer") that talks to the server

## Features

- Pattern matching (Naive, KMP, and Rabin-Karp algorithms, with timing comparison)
- Base composition (A/T/G/C percentages)
- Mutation analysis (compares all sequences against a reference sequence)
- Codon translation to amino acid / protein sequence
- Motif detection (promoters, transcription factor sites, restriction enzyme sites, etc. — 30+ known motifs)
- Virus signature detection (SARS-like, HIV, Dengue, Ebola, and other sample signatures)
- Approximate pattern matching (up to 3 mismatches)
- PDF export of results
- Local search history (per-browser, or per-account if you sign up)

## Option A: Run just the C program (no setup needed)

```bash
cd backend
gcc -o dna_analyzer dna_analyzer.c
./dna_analyzer
```

It will prompt you for sequences, a pattern, and an algorithm choice, then print results
to the terminal.

## Option B: Run the full web app

Requires [Node.js](https://nodejs.org) (v18+ recommended).

```bash
cd backend
npm install
npm start
```

Then open **http://localhost:3000** in your browser. The server serves the frontend
and handles analysis requests — sequences and pattern get sent to the server, analyzed,
and the results are rendered as interactive cards in the browser.

## Notes

- Search history and login are stored in your browser's `localStorage` — there's no
  real user database, so don't rely on it for sensitive data.
- The `dna_analyzer.c` CLI program and the `server.js` web server implement the *same*
  analysis logic independently — the C program is fully self-contained and doesn't
  require the Node server to run.

## License

MIT
