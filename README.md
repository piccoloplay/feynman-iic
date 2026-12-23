# Diagram IIc, derived from the Feynman rules

Silviu Robert Plesoiu, a.k.a. piccoloplay bunnyboy

**Site: <https://piccoloplay.github.io/feynman-iic/>**

An answer to *The Mathematical Verification Challenge of Feynman Diagram IIc* (24 November 2026).

- `index.html`, `it.html`: the site, in English and Italian
- `derivation.html`, `iic-report.pdf`: the full derivation
- `code/`: FORM and Python code, inputs, intermediate results, outputs (see `code/README.md`)
- `challenge.pdf`: the text of the challenge, which belongs to its authors

The site is static and has no external dependencies. To see it locally:

```
python3 -m http.server
```

then open <http://localhost:8000>. The site is published with GitHub Pages; to publish a copy: Settings, Pages, "Deploy from a branch", branch `main`,
folder `/ (root)`.

`files.json` lists the files that the "Download everything" button collects. After adding or removing files run
`python3 make_manifest.py`.

Derivation, code and text produced with an AI assistant (Claude, by Anthropic). Not reviewed by a physicist.
