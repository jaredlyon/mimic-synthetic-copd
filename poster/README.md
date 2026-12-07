# Editing and building the poster

Edit `poster/content.md`; it is the only poster text source.
Keep the front matter keys `title`, `authors`, `affiliation`, and `repo_url`.
Replace `repo_url: TBD` with the approved repository URL when available.
Keep every section id once, in this order:
`intro`, `methods`, `repo`, `data`, `results_a`, `results_b`, `discussion`, `future`, `references`.

## Content grammar

```text
## intro | Panel title
- **Bold lead.** Bullet text.
> Headline callout
Paragraph text; **bold** and *italic* are supported.
{{figure:pmse | Caption}}
{{figure:acf | Caption}} {{figure:icc | Caption}}
{{table:passfail | Caption}}
{{diagram:pipeline | Extract; De-identify; Generate; Score; Check}}
{{diagram:grid | A text; B text; C text; D text; E text}}
{{qr}}
```

Blank lines end paragraphs or lists. HTML comments are ignored.
Figure ids: `pmse`, `dist`, `acf`, `icc`; table ids: `passfail`, `privacy`.
Same-line figure tokens share a row. Preserve the diagram label order.
The QR area is a placeholder, not a generated scannable code.

## Build

On the project server, from the repository root:

```sh
Rscript poster/build.R
Rscript poster/build.R --placeholder
```

The normal build writes `poster/out/poster.pptx`, `poster.pdf`, and `preview.png`.
The placeholder build writes the same filenames under `poster/out_placeholder/`,
uses fabricated figure/table data, and never reads the restricted run outputs.
Only placeholder outputs may be shown to online LLMs.
The script resolves its own directory; an absolute script path works from any directory.
Dependencies: R with officer, flextable, ggplot2 and supporting packages;
Lato fonts; LibreOffice (`soffice`) and Poppler (`pdftoppm`) for PDF/PNG exports.
If LibreOffice is unavailable, the build produces the PowerPoint only.

## Import to Canva

Create design → Import file → choose the generated `poster.pptx`.
Text, shapes and tables remain editable; figures are images. Use Lato throughout.
Freeze content before final Canva polish: rebuilds do not carry Canva edits back
into `content.md`, and subsequent imports replace that downstream design.

## Data safety

`out/` contains real aggregates under the PhysioNet DUA. Never upload it, its
figures, tables, PDF, preview or PowerPoint to online LLMs. Do not inspect real
outputs through an LLM. Whether to upload real outputs to Canva is the team's
responsibility under its DUA and institutional rules; this workflow grants no permission.
