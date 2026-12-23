# nmr_coil_sim

## Styling

The web pages (`web/index.html`, `web/style.css`, and the single-file explorer built from
`explorer_template.html`) follow the jdmax pages design guideline:
https://raw.githubusercontent.com/jdmax/jdmax.github.io/main/DESIGN.md

- Group: NMR and polarimetry, `g-nmr` (green), set on `<html>`.
- Default theme: follows the system setting (no `data-default-theme`).
- Colors, fonts, header, cells, controls and footer come from https://jmaxwell.org/theme.css and
  theme.js; site CSS holds layout and widgets only and uses the theme's variables.
- `explorer_template.html` inlines the same rules as `web/style.css`: change both together, then run
  `python build_explorer.py --from-json`.
- Canvas plots read colors from the CSS variables and redraw on `jdmax:themechange`
  (series 1 `--accent`, series 2 `--ink`, references and fits `--muted` dashed).
