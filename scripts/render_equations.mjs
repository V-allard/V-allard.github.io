// Rend les équations LaTeX de scripts/equations.json en HTML statique (KaTeX) dans _includes/eq/<nom>.html.
// Usage : npm install katex (hors du dépôt) puis  NODE_PATH=<dossier>/node_modules node scripts/render_equations.mjs
// La page n'a ensuite besoin que de assets/katex/katex.min.css et des polices : aucun script KaTeX côté lecteur.
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { createRequire } from 'node:module';
const require = createRequire(import.meta.url);
const katex = require('katex');
const src = JSON.parse(readFileSync(new URL('./equations.json', import.meta.url)));
const out = new URL('../_includes/eq/', import.meta.url);
mkdirSync(out, { recursive: true });
for (const [name, tex] of Object.entries(src)) {
  if (name.startsWith('_')) continue;
  const inline = name.endsWith('-inline');
  const html = katex.renderToString(tex, { displayMode: !inline, throwOnError: true, output: 'htmlAndMathml', strict: 'error' });
  writeFileSync(new URL(name + '.html', out), inline ? html : '<div class="eq">' + html + '</div>\n');
  console.log('ok', name);
}
