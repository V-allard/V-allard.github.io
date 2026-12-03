# v-allard.github.io

Site personnel (Jekyll, GitHub Pages) — https://v-allard.github.io

## Où modifier quoi

| Je veux…                                  | Fichier                                   |
|-------------------------------------------|-------------------------------------------|
| changer la barre latérale, le pied de page | `_layouts/default.html`                   |
| ajouter / retirer une page du menu        | `_config.yml` → `nav:`                    |
| changer couleurs, polices, espacements    | `assets/css/main.css` (variables en haut) |
| texte de l'accueil                        | `index.html`                              |
| autres pages                              | `pages/<nom>/index.html`                  |

## Ajouter une publication ou un talk

Copier un bloc `<li>…</li>` existant dans `pages/publications/index.html` ou
`pages/talks/index.html` et le modifier. Classes disponibles :
`entry-date`, `entry-title`, `entry-meta`, `links` (boutons DOI / arXiv),
`badge` (ex. « Under review », « Invited »).

## Images

Les navigateurs n'affichent pas les PDF dans `<img>` : exporter en PNG puis
convertir en `.webp` (≈ 1600 px de large max). Exemple :

```bash
pdftoppm -png -r 150 -singlefile figure.pdf figure
cwebp -q 82 -resize 1600 0 figure.png -o assets/images/figure.webp
```
