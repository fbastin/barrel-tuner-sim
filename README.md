# barrel-tuner-sim

Simulation par éléments finis des **vibrations transversales d'un canon de
carabine**, et analyse de la **compensation positive** et de l'accord par
*tuner* (masse de bouche).

Modèle : poutre de Timoshenko (cisaillement et inertie de rotation de la
section ; élément à interpolation interdépendante, 2 d.d.l. par nœud,
`beam_element.jl` ; poutre d'Euler–Bernoulli jusqu'au 2026-12-10),
intégration temporelle de Newmark-β, excitation par le moment de recul
et par la charge mobile du projectile. Le mécanisme physique suit
G. Kolbe : les vibrations naissent du **recul, qui fait pivoter l'arme autour
de son centre de gravité** et imprime un moment à la culasse.

## Contenu

| Fichier | Rôle |
| --- | --- |
| `simulation.jl` | Simulation principale : modes propres, tir nominal, balayage de masse de tuner. Produit les figures `plot_*.png`. |
| `beam_element.jl` | Élément de poutre de Timoshenko en forme fermée (raideur, masse, fonctions de forme), commun aux scripts ; à cisaillement nul, l'élément d'Hermite d'Euler–Bernoulli. |
| `timoshenko_check.jl` | Contrôle de l'élément, et écart entre les poutres de Timoshenko et d'Euler–Bernoulli sur les fréquences, θ̇(t_b) et les balayages. |
| `harral_a22lr.jl` | Recréation de l'analyse FEA de A. Harral (canon *reverse taper* .22 LR d'« Esten »), à section variable, culasse encastrée. |
| `harral_rifle_sweep.jl` | Modèle du **fusil entier libre** sur deux sacs (canon + boîte + crosse + avant-bras), appuis unilatéraux, balayage géométrique. |
| `kolbe_validation.jl` | Chaîne de Kolbe confrontée au modèle : chute naturelle (avec et sans traînée), τ_v prédit par la balistique couplée contre la mesure sur 26", cible de compensation qui en découle. |
| `kolbe_amplitude.jl` | Amplitude du taux angulaire de bouche : le fusil libre atteint-il l'ordre de grandeur mesuré par Kolbe ? |
| `variability.jl` | Dispersion prédite quand l'excitation ne se répète pas d'un coup à l'autre (±30 % mesurés par Vaughn) : Monte-Carlo sur vitesse **et** amplitude, plancher non compensable, critère d'accord révisé. |
| `tuner_fr.tex` / `tuner_en.tex` | Document explicatif (physique, résultats, bibliographie) — versions française et anglaise. |
| `v1.tex`, `v2.tex`, `fig1.tex`, `code.jl.txt` | Versions antérieures, conservées pour l'historique. |
| `Makefile` | Génère les PDF (pdflatex, 2 passes) et le `.md` dérivé (pandoc). |

## Exécution

```sh
julia simulation.jl        # figures plot_*.png + tir nominal + balayage
julia harral_a22lr.jl      # table de dispersion façon Harral (culasse encastrée)
julia kolbe_validation.jl  # chaîne cinématique de Kolbe
julia kolbe_amplitude.jl   # amplitude du taux angulaire (fusil libre)
julia variability.jl     # dispersion prédite avec excitation variable (Monte-Carlo)
julia harral_rifle_sweep.jl  # balayage du fusil libre (long)
```

Dépendances Julia : `LinearAlgebra` et `Printf` (bibliothèque standard).
`simulation.jl` installe `Plots.jl` à la première exécution ; les autres
scripts s'en passent si le paquet est absent (les tableaux sont affichés, les
tracés ignorés).

Documents :

```sh
make pdf    # tuner_fr.pdf + tuner_en.pdf   (pdflatex)
make md     # tuner_fr.md                   (pandoc 3.1.3 de référence)
make clean  # auxiliaires LaTeX
```

## Ce que ce code reproduit — et ce qu'il ne reproduit pas

Ce simulateur vise les **ordres de grandeur** et la **structure physique**, pas
la reproduction au centième d'études dont les données ne sont pas publiées.

**Reproduit :**
- La **chute naturelle** de Kolbe, 0,016 MOA/ft/s à 50 m — par construction :
  la vitesse du modèle (318 m/s) a été choisie pour la retrouver. La traînée
  mesurée de l'Eley Tenex ne la change que de 1,4 % (`kolbe_validation.jl`).
- L'**ordre de grandeur de l'amplitude** du taux angulaire de bouche : le
  fusil libre, avec un moment de recul physiquement ancré, atteint un pic de
  quelques MOA/ms, celui de Kolbe (`kolbe_amplitude.jl`).
- Le rôle **décisif de la condition d'appui** : culasse encastrée → aucune
  compensation ; arme libre → dynamique de bouche radicalement différente.

**Ne reproduit pas :**
- La **sensibilité du temps de sortie** mesurée par Kolbe : la balistique
  couplée prédit τ_v = 7,62 µs/(m/s) sur le même canon de 26", contre 8,75
  (375 ft/s par ms), soit −13 %. La cible de compensation n'est donc connue
  qu'à 13 % près : 6,88 MOA/ms avec le modèle, 6,0 avec la mesure
  (`kolbe_validation.jl`).
- La **table de dispersion de Harral** ni les **amplitudes absolues de Kolbe**
  au centième : les deux dépendent de données non publiées (géométrie exacte
  de l'arme, souplesse du banc d'essai, amortissement). La dispersion prédite
  est notamment très sensible à l'amortissement du canon.
- La compensation est par ailleurs **spécifique à la distance** — elle masque
  l'écart de vitesse autour d'une distance, elle ne l'élimine pas.

Le modèle est **planaire** (vibration verticale seule) : la composante
horizontale du mouvement de bouche fixe un plancher de dispersion résiduelle
qu'il ne décrit pas.

## Sources

- A. Harral, « 22 Long Rifle Barrel Tuner Analysis — FEA Dynamic Analysis »,
  <https://varmintal.com/a22lr.htm>
- G. Kolbe, « Using barrel vibrations to tune a barrel »,
  <http://www.geoffrey-kolbe.com/articles/rimfire_accuracy/tuning_a_barrel.htm>
- A. Mallock, « The Recoil of Guns », *Proc. Roy. Soc.*, 1901.

Les bibliographies complètes figurent dans `tuner_fr.tex` / `tuner_en.tex`.

## Licence

- **Code** (`*.jl`, `Makefile`) : MIT — voir [`LICENSE`](LICENSE).
- **Documentation et figures** (`*.tex`, `*.md`, `*.pdf`, `*.png`) :
  CC BY-SA 4.0 — voir [`LICENSE-docs`](LICENSE-docs).

© 2026 Fabian Bastin. Extrait du site [tireur.org](https://tireur.org).
