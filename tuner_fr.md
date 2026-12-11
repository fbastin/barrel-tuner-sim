---
title: |
  Dynamique et Optimisation des Vibrations de Canon\
  De la théorie balistique à la simulation par éléments finis
---

::: center
:::

# Introduction : principes de la compensation positive {#sec:intro}

Cette première section présente le *pourquoi* et le *comment* de la
compensation positive sans recours aux outils mathématiques. Un lecteur
curieux qui souhaite seulement comprendre l'idée et son intérêt pratique
peut s'arrêter à la fin de la
section [1.8](#sec:plan){reference-type="ref" reference="sec:plan"} ;
les parties suivantes développent ensuite la modélisation rigoureuse et
la simulation numérique.

## Le défi du tir de précision

Dans les disciplines de tir de précision (couché à 50 mètres ISSF par
exemple), la recherche du groupement parfait se heurte aux limites
physiques de la munition. Même avec des lots de cartouches de qualité
*match*, il subsiste une variation inévitable de la vitesse de sortie du
canon --- la *vitesse initiale* --- d'une cartouche à l'autre. Cette
variation, souvent mesurée en pieds par seconde (fps), est typiquement
de l'ordre de quelques pour cent.

## Pourquoi une variation de vitesse fait varier le point d'impact

Une balle plus lente passe plus de temps en vol pour atteindre la cible
et subit donc l'accélération de la pesanteur plus longtemps : elle tombe
davantage. Mécaniquement, en cible, cela se traduit par un impact plus
bas qu'une balle rapide tirée avec le même réglage. Si le canon était un
tube parfaitement rigide et immobile, la dispersion des vitesses des
cartouches se traduirait inévitablement par une *traînée verticale* sur
la cible : les balles rapides en haut, les lentes en bas.

À titre d'ordre de grandeur, la chute vaut
$h = \tfrac12\,g\,(D/\bar v)^2$ pour une distance $D$ et une vitesse
initiale $\bar v$, si bien qu'un écart de vitesse $\Delta v$ décale
l'impact de $|\Delta h| \approx g\,D^2\,\Delta v / \bar v^3$. Pour une
.22 LR de match ($\bar v \approx 330$ m/s) tirée à $D = 50$ m, une
dispersion de $30$ fps ($\Delta v \approx 9$ m/s) produit ainsi, par le
seul temps de vol, une traînée verticale d'environ $6$ mm --- largement
de quoi ruiner un groupement de match. C'est précisément cette
dispersion que la compensation positive vise à annuler.

#### Ce que cela borne, et pourquoi le gain est contre-intuitif.

Ce terme est le *seul* qu'un tuner accordé retire : la dispersion propre
de la munition, le vent et le tireur restent intacts. En supposant ces
sources indépendantes, elles se composent en somme quadratique, de sorte
qu'un groupement $G$ ne peut au mieux se réduire qu'à
$$G_\text{res} \;=\; \sqrt{G^2 - \Delta h^2}, \qquad \Delta h \approx g\,D^2\,\Delta v / \bar v^3.
        \label{eq:gres}$$ Cette borne ne fait intervenir *aucune*
grandeur vibratoire --- ni amplitude, ni fréquence, ni masse de tuner
--- et se calcule donc à partir de trois chiffres que le tireur mesure
déjà : sa distance, son écart de vitesse au chronographe et son
groupement habituel. C'est, à ce titre, la prédiction la plus robuste de
ce document, là où les valeurs absolues de $\dot\theta$ des
sections [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"} et suivantes restent des ordres de
grandeur calibrés. Sa conséquence est contre-intuitive : *plus le tireur
est bon, plus un tuner rapporte*. En .22 LR à 50 m avec
$\Delta v = 10$ m/s, les écarts de vitesse pèsent $7{,}6$ mm ; sur un
groupement de $20$ mm, les supprimer ne fait gagner que $8\,\%$, tandis
que sur un groupement de $8$ mm le gain atteint $70\,\%$. Le tuner est
ainsi structurellement un outil de *benchrest*, ce qui explique aussi
que les témoignages divergent tant d'un tireur à l'autre. Cette borne ne
vaut toutefois que pour les armes à recul
(cf. section [7](#sec:pcp){reference-type="ref" reference="sec:pcp"}).

## Le canon vibre comme un diapason

En réalité, lorsque le coup part, le canon ne reste pas immobile : il se
met à vibrer. L'explosion de la poudre, le recul de l'arme, la course du
projectile dans le tube et son frottement contre les rayures excitent
des oscillations transversales --- c'est-à-dire de bas en haut et de
gauche à droite --- qui font bouger la bouche du canon de quelques
centièmes de degré, à la manière d'un diapason qui sonne après un choc.
Ces vibrations durent plusieurs dizaines de millisecondes, bien au-delà
du temps que met la balle pour parcourir le canon (typiquement 2 à 3
millisecondes).

Pendant ces 2 à 3 millisecondes, la bouche du canon est donc en
mouvement : elle monte, redescend, repasse par sa position d'équilibre,
etc. L'angle exact avec lequel la balle sort dépend non seulement de la
visée du tireur, mais aussi de *l'instant précis* de la sortie.

## Ce qui détermine l'ampleur des vibrations

D'où vient cette mise en branle ? La source dominante, soulignée par
G. Kolbe `\cite{KolbeSim}`{=latex}, est le *recul* : sous la poussée des
gaz, l'arme entière part en arrière et *pivote autour de son centre de
gravité*. Or l'axe du canon (la ligne de l'âme, par où sort la balle)
passe *au-dessus* de ce centre de gravité ; la poussée de recul s'exerce
donc avec un *bras de levier* et imprime un couple à l'arrière du canon,
exactement comme une chiquenaude donnée hors du centre fait basculer une
règle posée sur la table. Ce couple est le « coup de marteau » qui fait
sonner le diapason.

Deux grandeurs concrètes commandent alors l'*amplitude* du mouvement de
bouche :

-   le **poids total de l'arme** : une arme lourde encaisse le recul en
    bougeant moins, donc vibre moins ;

-   la **hauteur de l'âme au-dessus du centre de gravité** : plus ce
    bras de levier est grand, plus le couple --- et donc l'amplitude ---
    est important.

Ces deux paramètres n'apparaissent pas dans le réglage du tuner (qui
agit sur le *rythme* des vibrations, pas sur leur cause), mais ils
expliquent pourquoi deux carabines de canon identique mais de montage
différent ne se règlent pas pareil. Ils seront réintroduits formellement
à la section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"} comme le moment d'excitation $M_0(t)$.

## Le principe de la compensation positive

L'idée géniale, proposée dès 1901 par
A. Mallock `\cite{Mallock}`{=latex} et formalisée pour le tir moderne
par G. Kolbe (Border Barrels) `\cite{Kolbe,KolbeWeb}`{=latex}, est
d'*exploiter* ces vibrations plutôt que de les subir. Si l'on parvient à
régler le canon de sorte que la bouche soit en train de *monter* au
moment précis où la balle en sort, alors :

-   une balle **rapide** sort un peu *en avance* : à ce moment, le canon
    n'a pas encore eu le temps de beaucoup remonter, et la balle est
    lancée avec un angle plus *bas*
    (figure [1](#fig:compensation_positive){reference-type="ref"
    reference="fig:compensation_positive"}, trajectoire rouge) ;

-   une balle **lente** sort un peu *en retard* : le canon a continué à
    se relever, et la balle est lancée avec un angle plus *haut*
    (trajectoire bleue).

La balle lente est donc projetée *plus haut* initialement ; en cible,
son surcroît de chute (parce qu'elle a volé plus longtemps) est
exactement compensé par son surcroît de hauteur de départ. Toutes les
balles, rapides ou lentes, peuvent ainsi se retrouver au *même* point
d'impact. C'est ce que Kolbe appelle la *positive compensation*.

<figure id="fig:compensation_positive">

<figcaption>Principe géométrique de la compensation positive. Si la
bouche du canon est en train de monter lorsque les balles en sortent,
les balles plus lentes (qui sortent plus tard) bénéficient d’un angle de
lancement supérieur. Leur surcroît de hauteur de départ compense le
surcroît de chute dû à leur vol prolongé, et toutes les balles peuvent
se retrouver au même point d’impact en cible.</figcaption>
</figure>

## Le rôle du tuner

Pour que ce phénomène se produise, encore faut-il *accorder* les
vibrations du canon avec le temps de sortie de la balle --- d'où le
terme *tuner*, qui désigne une masse mobile (typiquement 100 à 400
grammes) fixée à la bouche du canon. En vissant ou en dévissant cette
masse, le tireur la rapproche ou l'éloigne de la bouche, ce qui modifie
subtilement la fréquence de vibration du canon. Cela revient à ajuster
le rythme du « diapason » : on rallonge ou raccourcit le temps qu'il
faut à la bouche pour repasser par sa position d'équilibre, afin que cet
instant tombe pile au moment où la balle moyenne sort.

Tout changement de munition ou même de lot demande en principe un
nouveau réglage, puisque la vitesse moyenne --- et donc le temps de
parcours dans le canon --- change. Les tireurs procèdent typiquement par
essais successifs (méthode dite du *ladder* ou
*Audette* `\cite{Audette}`{=latex}) : on tire plusieurs séries en
changeant la position du tuner d'un cran à chaque fois, et on retient la
position pour laquelle les groupements se resserrent le plus.

## Synthèse intuitive

En résumé, la compensation positive demande trois ingrédients :

1.  un canon qui vibre suffisamment pour bouger sensiblement entre la
    sortie d'une balle rapide et celle d'une balle lente ;

2.  un *accord* de ces vibrations qui place le moment de sortie de la
    balle moyenne au bon point de l'oscillation (la phase *ascendante*)
    ;

3.  un compromis quantitatif entre vitesse du mouvement angulaire et
    chute balistique : un canon qui se relève trop lentement ne
    compensera pas assez la dispersion, et un canon qui se relève trop
    vite la sur-compensera.

Les sections suivantes formalisent chacun de ces trois ingrédients et
montrent comment les paramètres physiques du canon, du tuner et de la
munition se combinent pour atteindre l'optimum.

## Plan du document {#sec:plan}

Le reste du document développe la théorie et la simulation :

-   Section [2](#sec:notations){reference-type="ref"
    reference="sec:notations"} : liste des notations et conventions
    utilisées.

-   Section [3](#sec:math){reference-type="ref" reference="sec:math"} :
    modélisation mathématique du canon (poutre d'Euler-Bernoulli,
    méthode des éléments finis, intégration par Newmark-$\beta$).

-   Section [4](#sec:modale){reference-type="ref"
    reference="sec:modale"} : analyse des fréquences propres et
    sensibilité au tuner.

-   Section [5](#sec:cinematique){reference-type="ref"
    reference="sec:cinematique"} : critère mathématique de la
    compensation positive, distinction nœud / ventre temporel,
    confirmation expérimentale de Kolbe et validation par la simulation
    numérique.

-   Section [6](#sec:conclusions){reference-type="ref"
    reference="sec:conclusions"} : conclusions pratiques pour le tireur.

# Notations et conventions {#sec:notations}

On adopte le système d'unités SI
($\text{m}, \text{kg}, \text{s}, \text{Pa}, \text{rad}$). L'axe $x$ est
aligné avec l'âme du canon, orienté de la culasse ($x=0$) vers la bouche
($x=L$). L'axe $y$ est transverse, orienté vers le haut. Sauf mention
contraire, les angles sont en radians ; les conversions usuelles sont
$1\ \text{MOA} = \pi/(180 \times 60)\ \text{rad} \approx 2{,}909 \times 10^{-4}\ \text{rad}$
et $1\ \text{mrad} \approx 3{,}438\ \text{MOA}.$

::: center
  Symbole                                           Signification                                                                  Unité
  ------------------------------------------------- ------------------------------------------------------------------------------ ----------------
  *Géométrie et matériau du canon*                                                                                                 
  $L$                                               Longueur du canon                                                              m
  $D_\text{ext}, D_\text{int}$                      Diamètres extérieur (profil) et intérieur (âme)                                m
  $A$                                               Aire de section transverse $\tfrac{\pi}{4}(D_\text{ext}^2 - D_\text{int}^2)$   m$^2$
  $I$                                               Moment quadratique $\tfrac{\pi}{64}(D_\text{ext}^4 - D_\text{int}^4)$          m$^4$
  $E$                                               Module d'Young (acier $\approx 200$ GPa)                                       Pa
  $\rho$                                            Masse volumique (acier $\approx 7850$ kg/m$^3$)                                kg/m$^3$
  $EI$                                              Rigidité en flexion                                                            N$\cdot$m$^2$
  $\rho A$                                          Masse linéique                                                                 kg/m
  *Cinématique de la poutre*                                                                                                       
  $y(x,t)$                                          Déflexion transverse au point $x$ et à l'instant $t$                           m
  $\theta(x,t) \equiv \partial y/\partial x$        Pente / angle de fibre neutre                                                  rad
  $\theta(L,t)$                                     Angle à la bouche du canon (angle de tir)                                      rad
  $\dot\theta = \partial \theta/\partial t$         Vitesse angulaire de bouche                                                    rad/s
  *Tuner*                                                                                                                          
  $m_t$                                             Masse du tuner (typiquement 100--400 g)                                        kg
  $J_t$                                             Moment d'inertie transverse du tuner                                           kg$\cdot$m$^2$
  *Modes propres*                                                                                                                  
  $\omega_n$                                        Pulsation propre du mode $n$                                                   rad/s
  $f_n = \omega_n/(2\pi)$                           Fréquence propre du mode $n$                                                   Hz
  $T_n = 1/f_n$                                     Période propre du mode $n$                                                     s
  $\phi_n(x)$                                       Forme spatiale du mode $n$                                                     ---
  $\zeta_n$                                         Taux d'amortissement modal                                                     ---
  *Projectile et balistique interne*                                                                                               
  $m_p$                                             Masse du projectile (.22 LR : $\approx 2{,}6$ g)                               kg
  $v(x,t)$                                          Vitesse du projectile à l'abscisse $x$                                         m/s
  $v_0, v_\text{muzzle}$                            Vitesse initiale (à la sortie de la bouche)                                    m/s
  $\bar v$                                          Vitesse moyenne effective dans le canon                                        m/s
  $t_b$                                             Temps de parcours du projectile dans le canon                                  s
  $p(t)$                                            Pression dans la chambre / l'âme                                               Pa
  $A_\text{bore} = \tfrac{\pi}{4} D_\text{int}^2$   Aire de la section utile de l'âme                                              m$^2$
  $\tau_v \equiv -\partial t_b/\partial v_0$        Sensibilité du temps de sortie à la vitesse initiale                           s/(m/s)
  *Cible et compensation*                                                                                                          
  $D$                                               Distance de tir (50 m pour la discipline ISSF couché)                          m
  $g$                                               Accélération de la pesanteur ($\approx 9{,}81$ m/s$^2$)                        m/s$^2$
  $h_\text{bal}(v_0)$                               Chute balistique à la distance $D$                                             m
  $\theta_\text{out}$                               Angle de bouche au moment $t_b$ : $\theta(L, t_b)$                             rad
  $\dot\theta_\text{out}^\star$                     Vitesse angulaire *cible* pour compensation complète                           rad/s
  *Simulation numérique*                                                                                                           
  $N$                                               Nombre d'éléments finis                                                        ---
  $L_e = L/N$                                       Longueur d'un élément                                                          m
  $[K], [M], [C]$                                   Matrices globales de raideur, masse, amortissement                             ---
  $\{u(t)\}$                                        Vecteur des d.d.l. nodaux (translations + rotations)                           ---
  $\Delta t$                                        Pas de temps d'intégration Newmark-$\beta$                                     s
  $\gamma, \beta$                                   Paramètres du schéma de Newmark                                                ---
  $h_\text{offset}$                                 Bras de levier du moment de recul à la culasse (excitation)                    m
:::

# Développement Mathématique {#sec:math}

## Modèle continu : poutre d'Euler--Bernoulli

On modélise le canon comme une poutre prismatique encastrée à la culasse
($x=0$) et libre à la bouche ($x=L$), de section $A(x)$ et de moment
quadratique $I(x)$ (admis constants par morceaux ; les profils *bull*,
*sporter* et coniques se traitent par variation par élément). En notant
$y(x,t)$ la déflexion transversale, l'équation aux dérivées partielles
régissant les petites oscillations vaut : $$\label{eq:EB}
        \rho A \,\frac{\partial^2 y}{\partial t^2} \;+\; \frac{\partial^2}{\partial x^2}\!\left(EI \,\frac{\partial^2 y}{\partial x^2}\right) \;=\; q(x,t),$$
où $q(x,t)$ représente le chargement transverse linéique. Les conditions
aux limites sont :
$$y(0,t) = 0,\qquad \frac{\partial y}{\partial x}(0,t) = 0,\qquad EI\,\frac{\partial^2 y}{\partial x^2}\bigg|_{x=L}\!\! = M_t,\qquad \frac{\partial}{\partial x}\!\left(EI\,\frac{\partial^2 y}{\partial x^2}\right)\bigg|_{x=L}\!\! = -F_t,$$
où $M_t$ et $F_t$ représentent respectivement le moment et la force
appliqués par le tuner (incluant ses effets inertiels). Pour un canon de
profil match à parois épaisses, l'hypothèse d'Euler--Bernoulli (sections
planes restant planes et normales à la fibre neutre) reste raisonnable
pour les premiers modes tant que $L/D_\text{ext} \gtrsim 20$ (ici
$27{,}5$) ; elle l'est moins pour les modes supérieurs, dont la
demi-longueur d'onde se rapproche du diamètre, et un modèle de
Timoshenko, intégrant l'inertie de rotation et la déformation par
cisaillement, devient préférable. Le contrôle `timoshenko_check.jl`
chiffre l'écart : la poutre de Timoshenko abaisse de $0{,}9$ à
$1{,}4\,\%$ la fréquence du mode 3 et de $1{,}7$ à $2{,}5\,\%$ celle du
mode 4, qui portent l'accord
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}) --- assez pour rapprocher de la bouche
d'une dizaine à une quinzaine de millimètres l'optimum et le nœud du
balayage en porte-à-faux
(section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}). Le modèle publié reste en Euler--Bernoulli ;
ses cotes sont à lire avec cette marge.

<figure id="fig:schema_canon">

<figcaption>Modèle du canon : poutre d’Euler-Bernoulli encastrée à la
culasse (<span class="math inline"><em>x</em> = 0</span>), libre à la
bouche (<span class="math inline"><em>x</em> = <em>L</em></span>),
portant à son extrémité une masse ponctuelle et son inertie de rotation
<span
class="math inline">(<em>m</em><sub><em>t</em></sub>,<em>J</em><sub><em>t</em></sub>)</span>
représentant le tuner. La courbe pointillée illustre une déflexion
transverse <span
class="math inline"><em>y</em>(<em>x</em>,<em>t</em>)</span>.</figcaption>
</figure>

## Discrétisation par éléments finis

On cherche une solution faible de
[\[eq:EB\]](#eq:EB){reference-type="eqref" reference="eq:EB"}. En
multipliant par une fonction test $w(x)$ de classe $\mathcal{C}^1$
vérifiant les conditions essentielles et en intégrant deux fois par
parties sur $[0,L]$, on obtient la *formulation variationnelle* :
$$\label{eq:weak}
        \int_0^L \rho A \,\ddot y\, w \,\mathrm{d}x \;+\; \int_0^L EI\, y'' w'' \,\mathrm{d}x \;=\; \int_0^L q\,w\,\mathrm{d}x \;+\; [\text{termes de bord}].$$

Le canon est partitionné en $N$ éléments de longueur $L_e$. Sur chaque
élément, on attribue deux degrés de liberté par nœud : la déflexion $y$
et la rotation $\theta = y'$. On exprime le champ local $y_e(\xi)$, où
$\xi \in [0,L_e]$ est la coordonnée locale, à l'aide des **fonctions de
forme d'Hermite cubiques** : $$\label{eq:hermite}
        y_e(\xi) = \mathbf{N}(\xi)\, \mathbf{u}_e, \qquad \mathbf{u}_e = \begin{pmatrix} y_1 \\ \theta_1 \\ y_2 \\ \theta_2 \end{pmatrix},$$
avec $$\begin{aligned}
        N_1(\xi) &= 1 - 3\bar\xi^2 + 2\bar\xi^3, & N_2(\xi) &= L_e\,(\bar\xi - 2\bar\xi^2 + \bar\xi^3), \\
        N_3(\xi) &= 3\bar\xi^2 - 2\bar\xi^3, & N_4(\xi) &= L_e\,(-\bar\xi^2 + \bar\xi^3),
    
\end{aligned}$$ où $\bar\xi = \xi/L_e$. Ces polynômes garantissent la
continuité $\mathcal{C}^1$ aux nœuds, exigée par l'opérateur
biharmonique de [\[eq:weak\]](#eq:weak){reference-type="eqref"
reference="eq:weak"}.

En reportant [\[eq:hermite\]](#eq:hermite){reference-type="eqref"
reference="eq:hermite"} dans
[\[eq:weak\]](#eq:weak){reference-type="eqref" reference="eq:weak"}, on
obtient pour chaque élément la matrice de raideur élémentaire
$$^e \;=\; \int_0^{L_e} EI\, (\mathbf{N}'')^{\!\top} \mathbf{N}'' \,\mathrm{d}\xi
        \;=\; \frac{EI}{L_e^3}
        \begin{bmatrix}
            12     & 6L_e   & -12    & 6L_e   \\
            6L_e   & 4L_e^2 & -6L_e  & 2L_e^2 \\
            -12    & -6L_e  & 12     & -6L_e  \\
            6L_e   & 2L_e^2 & -6L_e  & 4L_e^2
        \end{bmatrix},$$ et la matrice de masse cohérente
$$^e \;=\; \int_0^{L_e} \rho A\, \mathbf{N}^{\!\top} \mathbf{N} \,\mathrm{d}\xi
        \;=\; \frac{\rho A L_e}{420}
        \begin{bmatrix}
            156    & 22L_e  & 54     & -13L_e \\
            22L_e  & 4L_e^2 & 13L_e  & -3L_e^2 \\
            54     & 13L_e  & 156    & -22L_e \\
            -13L_e & -3L_e^2 & -22L_e & 4L_e^2
        \end{bmatrix}.$$ Le vecteur de chargement nodal s'obtient
analoguement par
$\mathbf{f}_e = \int_0^{L_e} q(\xi,t)\, \mathbf{N}^{\!\top}\,\mathrm{d}\xi$.

## Assemblage, conditions aux limites et intégration du tuner

Les matrices globales $[K]$ et $[M]$ de taille $2(N+1) \times 2(N+1)$
sont assemblées par sommation des contributions élémentaires sur les
degrés de liberté partagés. L'encastrement à la culasse impose
$y(0,t)=0$ et $\theta(0,t)=0$ : on supprime les deux premières lignes et
colonnes du système, ce qui définit les sous-matrices actives $[K]_a$ et
$[M]_a$.

L'ajout du tuner à la bouche (dernier nœud d'indice $N+1$) se traduit
par l'addition de sa masse $m_t$ sur le degré de liberté de translation
et de son moment d'inertie $J_t$ (calculé autour de l'axe
perpendiculaire à l'axe du canon, dans le plan de vibration) sur le
degré de rotation : $$_a \;\longleftarrow\; [M]_a \;+\;
        \underbrace{\begin{bmatrix}
                & \mathbf{0} & \\[2pt]
                \mathbf{0} & m_t & 0 \\[2pt]
                & 0 & J_t
        \end{bmatrix}}_{\text{aux d.d.l. de la bouche}}.$$ Si le tuner
est modélisé comme un cylindre de masse $m_t$, de rayon $R_t$ et de
longueur $\ell_t$, son moment d'inertie autour de l'axe transverse
passant par son centre de gravité vaut
$J_t = m_t\,(3R_t^2 + \ell_t^2)/12$ ; un décalage $d$ entre le centre de
gravité du tuner et la bouche introduit un terme additionnel $m_t d^2$
(théorème d'Huygens) ainsi qu'un couplage masse--rotation $m_t d$ qu'il
convient de prendre en compte pour un tuner long et déporté.

## Modélisation de l'excitation dynamique {#sec:excitation}

L'excitation $\{F(t)\}$ regroupe plusieurs contributions hétérogènes en
amplitude et en bande spectrale :

#### (a) Pression des gaz et recul.

La pression $p(t)$ dans la chambre engendre une force longitudinale
appliquée à la culasse. Si l'arme est tenue de manière non parfaitement
symétrique (ce qui est toujours le cas), cette force induit un moment
transverse $M_0(t)$ à la base du canon. Appliqué au nœud d'encastrement
même, un couple ne ferait rien ; le modèle l'applique à l'abscisse fixe
$x_M = L/20$, réparti sur les nœuds par les dérivées des fonctions de
forme, si bien que la réponse ne dépend pas du maillage (jusqu'au 10
décembre 2026, il l'appliquait au premier nœud libre, à $L/N$ de la
culasse, et la réponse variait presque en $1/N$ (tuner de 200 g sans
porte-à-faux) : $-0{,}43$, $-0{,}24$ et $-0{,}14$ MOA/ms à 10, 20 et 40
éléments ; elle vaut maintenant $-0{,}33$, $-0{,}24$, $-0{,}23$ et
$-0{,}23$ à 10, 20, 40 et 80). Ce point d'application fait partie de
l'excitation effective, comme $h_\text{offset}$ : ce n'est pas une cote
de l'arme. On modélise typiquement $p(t)$ par un profil de Pierret ou un
ajustement gaussien sur les courbes pression-temps mesurées, d'amplitude
pic $p_{\max} \sim 200$ MPa pour la .22 LR et de durée caractéristique
$\sim 0{,}5$ ms.

Physiquement, ce moment n'est pas un artefact d'asymétrie de tenue : il
existe même pour une arme tenue idéalement, car la *ligne de l'âme est
décalée du centre de gravité* de l'arme. Suivant la modélisation de
Kolbe `\cite{KolbeSim}`{=latex}, l'arme libre de masse $m_r$ recule et
tourne autour de son centre de gravité, situé à une distance
$h_\text{cg}$ *sous* l'axe de l'âme ; la force de recul
$F_\text{rec}(t) = p(t)\,A_\text{bore}$ s'exerce donc avec ce bras de
levier et imprime à la base du canon le moment $$\label{eq:moment_recul}
        M_0(t) \;=\; p(t)\,A_\text{bore}\,h_\text{cg},$$ tandis que
l'amplitude angulaire résultante décroît comme $1/m_r$ (une arme lourde
recule moins). Le modèle encastré ne contient pas le mouvement de corps
rigide du recul ; on relie donc le bras de levier $h_\text{offset}$ de
la section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"} au moment de recul physique en
factorisant sa dépendance, $$\label{eq:hoffset_phys}
        h_\text{offset}(m_r, h_\text{cg}) \;=\; h_\text{offset}^\text{réf}\,\frac{h_\text{cg}}{h_\text{cg}^\text{réf}}\,\frac{m_r^\text{réf}}{m_r},$$
où la *seule* constante $h_\text{offset}^\text{réf}$ est fixée une fois
pour toutes pour l'arme de référence ($m_r^\text{réf} = 5$ kg,
$h_\text{cg}^\text{réf} = 25{,}4$ mm --- les valeurs par défaut du
simulateur de Kolbe, non une mesure), et bornée par la mesure
d'excitation de Vaughn `\cite{Vaughn}`{=latex}
(section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"}). Au lieu de recalibrer pour chaque
arme, on *prédit* alors la dépendance à deux grandeurs mesurables sur
l'arme réelle --- le poids total $m_r$ (aisé à peser) et la distance
$h_\text{cg}$ de l'âme au centre de gravité (plus délicate, déterminée
par équilibrage) : monter le même canon sur une arme plus légère, ou
dont l'âme est plus haut placée au-dessus du centre de gravité, amplifie
les vibrations. Comme $h_\text{offset}$ ne fait que multiplier la
réponse, le nœud ($\theta(t_b)=0$) reste au même réglage du tuner (à
200 g, 87,8 mm pour $h_\text{offset}$ multiplié par 0,8, 1 ou 1,25) :
c'est la compensation obtenue, $\dot\theta(t_b)$ au nœud, qui change
dans le même rapport.

#### (a$'$) Conditions aux limites : encastrement *vs* action souple.

Le modèle ci-dessus suppose un encastrement parfait à la culasse
($y(0)=0,\ \theta(0)=0$). C'est une idéalisation :
Kolbe `\cite{KolbeSim}`{=latex} préfère ne *pas* bloquer la base et
représente la souplesse de la boîte de culasse par un tronçon
supplémentaire de poutre ($\sim 100$ mm de long, $\sim 38$ mm de
diamètre, alésage $\sim 25$ mm) ajouté à l'arrière, l'ensemble reculant
*librement* dans l'espace (hypothèse *free recoil*, bien approchée par
un tir au sac mais mise en défaut si une arme légère est fermement
épaulée). Notre encastrement rigide surestime donc légèrement la
fréquence fondamentale et ignore le mouvement de corps rigide du recul ;
il reste néanmoins pertinent pour l'*angle relatif* de bouche
$\theta(L,t)$, seule grandeur qui pilote la compensation
(cf. section [5](#sec:cinematique){reference-type="ref"
reference="sec:cinematique"}), et simplifie l'analyse modale. Le
raffinement « action souple » constitue l'extension naturelle pour un
travail quantitatif sur arme réelle.

#### (b) Charge mobile du projectile (effet de poids).

Le projectile, de masse $m_p$, applique en sa position courante $x_p(t)$
une force transverse due à la gravité (poids) et à l'engagement dans les
rayures. En première approximation, on traite le projectile comme une
force ponctuelle mobile :
$$q_p(x,t) \;=\; -m_p\,g\,\delta(x - x_p(t)),$$ où $g$ est
l'accélération de la pesanteur et $\delta$ la distribution de Dirac. Le
vecteur nodal correspondant s'obtient en évaluant les fonctions de forme
à la position $x_p(t)$. Le simulateur ne retient que ce poids
($0{,}025$ N). Il omet deux termes classiques de la dynamique des tubes
d'arme : les forces que la paroi exerce sur la balle pour lui faire
suivre l'âme en mouvement, $m_p(\ddot w + 2v\,\dot w' + v^2 w'')$ en
$x_p$, et l'effet Bourdon, par lequel la pression pousse vers
l'extérieur la paroi d'une âme courbée, comme une compression $p\,A_b$
de la culasse au culot. Le contrôle `bourdon_check.jl` les rétablit :
ils modifient $\dot\theta(L,t_b)$ de moins de $0{,}1$ MOA/ms et
déplacent l'optimum de moins d'un demi-millimètre. Au pic de pression,
la balle n'a parcouru que $2{,}6$ mm, et la colonne sous pression ne
couvre que le pied du canon, où l'encastrement annule presque la pente
des modes.

#### (c) Couple gyroscopique des rayures.

L'accélération angulaire imprimée par les rayures transmet un couple
réactif au canon, modélisable comme un moment réparti proportionnel à
$\dot v(x_p)$. Ce couple s'exerce autour de l'axe de l'âme : il tord le
canon sans le fléchir dans le plan vertical, et le modèle, plan, ne le
retient pas.

#### (d) Position du projectile.

La cinématique interne $x_p(t)$ est obtenue par intégration de
l'équation de l'écoulement interne :
$$m_p\,\ddot x_p \;=\; p(t)\, A_b \;-\; F_\text{frot}(x_p, \dot x_p),$$
où $A_b$ est la section utile du tube et $F_\text{frot}$ la résistance
d'engagement. Le temps de sortie $t_b$ vérifie $x_p(t_b) = L$ ; pour la
.22 LR Match dans un canon de 26\", $t_b \approx 1{,}5$ à $1{,}7$ ms.

## Schéma d'intégration temporelle de Newmark--$\beta$

L'équation semi-discrète de la structure s'écrit $$\label{eq:dynsemi}
        [M]\{\ddot u(t)\} \;+\; [C]\{\dot u(t)\} \;+\; [K]\{u(t)\} \;=\; \{F(t)\},$$
où $[C]$ est usuellement modélisé par un amortissement de Rayleigh
$[C] = \alpha_M [M] + \alpha_K [K]$ avec deux constantes
$(\alpha_M,\alpha_K)$ calibrées sur les taux d'amortissement modaux
mesurés ($\zeta_1 \sim 0{,}5\,\%$ à $1\,\%$ pour un canon en acier).

On utilise le schéma implicite de Newmark--$\beta$ pour avancer du pas
$n$ au pas $n+1$ ($\Delta t$) : $$\begin{aligned}
        \{u_{n+1}\} &= \{u_n\} + \Delta t\, \{\dot u_n\} + \tfrac{\Delta t^2}{2}\!\big((1-2\beta)\{\ddot u_n\} + 2\beta\,\{\ddot u_{n+1}\}\big), \label{eq:newmark1} \\
        \{\dot u_{n+1}\} &= \{\dot u_n\} + \Delta t\,\big((1-\gamma)\{\ddot u_n\} + \gamma\,\{\ddot u_{n+1}\}\big), \label{eq:newmark2}
    
\end{aligned}$$ dans lesquelles $\{\ddot u_{n+1}\}$ est obtenu en
réinjectant [\[eq:newmark1\]](#eq:newmark1){reference-type="eqref"
reference="eq:newmark1"} dans
[\[eq:dynsemi\]](#eq:dynsemi){reference-type="eqref"
reference="eq:dynsemi"} évaluée en $t_{n+1}$, ce qui conduit au système
linéaire :
$$\Big([M] + \gamma\,\Delta t\,[C] + \beta\,\Delta t^2\,[K]\Big)\,\{\ddot u_{n+1}\} \;=\; \{F_{n+1}\} - [C]\{\dot u_n^\star\} - [K]\{u_n^\star\},$$
où $\{u_n^\star\}$ et $\{\dot u_n^\star\}$ sont les prédicteurs
construits à partir des valeurs courantes. Le couple classique
$(\gamma,\beta) = (1/2, 1/4)$ (*average constant acceleration*) est
*inconditionnellement stable* et conserve l'énergie sans dissipation
numérique ; il est privilégié ici pour préserver fidèlement l'amplitude
des modes excités. Le pas de temps doit néanmoins résoudre la fréquence
d'intérêt la plus élevée : on prendra $\Delta t \lesssim T_{\max}/20$,
où $T_{\max}$ est la période du plus haut mode physiquement significatif
(typiquement quelques kHz pour un canon, donc $\Delta t \sim 10\,\mu$s).
Le simulateur descend à $1\,\mu$s jusqu'à la sortie de la balle :
$\dot\theta$ y varie jusqu'à 0,3 MOA/ms en $10\,\mu$s (0,04 près de
l'optimum), et il est lu à $t_b$ exact, par interpolation.

# Analyse modale et sensibilité au tuner {#sec:modale}

## Problème aux valeurs propres

En l'absence d'amortissement et d'excitation, on cherche des solutions
harmoniques $\{u(t)\} = \{\phi\}\,e^{\mathrm{i}\omega t}$, ce qui ramène
[\[eq:dynsemi\]](#eq:dynsemi){reference-type="eqref"
reference="eq:dynsemi"} à un problème aux valeurs propres généralisé :
$$\label{eq:eig}
        \big([K] - \omega^2 [M]\big)\,\{\phi\} = \mathbf{0}.$$ Les
solutions $(\omega_n^2,\{\phi_n\})$ donnent les pulsations propres
$\omega_n$ et les modes propres $\{\phi_n\}$. Les fréquences en hertz
sont $f_n = \omega_n/(2\pi)$. Pour le canon de référence du simulateur
(acier, $L=0{,}66$ m, $D_\text{ext}=24$ mm cylindrique,
$D_\text{int}=5{,}6$ mm), une résolution MEF à 20 éléments donne les
premiers modes suivants (fréquences en hertz ; les deux dernières
colonnes sont les réglages retenus en
section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}) :

::: center
  ------- --------- ------------------- --------- ---------- ---------
  Mode        Canon   Tuner à la bouche                100 g     200 g
                 nu               200 g     400 g   à 115 mm   à 65 mm
  $f_1$       39,95               34,16     30,08      35,27     32,85
  $f_2$       250,4               217,6     184,6      200,4     194,6
  $f_3$       701,1               602,1     450,9      525,4     525,9
  $f_4$     1 373,8             1 134,7     851,1    1 020,8   1 025,4
  $f_5$     2 271,3             1 785,9   1 497,6    1 732,9   1 725,8
  ------- --------- ------------------- --------- ---------- ---------
:::

La solution analytique pour la poutre cantilever nue,
$f_1 = \tfrac{1{,}875^2}{2\pi}\sqrt{EI/(\rho A L^4)}$, donne
$f_1 = 39{,}95$ Hz, que le calcul MEF retrouve. L'ajout d'un tuner de
200 g à la bouche fait chuter $f_1$ d'environ $14\,\%$ (de 39,9 à 34,2
Hz), un tuner de 400 g de $25\,\%$. Les modes supérieurs baissent
davantage : de 0 à 400 g, $26\,\%$ pour le mode 2, $36$ et $38\,\%$ pour
les modes 3 et 4. Le porte-à-faux accentue l'écart : sur toute la course
d'un tuner de 100 g (0 à 200 mm), $f_1$ ne baisse que de $7\,\%$, $f_3$
et $f_4$ de $29$ et $26\,\%$. C'est ce qui fait de ces deux modes, et
non du fondamental, les porteurs de l'accord
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}).

![Quatre premiers modes propres $\phi_n(x)$ du canon muni d'un tuner de
200 g (calcul MEF, 20 éléments). On notera la déformée monotone du mode
1 (ventre spatial à la bouche), et le rapprochement progressif des nœuds
spatiaux des modes supérieurs vers la bouche, conséquence de la
concentration de masse à
$x=L$.](plot_modes_propres.png){#fig:modes_propres
width="0.85\\linewidth"}

## Sensibilité par le quotient de Rayleigh {#sec:rayleigh}

Le *quotient de Rayleigh* associé au mode $n$ s'écrit
$$\omega_n^2 \;=\; \frac{\{\phi_n\}^{\!\top}[K]\{\phi_n\}}{\{\phi_n\}^{\!\top}[M]\{\phi_n\}}.$$
Soit $\phi_n^{(L)}$ la composante du mode au nœud de bouche (en
translation). Une perturbation $\delta m_t$ de la masse du tuner modifie
$[M]$ de $\delta m_t\,\phi_n^{(L)\,2}$ sur le dénominateur, sans toucher
à $[K]$. À l'ordre un, on obtient : $$\label{eq:dwdmt}
        \boxed{\;\frac{\mathrm{d}\omega_n^2}{\mathrm{d}m_t} \;\approx\; -\,\omega_n^2\,\frac{\big|\phi_n^{(L)}\big|^2}{\{\phi_n\}^{\!\top}[M]\{\phi_n\}}\;\le 0.\;}$$
Deux conclusions importantes en découlent :

1.  L'ajout de masse à la bouche *abaisse* toujours la fréquence (signe
    négatif).

2.  L'abaissement est d'autant plus marqué que le mode présente une
    grande amplitude à la bouche, rapportée à sa masse modale. Pour une
    poutre encastrée-libre, la bouche n'est un nœud spatial d'aucun mode
    : une masse ponctuelle abaisse donc tous les modes, dans des
    proportions comparables (de 0 à 400 g : $25\,\%$ pour $f_1$,
    $26\,\%$ pour $f_2$). L'inertie de rotation du tuner et son
    porte-à-faux pèsent en outre d'autant plus que la bouche *tourne*
    davantage dans le mode, c'est-à-dire que le mode est élevé : ils
    abaissent les modes 3 et 4 bien plus que le fondamental (tableau
    ci-dessus).

Ces propriétés fondent le mécanisme d'accord : en déplaçant la position
d'une masse mobile (ou en empilant des masselottes), le tireur balaye
continûment les fréquences propres du canon --- de quelques pour cent
pour le fondamental, de $20$ à $30\,\%$ pour les modes 3 et 4.

## Décomposition modale et réponse en régime transitoire {#sec:decomposition}

En décomposant la réponse sur la base des modes propres normalisés en
masse, $\{u(t)\} = \sum_n q_n(t)\{\phi_n\}$, l'équation
[\[eq:dynsemi\]](#eq:dynsemi){reference-type="eqref"
reference="eq:dynsemi"} se découple en
$$\ddot q_n(t) + 2\zeta_n \omega_n\, \dot q_n(t) + \omega_n^2\, q_n(t) \;=\; f_n(t),\quad f_n(t) = \{\phi_n\}^{\!\top}\{F(t)\}.$$
Pour une excitation impulsionnelle (la signature pression+projectile
s'apparente à une impulsion de quelques centaines de microsecondes),
chaque mode démarre un régime oscillatoire libre. La réponse globale à
la bouche en rotation est alors
$$\theta(L,t) \;=\; \sum_n \phi_n^{\theta(L)}\, q_n(t),$$ où
$\phi_n^{\theta(L)}$ est la composante de rotation du mode $n$ au nœud
de bouche. Le premier mode domine le *déplacement* de bouche, mais il ne
porte pas l'accord : la balle sort après un dixième de son cycle
($f_1 t_b \approx 0{,}09$), et toute la course du tuner n'en déplace la
phase de sortie que d'un centième de cycle. L'amortissement de Rayleigh
étant proportionnel, la décomposition est exacte : la somme des
contributions modales, intégrées chacune par le même schéma, redonne
$\dot\theta(L,t_b)$ à $10^{-10}$ MOA/ms près (script
`modal_decomposition.jl`). Sur les balayages de la
section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}, les modes 3 et 4 --- vers 0,5 et 1 kHz une
fois le tuner monté, que la balle voit $1{,}35$ et $2{,}6$ fois avant de
sortir --- portent ensemble $85$ à $105\,\%$ du débattement de
$\dot\theta(L,t_b)$ ; le mode 5 apporte jusqu'à $17\,\%$, le fondamental
et les modes 6 et suivants moins de $1\,\%$ chacun. La course du tuner
abaisse les modes 3 et 4 de $29$ et $26\,\%$ (100 g), ce qui recule leur
phase de sortie d'un demi-cycle et de $0{,}84$ cycle : de quoi faire
basculer la bouche d'un extrême à l'autre.

Ce partage tient à l'amortissement *supposé* autant qu'au canon. Fixé à
$\zeta = 1\,\%$ sur les modes 1 et 2, l'amortissement de Rayleigh croît
avec la fréquence : $2{,}3$ et $4{,}4\,\%$ sur les modes 3 et 4, $7$ à
$16\,\%$ sur les modes 5 à 7, qu'il a presque éteints à la sortie. Moins
amortis, ceux-ci participeraient à l'accord et le rendraient plus raide
; plus amortis, les modes 3 et 4 réduiraient l'autorité du tuner --- de
moitié vers $\zeta = 10\,\%$. Aucune mesure publiée ne tranche ; la page
 Mesurer l'amortissement d'un canon  du site propose un protocole, et
chiffre l'un et l'autre cas.

#### Régime transitoire, et non onde stationnaire établie.

Une mise en garde s'impose, dont Kolbe `\cite{KolbeSim}`{=latex} fait le
cœur de son argumentaire : il est tentant de représenter « la façon dont
vibre un canon » par les *solutions analytiques en ondes stationnaires*
de l'équation des poutres. Or ces ondes ne se forment *pas* pendant la
fenêtre utile. Leur vitesse de phase est trop faible pour qu'un régime
stationnaire ait le temps de s'établir sur la durée
$t_b \approx 1$--$3$ ms du passage de la balle : à cet instant, le canon
est encore dans la *réponse transitoire* au moment impulsionnel de
recul, et non dans un régime périodique installé. C'est précisément
pourquoi le découpage modal ci-dessus est exploité ici en *réponse
forcée transitoire* (intégrée pas à pas par Newmark-$\beta$) plutôt
qu'en superposition de modes d'amplitudes figées, et pourquoi le
raisonnement de la section [5.3](#sec:nodes){reference-type="ref"
reference="sec:nodes"} privilégie le *nœud temporel* (l'état instantané
de l'oscillation à $t_b$) sur le nœud spatial (propriété d'un mode
pleinement établi).

# Cinématique de bouche et compensation positive {#sec:cinematique}

## Temps de parcours et angle de bouche

Soit $v(x,t)$ la vitesse du projectile à l'abscisse $x$ ; le temps de
sortie vaut $$t_b \;=\; \int_0^L \frac{\mathrm{d}x}{v(x)}.$$ L'angle
effectif de lancement, à la sortie, s'écrit
$$\theta_\text{out} \;=\; \theta(L, t_b) \;=\; \left.\frac{\partial y}{\partial x}\right|_{x=L,\,t=t_b}.$$
Une variation $\Delta \theta_\text{out}$ entraîne un déplacement
vertical sur cible (à la distance $D$, sans correction balistique au
premier ordre) : $$\Delta h \;\approx\; D\,\Delta \theta_\text{out}.$$
La géométrie sous-jacente est celle de la
figure [1](#fig:compensation_positive){reference-type="ref"
reference="fig:compensation_positive"} de la vulgarisation : ce que la
section [1](#sec:intro){reference-type="ref" reference="sec:intro"}
décrivait qualitativement est ici reformulé en termes d'angle de bouche
et d'effet sur cible.

## Couplage entre dispersion de vitesse et dispersion verticale {#sec:couplage}

Une variation $\Delta v_0$ de la vitesse initiale induit deux effets
cumulés :

1.  *Chute balistique additionnelle.* À la distance $D$, pour une
    trajectoire tendue, la chute sous la ligne de visée s'écrit
    $h_\text{bal}(v_0) \simeq g D^2/(2 v_0^2)$, d'où $$\label{eq:dhbal}
                \frac{\partial h_\text{bal}}{\partial v_0} \;\simeq\; -\,\frac{g D^2}{v_0^3} \;<\;0.$$
    Numériquement, à $D=50$ m et $v_0 \approx 318$ m/s (1043 ft/s, Eley
    Tenex),
    $\partial h_\text{bal}/\partial v_0 \approx -0{,}76$ mm/(m/s), soit
    $-0{,}016$ MOA par ft/s : exactement le nombre calculé par
    Kolbe `\cite{Kolbe}`{=latex} à partir d'un solveur de trajectoire
    balistique. Le choix de $v_0$ importe et doit rester *cohérent* avec
    la munition sur laquelle $\tau_v$ a été mesuré (Eley Tenex,
    cf. ci-dessous) : à $v_0 = 308$ m/s on obtiendrait $-0{,}0176$ MOA
    par ft/s, soit 10 % de trop, et l'écart se propagerait jusqu'au
    critère [\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
    reference="eq:dthetaopt"}.

2.  *Décalage du temps de sortie.* La cinématique interne couple $t_b$
    et $v_0$ : à la limite, $t_b \propto 1/v_0$ donne
    $\partial t_b/\partial v_0 = -t_b/v_0$, mais la dépendance réelle
    est plus marquée car une charge plus énergique augmente la pression
    *partout* dans le tube et raccourcit $t_b$ davantage qu'un simple
    rapport cinématique. On notera donc
    $$\tau_v \;\equiv\; -\,\frac{\partial t_b}{\partial v_0} \;>\; 0,$$
    quantité directement mesurable à l'aide d'un chronographe couplé à
    un capteur de sortie de bouche. Kolbe
    rapporte `\cite{Kolbe}`{=latex}, pour Eley Tenex en canon de 26\",
    $$\tau_v \;\approx\; \frac{1\ \text{ms}}{375\ \text{ft/s}} \;=\; \frac{1\ \text{ms}}{114\ \text{m/s}} \;\approx\; 8{,}8\ \mu\text{s\,/\,(m/s)},$$
    et avance que cette valeur est, à $\pm 10\,\%$ près, une constante
    pour les canons rimfire de plus de 6 pouces.

La condition de compensation positive impose l'égalité des deux
contributions en cible : $$\label{eq:compensation}
        \boxed{\;\frac{\mathrm{d}\theta_\text{out}}{\mathrm{d}t}\bigg|_{t_b}\cdot \Delta t_b \;+\; \frac{1}{D}\frac{\partial h_\text{bal}}{\partial v_0}\Delta v_0 \;=\; 0.\;}$$
En substituant $\Delta t_b = -\tau_v\,\Delta v_0$ et
[\[eq:dhbal\]](#eq:dhbal){reference-type="eqref" reference="eq:dhbal"},
on obtient la *vitesse angulaire optimale* à la bouche au moment de la
sortie : $$\label{eq:dthetaopt}
        \dot \theta_\text{out}^\star \;=\; \frac{1}{D\,\tau_v}\,\frac{\partial h_\text{bal}}{\partial v_0} \;=\; -\,\frac{g\,D}{v_0^3\,\tau_v}.$$
*Le signe négatif de $\partial h_\text{bal}/\partial v_0$ et de
$\partial t_b/\partial v_0$ se composent pour rendre
$\dot\theta_\text{out}^\star$ positif : la bouche doit donc se relever
($\dot\theta>0$) au moment du départ du coup.* Numériquement, avec
$D=50$ m, $v_0 = 318$ m/s et $\tau_v = 8{,}8\,\mu$s/(m/s) :
$$\dot\theta_\text{out}^\star \;\approx\; 1{,}73\ \text{mrad/ms} \;\approx\; 5{,}96\ \text{MOA/ms},$$
à comparer aux $6{,}0$ MOA/ms mesurés expérimentalement par Kolbe :
*l'accord est meilleur que* $1\,\%$. **Cet accord vaut pour les chiffres
de Kolbe, non pour ceux du modèle** : il confronte la formule alimentée
par le $\tau_v$ *mesuré* ($8{,}8$) au $6{,}0$ *mesuré* au banc, deux
chemins indépendants qui se recoupent. Le simulateur, lui, prédit
$\tau_v = 7{,}6$, et la même formule lui rend alors $6{,}88$ MOA/ms.
Notons enfin que $\tau_v$ dépend de la longueur du canon ($7{,}07$ à
$610$ mm, $8{,}74$ à $762$ mm) : ce n'est pas une constante de
cartouche, et la longueur sur laquelle Kolbe a mesuré $8{,}8$ n'est
documentée dans aucune de nos sources. Ce n'est pas fortuit --- les deux
chemins sont indépendants. Kolbe multiplie sa chute naturelle mesurée
($0{,}016$ MOA par ft/s) par sa sensibilité de temps de sortie ($375$
ft/s par ms) ; nous partons de la cinématique balistique
[\[eq:dhbal\]](#eq:dhbal){reference-type="eqref" reference="eq:dhbal"}
et de $\tau_v$. Que les deux convergent à $1\,\%$ près valide la chaîne
de raisonnement, à condition de garder $v_0$ cohérent avec la munition
de référence.

## Nœud spatial *vs* nœud temporel : précision sémantique {#sec:nodes}

Le vocabulaire de *nœud* et *ventre*, hérité de l'acoustique des ondes
stationnaires, prête souvent à confusion lorsqu'il est appliqué au tir.
Deux significations physiquement distinctes coexistent :

#### Nœud/ventre spatial

--- points particuliers du *mode propre* $\phi_n(x)$ le long du canon :
un *nœud spatial* est un $x^\star$ tel que $\phi_n(x^\star)=0$
(déplacement transverse nul) ; un *ventre spatial* est un $x^\star$ où
$|\phi_n|$ atteint un maximum local. Pour le mode fondamental d'une
poutre encastrée-libre, le profil est monotone croissant de 0
(encastrement) à $\phi_1(L)$ (bouche). **La bouche est donc, par
construction, un ventre spatial du mode 1.** Aucun choix de tuner ne
déplace cette propriété : la bouche reste là où la balle sort, à $x=L$.

Les modes supérieurs ($n\ge 2$) présentent en revanche des nœuds
spatiaux *à l'intérieur* du canon. Une masse placée précisément à un
nœud spatial du mode $n$ laisse ce mode inchangé (cf. extension de
[\[eq:dwdmt\]](#eq:dwdmt){reference-type="eqref" reference="eq:dwdmt"} à
une masse positionnée hors de $x=L$). Dans ce modèle, ce ne serait pas
un avantage : l'accord étant porté par les modes 3 et 4
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}), une masse qui les laisserait inchangés
perdrait l'essentiel de son autorité.

#### Nœud/ventre temporel

--- points particuliers de l'oscillation *dans le temps* de l'angle de
bouche $\theta(L,t)$ : un *nœud temporel* est un instant $t^\star$ où
$\theta(L,t^\star)=0$ (passage par zéro) ; un *ventre temporel* est un
instant où $|\theta(L,t)|$ atteint un maximum
(i.e. $\dot\theta(L,t^\star)=0$). Pour un mode 1 quasi-sinusoïdal, ces
deux types d'instants alternent à un quart de période.

Le critère [\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
reference="eq:dthetaopt"} se traduit alors sans ambiguïté :

::: center
  Instant de sortie $t_b$               $\theta(L,t_b)$          $\dot\theta(L,t_b)$
  ---------------------------------- --------------------- -------------------------------
  **Ventre temporel** (*antinode*)    $\pm\Theta_1$ (max)                $0$
  **Nœud temporel** (*node*)                  $0$           $\pm\Theta_1\,\omega_1$ (max)
:::

**La compensation positive exige une sortie au voisinage d'un *nœud
temporel ascendant***, là où $\theta = 0$ et $\dot\theta > 0$ au
maximum. Sortir au sommet de l'oscillation (ventre temporel) est, au
contraire, le *pire* cas : non seulement $\dot\theta=0$ annule toute
compensation, mais on tire en plus avec un écart angulaire statique
maximal qui décale le point d'impact moyen.

<figure id="fig:noeud_temporel">

<figcaption>Distinction nœud / ventre temporel sur l’angle de bouche
<span class="math inline"><em>θ</em>(<em>L</em>,<em>t</em>)</span>. La
compensation positive impose <span
class="math inline"><em>t</em><sub><em>b</em></sub></span> au voisinage
d’un <em>nœud temporel ascendant</em> (point vert à <span
class="math inline"><em>t</em> = 0</span> et <span
class="math inline"><em>t</em> = <em>T</em><sub>1</sub></span>), où
<span class="math inline"><em>θ</em> = 0</span> mais <span
class="math inline"><em>θ̇</em></span> est maximal et positif. Sortir au
ventre temporel (points rouges, <span
class="math inline"><em>θ̇</em> = 0</span>) annule la
compensation.</figcaption>
</figure>

Ce qu'on appelle upward swing of the vibration at the muzzle dans
Kolbe `\cite{Kolbe,KolbeWeb}`{=latex} correspond précisément à ce *nœud
temporel ascendant*. Dans le jargon des compétiteurs (méthodes
*ladder* `\cite{Audette}`{=latex} ou *OCW* `\cite{Newberry}`{=latex}),
le node d'accord désigne plus largement une zone de *robustesse* de
groupement, c'est-à-dire un plateau autour duquel un petit décalage de
$t_b$ ne dégrade pas le groupement. Au sens strict de la mécanique
vibratoire, ce plateau est précisément la fenêtre autour d'un nœud
temporel ascendant --- où $\ddot\theta(L,t_b)$ est proche de zéro et
$\dot\theta(L,t_b)$ stationne près de sa valeur extrémale, ce qui rend
le tuning peu sensible aux fluctuations de $t_b$.

## Confirmation expérimentale (Kolbe, 2015)

Kolbe `\cite{KolbeWeb}`{=latex} a vérifié directement le critère
[\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
reference="eq:dthetaopt"} sur un banc instrumenté mesurant l'angle de
bouche par voie optique (polariseur croisé) avec une porte
photo-détectrice repérant l'instant exact de sortie. Sur un canon Border
de 26\", calibre .22 LR, munition Eley EPS Tenex, deux configurations
sont comparées :

::: center
  Configuration               $\dot\theta(L,t_b)$ mesuré          Groupements en cible    
  --------------------- -------------------------------------- -------------------------- --
  Canon nu               $-9{,}4$ MOA/ms (bouche descendante)   cordon *vertical* marqué  
  Canon + tuner 200 g    $+6{,}0$ MOA/ms (bouche ascendante)      groupements *ronds*     
:::

La valeur $+6{,}0$ MOA/ms coïncide avec le critère
[\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
reference="eq:dthetaopt"} pour 50 m et la munition employée.
L'élimination quasi-complète du cordonnement vertical confirme
expérimentalement que le critère est non seulement nécessaire (signe)
mais également suffisant (magnitude) lorsque les modes d'ordre supérieur
restent faiblement excités.

En particulier, Kolbe note que la *vitesse de translation verticale*
$\dot y(L,t_b)$ de la bouche contribue de manière négligeable à la
dispersion en cible, comparée à $\dot\theta(L,t_b)$ : c'est bien la
*rotation* de la bouche, et non sa translation, qui détermine l'angle de
lancement effectif. Ce constat justifie *a posteriori* le découpage
d.d.l. (translation + rotation) du modèle MEF, et oriente le contrôle
vers l'extraction de la composante rotationnelle au nœud terminal.

## Validation par simulation MEF + Newmark-$\beta$ {#sec:validation_num}

Le simulateur en `Julia` associé à ce document (`simulation.jl`)
implémente l'ensemble du formalisme : assemblage MEF, encastrement,
tuner, balistique intérieure *couplée* (la pression est intégrée depuis
une loi de combustion, de sorte que la conservation de la quantité de
mouvement est exacte par construction ; le profil « burnout » calé sur
$\tau_v$ qu'employaient les versions antérieures est abandonné depuis le
19 juillet 2026), excitation par moment de recul à la culasse
$M(t) = p(t)\,A_\text{bore}\,h_\text{offset}$, charge mobile du
projectile, amortissement de Rayleigh et schéma de Newmark-$\beta$. Le
bras de levier $h_\text{offset}$ y vaut $62{,}5$ mm. C'est une grandeur
*effective* et non une cote : elle situe le modèle à l'optimum de
compensation pour un réglage de tuner compris dans la course réelle. Son
référent physique est donné par la seule mesure publiée de l'excitation
elle-même, celle de Vaughn `\cite{Vaughn}`{=latex} (jauges de contrainte
sur l'anneau de culasse d'une .270 Win, chapitre 4) : le moment
*appliqué* qu'il rapporte, $\sim 1500$ in-lb, correspond à un bras de
$11{,}9$ mm, soit $\sim 9$ à $12$ mm une fois reporté en .22 LR par
[\[eq:hoffset_phys\]](#eq:hoffset_phys){reference-type="eqref"
reference="eq:hoffset_phys"}. Le rapport, de l'ordre de $\mathbf{6}$,
*chiffre* ce que l'ossature encastrée omet --- la rotation d'ensemble de
l'arme sous le recul. Adopter au contraire la valeur physique dans le
modèle amputé le rend inutilisable : la cible dérivée ($6{,}88$ MOA/ms)
n'est plus approchée, ni en masse ni en position. Le balayage
systématique de `sensitivity_map.jl` généralise ce constat : sur quatre
longueurs de canon et cinq amortissements, le bras de levier *requis*
pour atteindre la cible reste compris entre $3{,}4$ et $13{,}8$ fois la
cote physique. Aucun réglage ne referme cet écart, ce qui désigne un
mécanisme absent plutôt qu'un paramètre mal choisi. Ce diagnostic a
depuis été affiné (`sensitivity_coupled.jl`) : rendre ce mécanisme au
modèle --- avec le tube du tuner traité en poutre élastique --- abaisse
l'écart à $1{,}2$--$2{,}5$ fois selon l'amortissement, un quasi-manque
et non un mur, la cible restant toutefois inatteinte à tout réglage
physique. La seule grandeur confrontée à la mesure reste
$\dot\theta(L,t_b)$.

![Réponse transitoire simulée pour la configuration nominale (tuner
200 g monté à la bouche, $h_\text{offset} = 62{,}5$ mm). De haut en bas
: déflexion $y(L,t)$, angle de bouche $\theta(L,t)$, et vitesse
angulaire $\dot\theta(L,t)$. Le trait rouge pointillé marque
$t_b = 2{,}57$ ms (balistique intérieure couplée) ; le trait vert
pointillé indique la cible *dérivée* ($6{,}88$ MOA/ms). À $t_b$, cette
configuration sans porte-à-faux donne $\dot\theta = -0{,}24$ MOA/ms ---
le tuner a bien redressé le canon nu, qui vaut $-2{,}09$, mais le signe
reste négatif : c'est le porte-à-faux, non la seule masse, qui amène
$\dot\theta$ du bon côté (jusqu'à $+6{,}39$ à $65$ mm). Voir la réserve
ci-dessous.](plot_tir_nominal.png){#fig:reponse_transitoire
width="0.85\\linewidth"}

![Balayage paramétrique sur la masse du tuner $m_t \in [0, 400]$ g
(autres paramètres fixes). De haut en bas : (i) $\dot\theta(L,t_b)$
*change de signe*, mais pas de façon monotone : de $-2{,}1$ MOA/ms pour
le canon nu (bouche descendante à la sortie), il plonge à $-7{,}8$ vers
150 g, bascule jusqu'à $+5{,}8$ vers 250 g (montante), puis retombe vers
$+1{,}2$ à $+1{,}6$ au-delà de 350 g. Le basculement est le mécanisme de
Kolbe ; sa raideur vient des modes 3 et 4, que la masse abaisse de $36$
et $38\,\%$ sur la plage
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}) ; (ii) $\theta(L,t_b)$ passe de $-231$
µrad (canon nu) à $+491$ µrad vers 200 g, puis redescend à $-112$ µrad à
400 g : le point d'impact moyen se déplace avec la masse ; (iii) $f_1$
décroît de façon monotone de 39,9 à 30,1 Hz (relation prévue par le
quotient de Rayleigh, équation
[\[eq:dwdmt\]](#eq:dwdmt){reference-type="eqref" reference="eq:dwdmt"}).
La ligne horizontale est la cible *dérivée* ($6{,}88$ MOA/ms), et non
celle de Kolbe, comme l'indiquait par erreur la légende des versions
antérieures de la figure.](plot_balayage_tuner.png){#fig:balayage_tuner
width="0.85\\linewidth"}

#### Ce que le modèle prédit pour $\tau_v$, et ce qu'il ne faut pas lui faire dire.

La balistique intérieure est désormais *couplée* : la pression est
intégrée depuis une loi de combustion, la conservation de la quantité de
mouvement est exacte par construction, et
$\tau_v = -\partial t_b/\partial v_0$ cesse d'être un paramètre calé
pour devenir une *prédiction*. Le modèle rend
$\tau_v = 7{,}62\ \mu$s/(m/s) à sa longueur de canon ($660$ mm) et
$t_b = 2{,}57$ ms. Il ne faut pas confondre cette valeur avec les
$8{,}8$ mesurés par Kolbe : d'une part $\tau_v$ *dépend de la longueur
de canon* ($7{,}07$ à $610$ mm, $8{,}74$ à $762$), or la longueur du
banc de Kolbe n'est documentée nulle part ; d'autre part le profil «
burnout » des versions antérieures, qui *semblait* reproduire $8{,}8$, y
parvenait en étant calé pour cela --- c'est précisément l'erreur de
cible empruntée corrigée dans le cadre de statut en tête de ce document.
Ce qui est *réellement* validé, c'est la chaîne cinématique de Kolbe sur
*ses* chiffres, par deux chemins indépendants (script
`kolbe_validation.jl` : $0{,}016 \times 375 = 6{,}0$ MOA/ms retrouvé à
$1\,\%$) --- une validation de la *théorie*, non de notre simulateur.

Ce qui demeure hors de portée est l'*amplitude absolue*. À
$t_b = 2{,}57$ ms, le modèle encastré donne $\dot\theta(L,t_b)$ du bon
*signe* --- négatif pour le canon nu ($-2{,}09$ MOA/ms, bouche
descendante, comme les $-9{,}4$ mesurés par Kolbe), très sensible à la
masse de bouche posée sans porte-à-faux (de $-7{,}8$ à 150 g à $+5{,}8$
à 250 g ; $-0{,}24$ à 200 g, $+1{,}6$ à 400 g), porté à $+6{,}39$ en
vissant un tuner de 200 g à $65$ mm --- mais insuffisant pour atteindre
la cible *dérivée* de $6{,}88$ MOA/ms. Et ce déficit n'est pas un défaut
de réglage : le balayage systématique de `sensitivity_map.jl`, sur
quatre longueurs de canon et cinq amortissements, montre qu'atteindre la
cible exigerait un bras de levier de $3{,}4$ à $13{,}8$ fois sa valeur
physique, *sans exception*. C'est le symptôme, déjà rencontré, de la
*rotation de corps rigide* absente du modèle encastré, non un défaut du
profil balistique. Un modèle qui *contient* cette rotation
(`sensitivity_coupled.jl`) le confirme et le quantifie : le manque n'y
est plus que de $1{,}2$ à $2{,}5$ fois selon l'amortissement --- le «
$3{,}4$--$13{,}8$ » mesurait donc surtout ce que l'encastrement omet. Il
est d'ailleurs notable que le passage à la balistique couplée *améliore*
l'accord qualitatif : à l'ancien $t_b \approx 2{,}5$ ms le canon nu
ressortait *montant* (mauvais signe) ; au temps correct il ressort
*descendant*, conforme à Kolbe.

Ce déficit d'amplitude est depuis *levé* par le modèle du fusil libre
sur ses sacs (`harral_rifle_sweep.jl`, `kolbe_amplitude.jl`) : avec le
moment de recul physiquement ancré
($\int A_\text{bore}\,p\,dt = (1+\beta)\,m_p\,v$), le pic de
$|\dot\theta|$ y atteint $\sim 5$ MOA/ms pour une hauteur d'âme d'un
pouce, $\sim 10$ pour deux pouces --- l'ordre de grandeur de Kolbe, sans
paramètre de calage. La rotation de corps rigide n'y contribue pourtant
que $\sim 0{,}2$ MOA/ms : ce n'est pas elle qui fournit l'amplitude,
mais le *whip* élastique qu'elle excite une fois la culasse libérée.
Seul demeure hors de portée le calage *exact* de $\dot\theta(L,t_b)$ ---
sa phase à la sortie --- qui dépend de la fréquence de whip et du temps
de sortie réels, non publiés.

Ces tracés illustrent une distinction essentielle pour le tireur : le
tuner agit *principalement sur le point d'impact moyen* (via
$\theta(L,t_b)$) et *secondairement sur la dispersion verticale* (via
$\dot\theta(L,t_b)$). La fenêtre d'optimalité en $\dot\theta$ est large
(une quarantaine de millimètres de course à moins de 1 MOA/ms de la
cible, section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}) : les modes qui portent l'accord ne sont vus
qu'une à trois fois avant la sortie, et toute la course ne recule leur
phase de sortie que d'un demi-cycle à $0{,}84$ cycle. Le réglage du
tuner sert alors surtout à compenser la dispersion de vitesse, le
réglage du viseur prenant en charge le décalage du POI.

## Accord en position : le paramètre de réglage effectif {#sec:position}

Le balayage de la figure [6](#fig:balayage_tuner){reference-type="ref"
reference="fig:balayage_tuner"} porte sur la *masse* $m_t$, paramètre
commode dans le modèle. Ce n'est pourtant pas la variable de réglage sur
le terrain : la masse y est *fixée* (on monte un poids donné) et
l'accord se fait en *vissant* le tuner plus ou moins loin en
porte-à-faux devant la bouche, réglage continu compté en tours de
filetage.

Ce degré de liberté se modélise en déportant la masse du tuner d'une
distance $d$ devant le nœud de bouche. Le couplage masse--rotation d'une
masse déportée ajoute au couple de degrés de liberté $(y_L,\theta_L)$ la
contribution $$\mathbf{M}_\text{add} =
        \begin{bmatrix}
            m_t & m_t d \\[2pt]
            m_t d & m_t d^2 + J_\text{cm}
        \end{bmatrix},
        \label{eq:masse_deportee}$$ où $J_\text{cm}$ est l'inertie
propre du tuner autour de son centre de masse ; à $d = 0$ on retrouve la
masse ponctuelle du modèle précédent.

![Accord en position à masse fixe, pour deux masses encadrant la
fourchette réelle (100 et 200 g). En haut : $\dot\theta(L,t_b)$ en
fonction du porte-à-faux $d$ ; la bande verte marque $\pm 1$ MOA/ms
autour de la cible dérivée ($6{,}88$ MOA/ms). Le porte-à-faux seul fait
passer le taux angulaire de $-7{,}0$ à $+6{,}4$ MOA/ms (100 g) ou de
$-0{,}2$ à $+6{,}4$ (200 g) : dans les deux cas la course mène d'une
arme non compensée à moins de $0{,}5$ MOA/ms de la cible. En bas : $f_1$
décroît avec $d$, la position décalant les mêmes fréquences modales que
la masse --- de $7\,\%$ seulement pour $f_1$ sur la course à 100 g, de
$29$ et $26\,\%$ pour les modes 3 et 4, qui portent l'accord
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}).](plot_balayage_position.png){#fig:balayage_position
width="0.85\\linewidth"}

Trois résultats se dégagent. D'abord, *la position suffit à accorder* :
nul besoin de changer de poids, la course du tuner traverse toute la
plage utile. Ensuite, *le poids détermine où sur la course*, non la
possibilité d'accorder : $\dot\theta$ s'approche au plus près de la
cible vers $d \approx 115$ mm à 100 g et vers $d \approx 65$ mm à 200 g
--- sans l'atteindre, le maximum de $6{,}39$ restant sous les $6{,}88$
requis --- plus la masse est légère, plus le sweet spot est éloigné de
la bouche. Enfin, *l'optimum est large* dans les deux cas : la zone à
moins de 1 MOA/ms de la cible couvre $40$ mm de course à 100 g ($100$ à
$140$ mm) comme à 200 g ($45$ à $85$ mm). Masse et position forment
ainsi un unique *espace d'accord*, le poids fixant la courbe et la
position accordant dessus.

#### Ordres de grandeur des masses employées.

Les poids annoncés par les fabricants situent la fourchette :

::: center
  Tuner                                              Poids annoncé                       Destination
  ----------------------------- ------------------------------------------------------- --------------
  PMA 7/8-32                                        4,2 oz (119 g)                        centerfire
  Ezell PDT *light*                                  5 oz (142 g)                         centerfire
  Ezell PDT standard                                 7 oz (198 g)                         centerfire
  Harrell's Rimfire/Air                              8 oz (227 g)                          rimfire
  Starik/Centra, tube carbone    $\sim$`<!-- -->`{=html}200 à 220 g (ensemble complet)   rimfire ISSF
:::

soit $\sim 115$ à 230 g pour un tuner de bouche. Ces chiffres ne
désignent toutefois pas des objets comparables : chez Harrell's ou Ezell
le corps entier constitue la masse, accordée en la vissant sur quelques
millimètres de filetage ; le tube carbone Starik relève de
l'architecture inverse, un tube léger dans lequel une petite masse
coulisse sur plusieurs centimètres, de sorte que ses $\sim 200$ g
d'ensemble ne correspondent pas à la masse mobile, non publiée. Les deux
courbes de la figure [7](#fig:balayage_position){reference-type="ref"
reference="fig:balayage_position"} encadrent ces deux régimes.

#### Viser le nœud, non le chiffre.

La section [5](#sec:cinematique){reference-type="ref"
reference="sec:cinematique"} énonce la condition de compensation sous
deux formes : un taux angulaire cible, mais aussi et surtout une *sortie
au voisinage d'un nœud temporel ascendant*, là où $\theta = 0$ et où
$\dot\theta$ est maximal. Une version antérieure de ce document
affirmait ici que les deux formes *coïncident par quadrature*. **C'est
faux, et l'erreur mérite d'être expliquée** : la quadrature est réelle,
mais elle porte sur le *temps* --- à porte-à-faux fixé, $\dot\theta(t)$
est bien maximal quand $\theta(t)$ passe par zéro. Elle ne dit rien du
balayage en *position*, qui change à la fois l'amplitude et la phase du
système. Le balayage le montre : $\dot\theta$ culmine vers $115$ mm
quand $\theta$ ne s'annule qu'à $147$ mm. C'était une conflation entre
deux quadratures, l'une temporelle et vraie, l'autre positionnelle et
fausse --- et c'est elle qui faisait croire que régler sur le chiffre
revenait à régler sur le nœud. Tant que l'excitation était supposée
identique à chaque coup, l'écart restait sans conséquence visible ; dès
lors qu'elle varie (point 12), il se paie, la sensibilité à cette
variabilité étant proportionnelle à l'angle *absolu* $\theta(t_b)$. La
cible dérivée vaut $6{,}88$ MOA/ms et $\dot\theta$ culmine à $6{,}39$ :
elle n'est atteignable à *aucun* réglage, de sorte que  au plus proche 
retombe sur le *maximum* de $\dot\theta$ --- $115$ mm à 100 g, $65$ mm à
200 g --- qui n'est pas le nœud. Le simulateur de variabilité
(`variability.jl`) chiffre l'écart à un **facteur 2,5** à 100 g et
**2,3** à 200 g sur la dispersion prédite ($0{,}94$ contre $0{,}38$ mm
d'écart-type à 50 m à 100 g ; $0{,}77$ contre $0{,}34$ mm à 200 g, dont
le minimum est à $85$ mm), le minimum de dispersion se trouvant à 100 g
vers $\sim 140$ mm (fourchette et non cote : la position du nœud dépend
de l'inertie propre du tuner, donc de son architecture --- le modèle
décrit ici un ensemble tube à paroi mince, dont le rayon de giration
découle de la masse installée, soit $\sim 2{,}8$ cm à 100 g et
$\sim 5{,}0$ cm à 200 g). Cette cote a déjà bougé plusieurs fois : une
version antérieure annonçait $110$ mm, l'inertie du tuner y étant
traitée comme une constante indépendante de la masse installée. Un tel
porte-à-faux n'est réalisable qu'avec l'architecture à tube
(Starik/Centra, tubes de 19 à 36 cm), non avec un corps vissé ; la
flèche statique ajoutée est négligeable (quelques centièmes de
millimètre). En revanche **la liaison ne peut plus être tenue pour
rigide** : l'ensemble tube résonne entre $0{,}7$ et $1{,}8$ kHz pour 100
à 200 g portés à 10 à 15 cm sur un tube acier (`flexible_tube.jl`), bien
au-dessus du mode fondamental ($35$ Hz) --- ce dont une version
antérieure concluait à la rigidité --- mais *dans* la bande des modes 3
et 4 qui portent l'accord, ou juste au-dessus
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}). Dans la bande qui compte, le tube
possède donc sa propre dynamique, et le modéliser comme une masse
ponctuelle affectée d'une inertie devient injustifié : limite **non
résolue**, propre à l'architecture à tube. Ce résultat conforte par
ailleurs le *ladder tune* : le tireur qui balaie la course et retient le
meilleur groupement trouve le nœud sans le calculer, là où viser un
chiffre de taux angulaire l'en écarte. *Statut* : le mauvais placement
découle du critère de la
section [5](#sec:cinematique){reference-type="ref"
reference="sec:cinematique"} et se lit sur le balayage ; son *coût*
chiffré dépend en revanche du modèle de variabilité et de son paramètre
le moins assuré --- prédiction testable, non validée.

#### Finesse du réglage.

Les pas relevés sur un tuner Starik/Centra --- porte-poids par crans de
10 mm, réglage fin à 5 tours pour 2,5 mm, soit un pas de 0,5 mm ---
correspondent, sur la courbe de la
figure [7](#fig:balayage_position){reference-type="ref"
reference="fig:balayage_position"}, à $\sim 0{,}01$ MOA/ms par tour près
de l'optimum (jusqu'à $\sim 0{,}04$ dans la partie raide). La largeur de
l'optimum, $\sim 40$ mm soit $\sim 80$ tours, explique qu'un *ladder
tune* converge sans exiger une précision au tour près.

# Conclusions pratiques pour le tireur {#sec:conclusions}

Le formalisme précédent, validé numériquement par la simulation par
éléments finis, conduit à plusieurs conclusions exploitables.

#### 1. Effet d'une masse de bouche.

L'ajout d'une masse à la bouche *abaisse* toutes les fréquences propres
(cf. [\[eq:dwdmt\]](#eq:dwdmt){reference-type="eqref"
reference="eq:dwdmt"}). Pour le canon de référence, de 0 à 400 g, le
fondamental passe de 39,9 à 30,1 Hz ; mais la balle n'en voit qu'un
dixième de cycle, et ce décalage ne déplace sa phase de sortie que de
quelques centièmes de cycle. Ce sont les modes 3 et 4, vus une à trois
fois avant la sortie, que le tuner accorde : la masse les abaisse de
$36$ et $38\,\%$ sur la même plage, et toute la course d'un tuner de
100 g (0 à 200 mm) de $29$ et $26\,\%$, assez pour reculer leur phase de
sortie d'un demi-cycle et de $0{,}84$ cycle
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}).

#### 2. Sens du réglage.

Allonger la position effective du tuner (le visser vers l'extérieur)
augmente $J_t$ et le bras de levier, ce qui amplifie l'effet de la masse
et abaisse les fréquences propres, surtout celles des modes 2 à 4. C'est
le geste qui « ralentit » la cinématique de bouche et retarde le passage
par zéro de $\theta(L,t)$ : utile pour des munitions plus lentes (sortie
$t_b$ retardée).

#### 3. Sensibilité à la munition.

Tout changement de lot ou de marque modifie $\bar v$ et donc $t_b$. Un
décalage de 0,1 ms sur $t_b$ ne représente que $0{,}35\,\%$ de la
période fondamentale ($T_1 \approx 28$ ms au réglage), mais $5$ et
$10\,\%$ des périodes des modes 3 et 4 qui portent l'accord
($T_3 \approx 1{,}9$ et $T_4 \approx 1{,}0$ ms) : de quoi déplacer
sensiblement la phase de sortie sur laquelle repose le réglage. Tout
nouveau lot doit donc faire l'objet d'un retuning systématique au pas de
tuner (méthode *ladder tune* ou *Audette*).

#### 4. Limites physiques.

Le tuner ne supprime pas la dispersion intrinsèque de la munition : il
convertit une dispersion verticale en un groupement réellement plus
serré uniquement si
[\[eq:compensation\]](#eq:compensation){reference-type="eqref"
reference="eq:compensation"} est vérifiée à $\pm$ quelques MOA/ms près.
La dispersion horizontale, indépendante du couple
($\Delta v_0,\, \theta_\text{out}$), n'est pas compensée. Le gain
attendu en cible reste donc borné par les autres sources d'erreur (vent,
plomb de balle, parallaxe, mire).

#### 5. Les modes supérieurs, porteurs de l'accord.

Les modes 3 et 4 ne sont pas une oscillation parasite superposée au
fondamental : ce sont eux qui portent l'accord
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}). Deux conséquences. D'abord, le réglage
est sensible à tout ce qui déplace leurs fréquences : le lot de
munitions (point 3), l'échauffement du canon (pour $+30$ à
$+60\,^\circ$C, $0{,}5$ à $1{,}1\,\%$ de fréquence, et un optimum qui se
rapproche de la bouche de 4 à 8,5 mm à 100 g), la théorie de poutre
elle-même (une dizaine à une quinzaine de millimètres,
section [3](#sec:math){reference-type="ref" reference="sec:math"}).
Ensuite, le modèle suppose les modes 5 et au-delà amortis au point de ne
presque rien apporter ; s'ils l'étaient moins, ils participeraient à
l'accord, et les plages de réglage utiles se resserreraient (à $5$ mm au
plus si $\zeta = 1\,\%$ sur les modes 5 à 7, contre une quarantaine de
millimètres). Seule une mesure d'amortissement peut trancher.

#### 6. Domaine de validité : centerfire *vs* rimfire.

Une réserve d'honnêteté, formulée par Kolbe
lui-même `\cite{KolbeSim}`{=latex}, mérite d'être rapportée. Le
*principe* de compensation positive
(sections [1](#sec:intro){reference-type="ref" reference="sec:intro"}
et [5](#sec:cinematique){reference-type="ref"
reference="sec:cinematique"}) est général et fut d'abord établi pour le
rimfire. En revanche, le *modèle d'excitation par moment impulsionnel de
recul* retenu ici (et dans le simulateur de Kolbe) est avant tout
pertinent pour les calibres *centerfire* : la courbe pression-temps y
est longue ($\sim 1$ ms, pic $\sim 350$ MPa $\approx 50\,000$ psi,
profil type .308 Win) et le recul élevé, si bien que le moment de recul
domine effectivement la mise en vibration. Pour la *.22 LR*, l'impulsion
de pression est si brève que, selon Kolbe, le moment de recul seul
reproduit mal les vibrations observées : d'*autres* sources d'excitation
(engagement dans les rayures, effet de poids du projectile mobile, jeux
de l'assemblage) y prennent une part comparable. Notre modèle ne les
intègre pas : des contributions (b) et (c) de la
section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"}, il ne retient que le poids du projectile,
et les forces d'inertie de la balle comme l'effet Bourdon, chiffrés à
part, changent $\dot\theta(L,t_b)$ de moins de $0{,}1$ MOA/ms. Ce
document annonçait jusqu'au 2026-12-10 qu'il les intégrait
partiellement. Les valeurs numériques rimfire avancées ici doivent donc
être lues comme des *ordres de grandeur calibrés*, non comme des
prédictions absolues. La validation expérimentale directe
(section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"}) reste la référence pour le rimfire.

#### 7. Un modèle planaire : vibration verticale seulement.

Une seconde réserve d'honnêteté porte sur la dimensionnalité du modèle.
Tout le développement précédent est *planaire* : la poutre
d'Euler-Bernoulli [\[eq:EB\]](#eq:EB){reference-type="eqref"
reference="eq:EB"} n'est résolue que dans un seul plan et ne décrit que
la composante *verticale* de l'oscillation de bouche. Rien n'oblige
pourtant le canon à ne vibrer que verticalement : en réalité la bouche
décrit une *orbite bidimensionnelle* (un « whip » elliptique), et sa
composante horizontale --- déjà signalée comme non compensée au point 4
--- n'est corrigée par aucun mécanisme de compensation positive. Elle
s'ajoute en dispersion résiduelle et fixe un plancher à la précision
atteignable. Si le modèle vertical reste néanmoins pertinent au premier
ordre, c'est que *deux effets brisent la symétrie* et privilégient le
plan vertical : la *gravité*, qui impose une flèche statique et oriente
le mode dominant ; et la *géométrie du recul*, dont le couple de
relèvement (âme au-dessus du centre de gravité,
section [1](#sec:intro){reference-type="ref" reference="sec:intro"}) est
essentiellement vertical. Surtout, la compensation positive
[\[eq:compensation\]](#eq:compensation){reference-type="eqref"
reference="eq:compensation"} n'exige pas que la vibration soit
*purement* verticale : il suffit que la composante verticale de l'angle
à la bouche corrèle, dans le bon sens, avec le temps de sortie $t_b$
(donc avec la vitesse initiale). Le mouvement horizontal ajoute du bruit
sans détruire ce bénéfice, ce que confirme le succès empirique des
tuners en benchrest .22 LR. Le modèle planaire est donc un modèle de
*premier ordre* : utile et prédictif, mais qui sous-estime
structurellement la dispersion réelle.

#### 8. Un réglage spécifique à la distance.

La vitesse angulaire optimale
[\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
reference="eq:dthetaopt"} est *proportionnelle à la distance de tir* :
$\dot\theta_\text{out}^\star = -\,gD/(v_0^3\,\tau_v) \propto D$. Un
tuner accordé pour $D = 50$ m ne réalise donc l'égalité
[\[eq:compensation\]](#eq:compensation){reference-type="eqref"
reference="eq:compensation"} qu'à cette distance ; à une autre distance,
le terme balistique (en
$\partial h_\text{bal}/\partial v_0 \propto D^2$) et le terme angulaire
(en $\dot\theta_\text{out}\,D$) ne s'annulent plus exactement et la
compensation devient *partielle* --- sous-compensation au-delà de la
distance de réglage, sur-compensation en-deçà ---, la dispersion de
vitesse réapparaissant graduellement en traînée verticale. Il faut en
retenir que la compensation positive ne *réduit pas* la dispersion de
vitesse initiale du lot (l'écart-type des vitesses reste inchangé) :
elle en *masque* l'effet vertical, et seulement au voisinage de la
distance de réglage. Un lot à faible écart-type de vitesse reste donc
préférable, et un tuner gagne à être vérifié à la distance de la
compétition. Le phénomène est néanmoins progressif : un réglage établi à
courte distance conserve une part de son bénéfice à plus longue distance
tant que le groupement intrinsèque reste inférieur à la traînée
balistique qu'il corrige.

#### 9. Un tuner n'est pas toujours bénéfique : l'étude MEF de Harral.

Une dernière mise en garde, empirique celle-là, vient d'une simulation
par éléments finis indépendante conduite par
A. Harral `\cite{Harral}`{=latex} sur une carabine benchrest .22 LR
(l'arme d'« Esten »). En calculant, pour la plage de vitesses
1035--1075 fps, la traînée verticale sur cible avec et sans masse de
bouche, Harral obtient un résultat contre-intuitif : le *meilleur*
groupement vertical est ici obtenu *sans* tuner ($0{,}091$ pouce, soit
$\approx 2{,}3$ mm), l'ajout d'une masse le *dégradant* monotonement ---
$0{,}122$ pouce ($\approx 3{,}1$ mm) avec 4,9 oz ($\approx 139$ g),
$0{,}183$ pouce ($\approx 4{,}6$ mm) avec 16 oz ($\approx 454$ g).
L'interprétation est cohérente avec notre formalisme : ce canon nu place
déjà, par sa géométrie (profil *reverse taper* flexible), la sortie de
balle $t_b$ sur un flanc *ascendant* favorable de $\theta(L,t)$ ;
alourdir la bouche ralentit la cinématique
[\[eq:dwdmt\]](#eq:dwdmt){reference-type="eqref" reference="eq:dwdmt"}
et fait dériver $t_b$ vers un flanc *descendant*, où la combinaison
devient additive (dispersion *aggravée*). On retiendra deux leçons
pratiques : (i) le tuner ne *crée* pas la compensation, il ne fait que
*déplacer* $t_b$ dans le cycle vibratoire --- si le canon est déjà bien
placé, la meilleure position de tuner peut être « aucune masse », et son
rôle se réduit à *réaccorder* après un changement de lot ou de distance
(point 3 et point 8) ; (ii) une masse *légère*, à réglage plus fin, est
préférable à une masse lourde qui risque de « survoler » l'optimum d'un
cran à l'autre. Harral confirme par ailleurs, sur la même étude, le
caractère spécifique à la distance (point 8), un réglage à 50 yd ne
restant pas optimal à 100 yd.

*Réserve sur cette mise en garde.* Tout ce qui précède repose sur une
source *unique et purement numérique*. Kolbe `\cite{KolbeSim}`{=latex}
--- qui, lui, a mesuré --- juge ce travail non confirmé :  His work has
lacked the experimental confirmation needed to verify his computer
modelling, however.  Harral ne publie ni les données de son arme (un
seul chiffre : 10,5 lb), ni ses fréquences propres, ni son
amortissement. Le résultat reste plausible et cohérent avec le
formalisme, mais doit être lu comme une *prédiction de simulation non
validée*, non comme un fait mesuré.

#### 10. À l'étau ou à l'épaule ? La condition d'appui *est* le mécanisme.

La question la plus fréquente en pratique --- faut-il accorder l'arme
serrée dans un étau, pour « éliminer le facteur humain » ? --- appelle
une réponse tranchée : *non*, et pas pour une raison de réalisme, mais
parce qu'un étau rigide *supprime le phénomène même que l'on cherche à
régler*. Le moment excitateur
[\[eq:moment_recul\]](#eq:moment_recul){reference-type="eqref"
reference="eq:moment_recul"} n'existe que parce que l'arme *recule et
pivote autour de son centre de gravité*
(section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"}) ; bloquer rigidement la base annule ce
terme, et il ne subsiste que la flexion élastique du tube, qui ne
produit *aucune* compensation. Le banc de Kolbe lui-même était un étau
--- mais il précise qu'il n'était pas rigide :  The relatively thin base
plate flexed under recoil and allowed the barrel clamp to rotate
backwards, resulting in an upwards vertical muzzle flip.  Un serrage
réellement rigide n'aurait rien montré. Pour le *benchrest*, la question
est close : le tir au sac est, selon Kolbe,  a fair approximation  du
recul libre postulé par le modèle. Pour le *tir épaulé ou couché*, en
revanche, épauler ajoute de la masse effective et contraint la rotation
: puisque l'amplitude varie comme $h_\text{cg}/m_r$
[\[eq:hoffset_phys\]](#eq:hoffset_phys){reference-type="eqref"
reference="eq:hoffset_phys"}, un accord établi en recul libre n'a aucune
raison d'être optimal épaulé. Kolbe reste prudent ( if a small calibre
rifle is gripped tightly or pulled hard into the shoulder then the
recoil dynamics could be affected ) et ne l'a pas mesuré. En l'état des
connaissances, la règle de prudence est donc : *accorder dans la
position de tir*, et re-vérifier l'accord si l'on change de position ou
de tenue.

#### 11. Une recréation infructueuse de l'étude de Harral.

L'analyse du point 9 a été rejouée dans le cadre MEF de ce document ---
poutre d'Euler-Bernoulli à *section variable* reproduisant le contour
*reverse taper* d'Esten, réponse transitoire Newmark-$\beta$, puis la
formule de point d'impact de Harral (projection de bouche $+$ vitesse
verticale $\times$ temps de vol $-$ chute). La recréation *échoue*, et
le diagnostic éclaire les limites du modèle encastré. Trois causes ont
été identifiées, dont deux corrigées.

*(i) La projection de bouche de Harral n'est pas de la vibration, mais
de la flèche statique* (corrigé). Sa page l'indique explicitement :
 Gravity is applied and the stock deforms as well as the barrel sag. 
Ses $-1{,}32''\to-2{,}42''$ décrivent un canon s'affaissant sous le
poids croissant du tuner, avant même le départ du coup. Le script
n'appliquait initialement aucune gravité ; il applique désormais le
poids propre du canon et du tuner et démarre à l'équilibre statique
$\mathbf{U}_0 = \mathbf{K}_a^{-1}\mathbf{F}_\text{grav}$, donnant
$-1{,}13 / -1{,}41 / -1{,}61 / -2{,}02''$ contre
$-1{,}32 / -1{,}72 / -1{,}96 / -2{,}42''$ chez Harral : même tendance et
même ordre de grandeur *sans aucun calage*, l'écart résiduel
correspondant à la crosse, que Harral modélise et que ce script ignore.

*(ii) La calibration comparait une amplitude dynamique à un nombre
statique* (corrigé). Caler le pic de l'oscillation sur
$\approx 1{,}5''$, c'est-à-dire sur la flèche *statique* de Harral,
gonflait l'amplitude d'environ un ordre de grandeur. La flèche statique
étant désormais produite par la gravité, ce calage a disparu --- mais il
faut en tirer la conséquence : *plus rien, dans les données publiées par
Harral, ne contraint l'amplitude dynamique*, devenue un paramètre libre
assumé.

*(iii) Les conditions aux limites décrivent un autre système* (cause
décisive, non résolue). Harral modélise le fusil entier, libre de
reculer et de tourner :  The stock contacts the simulated sandbag rests
with zero friction in the calculation. The rests are fixed in space.  Il
s'agit d'un *appui unilatéral sans frottement* --- ni encastrement, ni
arme flottante. Le modèle encastré supprime au contraire toute rotation
d'ensemble, c'est-à-dire précisément le mécanisme dont procède la
compensation positive (point 10). Il ne subsiste que la flexion
élastique : le fondamental à 35 Hz est hors-jeu et l'angle de bouche
oscille à $\sim 400$ Hz, de sorte que $t_b$ tombe sur une pente raide de
cette oscillation rapide. La valeur qui s'y lit n'est pas une
compensation mais un échantillonnage à un instant arbitraire, et la
sortie ne peut être décalée pour rattraper la phase : à 315 m/s sur
63 cm, le plancher absolu est de 2,0 ms.

Ajuster l'amplitude ne corrige rien, comme l'a démontré l'ajout de la
gravité. Avant correction, la dispersion calculée *décroissait* quand la
bouche s'alourdissait ($0{,}148''$ nu $\to 0{,}085''$ à 16 oz) là où
Harral la donne *croissante* ($0{,}091'' \to 0{,}183''$) : la conclusion
physique opposée. Une fois l'amplitude ramenée à une valeur réaliste et
la balistique interne corrigée (profil « burnout » alors en vigueur,
$t_b = 2{,}69$ ms ; la conclusion est insensible au passage ultérieur à
la balistique couplée), l'inversion disparaît et la dispersion se
resserre autour de la valeur *non compensée* ---
$0{,}159 / 0{,}168 / 0{,}170 / 0{,}169''$ pour les quatre masses, toutes
voisines de $0{,}173''$, sans trace de la structure de Harral. Le
système étant linéaire, ce résultat était prévisible : ce qui manque
n'est pas un facteur d'échelle mais la *rotation de corps rigide* du
fusil au recul. Il s'agit donc d'une lacune de modélisation, non d'une
erreur d'implémentation --- lacune levée depuis par le modèle du fusil
libre (section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"}).

*Précisions de méthode.* La ligne « bouche rigide » ($0{,}173''$)
retrouvée au centième près ne constitue pas une validation : elle se
calcule en soustrayant deux valeurs de chute que Harral publie lui-même,
sans qu'aucune simulation n'intervienne. Son analyse modale ne peut pas
davantage être reproduite, car *il ne publie aucune fréquence propre*.
Enfin, un piège attend toute reprise de l'exercice : chez Harral,
tableau et graphiques n'ont pas la même référence ---  The sag due to
gravity was in the calculations, but subtracted out for the chart.  La
flèche statique est retirée des *courbes*, non de la colonne *proj* du
tableau.

#### 12. Une excitation supposée identique à chaque coup.

Le modèle applique coup après coup *exactement* le même moment de recul
: une même cartouche y produit une même vibration, donc un même angle de
bouche à la sortie. L'hypothèse est commode --- elle autorise à parler
d'*un* instant de sortie et d'*un* réglage optimal --- mais elle est
fausse, et l'écart a été mesuré. Vaughn `\cite{Vaughn}`{=latex} a
instrumenté l'anneau de culasse à jauges de contrainte : sur une
.270 Win, le moment crête vaut nominalement 450 in-lb mais *varie de 300
à 600 in-lb d'un coup à l'autre avec le même lot*, soit
$\sim \pm 30\,\%$, l'instant du pic se déplaçant lui aussi. Il en
attribue l'essentiel aux variations de poussée de culasse et aux
asymétries du boîtier. Sur son arme non modifiée, cette *variabilité*
--- et non la vibration moyenne --- produit à elle seule
$\sim 0{,}8$ pouce ($\sim 20$ mm) de dispersion à 100 yards. Trois
conséquences pour ce document : un tuner accordé sur le comportement
*moyen* subit malgré tout cet étalement, qui constitue un *plancher* au
même titre que la dispersion propre de la munition ; la fenêtre
d'optimalité étroite de la
section [5](#sec:cinematique){reference-type="ref"
reference="sec:cinematique"} est en réalité *brouillée*, $t_b$ et
l'amplitude ne se répétant pas à l'identique ; enfin le moment de recul
n'est pas la seule source --- Vaughn en identifie *trois* (recul sur le
tenon, poussée de culasse sur des tenons inégalement engagés, asymétrie
du boîtier) là où
[\[eq:moment_recul\]](#eq:moment_recul){reference-type="eqref"
reference="eq:moment_recul"} n'en retient qu'une, et supprimer la seule
composante de recul *n'annule pas* le moment mais révèle une composante
inverse. Ces chiffres portent sur une carabine centerfire de chasse :
leur ordre de grandeur ne se transpose pas à la .22 LR de match, mais le
mécanisme, lui, se transpose.

#### Synthèse des statuts.

Les éléments réunis dans ce document sont de nature inégale et gagnent à
être distingués : *mesuré* --- le principe de compensation positive et
le critère de 6,0 MOA/ms (Kolbe, deux méthodes indépendantes
concordantes) ; *calculé mais non validé* --- l'étude de Harral, d'où
procède la mise en garde du point 9, et le rôle des modes 3 et 4 dans
l'accord, qui dépend d'un amortissement non mesuré (point 5) ; *en
échec* --- la recréation ci-dessus, faute de rotation d'ensemble ; *hors
modèle* --- la vibration horizontale (point 7), l'excitation rimfire
au-delà du seul moment de recul (point 6), la variabilité de cette
excitation d'un coup à l'autre, mesurée à $\pm 30\,\%$ (point 12), et le
cisaillement de la poutre, que la théorie d'Euler--Bernoulli néglige
(section [3](#sec:math){reference-type="ref" reference="sec:math"}).

# Cas de l'arme à air précomprimée (PCP) {#sec:pcp}

Les fabricants d'armes à air haut de gamme proposent des *harmonic
tuners* de bouche. Ces dispositifs ont un effet, mais par un mécanisme
distinct de celui développé dans ce document, et la distinction mérite
d'être posée précisément car deux écoles d'accord coexistent.

#### La compensation positive est largement hors-jeu.

Tout le formalisme précédent repose sur le *recul* : c'est lui qui fait
pivoter l'arme autour de son centre de gravité et imprime le moment
excitateur
[\[eq:moment_recul\]](#eq:moment_recul){reference-type="eqref"
reference="eq:moment_recul"}. Or un PCP est quasi sans recul, certains
modèles étant même conçus *recoilless*. Le terme d'excitation dominant
s'effondre donc, et rien ne garantit plus que la bouche monte au taux
requis par [\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
reference="eq:dthetaopt"} : ce taux procédait précisément de la rotation
de recul.

#### Le mécanisme opérant est celui de la « bouche stationnaire ».

::: center
  École                         Condition à la sortie                      Effet                 Exige le recul
  ----------------------- --------------------------------- ----------------------------------- ----------------
  Compensation positive    $\dot\theta$ maximale, positive   masque la dispersion de vitesse ;        oui
  (Kolbe, ce document)            (bouche montante)              spécifique à la distance       
  Bouche stationnaire          $\dot\theta \approx 0$        rend l'angle de sortie insensible        non
  (nœud)                      (point de rebroussement)             à la gigue sur $t_b$         
:::

La seconde condition ne dépend pas de la source d'excitation. Or le
canon d'un PCP vibre malgré l'absence de recul, par la frappe du marteau
sur la soupape, le souffle d'air et le passage du plomb (frottement,
gravure, effet de charge mobile) --- ce dernier terme figurant déjà dans
le modèle. Un poids de bouche décale les fréquences modales et déplace
$t_b$ dans ce cycle de *whip*.

À un extremum de $\theta$ on annule $\dot\theta$ mais non $\ddot\theta$
: la dispersion résiduelle y est du *second ordre* en $\Delta t$,
variant comme $\tfrac{1}{2}\ddot\theta\,\Delta t^2$. Elle est donc
minimisée, non annulée --- différence de fond avec la compensation
positive, qui *utilise* le terme du premier ordre $\dot\theta\,\Delta t$
pour annuler la chute balistique là où la bouche stationnaire
l'*élimine*. Deux confusions sont à écarter : viser un maximum de
$\dot\theta$ (cible de la compensation positive, qui exige le recul) au
lieu de $\dot\theta \approx 0$ ; et viser un extremum du *déplacement*
$y(t)$ plutôt que de l'*angle* $\theta(t)$, alors que Kolbe a mesuré que
la vitesse de translation de la bouche contribue négligeablement à la
dispersion. Dans le transitoire réel, $\theta$ et $y$ culminent à des
instants différents.

#### Structure d'un simulateur.

Contre-intuitivement, le PCP *éloigne* du schéma « fusil libre » de
Harral. Ce schéma élaboré (recul libre, appuis unilatéraux, degrés de
liberté de corps rigide) n'a qu'un objet : capturer la rotation
d'ensemble entraînée par le recul. Ce terme étant négligeable sur un
PCP, la lacune de l'encastrement devient sans effet : l'ossature
encastrée est même plus conforme à ses propres hypothèses pour un PCP
que pour la .22 LR pour laquelle elle a été écrite. L'essentiel du
travail porte donc sur l'*excitation* : retirer le moment de recul,
ajouter une impulsion marteau/soupape ainsi qu'une charge mobile
réaliste, et viser $\dot\theta(L,t_b) \approx 0$.

#### Résultats.

Cette structure est implémentée dans `pcp_tuner.jl`. Elle exploite une
propriété qui rend le calcul possible malgré l'excitation inconnue : le
système étant linéaire, la *position* des sweet spots ($\dot\theta = 0$)
ne dépend que de la réponse unitaire --- modes propres et temps de
sortie ---, non de l'amplitude de l'excitation. On peut donc prédire *à
quel réglage* la bouche devient stationnaire sans mesurer la frappe du
marteau ; seule la *profondeur* du gain reste hors de portée.

Le calcul corrige une idée reçue : on se représente volontiers un «
peigne » de sweet spots rapprochés. Le *whip* oscille certes vite dans
le temps ($\sim 250$--700 Hz), mais sa fréquence ne se décale que de
$\sim 20\,\%$ quand on charge le tuner de 100 g, de sorte que la phase à
$t_b$ ne balaie qu'une fraction de cycle. Sur un canon .22 airgun
représentatif, $\dot\theta(t_b)$ ne croise zéro qu'une fois dans la
plage réaliste. Comme en .22 LR
(section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}), le réglage effectif est la *position* : à
masse fixe, $\dot\theta(t_b)$ traverse zéro à un porte-à-faux précis ---
vers 63 mm pour 70 g, avec un optimum large ($\sim 18$ mm). La masse
déplace ce sweet spot le long de la course suivant une courbe d'accord
régulière (89 mm à 40 g, 63 mm à 70 g, 44 mm à 100 g) : plus le poids
est lourd, plus le sweet spot se rapproche de la bouche.

![Courbe d'accord d'un tuner PCP .22 : porte-à-faux du sweet spot
(bouche stationnaire, $\dot\theta = 0$) en fonction de la masse fixée.
Ces valeurs sont propres au canon simulé ; c'est la *forme* de la
relation qui est robuste, non les chiffres au
millimètre.](plot_pcp_courbe_accord.png){#fig:pcp_accord
width="0.85\\linewidth"}

#### Réserves.

La variable dominante de précision d'un PCP est ailleurs : régularité du
régulateur et appariement plomb/vitesse. Un tuner ne rattrape ni un
régulateur mal réglé, ni de mauvais plombs, et sur un PCP bien régulé il
reste peu de dispersion de vitesse à masquer. Beaucoup de gains
attribués au tuner viennent par ailleurs d'un changement de plomb testé
simultanément --- même piège méthodologique qu'en .22 LR. Enfin, la
profondeur du bénéfice dépend de l'amplitude d'excitation, non mesurée :
le modèle donne le *où*, non le *combien*.

# Bibliographie {#bibliographie .unnumbered}

::: thebibliography
9

S. S. Rao, *Mechanical Vibrations*, Pearson, 2017.

L. Meirovitch, *Elements of Vibration Analysis*, McGraw-Hill, 1986.

K.-J. Bathe, *Finite Element Procedures*, 2nd ed., Prentice Hall, 2014.

D. Carlucci and S. Jacobson, *Ballistics: Theory and Design of Guns and
Ammunition*, 3rd ed., CRC Press, 2018.

H. R. Vaughn, *Rifle Accuracy Facts*, Precision Shooting Inc., 1998. ---
Seule source mesurant l'*excitation* elle-même (jauges de contrainte à
l'anneau de culasse, accéléromètre à la bouche), en centerfire.

G. Kolbe, *Using barrel vibrations to tune a barrel --- The Vibrations
of a Barrel Tuned for Positive Compensation*, Border Barrels, 2015.

G. Kolbe, *The Vibrations of a Barrel Tuned for Positive Compensation*
(article en ligne, mise à jour du 18 novembre 2015),\
<http://www.geoffrey-kolbe.com/articles/rimfire_accuracy/tuning_a_barrel.htm>.

G. Kolbe, *Barrel Vibrations Simulator* (modèle « lumped parameter » par
éléments finis et notes de modélisation, en ligne, consulté en juin
2026),\
<http://www.geoffrey-kolbe.com/articles/rimfire_accuracy/barrel_vibrations.htm>.

A. Mallock, *Vibrations of Rifle Barrels*, Proceedings of the Royal
Society, Vol. 68, p. 327, 1901.\
<https://www.tireur.org/articles/Mall01.pdf>.

C. Audette, méthode dite du *ladder* (un coup par charge, lu sur cible à
longue distance), exposée dans *Precision Shooting Magazine*.

D. Newberry, *The Optimal Charge Weight (OCW) Method* --- groupes de
trois coups par incréments de charge, à distinguer du *ladder*
d'Audette.

A. Harral, *Al's 22LR --- Barrel Tuner Analysis* (étude par éléments
finis d'un tuner de bouche sur carabine benchrest .22 LR, en ligne,
consulté en juillet 2026),\
<https://varmintal.com/a22lr.htm>.

N. M. Newmark, *A Method of Computation for Structural Dynamics*, ASCE
Journal of the Engineering Mechanics Division, 85(3), pp. 67--94, 1959.
:::
