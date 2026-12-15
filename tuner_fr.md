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
.22 LR de match ($\bar v \approx 318$ m/s, la vitesse retenue dans tout
ce document) tirée à $D = 50$ m, une dispersion de $30$ fps
($\Delta v \approx 9$ m/s) produit ainsi, par le seul temps de vol, une
traînée verticale d'environ $7$ mm --- largement de quoi ruiner un
groupement de match. C'est précisément cette dispersion que la
compensation positive vise à annuler.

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
met à vibrer. La combustion de la poudre, le recul de l'arme, la course
du projectile dans le tube et son frottement contre les rayures excitent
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

Ces deux paramètres n'apparaissent pas dans le réglage du tuner, qui
agit sur le *rythme* des vibrations et non sur leur cause : sur deux
carabines de canon identique mais de montage différent, le tuner trouve
le même nœud, mais la compensation obtenue n'est pas la même. Ils seront
réintroduits formellement à la
section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"} comme le moment d'excitation $M_0(t)$.

## Le principe de la compensation positive

L'idée, avancée dès 1901 par A. Mallock `\cite{Mallock}`{=latex} et
reprise pour le tir moderne par G. Kolbe (Border
Barrels) `\cite{Kolbe}`{=latex}, est d'*exploiter* ces vibrations plutôt
que de les subir. Le *Textbook of Small Arms* britannique de 1929 la
nomme *compensation* et en rapporte un cas observé sur le fusil de
service à Bisley en 1920 `\cite{TSA1929}`{=latex}. Si l'on parvient à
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
terme *tuner*, qui désigne une masse mobile (typiquement 100 à 250
grammes) fixée à la bouche du canon. En vissant ou en dévissant cette
masse, le tireur la rapproche ou l'éloigne de la bouche, ce qui modifie
subtilement la fréquence de vibration du canon. Cela revient à ajuster
le rythme du « diapason » : on rallonge ou raccourcit le temps qu'il
faut à la bouche pour repasser par sa position d'équilibre, afin que cet
instant tombe pile au moment où la balle moyenne sort.

Tout changement de munition ou même de lot demande en principe un
nouveau réglage, puisque la vitesse moyenne --- et donc le temps de
parcours dans le canon --- change. Les tireurs procèdent typiquement par
essais successifs (à la manière du *ladder test*
d'Audette `\cite{Audette}`{=latex}, qui fait varier la charge de poudre)
: on tire plusieurs séries en changeant la position du tuner d'un cran à
chaque fois, et on retient la position pour laquelle les groupements se
resserrent le plus.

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
    modélisation mathématique du canon (poutre de Timoshenko, méthode
    des éléments finis, intégration par Newmark-$\beta$).

-   Section [4](#sec:modale){reference-type="ref"
    reference="sec:modale"} : analyse des fréquences propres et
    sensibilité au tuner.

-   Section [5](#sec:cinematique){reference-type="ref"
    reference="sec:cinematique"} : critère mathématique de la
    compensation positive, distinction nœud / ventre temporel,
    confirmation expérimentale de Kolbe, simulation numérique et accord
    en position.

-   Section [6](#sec:conclusions){reference-type="ref"
    reference="sec:conclusions"} : conclusions pratiques pour le tireur.

-   Section [7](#sec:pcp){reference-type="ref" reference="sec:pcp"} :
    cas de l'arme à air précomprimée, où l'accord relève d'un autre
    mécanisme.

-   Annexe [8](#sec:scripts){reference-type="ref"
    reference="sec:scripts"} : calculs de contrôle qui étayent les
    chiffres du document.

# Notations et conventions {#sec:notations}

On adopte le système d'unités SI
($\text{m}, \text{kg}, \text{s}, \text{Pa}, \text{rad}$). L'axe $x$ est
aligné avec l'âme du canon, orienté de la culasse ($x=0$) vers la bouche
($x=L$). L'axe $y$ est transverse, orienté vers le haut. Sauf mention
contraire, les angles sont en radians ; les conversions usuelles sont
$1\ \text{MOA} = \pi/(180 \times 60)\ \text{rad} \approx 2{,}909 \times 10^{-4}\ \text{rad}$
et $1\ \text{mrad} \approx 3{,}438\ \text{MOA}.$

  Symbole                                           Signification                                                                  Unité
  ------------------------------------------------- ------------------------------------------------------------------------------ ----------------
  *Géométrie et matériau du canon*                                                                                                 
  $L$                                               Longueur du canon                                                              m
  $D_\text{ext}, D_\text{int}$                      Diamètres extérieur (profil) et intérieur (âme)                                m
  $A$                                               Aire de section transverse $\tfrac{\pi}{4}(D_\text{ext}^2 - D_\text{int}^2)$   m$^2$
  $I$                                               Moment quadratique $\tfrac{\pi}{64}(D_\text{ext}^4 - D_\text{int}^4)$          m$^4$
  $E$                                               Module d'Young (acier $\approx 200$ GPa)                                       Pa
  $\nu$                                             Coefficient de Poisson (acier $\approx 0{,}3$)                                 ---
  $G$                                               Module de cisaillement $E/(2(1+\nu))$ (acier $\approx 77$ GPa)                 Pa
  $\kappa$                                          Coefficient de cisaillement de la section (canon : $0{,}783$)                  ---
  $\rho$                                            Masse volumique (acier $\approx 7850$ kg/m$^3$)                                kg/m$^3$
  $EI$                                              Rigidité en flexion                                                            N$\cdot$m$^2$
  $\kappa G A$                                      Rigidité en cisaillement                                                       N
  $\rho A$                                          Masse linéique                                                                 kg/m
  $\rho I$                                          Inertie de rotation linéique de la section                                     kg$\cdot$m
  *Cinématique de la poutre*                                                                                                       
  $y(x,t)$                                          Déflexion transverse au point $x$ et à l'instant $t$                           m
  $\theta \equiv \psi(x,t)$                         Rotation de section ($\partial y/\partial x$ en Euler--Bernoulli seulement)    rad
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
  $\Phi$                                            Paramètre de cisaillement $12EI/(\kappa G A L_e^2)$ de l'élément               ---
  $[K], [M], [C]$                                   Matrices globales de raideur, masse, amortissement                             ---
  $\{u(t)\}$                                        Vecteur des d.d.l. nodaux (translations + rotations)                           ---
  $\Delta t$                                        Pas de temps d'intégration Newmark-$\beta$                                     s
  $\gamma, \beta$                                   Paramètres du schéma de Newmark                                                ---
  $h_\text{offset}$                                 Bras de levier du moment de recul à la culasse (excitation)                    m

# Développement Mathématique {#sec:math}

## Modèle continu : poutre de Timoshenko

On modélise le canon comme une poutre encastrée à la culasse ($x=0$) et
libre à la bouche ($x=L$), de section $A(x)$ et de moment quadratique
$I(x)$ (admis constants par morceaux ; les profils *bull*, *sporter* et
coniques se traitent par variation par élément). La poutre de
Timoshenko `\cite{Timoshenko}`{=latex} décrit chaque section par deux
champs : la déflexion transversale $y(x,t)$ et la rotation de la section
droite $\psi(x,t)$, qui diffère de la pente $\partial y/\partial x$ du
glissement $\gamma_s = \partial y/\partial x - \psi$. L'effort tranchant
vaut $T = \kappa G A\,\gamma_s$ et le moment fléchissant
$M = EI\,\partial\psi/\partial x$ ; les petites oscillations obéissent
aux deux équations $$\label{eq:timo}
        \begin{aligned}
            \rho A \,\frac{\partial^2 y}{\partial t^2} \;-\; \frac{\partial}{\partial x}\!\left[\kappa G A\left(\frac{\partial y}{\partial x} - \psi\right)\right] &= q(x,t),\\
            \rho I \,\frac{\partial^2 \psi}{\partial t^2} \;-\; \frac{\partial}{\partial x}\!\left(EI\,\frac{\partial \psi}{\partial x}\right) \;-\; \kappa G A\left(\frac{\partial y}{\partial x} - \psi\right) &= \mu(x,t),
        \end{aligned}$$ où $q(x,t)$ représente le chargement transverse
linéique et $\mu(x,t)$ un couple linéique, $\rho I$ l'inertie de
rotation de la section, $G = E/(2(1+\nu))$ le module de cisaillement et
$\kappa$ le coefficient de cisaillement, qui tient compte de la
répartition non uniforme du cisaillement sur la section. Pour un tube
épais, la formule de Cowper `\cite{Cowper}`{=latex} donne
$$\kappa \;=\; \frac{6(1+\nu)(1+r^2)^2}{(7+6\nu)(1+r^2)^2 + (20+12\nu)\,r^2}, \qquad r = \frac{D_\text{int}}{D_\text{ext}},$$
soit $\kappa = 0{,}783$ pour le canon de référence ($r = 0{,}233$,
$\nu = 0{,}3$). Les conditions aux limites sont :
$$y(0,t) = 0,\qquad \psi(0,t) = 0,\qquad EI\,\frac{\partial \psi}{\partial x}\bigg|_{x=L}\!\! = M_t,\qquad \kappa G A\left(\frac{\partial y}{\partial x} - \psi\right)\bigg|_{x=L}\!\! = F_t,$$
où $M_t$ et $F_t$ représentent respectivement le moment et la force
appliqués par le tuner (incluant ses effets inertiels). Si l'on néglige
le cisaillement ($\kappa G A \to \infty$, donc
$\psi = \partial y/\partial x$) et l'inertie de rotation
($\rho I \to 0$), les deux équations se réduisent à celle
d'Euler--Bernoulli : $$\label{eq:EB}
        \rho A \,\frac{\partial^2 y}{\partial t^2} \;+\; \frac{\partial^2}{\partial x^2}\!\left(EI \,\frac{\partial^2 y}{\partial x^2}\right) \;=\; q(x,t).$$

La poutre de Timoshenko est celle du simulateur. La poutre
d'Euler--Bernoulli [\[eq:EB\]](#eq:EB){reference-type="eqref"
reference="eq:EB"}, dont les sections planes restent normales à la fibre
neutre, reste raisonnable pour les premiers modes tant que
$L/D_\text{ext} \gtrsim 20$ (ici $27{,}5$), mais elle l'est moins pour
les modes 3 et 4, qui portent l'accord
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}) et dont la demi-longueur d'onde ne fait
plus que quelques diamètres. Un calcul de contrôle
(annexe [8](#sec:scripts){reference-type="ref" reference="sec:scripts"})
chiffre l'écart : la poutre de Timoshenko abaisse de $0{,}9$ à
$1{,}4\,\%$ la fréquence du mode 3, de $1{,}7$ à $2{,}5\,\%$ celle du
mode 4 et de $2{,}6$ à $3{,}9\,\%$ celle du mode 5. C'est peu en
fréquence, mais la balle voit le mode 4 accomplir plus de deux cycles et
demi avant de sortir : avec la poutre d'Euler--Bernoulli, le décalage de
phase qui en résulterait placerait l'optimum du balayage en porte-à-faux
une quinzaine de millimètres plus loin de la bouche ($115$ au lieu de
$100$ mm à 100 g, $65$ au lieu de $50$ mm à 200 g), et le nœud une
dizaine (section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}). Le même contrôle confronte le modèle à une
référence indépendante (400 éléments linéaires, 40 modes) : leurs
balayages diffèrent de moins de $0{,}04$ MOA/ms ; quand $\kappa$ varie
de $0{,}6$ à $0{,}9$, l'optimum ne bouge que de 5 mm. L'angle de bouche
$\theta(L,t)$ est lu sur la rotation de section $\psi(L,t)$ : le tuner,
serré sur la bouche, tourne avec elle. La balle, elle, sort selon l'axe
de l'âme, de pente $\partial y/\partial x$ ; lire cette pente plutôt que
$\psi$ change $\dot\theta(L,t_b)$ de moins de $0{,}06$ MOA/ms sur les
balayages.

<figure id="fig:schema_canon">

<figcaption>Modèle du canon : poutre de Timoshenko encastrée à la
culasse (<span class="math inline"><em>x</em> = 0</span>), libre à la
bouche (<span class="math inline"><em>x</em> = <em>L</em></span>),
portant à son extrémité une masse et son inertie de rotation <span
class="math inline">(<em>m</em><sub><em>t</em></sub>,<em>J</em><sub><em>t</em></sub>)</span>
représentant le tuner, déportée d’une distance <span
class="math inline"><em>d</em></span> dans le réglage en position
(section <a href="#sec:position" data-reference-type="ref"
data-reference="sec:position">5.6</a>). La courbe pointillée illustre
une déflexion transverse <span
class="math inline"><em>y</em>(<em>x</em>,<em>t</em>)</span>.</figcaption>
</figure>

## Discrétisation par éléments finis

On cherche une solution faible de
[\[eq:timo\]](#eq:timo){reference-type="eqref" reference="eq:timo"}. En
multipliant les deux équations par des fonctions test $w(x)$ et
$\chi(x)$ vérifiant les conditions essentielles et en intégrant par
parties sur $[0,L]$, on obtient la *formulation variationnelle* :
$$\label{eq:weak}
        \begin{split}
            &\int_0^L \!\big(\rho A \,\ddot y\, w + \rho I\,\ddot\psi\,\chi\big)\,\mathrm{d}x \;+\; \int_0^L \!\big[EI\, \psi'\chi' + \kappa G A\,(y' - \psi)(w' - \chi)\big]\,\mathrm{d}x \\
            &\qquad =\; \int_0^L \!\big(q\,w + \mu\,\chi\big)\,\mathrm{d}x \;+\; [\text{termes de bord}].
        \end{split}$$

Le canon est partitionné en $N$ éléments de longueur $L_e$. Chaque nœud
porte deux degrés de liberté : la déflexion $y$ et la rotation de
section $\psi$, notée $\theta$ dans la suite. Interpoler $y$ et $\psi$
indépendamment, par des polynômes de même degré, rend l'élément trop
raide dès qu'il est court devant le diamètre (*verrouillage en
cisaillement*). On emploie donc l'élément à *interpolation
interdépendante* de Przemieniecki `\cite{Przemieniecki}`{=latex} et de
Friedman et Kosmatka `\cite{FriedmanKosmatka}`{=latex} : $y$ y est
cubique et $\psi$ quadratique, liés de sorte que l'élément rende
exactement la statique d'une poutre de Timoshenko sans charge répartie,
à tout élancement. Il dépend du paramètre de cisaillement
$$\Phi \;=\; \frac{12\,EI}{\kappa G A\,L_e^2},$$ qui vaut $1{,}388$ pour
le canon de référence à 20 éléments ($L_e = 33$ mm, à peine un diamètre
et demi) ; sur la longueur entière du canon, il ne vaudrait que
$0{,}0035$ : c'est à l'échelle des modes élevés, non du fondamental, que
le cisaillement compte. En notant $\bar\xi = \xi/L_e$, où
$\xi \in [0,L_e]$ est la coordonnée locale, et
$\mathbf{u}_e = (y_1, \theta_1, y_2, \theta_2)^\top$ les degrés de
liberté de l'élément, $$\begin{aligned}
        y_e &= \tfrac{1}{1+\Phi}\Big[\big(1 + \Phi - \Phi\bar\xi - 3\bar\xi^2 + 2\bar\xi^3\big)\,y_1 + \big(\Phi\bar\xi + 3\bar\xi^2 - 2\bar\xi^3\big)\,y_2 \\
        &\qquad + L_e\big((1+\tfrac{\Phi}{2})\bar\xi - (2+\tfrac{\Phi}{2})\bar\xi^2 + \bar\xi^3\big)\,\theta_1 \\
        &\qquad + L_e\big(-\tfrac{\Phi}{2}\bar\xi - (1-\tfrac{\Phi}{2})\bar\xi^2 + \bar\xi^3\big)\,\theta_2\Big] \;=\; \mathbf{N}_y\,\mathbf{u}_e,\\
        \psi_e &= \tfrac{1}{1+\Phi}\Big[\tfrac{6(\bar\xi^2-\bar\xi)}{L_e}\,(y_1 - y_2) + \big(1 + \Phi - (4+\Phi)\bar\xi + 3\bar\xi^2\big)\,\theta_1 \\
        &\qquad + \big(3\bar\xi^2 - (2-\Phi)\bar\xi\big)\,\theta_2\Big] \;=\; \mathbf{N}_\psi\,\mathbf{u}_e.
    
\end{aligned}$$ En reportant ces interpolations dans
[\[eq:weak\]](#eq:weak){reference-type="eqref" reference="eq:weak"}, on
obtient en forme fermée la matrice de raideur élémentaire
$$^e \;=\; \frac{EI}{(1+\Phi)\,L_e^3}
        \begin{bmatrix}
            12     & 6L_e            & -12    & 6L_e            \\
            6L_e   & (4+\Phi)L_e^2   & -6L_e  & (2-\Phi)L_e^2   \\
            -12    & -6L_e           & 12     & -6L_e           \\
            6L_e   & (2-\Phi)L_e^2   & -6L_e  & (4+\Phi)L_e^2
        \end{bmatrix}$$ et la matrice de masse cohérente, somme des
inerties de translation et de rotation,
$$^e \;=\; \frac{\rho A L_e}{(1+\Phi)^2}
        \begin{bmatrix}
            m_1  & m_2  & m_3  & m_4  \\
            m_2  & m_5  & -m_4 & m_6  \\
            m_3  & -m_4 & m_1  & -m_2 \\
            m_4  & m_6  & -m_2 & m_5
        \end{bmatrix}
        \;+\; \frac{\rho I}{(1+\Phi)^2\,L_e}
        \begin{bmatrix}
            r_1  & r_2  & -r_1 & r_2  \\
            r_2  & r_3  & -r_2 & r_4  \\
            -r_1 & -r_2 & r_1  & -r_2 \\
            r_2  & r_4  & -r_2 & r_3
        \end{bmatrix},$$ avec $$\begin{aligned}
        m_1 &= \tfrac{13}{35} + \tfrac{7}{10}\Phi + \tfrac{1}{3}\Phi^2, & m_2 &= \big(\tfrac{11}{210} + \tfrac{11}{120}\Phi + \tfrac{1}{24}\Phi^2\big)L_e, \\
        m_3 &= \tfrac{9}{70} + \tfrac{3}{10}\Phi + \tfrac{1}{6}\Phi^2, & m_4 &= -\big(\tfrac{13}{420} + \tfrac{3}{40}\Phi + \tfrac{1}{24}\Phi^2\big)L_e, \\
        m_5 &= \big(\tfrac{1}{105} + \tfrac{1}{60}\Phi + \tfrac{1}{120}\Phi^2\big)L_e^2, & m_6 &= -\big(\tfrac{1}{140} + \tfrac{1}{60}\Phi + \tfrac{1}{120}\Phi^2\big)L_e^2, \\
        r_1 &= \tfrac{6}{5}, & r_2 &= \big(\tfrac{1}{10} - \tfrac{1}{2}\Phi\big)L_e, \\
        r_3 &= \big(\tfrac{2}{15} + \tfrac{1}{6}\Phi + \tfrac{1}{3}\Phi^2\big)L_e^2, & r_4 &= \big(-\tfrac{1}{30} - \tfrac{1}{6}\Phi + \tfrac{1}{6}\Phi^2\big)L_e^2.
    
\end{aligned}$$ Le calcul de contrôle
(annexe [8](#sec:scripts){reference-type="ref" reference="sec:scripts"})
retrouve ces formes fermées en intégrant les fonctions de forme (écart
relatif de $5 \times 10^{-12}$ sur la raideur, $2 \times 10^{-16}$ sur
la masse).

À $\Phi = 0$ et $\rho I = 0$, l'élément redevient exactement celui
d'Euler--Bernoulli : $\psi$ se confond avec la pente $y'$ et
$\mathbf{N}_y$ avec les **fonctions de forme d'Hermite cubiques**
$$\begin{aligned}
        N_1(\xi) &= 1 - 3\bar\xi^2 + 2\bar\xi^3, & N_2(\xi) &= L_e\,(\bar\xi - 2\bar\xi^2 + \bar\xi^3), \\
        N_3(\xi) &= 3\bar\xi^2 - 2\bar\xi^3, & N_4(\xi) &= L_e\,(-\bar\xi^2 + \bar\xi^3),
    
\end{aligned}$$ qui garantissent la continuité $\mathcal{C}^1$ exigée
par l'opérateur biharmonique de
[\[eq:EB\]](#eq:EB){reference-type="eqref" reference="eq:EB"}. Raideur
et masse deviennent alors $$^e_{\Phi=0} \;=\; \frac{EI}{L_e^3}
        \begin{bmatrix}
            12     & 6L_e   & -12    & 6L_e   \\
            6L_e   & 4L_e^2 & -6L_e  & 2L_e^2 \\
            -12    & -6L_e  & 12     & -6L_e  \\
            6L_e   & 2L_e^2 & -6L_e  & 4L_e^2
        \end{bmatrix},$$ $$^e_{\Phi=0} \;=\; \frac{\rho A L_e}{420}
        \begin{bmatrix}
            156    & 22L_e  & 54     & -13L_e \\
            22L_e  & 4L_e^2 & 13L_e  & -3L_e^2 \\
            54     & 13L_e  & 156    & -22L_e \\
            -13L_e & -3L_e^2 & -22L_e & 4L_e^2
        \end{bmatrix}.$$ C'est ce cas limite que rétablit le calcul de
contrôle pour comparer les deux théories
(annexe [8](#sec:scripts){reference-type="ref"
reference="sec:scripts"}).

Le vecteur de chargement nodal s'obtient par
$\mathbf{f}_e = \int_0^{L_e} q\,\mathbf{N}_y^{\!\top}\,\mathrm{d}\xi$ :
une force ponctuelle $F$ appliquée en $\xi_0$ se répartit en
$\mathbf{N}_y(\xi_0)^{\!\top} F$, un couple ponctuel $C$ en
$\mathbf{N}_\psi(\xi_0)^{\!\top} C$, puisqu'un couple travaille sur la
rotation de la section. Une charge uniforme donne le même vecteur nodal
que sous Euler--Bernoulli,
$q L_e\,(\tfrac12,\ \tfrac{L_e}{12},\ \tfrac12,\ -\tfrac{L_e}{12})^\top$.

## Assemblage, conditions aux limites et intégration du tuner {#sec:assemblage}

Les matrices globales $[K]$ et $[M]$ de taille $2(N+1) \times 2(N+1)$
sont assemblées par sommation des contributions élémentaires sur les
degrés de liberté partagés. L'encastrement à la culasse impose
$y(0,t)=0$ et $\theta(0,t)=0$ : on supprime les deux premières lignes et
colonnes du système, ce qui définit les sous-matrices actives $[K]_a$ et
$[M]_a$.

Le tuner monté à la bouche (dernier nœud, d'indice $N+1$) ajoute sa
masse $m_t$ au degré de liberté de translation et son moment d'inertie
$J_t$ (autour de l'axe perpendiculaire à l'axe du canon, dans le plan de
vibration) au degré de rotation : $$_a \;\longleftarrow\; [M]_a \;+\;
        \underbrace{\begin{bmatrix}
                & \mathbf{0} & \\[2pt]
                \mathbf{0} & m_t & 0 \\[2pt]
                & 0 & J_t
        \end{bmatrix}}_{\text{aux d.d.l. de la bouche}}.$$ Le simulateur
représente le tuner par un tube d'acier à paroi mince, de 40 mm de
diamètre et 1,25 mm d'épaisseur, dont la longueur $\ell_t$ découle de la
masse installée. Pour des rayons extérieur et intérieur $R_e$ et $R_i$,
son moment d'inertie autour de l'axe transverse passant par son centre
de gravité vaut $J_t = m_t\,\big(3(R_e^2 + R_i^2) + \ell_t^2\big)/12$,
soit un rayon de giration de $2{,}8$ cm à 100 g et de $5{,}0$ cm à
200 g. Déporté d'une distance $d$ devant la bouche, le tuner ajoute en
outre un terme $m_t d^2$ (théorème d'Huygens) et un couplage
masse--rotation $m_t d$ : c'est ce porte-à-faux qui sert de variable de
réglage (section [5.6](#sec:position){reference-type="ref"
reference="sec:position"},
équation [\[eq:masse_deportee\]](#eq:masse_deportee){reference-type="eqref"
reference="eq:masse_deportee"}).

## Modélisation de l'excitation dynamique {#sec:excitation}

L'excitation $\{F(t)\}$ regroupe plusieurs contributions hétérogènes en
amplitude et en bande spectrale :

#### (a) Pression des gaz et recul.

La pression $p(t)$ dans la chambre engendre une force longitudinale
$p(t)\,A_\text{bore}$ sur la culasse. Comme la ligne de l'âme ne passe
pas par le centre de gravité de l'arme, cette force induit un moment
transverse $M_0(t)$ à la base du canon. Appliqué au nœud d'encastrement
même, un couple ne ferait rien ; le modèle l'applique à l'abscisse fixe
$x_M = L/20$, réparti sur les nœuds par les fonctions de forme de la
rotation $\mathbf{N}_\psi$, si bien que la réponse converge quand on
raffine le maillage : pour un tuner de 200 g sans porte-à-faux,
$\dot\theta(L,t_b)$ vaut $+2{,}34$, $+2{,}53$, $+2{,}56$ et
$+2{,}57$ MOA/ms à 10, 20, 40 et 80 éléments, alors qu'un couple
appliqué au premier nœud libre, à $L/N$ de la culasse, donnerait une
réponse variant presque en $1/N$. Ce point d'application fait partie de
l'excitation effective, comme $h_\text{offset}$ : ce n'est pas une cote
de l'arme. La pression n'est pas un profil imposé : elle découle de la
balistique intérieure couplée du paragraphe (d). Elle culmine à
$\sim 99$ MPa, $0{,}135$ ms après le début de la combustion, quand la
balle n'a parcouru que $2{,}6$ mm, et sa largeur à mi-hauteur est de
$0{,}2$ ms.

Ce moment ne doit rien à une asymétrie de tenue : il existe même pour
une arme tenue idéalement, parce que la *ligne de l'âme est décalée du
centre de gravité* de l'arme. Suivant la modélisation de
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
simulateur de Kolbe, non une mesure), et dont la
section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"} confronte la valeur à la mesure
d'excitation de Vaughn `\cite{Vaughn}`{=latex}. Au lieu de recalibrer
pour chaque arme, on *prédit* alors la dépendance à deux grandeurs
mesurables sur l'arme réelle --- le poids total $m_r$ (aisé à peser) et
la distance $h_\text{cg}$ de l'âme au centre de gravité (plus délicate,
déterminée par équilibrage) : monter le même canon sur une arme plus
légère, ou dont l'âme est plus haut placée au-dessus du centre de
gravité, amplifie les vibrations. Comme $h_\text{offset}$ ne fait que
multiplier la réponse, le nœud ($\theta(t_b)=0$) reste au même réglage
du tuner (à 200 g, 78,5 mm pour $h_\text{offset}$ multiplié par 0,8, 1
ou 1,25) : c'est la compensation obtenue, $\dot\theta(t_b)$ au nœud, qui
change dans le même rapport.

#### (a$'$) Conditions aux limites : encastrement *vs* action souple.

Le modèle ci-dessus suppose un encastrement parfait à la culasse
($y(0)=0,\ \theta(0)=0$). C'est une idéalisation.
Kolbe `\cite{KolbeSim}`{=latex} ne bloque pas la base : il représente la
souplesse de la boîte de culasse par un tronçon de poutre ajouté à
l'arrière (100 mm de long, 38 mm de diamètre, alésage de 25,4 mm) et
laisse l'ensemble reculer librement, hypothèse qu'il juge bien approchée
par un tir au sac et mise en défaut si l'arme est fermement tenue ou
épaulée. L'encastrement rigide surestime donc les fréquences : un
ressort de torsion à la culasse, de raideur choisie
($1{,}08 \times 10^4$ N m/rad) pour reproduire le rapport $f_2/f_1$
mesuré par O'Neil `\cite{ONeil}`{=latex}, abaisse le fondamental de 40 à
24 Hz et le mode 2 de 249 à 193 Hz. Cette mesure étant jugée
insuffisamment résolue par son auteur même, le simulateur garde
l'encastrement rigide par défaut. L'encastrement ignore aussi la
rotation de l'arme sous le recul ; la
section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"} chiffre ce qu'elle change, à l'aide de
modèles qui la contiennent.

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
de la culasse au culot. Un calcul de contrôle les rétablit
(annexe [8](#sec:scripts){reference-type="ref" reference="sec:scripts"})
: ils modifient $\dot\theta(L,t_b)$ de moins de $0{,}1$ MOA/ms et
déplacent l'optimum de moins d'un demi-millimètre. Au pic de pression,
la balle n'a parcouru que $2{,}6$ mm, et la colonne sous pression ne
couvre que le pied du canon, où l'encastrement annule presque la pente
des modes.

#### (c) Couple de torsion des rayures.

En imprimant à la balle sa rotation, les rayures reçoivent un couple de
réaction, appliqué au droit de la balle et proportionnel à son
accélération $\dot v(x_p)$. Ce couple s'exerce autour de l'axe de l'âme
: il tord le canon sans le fléchir dans le plan vertical, et le modèle,
plan, ne le retient pas.

#### (d) Position du projectile.

La cinématique interne $x_p(t)$ est obtenue en intégrant l'équation du
mouvement de la balle sous la poussée des gaz :
$$m_\text{eff}(t)\,\ddot x_p \;=\; p(t)\, A_b, \qquad p(t) \;=\; \frac{f\omega\, z(t)}{V_0 + A_b\, x_p(t)},$$
où $A_b$ est la section de l'âme, $z(t)$ la fraction de poudre brûlée
(loi de combustion de temps caractéristique 150 $\mu$s), $f\omega$
l'impétus de la charge, seul paramètre d'échelle, calé pour rendre la
vitesse de bouche, $V_0$ le volume initial de la chambre, et
$m_\text{eff} = m_p + \omega z/3$ la masse de la balle augmentée d'un
tiers des gaz brûlés (approximation de Lagrange). Le modèle ne contient
pas de terme de frottement. La pression et la course de la balle sont
ainsi liées par construction : l'impulsion que les gaz transmettent à la
culasse est celle qui accélère la balle. Le temps de sortie $t_b$
vérifie $x_p(t_b) = L$ ; il ne peut descendre sous $L/v_0 = 2{,}08$ ms,
temps d'une balle qui atteindrait d'emblée sa vitesse de bouche, et le
modèle donne $t_b = 2{,}57$ ms.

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
$D_\text{int}=5{,}6$ mm), une résolution MEF à 20 éléments (poutre de
Timoshenko) donne les premiers modes suivants (fréquences en hertz ; les
deux dernières colonnes sont les réglages retenus en
section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}) :

::: center
  ------- --------- ------------------- --------- ---------- ---------
  Mode        Canon   Tuner à la bouche                100 g     200 g
                 nu               200 g     400 g   à 100 mm   à 50 mm
  $f_1$       39,92               34,13     30,06      35,45     33,14
  $f_2$       248,9               216,5     183,9      204,0     199,2
  $f_3$       691,2               595,5     448,0      535,8     537,6
  $f_4$     1 339,1             1 114,8     837,9    1 025,3   1 029,8
  $f_5$     2 182,9             1 739,5   1 455,3    1 705,5   1 694,0
  ------- --------- ------------------- --------- ---------- ---------
:::

La solution analytique pour la poutre cantilever nue,
$f_1 = \tfrac{1{,}875^2}{2\pi}\sqrt{EI/(\rho A L^4)}$, donne
$f_1 = 39{,}95$ Hz sous Euler--Bernoulli ; la poutre de Timoshenko n'en
retranche que $0{,}09\,\%$ ($39{,}92$ Hz), le cisaillement et l'inertie
de rotation étant négligeables à la longueur d'onde du fondamental.
L'ajout d'un tuner de 200 g à la bouche fait chuter $f_1$ d'environ
$14\,\%$ (de 39,9 à 34,1 Hz), un tuner de 400 g de $25\,\%$. Les modes
supérieurs baissent davantage : de 0 à 400 g, $26\,\%$ pour le mode 2,
$35$ et $37\,\%$ pour les modes 3 et 4. Le porte-à-faux accentue l'écart
: sur toute la course d'un tuner de 100 g (0 à 200 mm), $f_1$ ne baisse
que de $7\,\%$, $f_3$ et $f_4$ de $29$ et $25\,\%$. C'est ce qui fait de
ces deux modes, et non du fondamental, les porteurs de l'accord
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
continûment les fréquences propres du canon : sur la course d'un tuner
de 100 g, de $7\,\%$ pour le fondamental, d'un quart environ pour les
modes 2 à 4.

## Décomposition modale et réponse en régime transitoire {#sec:decomposition}

En décomposant la réponse sur la base des modes propres normalisés en
masse, $\{u(t)\} = \sum_n q_n(t)\{\phi_n\}$, l'équation
[\[eq:dynsemi\]](#eq:dynsemi){reference-type="eqref"
reference="eq:dynsemi"} se découple en
$$\ddot q_n(t) + 2\zeta_n \omega_n\, \dot q_n(t) + \omega_n^2\, q_n(t) \;=\; f_n(t),\quad f_n(t) = \{\phi_n\}^{\!\top}\{F(t)\}.$$
Pour une excitation impulsionnelle (la pression retombe à mi-hauteur en
$0{,}2$ ms, bien avant la sortie de la balle), chaque mode démarre un
régime oscillatoire libre. La réponse globale à la bouche en rotation
est alors $$\theta(L,t) \;=\; \sum_n \phi_n^{\theta(L)}\, q_n(t),$$ où
$\phi_n^{\theta(L)}$ est la composante de rotation du mode $n$ au nœud
de bouche. Le premier mode domine le *déplacement* de bouche, mais il ne
porte pas l'accord : la balle sort après un dixième de son cycle
($f_1 t_b \approx 0{,}09$), et toute la course du tuner n'en déplace la
phase de sortie que d'un centième de cycle. L'amortissement de Rayleigh
étant proportionnel, la décomposition est exacte : la somme des
contributions modales, intégrées chacune par le même schéma, redonne
$\dot\theta(L,t_b)$ à $10^{-10}$ MOA/ms près
(annexe [8](#sec:scripts){reference-type="ref"
reference="sec:scripts"}). Sur les balayages de la
section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}, les modes 3 et 4 --- vers 0,5 et 1 kHz une
fois le tuner monté, que la balle voit $1{,}38$ et $2{,}6$ fois avant de
sortir --- portent l'essentiel du débattement de $\dot\theta(L,t_b)$ :
ensemble $89\,\%$ sur le balayage en masse et $98\,\%$ sur le balayage
en porte-à-faux à 100 g, le mode 5 apportant $13$ et $5\,\%$. À 200 g,
le partage est moins net : le mode 4 porte à lui seul $92\,\%$ du
débattement, mais le mode 3 en retranche $36\,\%$, et les modes 2 et 5
en apportent $23$ et $22\,\%$ ; les modes 3 et 4 n'en portent plus
ensemble que $56\,\%$. Le fondamental et les modes 6 et suivants restent
sous $1{,}5\,\%$ chacun. La course du tuner abaisse les modes 3 et 4 de
$29$ et $25\,\%$ (100 g), ce qui recule leur phase de sortie d'un
demi-cycle et de $0{,}81$ cycle : de quoi faire basculer la bouche d'un
extrême à l'autre.

Ce partage tient à l'amortissement *supposé* autant qu'au canon. Fixé à
$\zeta = 1\,\%$ sur les modes 1 et 2, l'amortissement de Rayleigh croît
avec la fréquence : $2{,}3$ et $4{,}3\,\%$ sur les modes 3 et 4, $7$ à
$15\,\%$ sur les modes 5 à 7, qu'il a presque éteints à la sortie. Moins
amortis, ceux-ci participeraient à l'accord et le rendraient plus raide
; plus amortis, les modes 3 et 4 réduiraient l'autorité du tuner --- de
moitié vers $\zeta = 10\,\%$. Aucune mesure publiée ne tranche ; la page
 Mesurer l'amortissement d'un canon  du site propose un protocole, et
chiffre l'un et l'autre cas.

#### Régime transitoire, et non onde stationnaire établie.

Une mise en garde s'impose, que Kolbe `\cite{KolbeSim}`{=latex} formule
pour justifier un modèle numérique : il est tentant de représenter « la
façon dont vibre un canon » par les *solutions analytiques en ondes
stationnaires* de l'équation des poutres. Or ces ondes ne se forment
*pas* pendant la fenêtre utile. Leur vitesse de phase est trop faible
pour qu'un régime stationnaire ait le temps de s'établir sur la durée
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
    Numériquement, à $D=50$ m et $v_0 \approx 318$ m/s (1 043 ft/s, Eley
    Tenex),
    $\partial h_\text{bal}/\partial v_0 \approx -0{,}76$ mm/(m/s), soit
    $-0{,}016$ MOA par ft/s. C'est le chiffre que
    Kolbe `\cite{Kolbe}`{=latex} tire de son logiciel de trajectoire
    (hausses de 9,3 et 8,5 MOA à 1 010 et 1 060 ft/s) ; mais la vitesse
    de 318 m/s du modèle a été choisie pour le retrouver, si bien que
    cet accord fixe $v_0$ plutôt qu'il ne vérifie la formule. La
    traînée, que celle-ci néglige, ne la change guère à cette vitesse :
    avec le coefficient de traînée de l'Eley Tenex mesuré au
    BRL `\cite{McCoy}`{=latex}, la sensibilité vaut $-0{,}75$ mm/(m/s),
    1,4 % de moins, car près de Mach 0,93 la traînée croît assez vite
    avec la vitesse pour que les balles rapides perdent davantage. Elle
    varie en revanche comme $1/v_0^3$ : à $v_0 = 308$ m/s, on
    obtiendrait $-0{,}0176$ MOA par ft/s, 10 % de plus, et l'écart se
    propagerait jusqu'au critère
    [\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
    reference="eq:dthetaopt"}. La valeur de $v_0$ doit donc rester
    cohérente avec la munition de référence.

2.  *Décalage du temps de sortie.* La cinématique interne couple $t_b$
    et $v_0$ : à la limite, $t_b \propto 1/v_0$ donne
    $\partial t_b/\partial v_0 = -t_b/v_0$, mais la dépendance réelle
    est plus marquée car une charge plus énergique augmente la pression
    *partout* dans le tube et raccourcit $t_b$ davantage qu'un simple
    rapport cinématique. On notera donc
    $$\tau_v \;\equiv\; -\,\frac{\partial t_b}{\partial v_0} \;>\; 0,$$
    quantité directement mesurable à l'aide d'un chronographe couplé à
    un capteur de sortie de bouche. Kolbe `\cite{Kolbe}`{=latex} l'a
    mesurée pour l'Eley Tenex dans un canon de 26 pouces ; ses données
    sont, dit-il, bruitées, mais la tendance est nette :
    $$\tau_v \;\approx\; \frac{1\ \text{ms}}{375\ \text{ft/s}} \;=\; \frac{1\ \text{ms}}{114\ \text{m/s}} \;\approx\; 8{,}8\ \mu\text{s\,/\,(m/s)},$$
    Il avance, sans l'avoir mesuré sur d'autres longueurs, que cette
    valeur pourrait être une constante pour les canons rimfire de plus
    de six pouces environ ; le modèle la fait au contraire dépendre de
    la longueur (section [5.5](#sec:validation_num){reference-type="ref"
    reference="sec:validation_num"}).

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
C'est, à l'arrondi près, le taux de $6{,}0$ MOA/ms que Kolbe obtient en
multipliant sa chute balistique ($0{,}016$ MOA par ft/s) par son
$\tau_v$ ($375$ ft/s par ms). Ce n'est pas une vérification indépendante
: les deux calculs partagent le même $\tau_v$ mesuré, et la même chute,
puisque $v_0$ a été choisi pour la retrouver. La confirmation
expérimentale est ailleurs : Kolbe a accordé un canon jusqu'à lire ce
taux à la sortie, et ses groupements sont devenus ronds
(section [5.4](#sec:kolbe_exp){reference-type="ref"
reference="sec:kolbe_exp"}). Le simulateur, lui, prédit
$\tau_v = 7{,}62\ \mu$s/(m/s) à la même longueur de 26 pouces, 13 % de
moins que Kolbe, et la même formule lui rend $6{,}88$ MOA/ms : c'est la
cible *dérivée* retenue dans la suite, celle qui est cohérente avec la
cinématique du modèle. L'écart entre les deux $\tau_v$ est discuté en
section [5.5](#sec:validation_num){reference-type="ref"
reference="sec:validation_num"}.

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
Kolbe `\cite{Kolbe}`{=latex} correspond précisément à ce *nœud temporel
ascendant*. Dans le jargon des compétiteurs (méthodes
*ladder* `\cite{Audette}`{=latex} ou *OCW* `\cite{Newberry}`{=latex}),
le node d'accord désigne plus largement une zone de *robustesse* de
groupement, c'est-à-dire un plateau autour duquel un petit décalage de
$t_b$ ne dégrade pas le groupement. Au sens strict de la mécanique
vibratoire, ce plateau est précisément la fenêtre autour d'un nœud
temporel ascendant --- où $\ddot\theta(L,t_b)$ est proche de zéro et
$\dot\theta(L,t_b)$ stationne près de sa valeur extrémale, ce qui rend
le tuning peu sensible aux fluctuations de $t_b$.

## Confirmation expérimentale (Kolbe, 2015) {#sec:kolbe_exp}

Kolbe `\cite{Kolbe}`{=latex} a mesuré l'angle de bouche par voie optique
--- une feuille polarisante fixée sous la bouche, éclairée vers des
détecteurs polarisés à 45° --- avec une barrière photoélectrique
repérant l'instant de sortie. Sur le banc de Border Barrels, un canon
.22 LR de 26 pouces et 0,943 pouce de diamètre, dépassant de 17 pouces
de sa bride, tire de l'Eley EPS Tenex à 50 m. Le banc n'est pas rigide :
sa plaque de base fléchit au recul et laisse la bride basculer vers
l'arrière (point 10 de la
section [6](#sec:conclusions){reference-type="ref"
reference="sec:conclusions"}). Deux configurations sont comparées :

::: center
  Configuration               $\dot\theta(L,t_b)$ mesuré          Groupements en cible
  --------------------- -------------------------------------- --------------------------
  Canon nu               $-9{,}4$ MOA/ms (bouche descendante)   cordon *vertical* marqué
  Canon + tuner 200 g    $+6{,}0$ MOA/ms (bouche ascendante)      groupements *ronds*
:::

Pour le canon nu, le taux de $-9{,}4$ MOA/ms s'obtient de deux façons
indépendantes : sur la cible, par la pente de la hauteur d'impact en
fonction de la vitesse mesurée (20 coups ; $0{,}041$ MOA par ft/s, dont
Kolbe retranche les $0{,}016$ de la chute balistique avant de multiplier
par son $\tau_v$), et au capteur, sur un seul coup. L'accord des deux
corrobore au passage son $\tau_v$, qui sert à la conversion. Avec 200 g,
Kolbe accorde le canon jusqu'à lire $+6{,}0$ MOA/ms à la sortie, la
valeur que donne le critère
[\[eq:dthetaopt\]](#eq:dthetaopt){reference-type="eqref"
reference="eq:dthetaopt"} pour 50 m et sa munition, et les groupements
deviennent ronds, aussi larges que hauts : la dispersion verticale due à
la vitesse a disparu. C'est un essai unique, jugé à la forme des
groupements ; il confirme le signe et l'ordre de grandeur du critère,
non sa valeur au pour cent près.

En particulier, Kolbe note que la *vitesse de translation verticale*
$\dot y(L,t_b)$ de la bouche contribue de manière négligeable à la
dispersion en cible, comparée à $\dot\theta(L,t_b)$ : c'est bien la
*rotation* de la bouche, et non sa translation, qui détermine l'angle de
lancement effectif. Ce constat justifie de retenir comme grandeur
d'accord la rotation de bouche $\theta(L,t)$, que le modèle porte comme
degré de liberté au nœud terminal.

## Validation par simulation MEF + Newmark-$\beta$ {#sec:validation_num}

Le simulateur en `Julia` associé à ce document
(annexe [8](#sec:scripts){reference-type="ref" reference="sec:scripts"})
implémente l'ensemble du formalisme : assemblage MEF, encastrement,
tuner, balistique intérieure couplée
(section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"}, paragraphe (d)), excitation par le moment
de recul appliqué à la culasse,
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
*chiffre* ce que l'ossature encastrée omet : la culasse libre de tourner
avec l'arme sous le recul. Adopter au contraire la valeur physique dans
le modèle encastré le rend inutilisable : la cible dérivée ($6{,}88$
MOA/ms) n'est plus approchée, ni en masse ni en position. Un balayage
systématique, sur quatre longueurs de canon et cinq amortissements,
généralise ce constat : le bras de levier *requis* pour atteindre la
cible reste compris entre $3{,}4$ et $14{,}3$ fois la cote physique.
Aucun réglage ne referme cet écart, ce qui désigne un mécanisme absent
plutôt qu'un paramètre mal choisi. Rendre ce mécanisme au modèle ---
avec le tube du tuner traité en poutre élastique --- abaisse l'écart à
$1{,}4$--$2{,}6$ fois selon l'amortissement : un quasi-manque, et non un
mur. La seule grandeur confrontée à la mesure reste $\dot\theta(L,t_b)$.

![Réponse transitoire simulée pour la configuration nominale (tuner
200 g monté à la bouche, $h_\text{offset} = 62{,}5$ mm). De haut en bas
: déflexion $y(L,t)$, angle de bouche $\theta(L,t)$, et vitesse
angulaire $\dot\theta(L,t)$. Le trait rouge pointillé marque
$t_b = 2{,}57$ ms (balistique intérieure couplée) ; le trait vert
pointillé indique la cible *dérivée* ($6{,}88$ MOA/ms). À $t_b$, cette
configuration sans porte-à-faux donne $\dot\theta = +2{,}53$ MOA/ms ---
le tuner a redressé le canon nu, qui vaut $-4{,}02$, jusqu'au bon signe,
mais à un peu plus du tiers de la cible : c'est le porte-à-faux qui
amène $\dot\theta$ près de celle-ci (jusqu'à $+6{,}51$ à $50$ mm). Voir
la réserve ci-dessous.](plot_tir_nominal.png){#fig:reponse_transitoire
width="0.85\\linewidth"}

![Balayage paramétrique sur la masse du tuner $m_t \in [0, 400]$ g
(autres paramètres fixes). De haut en bas : (i) $\dot\theta(L,t_b)$
*change de signe*, mais pas de façon monotone : de $-4{,}0$ MOA/ms pour
le canon nu (bouche descendante à la sortie), il plonge à $-7{,}5$ vers
125 g, bascule jusqu'à $+5{,}8$ vers 225 g (montante), puis retombe vers
$+0{,}8$ à $+1{,}6$ au-delà de 350 g. Le basculement est le mécanisme de
Kolbe ; sa raideur vient des modes 3 et 4, que la masse abaisse de $35$
et $37\,\%$ sur la plage
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}) ; (ii) $\theta(L,t_b)$ passe de $-155$
µrad (canon nu) à $+472$ µrad vers 175 g, puis redescend à $-94$ µrad à
400 g : le point d'impact moyen se déplace avec la masse ; (iii) $f_1$
décroît de façon monotone de 39,9 à 30,1 Hz (relation prévue par le
quotient de Rayleigh, équation
[\[eq:dwdmt\]](#eq:dwdmt){reference-type="eqref" reference="eq:dwdmt"}).
La ligne horizontale est la cible *dérivée* ($6{,}88$
MOA/ms).](plot_balayage_tuner.png){#fig:balayage_tuner
width="0.85\\linewidth"}

#### Ce que le modèle prédit pour $\tau_v$, et ce qu'il ne faut pas lui faire dire.

La balistique intérieure étant couplée,
$\tau_v = -\partial t_b/\partial v_0$ n'est pas un paramètre calé mais
une *prédiction*. Le modèle rend $\tau_v = 7{,}62\ \mu$s/(m/s) et
$t_b = 2{,}57$ ms à sa longueur de canon, 660 mm. C'est aussi la
longueur du canon sur lequel Kolbe a mesuré $8{,}8$ : à longueur égale,
le modèle sous-estime donc $\tau_v$ de 13 %. $\tau_v$ dépend bien de la
longueur ($7{,}07$ à $610$ mm, $8{,}74$ à $762$ mm), mais ce n'est pas
ce qui explique l'écart. Celui-ci relève de la balistique intérieure, et
ne se referme pas en retouchant ses paramètres : sur 27 combinaisons du
volume de chambre, du temps de combustion et de son exposant, $\tau_v$
reste entre $7{,}59$ et $8{,}24\ \mu$s/(m/s). Ces 13 % bornent la
précision de la cible : $6{,}88$ MOA/ms avec le $\tau_v$ du modèle,
$6{,}0$ avec celui de Kolbe. La chaîne de Kolbe, elle, est cohérente sur
ses propres chiffres (section [5.2](#sec:couplage){reference-type="ref"
reference="sec:couplage"}) ; ce n'est pas une validation du simulateur.

Ce qui demeure hors de portée est l'*amplitude absolue*. À
$t_b = 2{,}57$ ms, le modèle encastré donne $\dot\theta(L,t_b)$ du bon
*signe* --- négatif pour le canon nu ($-4{,}02$ MOA/ms, bouche
descendante, comme les $-9{,}4$ mesurés par Kolbe sur un montage, il est
vrai, différent), très sensible à la masse de bouche posée sans
porte-à-faux (de $-7{,}5$ à 125 g à $+5{,}8$ à 225 g ; $+2{,}53$ à
200 g, $+1{,}6$ à 400 g), porté à $+6{,}51$ en vissant un tuner de 200 g
à $50$ mm --- mais à $5\,\%$ sous la cible *dérivée* de $6{,}88$ MOA/ms,
et avec un bras de levier effectif six fois trop grand. Ce manque de
$5\,\%$ est plus petit que l'incertitude sur $\tau_v$ ; celui qui compte
est l'écart au bras physique, de $3{,}4$ à $14{,}3$ fois sur le modèle
encastré, de $1{,}4$ à $2{,}6$ fois sur un modèle qui contient la
rotation d'ensemble de l'arme : le premier chiffre mesurait donc surtout
ce que l'encastrement omet.

Le modèle du fusil libre sur ses sacs lève ce déficit d'amplitude
(annexe [8](#sec:scripts){reference-type="ref" reference="sec:scripts"})
: avec le moment de recul $p(t)\,A_\text{bore}\,h$ que donne la
balistique intérieure couplée du paragraphe (d) de la
section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"}, $h$ étant la hauteur de l'âme au-dessus des
sacs, le pic de $|\dot\theta|$ y atteint $6{,}6$ MOA/ms pour une hauteur
d'âme d'un pouce, $13$ pour deux pouces --- l'ordre de grandeur de
Kolbe, sans paramètre de calage. La rotation de corps rigide n'y
contribue pourtant que $0{,}15$ MOA/ms : ce n'est pas elle qui fournit
l'amplitude, mais le *whip* élastique qu'elle excite une fois la culasse
libérée. Seul demeure hors de portée le calage *exact* de
$\dot\theta(L,t_b)$ --- sa phase à la sortie --- qui dépend de la
fréquence de whip et du temps de sortie réels, non publiés.

Ces tracés illustrent une distinction essentielle pour le tireur : le
tuner agit *principalement sur le point d'impact moyen* (via
$\theta(L,t_b)$) et *secondairement sur la dispersion verticale* (via
$\dot\theta(L,t_b)$). La fenêtre d'optimalité en $\dot\theta$ est large
(une quarantaine de millimètres de course à moins de 1 MOA/ms de la
cible, section [5.6](#sec:position){reference-type="ref"
reference="sec:position"}) : les modes qui portent l'accord ne sont vus
qu'une à trois fois avant la sortie, et toute la course ne recule leur
phase de sortie que d'un demi-cycle à $0{,}81$ cycle. Le réglage du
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
propre du tuner autour de son centre de masse ; à $d = 0$, on retrouve
la masse et l'inertie de la
section [3.3](#sec:assemblage){reference-type="ref"
reference="sec:assemblage"}.

![Accord en position à masse fixe, pour deux masses encadrant la
fourchette réelle (100 et 200 g). En haut : $\dot\theta(L,t_b)$ en
fonction du porte-à-faux $d$ ; la bande verte marque $\pm 1$ MOA/ms
autour de la cible dérivée ($6{,}88$ MOA/ms). Le porte-à-faux seul fait
passer le taux angulaire de $-7{,}3$ à $+6{,}5$ MOA/ms (100 g) ou de
$+2{,}5$ à $+6{,}5$ (200 g) : la course mène d'une arme non compensée
(100 g) ou à peine compensée (200 g) à moins de $0{,}4$ MOA/ms de la
cible. En bas : $f_1$ décroît avec $d$, la position décalant les mêmes
fréquences modales que la masse --- de $7\,\%$ seulement pour $f_1$ sur
la course à 100 g, de $29$ et $25\,\%$ pour les modes 3 et 4, qui
portent l'accord (section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}).](plot_balayage_position.png){#fig:balayage_position
width="0.85\\linewidth"}

Trois résultats se dégagent. D'abord, *la position suffit à accorder* :
nul besoin de changer de poids, la course du tuner traverse toute la
plage utile. Ensuite, *le poids détermine où sur la course*, non la
possibilité d'accorder : $\dot\theta$ s'approche au plus près de la
cible vers $d \approx 100$ mm à 100 g et vers $d \approx 50$ mm à 200 g
--- sans l'atteindre, le maximum de $6{,}52$ restant sous les $6{,}88$
requis --- plus la masse est légère, plus le sweet spot est éloigné de
la bouche. Enfin, *l'optimum est large* dans les deux cas : la zone à
moins de 1 MOA/ms de la cible couvre $40$ mm de course à 100 g ($85$ à
$125$ mm) comme à 200 g ($30$ à $70$ mm). Masse et position forment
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
  Starik/Centra, tube carbone    $\sim$`<!-- -->`{=html}170 à 200 g (ensemble complet)   rimfire ISSF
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
$\dot\theta$ est maximal. On pourrait croire que les deux coïncident,
$\theta$ et $\dot\theta$ étant en quadrature. Mais la quadrature porte
sur le *temps* --- à porte-à-faux fixé, $\dot\theta(t)$ est bien maximal
quand $\theta(t)$ passe par zéro --- et ne dit rien du balayage en
*position*, qui change à la fois l'amplitude et la phase du système. Le
balayage le montre : $\dot\theta(t_b)$ culmine vers $100$ mm quand
$\theta(t_b)$ ne s'annule qu'à $137$ mm. L'écart serait sans conséquence
si l'excitation se répétait à l'identique d'un coup à l'autre ; elle
varie (point 12 de la section [6](#sec:conclusions){reference-type="ref"
reference="sec:conclusions"}), et la sensibilité à cette variabilité est
proportionnelle à l'angle *absolu* $\theta(t_b)$. Avec la cible du
modèle ($6{,}88$ MOA/ms), qu'aucun réglage n'atteint,  au plus proche 
retombe sur le maximum de $\dot\theta$ --- $100$ mm à 100 g, $50$ mm à
200 g --- qui n'est pas le nœud. Un tirage de Monte-Carlo sur la vitesse
et sur l'amplitude de l'excitation chiffre l'écart à un **facteur 2,5**
aux deux masses sur la dispersion prédite ($1{,}10$ contre $0{,}43$ mm
d'écart-type à 50 m à 100 g ; $0{,}94$ contre $0{,}38$ mm à 200 g), le
minimum de dispersion se trouvant vers $130$ mm à 100 g et $75$ mm à
200 g. Avec le $\tau_v$ de Kolbe, la cible ($6{,}0$) serait atteinte
deux fois sur la course. Du côté de la bouche (vers $83$ mm à 100 g,
$31$ mm à 200 g), la dispersion vaudrait six à sept fois le minimum ; du
côté opposé (vers $122$ et $71$ mm), $1{,}6$ et $1{,}3$ fois. Le
minimum, lui, ne bouge guère ($135$ et $75$ mm) : le nœud reste le
meilleur repère quel que soit $\tau_v$. Ces cotes sont des fourchettes :
la position du nœud dépend de l'inertie propre du tuner, donc de son
architecture. Le modèle décrit un ensemble tube à paroi mince, dont le
rayon de giration découle de la masse installée ($\sim 2{,}8$ cm à 100 g
et $\sim 5{,}0$ cm à 200 g). Un tel porte-à-faux n'est réalisable
qu'avec l'architecture à tube (Starik/Centra, tubes de 19 ou
32 cm `\cite{Starik}`{=latex}), non avec un corps vissé ; la flèche
statique ajoutée est négligeable (quelques centièmes de millimètre). En
revanche **la liaison ne peut plus être tenue pour rigide** : l'ensemble
tube résonne entre $0{,}7$ et $1{,}6$ kHz pour 100 à 200 g portés à 10 à
15 cm sur un tube acier, bien au-dessus du mode fondamental ($35$ Hz),
mais *dans* la bande des modes 3 et 4 qui portent l'accord, ou juste
au-dessus (section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}). Dans la bande qui compte, le tube
possède donc sa propre dynamique, et le modéliser comme une masse
ponctuelle affectée d'une inertie devient injustifié : limite **non
résolue**, propre à l'architecture à tube. Ce résultat conforte par
ailleurs le *ladder tune* : le tireur qui balaie la course et retient le
meilleur groupement trouve le nœud sans le calculer, là où viser un
chiffre de taux angulaire peut l'en écarter. *Statut* : l'écart entre
les deux critères se lit sur le balayage ; son *coût* chiffré dépend du
modèle de variabilité et de son paramètre le moins assuré --- prédiction
testable, non validée.

#### Finesse du réglage.

Les pas relevés lors d'un essai publié d'un tuner
Starik/Centra `\cite{StarikEssai}`{=latex} --- porte-poids par crans de
10 mm, réglage fin à 5 tours pour 2,5 mm, soit un pas de 0,5 mm ---
correspondent, sur la courbe de la
figure [7](#fig:balayage_position){reference-type="ref"
reference="fig:balayage_position"} à 100 g, à $\sim 0{,}01$ MOA/ms par
tour près de l'optimum, $\sim 0{,}04$ en bordure de la zone utile, et
jusqu'à $0{,}14$ dans la partie la plus raide de la courbe, loin de la
cible. La largeur de l'optimum, $\sim 40$ mm soit $\sim 80$ tours,
explique qu'un *ladder tune* converge sans exiger une précision au tour
près.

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
$35$ et $37\,\%$ sur la même plage, et toute la course d'un tuner de
100 g (0 à 200 mm) de $29$ et $25\,\%$, assez pour reculer leur phase de
sortie d'un demi-cycle et de $0{,}81$ cycle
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
sensiblement la phase de sortie sur laquelle repose le réglage. Or
0,1 ms correspond, par $\tau_v$, à un écart de vitesse moyenne d'une
douzaine de m/s. Tout nouveau lot appelle donc un nouvel accord, en
balayant la course du tuner à la manière du *ladder
test* `\cite{Audette}`{=latex}.

#### 4. Limites physiques.

Le tuner ne supprime pas la dispersion intrinsèque de la munition : il
ne retire la dispersion verticale due à la vitesse que dans la mesure où
[\[eq:compensation\]](#eq:compensation){reference-type="eqref"
reference="eq:compensation"} est approchée : à 1 MOA/ms de la cible, il
en laisse environ 15 %. La dispersion horizontale, indépendante du
couple ($\Delta v_0,\, \theta_\text{out}$), n'est pas compensée. Le gain
attendu en cible reste donc borné par les autres sources d'erreur (vent,
défauts des balles, parallaxe, visée).

#### 5. Les modes supérieurs, porteurs de l'accord.

Les modes 3 et 4 ne sont pas une oscillation parasite superposée au
fondamental : ce sont eux qui portent l'accord
(section [4.3](#sec:decomposition){reference-type="ref"
reference="sec:decomposition"}). Deux conséquences. D'abord, le réglage
est sensible à tout ce qui déplace leurs fréquences : le lot de
munitions (point 3), l'échauffement du canon (pour $+30$ à
$+60\,^\circ$C, $0{,}5$ à $1{,}1\,\%$ de fréquence, et un optimum qui se
rapproche de la bouche de 4 à 8 mm à 100 g), la théorie de poutre
elle-même (une dizaine à une quinzaine de millimètres entre
Euler--Bernoulli et Timoshenko,
section [3](#sec:math){reference-type="ref" reference="sec:math"}).
Ensuite, le modèle suppose les modes 5 et au-delà amortis au point de ne
presque rien apporter ; s'ils l'étaient moins, ils participeraient à
l'accord, et les plages de réglage utiles se resserreraient (pour un
tuner de 100 g, à $15$ mm au plus si $\zeta = 1\,\%$ sur les modes 5
à 7, contre une quarantaine de millimètres ; à 200 g, elles garderaient
cette largeur). Seule une mesure d'amortissement peut trancher.

#### 6. Domaine de validité : centerfire *vs* rimfire.

Kolbe `\cite{KolbeSim}`{=latex} formule lui-même une réserve qui mérite
d'être rapportée. Le *principe* de compensation positive
(sections [1](#sec:intro){reference-type="ref" reference="sec:intro"}
et [5](#sec:cinematique){reference-type="ref"
reference="sec:cinematique"}) est général, et c'est en rimfire qu'il l'a
mesuré. Mais le *modèle d'excitation par moment de recul*, retenu ici
comme dans son simulateur, a été conçu pour les calibres *centerfire*,
dont la courbe pression-temps est plus longue (il la prend semblable à
celle de la .308 Win, avec un pic de $\sim 50\,000$ psi, soit
$\sim 345$ MPa) et le recul plus fort. Pour la *.22 LR*, écrit-il, la
courbe pression-temps est trop brève pour qu'un modèle de ce type
reproduise les vibrations, d'autres sources, non modélisées, semblant y
compter ; et il conclut que son modèle ne convient pas au rimfire. Les
candidates sont celles de la
section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"} --- forces d'inertie de la balle, effet
Bourdon, couple des rayures --- auxquelles s'ajoutent les jeux de
l'assemblage. Notre modèle ne retient que le poids du projectile ; les
forces d'inertie de la balle comme l'effet Bourdon, chiffrés à part,
changent $\dot\theta(L,t_b)$ de moins de $0{,}1$ MOA/ms. Les valeurs
numériques rimfire avancées ici doivent donc être lues comme des *ordres
de grandeur calibrés*, non comme des prédictions absolues ; la mesure
directe de Kolbe (section [5.4](#sec:kolbe_exp){reference-type="ref"
reference="sec:kolbe_exp"}) reste la référence pour le rimfire.

#### 7. Un modèle planaire : vibration verticale seulement.

Une seconde réserve d'honnêteté porte sur la dimensionnalité du modèle.
Tout le développement précédent est *planaire* : la poutre de Timoshenko
[\[eq:timo\]](#eq:timo){reference-type="eqref" reference="eq:timo"}
n'est résolue que dans un seul plan et ne décrit que la composante
*verticale* de l'oscillation de bouche. Rien n'oblige pourtant le canon
à ne vibrer que verticalement : en réalité la bouche décrit une *orbite
bidimensionnelle* (un « whip » elliptique), et sa composante horizontale
--- déjà signalée comme non compensée au point 4 --- n'est corrigée par
aucun mécanisme de compensation positive. Elle s'ajoute en dispersion
résiduelle et fixe un plancher à la précision atteignable. Si le modèle
vertical reste néanmoins pertinent au premier ordre, c'est que *deux
effets brisent la symétrie* et privilégient le plan vertical : la
*gravité*, qui impose une flèche statique et oriente le mode dominant ;
et la *géométrie du recul*, dont le couple de relèvement (âme au-dessus
du centre de gravité, section [1](#sec:intro){reference-type="ref"
reference="sec:intro"}) est essentiellement vertical. Surtout, la
compensation positive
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
alourdir la bouche abaisse les fréquences
[\[eq:dwdmt\]](#eq:dwdmt){reference-type="eqref" reference="eq:dwdmt"}
et fait glisser la sortie vers un flanc *descendant*, où la combinaison
devient additive (dispersion *aggravée*). On retiendra deux leçons
pratiques : (i) le tuner ne *crée* pas la compensation, il ne fait que
*déplacer* la sortie dans le cycle vibratoire --- si le canon est déjà
bien placé, la meilleure position de tuner peut être « aucune masse »,
et son rôle se réduit à *réaccorder* après un changement de lot ou de
distance (point 3 et point 8) ; (ii) --- c'est une inférence, non un
résultat de Harral --- une masse *légère*, à réglage plus fin, est
préférable à une masse lourde qui risque de « survoler » l'optimum d'un
cran à l'autre. Harral confirme par ailleurs, sur la même étude, le
caractère spécifique à la distance (point 8), un réglage à 50 yd ne
restant pas optimal à 100 yd.

*Réserve sur cette mise en garde.* Tout ce qui précède repose sur une
source *unique et purement numérique*. Kolbe `\cite{Kolbe}`{=latex} ---
qui, lui, a mesuré --- juge ce travail non confirmé :  His work has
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
raison d'être optimal épaulé. Kolbe reste prudent ( if small calibre
rifle is gripped tightly or pulled hard into the shoulder then the
recoil dynamics could be affected ) et ne l'a pas mesuré. En l'état des
connaissances, la règle de prudence est donc : *accorder dans la
position de tir*, et re-vérifier l'accord si l'on change de position ou
de tenue.

#### 11. Une recréation infructueuse de l'étude de Harral.

L'analyse du point 9 a été rejouée dans le cadre MEF de ce document ---
poutre de Timoshenko à *section variable* reproduisant le contour
*reverse taper* d'Esten, réponse transitoire Newmark-$\beta$, puis la
formule de point d'impact de Harral (projection de bouche $+$ vitesse
verticale $\times$ temps de vol $-$ chute). La recréation *échoue*, et
le diagnostic éclaire les limites du modèle encastré. Trois causes
l'expliquent.

*(i) La projection de bouche de Harral n'est pas de la vibration, mais
de la flèche statique.* Sa page l'indique explicitement :  Gravity is
applied and the stock deforms as well as the barrel sage  (*sic*). Ses
$-1{,}32''\to-2{,}42''$ décrivent un canon s'affaissant sous le poids
croissant du tuner, avant même le départ du coup. Le calcul applique
donc le poids propre du canon et du tuner et démarre à l'équilibre
statique $\mathbf{U}_0 = \mathbf{K}_a^{-1}\mathbf{F}_\text{grav}$,
donnant $-1{,}13 / -1{,}41 / -1{,}61 / -2{,}01''$ contre
$-1{,}32 / -1{,}72 / -1{,}96 / -2{,}42''$ chez Harral : même tendance et
même ordre de grandeur *sans aucun calage*, l'écart résiduel
correspondant à la crosse, que Harral modélise et que ce calcul ignore.

*(ii) Rien, dans les données publiées par Harral, ne contraint
l'amplitude dynamique.* La flèche statique étant produite par la
gravité, cette amplitude devient un paramètre libre assumé. La caler sur
la projection de bouche, c'est-à-dire sur une flèche statique, la
gonflerait d'environ un ordre de grandeur.

*(iii) Les conditions aux limites décrivent un autre système* (cause
décisive, non résolue). Harral modélise le fusil entier, libre de
reculer et de tourner :  The stock contacts the simulated sandbag rests
with zero friction in the calculation. The rests are fixed in space.  Il
s'agit d'un *appui unilatéral sans frottement* --- ni encastrement, ni
arme flottante. Le modèle encastré supprime au contraire toute rotation
d'ensemble, c'est-à-dire précisément le mécanisme dont procède la
compensation positive (point 10). Il ne subsiste que la flexion
élastique : le fondamental à 35 Hz est hors-jeu et, à la sortie, l'angle
de bouche est porté par les modes 2 et 3 (253 et 729 Hz sur le canon
nu). La balle sort sur une portion lente de cette réponse, où le taux de
bouche ne vaut que 5 à 12 % de son pic selon la masse : l'angle change à
peine entre les deux temps de sortie, et la dispersion reste celle d'une
bouche immobile. La valeur qui s'y lit n'est pas une compensation mais
un échantillonnage à un instant arbitraire, et la sortie ne peut être
décalée pour rattraper une phase plus favorable : à 315 m/s sur 63 cm,
le plancher absolu est de 2,0 ms.

Ajuster l'amplitude ne corrige rien. Ramenée à une valeur réaliste, elle
laisse la dispersion se resserrer autour de la valeur *non compensée*
--- $0{,}165 / 0{,}172 / 0{,}172 / 0{,}170''$ pour les quatre masses,
toutes voisines de $0{,}173''$, sans trace de la structure de Harral,
qui la donne croissante avec la masse ($0{,}091'' \to 0{,}183''$). La
balistique intérieure est celle du paragraphe (d) de la
section [3.4](#sec:excitation){reference-type="ref"
reference="sec:excitation"}, appliquée au canon de Harral
($t_b = 2{,}47$ ms à 1 035 ft/s). Le système étant linéaire, ce résultat
était prévisible : ce qui manque n'est pas un facteur d'échelle mais la
*rotation de corps rigide* du fusil au recul. Il s'agit donc d'une
lacune de modélisation, non d'une erreur d'implémentation --- lacune que
lève le modèle du fusil libre
(section [5.5](#sec:validation_num){reference-type="ref"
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
être distingués : *mesuré* --- le principe de compensation positive
(Kolbe : un canon accordé à 6,0 MOA/ms groupe rond, et le taux du canon
nu se lit concordant sur la cible et au capteur) ; *mesuré, et en écart
avec le modèle* --- $\tau_v$, 13 % au-dessus de la prédiction à longueur
égale ; *calculé mais non validé* --- l'étude de Harral, d'où procède la
mise en garde du point 9, et le rôle des modes 3 et 4 dans l'accord, qui
dépend d'un amortissement non mesuré (point 5) ; *en échec* --- la
recréation ci-dessus, faute de rotation d'ensemble ; *hors modèle* ---
la vibration horizontale (point 7), l'excitation rimfire au-delà du seul
moment de recul (point 6), et la variabilité de cette excitation d'un
coup à l'autre, mesurée à $\pm 30\,\%$ (point 12). Le cisaillement et
l'inertie de rotation de la section sont pris en compte (poutre de
Timoshenko, section [3](#sec:math){reference-type="ref"
reference="sec:math"}).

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

Cette structure est implémentée dans un script distinct
(annexe [8](#sec:scripts){reference-type="ref"
reference="sec:scripts"}). Elle exploite une propriété qui rend le
calcul possible malgré l'excitation inconnue : le système étant
linéaire, la *position* des sweet spots ($\dot\theta = 0$) ne dépend que
de la réponse unitaire --- modes propres et temps de sortie ---, non de
l'amplitude de l'excitation. On peut donc prédire *à quel réglage* la
bouche devient stationnaire sans mesurer la frappe du marteau ; seule la
*profondeur* du gain reste hors de portée.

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
vers 54 mm pour 70 g, avec un optimum large ($\sim 14$ mm). La masse
déplace ce sweet spot le long de la course suivant une courbe d'accord
régulière (81 mm à 40 g, 54 mm à 70 g, 30 mm à 100 g) : plus le poids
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

# Calculs de contrôle {#sec:scripts}

Les chiffres de ce document sortent du simulateur et de calculs séparés,
publiés avec lui (<https://github.com/fbastin/barrel-tuner-sim>) :

::: center
  --------------------------------------------------------------------
  Script                     Ce qu'il calcule
  -------------------------- -----------------------------------------
  `simulation.jl`            modèle de référence : modes propres, tir
                             nominal, balayages en masse et en
                             position, figures

  `beam_element.jl`          élément de poutre de Timoshenko (raideur,
                             masse, fonctions de forme)

  `kolbe_validation.jl`      chaîne de Kolbe : chute, avec et sans
                             traînée ; $\tau_v$ prédit contre $\tau_v$
                             mesuré ; cible de compensation

  `timoshenko_check.jl`      contrôle de l'élément ; écart entre
                             poutres de Timoshenko et
                             d'Euler--Bernoulli

  `modal_decomposition.jl`   part de chaque mode dans
                             $\dot\theta(L,t_b)$ ; sensibilité à
                             l'amortissement

  `bourdon_check.jl`         forces d'inertie de la balle et effet
                             Bourdon

  `sensitivity_map.jl`       bras de levier requis selon la longueur
                             et l'amortissement (modèle encastré)

  `sensitivity_coupled.jl`   même question, avec la rotation de l'arme
                             et un tube de tuner élastique

  `harral_rifle_sweep.jl`    fusil libre sur ses sacs

  `kolbe_amplitude.jl`       amplitude du taux angulaire du fusil
                             libre

  `variability.jl`           dispersion prédite avec une excitation
                             variable d'un coup à l'autre

  `flexible_tube.jl`         résonance propre d'un tuner à tube

  `harral_a22lr.jl`          recréation de l'étude de Harral, culasse
                             encastrée

  `pcp_tuner.jl`             accord d'un tuner d'arme à air
  --------------------------------------------------------------------
:::

::: thebibliography
9

S. S. Rao, *Mechanical Vibrations*, Pearson, 2017.

L. Meirovitch, *Elements of Vibration Analysis*, McGraw-Hill, 1986.

K.-J. Bathe, *Finite Element Procedures*, 2nd ed., Prentice Hall, 2014.

S. P. Timoshenko, *On the Correction for Shear of the Differential
Equation for Transverse Vibrations of Prismatic Bars*, Philosophical
Magazine, Series 6, 41(245), pp. 744--746, 1921.

G. R. Cowper, *The Shear Coefficient in Timoshenko's Beam Theory*,
Journal of Applied Mechanics, 33(2), pp. 335--340, 1966.

J. S. Przemieniecki, *Theory of Matrix Structural Analysis*,
McGraw-Hill, 1968.

Z. Friedman and J. B. Kosmatka, *An Improved Two-Node Timoshenko Beam
Finite Element*, Computers & Structures, 47(3), pp. 473--481, 1993.

D. Carlucci and S. Jacobson, *Ballistics: Theory and Design of Guns and
Ammunition*, 3rd ed., CRC Press, 2018.

H. R. Vaughn, *Rifle Accuracy Facts*, Precision Shooting Inc., 1998. ---
Seule source mesurant l'*excitation* elle-même (jauges de contrainte à
l'anneau de culasse, accéléromètre à la bouche), en centerfire.

G. Kolbe, *Using barrel vibrations to tune a barrel --- The Vibrations
of a Barrel Tuned for Positive Compensation*, Border Barrels (article en
ligne, mise à jour du 18 novembre 2015),\
<http://www.geoffrey-kolbe.com/articles/rimfire_accuracy/tuning_a_barrel.htm>.

G. Kolbe, *Barrel Vibrations Simulator* (modèle « lumped parameter » par
éléments finis et notes de modélisation, en ligne, consulté en juin
2026),\
<http://www.geoffrey-kolbe.com/articles/rimfire_accuracy/barrel_vibrations.htm>.

A. Mallock, *Vibrations of Rifle Barrels*, Proceedings of the Royal
Society, Vol. 68, p. 327, 1901.\
<https://www.tireur.org/articles/Mall01.pdf>.

War Office, *Textbook of Small Arms*, HMSO, Londres, 1929, p. 55--56 («
compensation » ; la munition Mark VII à Bisley en 1920).\
<https://www.tireur.org/books/libres/textbook_of_small_arms_1929.pdf>.

C. Audette, *It Ain't Necessarily So*, conférence publiée dans
*High-Power Rifle Shooting*, vol. III, NRA (National Championship
Training Clinics Manual Series), lue dans une retranscription : le -shot
system , qu'Audette ne revendique pas, un coup par charge par pas de
0,3 grain, lu sur cible à 300 yards. Méthode appliquée par R.
Constantine, *Incremental Load Development Method*, *Precision Shooting
Annual*, 1997,\
<https://www.whiteoakarmament.com/pub/media/blog/It_Aint_necessarily_so_2.pdf>.

D. Newberry, *The Optimal Charge Weight (OCW) Method* --- groupes de
trois coups par incréments de charge, tirés en rotation, à distinguer du
*ladder* d'Audette,\
<https://www.ocwreloading.com/>.

A. Harral, *Al's 22LR --- Barrel Tuner Analysis* (étude par éléments
finis d'un tuner de bouche sur carabine benchrest .22 LR, en ligne,
consulté en juillet 2026),\
<https://varmintal.com/a22lr.htm>.

D. O'Neil, *The Optimization of Rifle Barrel Harmonics*, mémoire de
master, Université du Vermont, 2022,\
<https://hdl.handle.net/20.500.14849/3546>.

R. L. McCoy, *Aerodynamic Characteristics of Caliber .22 Long Rifle
Match Ammunition*, BRL-MR-3877, Ballistic Research Laboratory, 1990.

Tec-Hro, *Starik carbon tube* (fiche du fabricant : longueurs de 19 et
32 cm, ensemble d'environ 200 g, consultée en décembre 2026),\
<https://tec-hro.de/schiesssport/en/barrel-sleeve-barrel-extension/326-starik-carbon-tube.html>.

Warwickshire Armourers Rifle and Pistol Club, *CENTRA 'Starik' Barrel
Tuner* (essai dans les installations d'Eley : porte-poids par crans de
10 mm, 5 tours pour 2,5 mm, consulté en décembre 2026),\
<https://www.warpc.org/?p=394>.

N. M. Newmark, *A Method of Computation for Structural Dynamics*, ASCE
Journal of the Engineering Mechanics Division, 85(3), pp. 67--94, 1959.
:::
