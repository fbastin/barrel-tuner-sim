# =============================================================================
# beam_element.jl — élément de poutre de Timoshenko, commun aux scripts du tuner
# =============================================================================
# POURQUOI (2026-12-10). Les scripts utilisaient jusque-là une poutre
# d'Euler-Bernoulli, qui néglige le cisaillement et l'inertie de rotation de la
# section. Sur le canon de 24 mm, ces deux effets abaissent les modes 3 et 4, qui
# portent l'accord, de 0,9 à 2,5 %, et les modes 5 et 6 de 2,4 à 5,4 %. C'est peu
# en fréquence, mais le mode 4 fait 2,6 cycles avant la sortie de la balle et le
# mode 5 en fait 4,4 : 1,7 % d'erreur sur l'un décale sa phase de 16° à la
# sortie, 2,9 % sur l'autre de 46°. Le tuner rattrape ce décalage en changeant de
# position, si bien que la poutre d'Euler-Bernoulli plaçait l'optimum une
# quinzaine de millimètres trop loin de la bouche (timoshenko_check.jl).
#
# L'ÉLÉMENT. Deux degrés de liberté par nœud : la déflexion w et la rotation de
# la section ψ. Sous Euler-Bernoulli, ψ est la pente w' ; ici les deux diffèrent
# de l'angle de cisaillement γ = w' − ψ. Les fonctions de forme sont
# « interdépendantes » (Przemieniecki, 1968 ; Friedman et Kosmatka, 1993) : elles
# rendent exactement la statique d'une poutre sans charge répartie, à tout
# élancement, donc sans verrouillage en cisaillement. Raideur et masse
# (translation ρA et inertie de rotation ρI) sont écrites en forme fermée ;
# timoshenko_check.jl les retrouve en intégrant les fonctions de forme.
#
#     φ = 12 EI / (κ G A Le²),   G = E / (2(1 + ν)),   κ de Cowper (1966)
#
# À φ = 0 et ρI = 0, l'élément est exactement celui d'Hermite (Euler-Bernoulli) :
# c'est ainsi que les scripts comparent les deux théories, et que les pièces sans
# section définie (crosse, tube du tuner) restent en Euler-Bernoulli.
#
# CE QUE LES SCRIPTS LISENT. θ est lu sur le degré de liberté de rotation de la
# bouche, donc ψ. Le tuner, serré sur la bouche, tourne avec la section : c'est
# bien ψ qui entre dans son couplage masse/rotation. La balle, elle, sort selon
# l'axe de l'âme, de pente w'. timoshenko_check.jl chiffre l'écart entre les deux
# lectures sur les balayages publiés.
# =============================================================================

"""
    kappa_cowper(r; ν = 0.3)

Coefficient de cisaillement de Cowper (1966) pour une section annulaire de
rapport de rayons r = R_int / R_ext (r = 0 : section pleine).
"""
kappa_cowper(r; ν = 0.3) =
    6 * (1 + ν) * (1 + r^2)^2 / ((7 + 6ν) * (1 + r^2)^2 + (20 + 12ν) * r^2)

"""
    section_props(E, ρ, D_ext, D_int; ν = 0.3)

Grandeurs d'une section annulaire : EI, ρA, κGA, ρI et κ.
"""
function section_props(E, ρ, D_ext, D_int; ν = 0.3)
    A = π / 4 * (D_ext^2 - D_int^2)
    I = π / 64 * (D_ext^4 - D_int^4)
    κ = kappa_cowper(D_int / D_ext; ν = ν)
    return (EI = E * I, ρA = ρ * A, κGA = κ * E / (2 * (1 + ν)) * A, ρI = ρ * I, κ = κ)
end

"Paramètre de cisaillement φ = 12 EI / (κGA Le²) ; nul si κGA est infini."
shear_phi(Le, EI, κGA) = isfinite(κGA) ? 12 * EI / (κGA * Le^2) : 0.0

"""
    beam_element(Le, EI, ρA; κGA = Inf, ρI = 0.0)

Raideur et masse cohérente (4 × 4, ordre w₁, ψ₁, w₂, ψ₂) de l'élément de
Timoshenko à interpolation interdépendante. Par défaut (κGA infini, ρI nul),
c'est l'élément d'Hermite d'Euler-Bernoulli.
"""
function beam_element(Le, EI, ρA; κGA = Inf, ρI = 0.0)
    φ = shear_phi(Le, EI, κGA)
    c = 1 / (1 + φ)
    L2 = Le^2
    K = (EI * c / Le^3) .* [
         12.0     6Le             -12.0    6Le            ;
         6Le      (4 + φ) * L2    -6Le     (2 - φ) * L2   ;
        -12.0    -6Le              12.0   -6Le            ;
         6Le      (2 - φ) * L2    -6Le     (4 + φ) * L2   ]
    # Inertie de translation ρA
    m1 = 13/35 + 7φ/10 + φ^2/3
    m2 = (11/210 + 11φ/120 + φ^2/24) * Le
    m3 = 9/70 + 3φ/10 + φ^2/6
    m4 = -(13/420 + 3φ/40 + φ^2/24) * Le
    m5 = (1/105 + φ/60 + φ^2/120) * L2
    m6 = -(1/140 + φ/60 + φ^2/120) * L2
    Mt = (ρA * Le * c^2) .* [
        m1   m2   m3   m4 ;
        m2   m5  -m4   m6 ;
        m3  -m4   m1  -m2 ;
        m4   m6  -m2   m5 ]
    # Inertie de rotation ρI
    r1 = 6/5
    r2 = (1/10 - φ/2) * Le
    r3 = (2/15 + φ/6 + φ^2/3) * L2
    r4 = (-1/30 - φ/6 + φ^2/6) * L2
    Mr = (ρI * c^2 / Le) .* [
         r1   r2  -r1   r2 ;
         r2   r3  -r2   r4 ;
        -r1  -r2   r1  -r2 ;
         r2   r4  -r2   r3 ]
    return K, Mt .+ Mr
end

# Fonctions de forme sur ξ = (x − x_début) / Le ∈ [0, 1]. À φ = 0 : Hermite, et
# shape_ψ se confond avec la pente shape_dw.
"Déflexion w(ξ) = N · q."
function shape_w(ξ, Le, φ)
    c = 1 / (1 + φ)
    return c .* (2ξ^3 - 3ξ^2 - φ * ξ + 1 + φ,
                 Le * (ξ^3 - (2 + φ / 2) * ξ^2 + (1 + φ / 2) * ξ),
                 -(2ξ^3 - 3ξ^2 - φ * ξ),
                 Le * (ξ^3 - (1 - φ / 2) * ξ^2 - (φ / 2) * ξ))
end

"Pente de l'axe w'(ξ) = dN/dx · q."
function shape_dw(ξ, Le, φ)
    c = 1 / (1 + φ)
    return c .* ((6ξ^2 - 6ξ - φ) / Le,
                 3ξ^2 - (4 + φ) * ξ + 1 + φ / 2,
                 -(6ξ^2 - 6ξ - φ) / Le,
                 3ξ^2 - (2 - φ) * ξ - φ / 2)
end

"Courbure de l'axe w''(ξ) = d²N/dx² · q."
function shape_d2w(ξ, Le, φ)
    c = 1 / (1 + φ)
    return c .* ((12ξ - 6) / Le^2,
                 (6ξ - 4 - φ) / Le,
                 -(12ξ - 6) / Le^2,
                 (6ξ - 2 + φ) / Le)
end

"Rotation de section ψ(ξ) ; un couple appliqué à la section travaille sur ψ."
function shape_ψ(ξ, Le, φ)
    c = 1 / (1 + φ)
    return c .* (6 * (ξ^2 - ξ) / Le,
                 3ξ^2 - (4 + φ) * ξ + 1 + φ,
                 -6 * (ξ^2 - ξ) / Le,
                 3ξ^2 - (2 - φ) * ξ)
end
