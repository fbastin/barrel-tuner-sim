# =============================================================================
# LA POUTRE D'EULER-BERNOULLI SUFFIT-ELLE DANS LA BANDE QUI PORTE L'ACCORD ?
#
# POURQUOI (2026-12-10). La page « Tuners et vibrations » tenait la validité du
# calcul pour vérifiée dans cette bande : longueur d'onde égale à une quarantaine
# de rayons de giration, maillage convergé. Le maillage l'est (fréquences stables
# à 0,05 % de 20 à 80 éléments). Mais ce rapport ne dit pas que l'erreur de la
# THÉORIE est négligeable. Le cisaillement et l'inertie de rotation de la section,
# que la poutre d'Euler-Bernoulli omet, abaissent une fréquence d'environ
# ½·(k·r_g)²·(1 + E/κG) : 1 à 3 % pour les modes 3 à 5 d'un canon de 24 mm. Or ces
# modes sont vus 1,3 à 4,5 fois avant la sortie (modal_decomposition.jl) : 2 % de
# fréquence y font 15 à 20° de phase à t_b.
#
# MÉTHODE. Même canon, même tuner (corps rigide lié à la SECTION de bouche : sa
# rotation est celle de la section, ψ), même excitation (moment de recul appliqué
# à x = L/20 sur ψ, poids du projectile), même amortissement de Rayleigh (1 % sur
# les modes 1-2 du système considéré), même grille et même lecture interpolée à
# t_b. Seule la poutre change. Éléments linéaires à intégration réduite du
# cisaillement (pas de verrouillage), 400 éléments ; superposition des 40 premiers
# modes (au-delà, la contribution est nulle à 1e-3 MOA/ms, cf.
# modal_decomposition.jl). Convergence vérifiée à 800 éléments : écart < 0,01
# MOA/ms.
#
# CONTRÔLE D'IMPLÉMENTATION. La même poutre, cisaillement rendu 100 fois plus raide
# et inertie de rotation divisée par 100, doit redonner simulation.jl : c'est la
# ligne « E-B (lin.) » des tableaux. (Pas de rigidité infinie : le conditionnement
# de la matrice de masse s'effondrerait.)
#
# κ : coefficient de Cowper (1966) pour un tube épais, Ri/Ro = 0,233 → 0,78. La
# sensibilité à κ est balayée en fin de script (0,6 et 0,9).
#
# LECTURE DE L'ANGLE. En Timoshenko, la rotation de section ψ et la pente de l'âme
# w' diffèrent du glissement de cisaillement. La balle suit l'âme (w'), le tuner
# tourne avec la section (ψ). Les deux sont donnés ; ils diffèrent de quelques
# centièmes de MOA/ms.
#
# Le modèle publié N'EST PAS basculé en Timoshenko : toutes les cotes publiées
# (wiki, PDF, simulateur web, références de contrôle) changeraient. Ce script en
# mesure l'enjeu.
#
# Usage :   julia timoshenko_check.jl          (environ deux minutes)
# =============================================================================

include(joinpath(@__DIR__, "simulation.jl"))
using Printf, LinearAlgebra

const ν_ACIER = 0.3
const G_ACIER = E / (2 * (1 + ν_ACIER))
const RI_RO   = D_in / D_out
const κ_COWPER = 6 * (1 + ν_ACIER) * (1 + RI_RO^2)^2 /
                 ((7 + 6ν_ACIER) * (1 + RI_RO^2)^2 + (20 + 12ν_ACIER) * RI_RO^2)
const NT      = 400          # éléments de poutre
const N_MODES = 40           # modes superposés

# Matrices (actives, culasse encastrée : w = ψ = 0). shear/rotary = false donne la
# limite d'Euler-Bernoulli (×100 sur κGA, ×1/100 sur ρI).
function build_timoshenko(m_tuner, J_tuner; d = 0.0, shear = true, rotary = true, κ = κ_COWPER)
    h = L / NT
    n = 2 * (NT + 1)
    K = zeros(n, n); M = zeros(n, n)
    κGA = (shear ? 1.0 : 100.0) * κ * G_ACIER * A_sec
    Bs = [-1 / h, -0.5, 1 / h, -0.5]                 # γ = w' − ψ au milieu de l'élément
    Ke = (E * I_sec / h) .* [0 0 0 0; 0 1 0 -1; 0 0 0 0; 0 -1 0 1] .+ (κGA * h) .* (Bs * Bs')
    Mw = (ρA * h / 6) .* [2 1; 1 2]
    Mr = ((rotary ? 1.0 : 0.01) * ρ_steel * I_sec * h / 6) .* [2 1; 1 2]
    for e in 1:NT
        idx = [2e - 1, 2e, 2e + 1, 2e + 2]
        K[idx, idx] .+= Ke
        M[[2e - 1, 2e + 1], [2e - 1, 2e + 1]] .+= Mw
        M[[2e, 2e + 2], [2e, 2e + 2]] .+= Mr
    end
    act = 3:n
    Ka = K[act, act]; Ma = M[act, act]
    Ma[end-1, end-1] += m_tuner                      # tuner : y_cdm = w_L + d·ψ_L
    Ma[end-1, end]   += m_tuner * d
    Ma[end, end-1]   += m_tuner * d
    Ma[end, end]     += m_tuner * d^2 + J_tuner
    return Ka, Ma, h
end

# Charges consistantes (fonctions linéaires). Indice actif = indice global − 2.
function charges(t, kin, n, h, h_offset)
    F = zeros(n)
    Mo = kin.p(t) * A_bore * h_offset
    x = X_MOMENT_FRAC * L
    e = clamp(Int(floor(x / h + 1e-9)) + 1, 1, NT); ξ = x / h - (e - 1)
    for (g, w) in ((2e, 1 - ξ), (2e + 2, ξ))
        1 <= g - 2 <= n && (F[g-2] += Mo * w)
    end
    xp = kin.x(t)
    if 0 < xp < L
        e = clamp(Int(floor(xp / h)) + 1, 1, NT); ξ = xp / h - (e - 1)
        for (g, w) in ((2e - 1, 1 - ξ), (2e + 1, ξ))
            1 <= g - 2 <= n && (F[g-2] += -m_p * g_accel * w)
        end
    end
    return F
end

function tir(m_tuner; d = 0.0, shear = true, rotary = true, κ = κ_COWPER, h_offset = H_OFFSET_EFF)
    Ka, Ma, h = build_timoshenko(m_tuner, tuner_inertia(m_tuner); d = d, shear = shear,
                                 rotary = rotary, κ = κ)
    dec = eigen(Symmetric(Ka), Symmetric(Ma))
    o = sortperm(dec.values)[1:N_MODES]
    ω = sqrt.(dec.values[o]); Φ = Matrix(dec.vectors)[:, o]
    for k in 1:N_MODES
        Φ[:, k] ./= sqrt(Φ[:, k]' * Ma * Φ[:, k])
    end
    _, α, β = rayleigh_damping(Ma, Ka, ω[1], ω[2], ZETA_DEFAULT, ZETA_DEFAULT)
    ζ = α ./ (2 .* ω) .+ β .* ω ./ 2
    kin = projectile_kinematics(v_muzzle, L)
    ts = collect(0:1e-6:(kin.t_b + 1e-6)); n = size(Ka, 1)
    fq = Φ' * reduce(hcat, [charges(t, kin, n, h, h_offset) for t in ts])
    ib = clamp(searchsortedlast(ts, kin.t_b), 1, length(ts) - 1)
    wb = (kin.t_b - ts[ib]) / (ts[ib+1] - ts[ib])
    q_b = zeros(N_MODES); qd_b = zeros(N_MODES)
    for k in 1:N_MODES                               # Newmark γ = 1/2, β = 1/4, mode par mode
        cc = 2ζ[k] * ω[k]; kk = ω[k]^2
        q = 0.0; qd = 0.0; a = fq[k, 1]
        for i in 1:ib
            hh = ts[i+1] - ts[i]
            up = q + hh * qd + 0.25hh^2 * a; vp = qd + 0.5hh * a
            an = (fq[k, i+1] - cc * vp - kk * up) / (1 + 0.5hh * cc + 0.25hh^2 * kk)
            qn = up + 0.25hh^2 * an; qdn = vp + 0.5hh * an
            if i == ib
                q_b[k] = q + (qn - q) * wb; qd_b[k] = qd + (qdn - qd) * wb
            end
            q = qn; qd = qdn; a = an
        end
    end
    ψ = Φ[end, :]; pente = (Φ[end-1, :] .- Φ[end-3, :]) ./ h
    return (f = ω ./ 2π, θ̇ψ = moa_per_ms(ψ' * qd_b), θ̇w = moa_per_ms(pente' * qd_b), θψ = ψ' * q_b)
end

# Maximum (parabole sur trois points) et passage de θ par zéro (interpolation linéaire).
function reperes(ds, y, θ)
    i = clamp(argmax(y), 2, length(y) - 1)
    y0, y1, y2 = y[i-1], y[i], y[i+1]
    den = y0 - 2y1 + y2
    δ = den == 0 ? 0.0 : 0.5 * (y0 - y2) / den
    dmax = ds[i] + δ * (ds[2] - ds[1])
    ymax = y1 - 0.25 * (y0 - y2) * δ
    j = findfirst(k -> θ[k] * θ[k+1] < 0, 1:length(θ)-1)
    dzero = j === nothing ? NaN : ds[j] - θ[j] * (ds[j+1] - ds[j]) / (θ[j+1] - θ[j])
    return dmax, ymax, dzero
end

function main()
    println("="^78)
    println(" Euler-Bernoulli (modèle publié) contre Timoshenko — même canon, même tir")
    println("="^78)
    @printf("κ (Cowper, Ri/Ro = %.3f) = %.3f ; G = %.1f GPa ; %d éléments, %d modes\n",
            RI_RO, κ_COWPER, G_ACIER / 1e9, NT, N_MODES)

    println("\n[1] Fréquences (Hz) et θ̇(t_b) (MOA/ms) aux réglages publiés")
    for (lab, m, d) in (("canon nu", 0.0, 0.0), ("200 g à la bouche", 0.2, 0.0),
                        ("100 g à 115 mm", 0.1, 0.115), ("200 g à 65 mm", 0.2, 0.065))
        Ka, Ma = build_system(m, tuner_inertia(m); d_overhang = d)
        fEB = sort(sqrt.(eigen(Symmetric(Ka), Symmetric(Ma)).values) ./ 2π)[1:7]
        pub = simulate_shot(m; d_overhang = d, h_offset = H_OFFSET_EFF, verbose = false).θdot_MOAms
        e = tir(m; d = d, shear = false, rotary = false)
        t = tir(m; d = d)
        println("  $lab")
        @printf("    %-24s %s   θ̇ %+6.3f\n", "simulation.jl", join([@sprintf("%8.1f", x) for x in fEB]), pub)
        @printf("    %-24s %s   θ̇ %+6.3f\n", "E-B (lin.)", join([@sprintf("%8.1f", x) for x in e.f[1:7]]), e.θ̇ψ)
        @printf("    %-24s %s   θ̇ %+6.3f (ψ) %+6.3f (w')\n", "Timoshenko", join([@sprintf("%8.1f", x) for x in t.f[1:7]]),
                t.θ̇ψ, t.θ̇w)
        @printf("    %-24s %s\n", "écart (%)", join([@sprintf("%8.2f", 100(t.f[k] / e.f[k] - 1)) for k in 1:7]))
    end

    println("\n[2] Balayages en porte-à-faux (pas de 5 mm ; maximum par parabole)")
    ds = collect(0.0:0.005:0.20)
    for m in (0.1, 0.2)
        e = [tir(m; d = d, shear = false, rotary = false) for d in ds]
        t = [tir(m; d = d) for d in ds]
        ye = [x.θ̇ψ for x in e]; yt = [x.θ̇ψ for x in t]
        a = reperes(ds, ye, [x.θψ for x in e]); b = reperes(ds, yt, [x.θψ for x in t])
        @printf("  %.0f g  E-B (lin.)  : θ̇ max %+.2f à %5.1f mm ; θ = 0 à %5.1f mm ; débattement %5.2f\n",
                1e3m, a[2], 1e3a[1], 1e3a[3], maximum(ye) - minimum(ye))
        @printf("        Timoshenko  : θ̇ max %+.2f à %5.1f mm ; θ = 0 à %5.1f mm ; débattement %5.2f\n",
                b[2], 1e3b[1], 1e3b[3], maximum(yt) - minimum(yt))
        @printf("        écart point à point : jusqu'à %.2f MOA/ms\n", maximum(abs.(yt .- ye)))
    end

    println("\n[3] Sensibilité au coefficient de cisaillement, 100 g")
    for κ in (0.6, κ_COWPER, 0.9)
        r = [tir(0.1; d = d, κ = κ) for d in ds]
        b = reperes(ds, [x.θ̇ψ for x in r], [x.θψ for x in r])
        @printf("  κ = %.2f : θ̇ max %+.2f à %5.1f mm ; θ = 0 à %5.1f mm\n", κ, b[2], 1e3b[1], 1e3b[3])
    end
    println("-"^78)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
