# =============================================================================
# LA POUTRE DE TIMOSHENKO DU MODÈLE PUBLIÉ : CONTRÔLE, ET CE QU'ELLE A CHANGÉ
#
# HISTORIQUE. Jusqu'au 2026-12-10, simulation.jl utilisait une poutre
# d'Euler-Bernoulli. La page « Tuners et vibrations » tenait la validité du calcul
# pour vérifiée : longueur d'onde égale à une quarantaine de rayons de giration,
# maillage convergé. Le maillage l'était, mais ce rapport ne dit pas que l'erreur
# de la THÉORIE est négligeable. Le cisaillement et l'inertie de rotation de la
# section, que la poutre d'Euler-Bernoulli omet, abaissent une fréquence d'environ
# ½·(k·r_g)²·(1 + E/κG) : 1 à 3 % pour les modes 3 à 5 d'un canon de 24 mm. Or ces
# modes sont vus 1,3 à 4,5 fois avant la sortie (modal_decomposition.jl) : 2 % de
# fréquence y font 15 à 20° de phase à t_b. Ce script l'a établi le 2026-12-10, et
# le modèle publié est passé le jour même à la poutre de Timoshenko
# (beam_element.jl). Il en garde le contrôle :
#
#   [0] l'élément de beam_element.jl : forme fermée contre intégration de ses
#       fonctions de forme, limite d'Euler-Bernoulli, statique exacte ;
#   [1] le modèle publié (20 éléments interdépendants) contre une référence
#       indépendante : 400 éléments linéaires à intégration réduite du
#       cisaillement (pas de verrouillage), superposition des 40 premiers modes
#       (au-delà, la contribution est nulle à 1e-3 MOA/ms) ; et l'écart avec
#       l'ancienne poutre, simulation.jl sous BEAM_THEORY[] = :euler_bernoulli ;
#   [2] les balayages en porte-à-faux, sous les deux poutres, et la référence ;
#   [3] la sensibilité au coefficient de cisaillement.
#
# Même canon, même tuner (corps rigide lié à la SECTION de bouche : sa rotation
# est celle de la section, ψ), même excitation (moment de recul appliqué à
# x = L/20 sur ψ, poids du projectile), même amortissement de Rayleigh (1 % sur
# les modes 1-2 du système considéré), même lecture interpolée à t_b.
#
# κ : coefficient de Cowper (1966) pour un tube épais, Ri/Ro = 0,233 → 0,78.
#
# LECTURE DE L'ANGLE. En Timoshenko, la rotation de section ψ et la pente de l'âme
# w' diffèrent du glissement de cisaillement. La balle suit l'âme (w'), le tuner
# tourne avec la section (ψ). Le modèle publié lit ψ ; la référence donne les deux,
# et [2] borne leur écart sur les balayages.
#
# Usage :   julia timoshenko_check.jl          (environ trois minutes)
# =============================================================================

include(joinpath(@__DIR__, "simulation.jl"))
using Printf, LinearAlgebra

const G_ACIER  = E / (2 * (1 + NU_STEEL))
const κ_COWPER = KAPPA_BARREL                    # Cowper, Ri/Ro = 0,233
const NT      = 400          # éléments de poutre
const N_MODES = 40           # modes superposés

# Référence indépendante : éléments linéaires (w et ψ interpolés séparément),
# cisaillement intégré au milieu de l'élément. Matrices actives, culasse
# encastrée : w = ψ = 0.
function build_timoshenko(m_tuner, J_tuner; d = 0.0, κ = κ_COWPER)
    h = L / NT
    n = 2 * (NT + 1)
    K = zeros(n, n); M = zeros(n, n)
    κGA = κ * G_ACIER * A_sec
    Bs = [-1 / h, -0.5, 1 / h, -0.5]                 # γ = w' − ψ au milieu de l'élément
    Ke = (E * I_sec / h) .* [0 0 0 0; 0 1 0 -1; 0 0 0 0; 0 -1 0 1] .+ (κGA * h) .* (Bs * Bs')
    Mw = (ρA * h / 6) .* [2 1; 1 2]
    Mr = (ρ_steel * I_sec * h / 6) .* [2 1; 1 2]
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

function tir(m_tuner; d = 0.0, κ = κ_COWPER, h_offset = H_OFFSET_EFF)
    Ka, Ma, h = build_timoshenko(m_tuner, tuner_inertia(m_tuner); d = d, κ = κ)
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

# [0] Élément interdépendant : forme fermée contre intégration de Gauss de ses
# fonctions de forme (5 points ; dψ/dx par différence centrée, ψ étant quadratique).
function controle_element()
    Le = L_e
    s = section_props(E, ρ_steel, D_out, D_in; ν = NU_STEEL)
    φ = shear_phi(Le, s.EI, s.κGA)
    K, M = beam_element(Le, s.EI, s.ρA; κGA = s.κGA, ρI = s.ρI)
    gx = (0.0469100770306680, 0.2307653449471585, 0.5, 0.7692346550528415, 0.9530899229693320)
    gw = (0.1184634425280945, 0.2393143352496832, 0.2844444444444444, 0.2393143352496832, 0.1184634425280945)
    Kq = zeros(4, 4); Mq = zeros(4, 4)
    for (ξ, w) in zip(gx, gw)
        Nw = collect(shape_w(ξ, Le, φ)); Nψ = collect(shape_ψ(ξ, Le, φ)); dw = collect(shape_dw(ξ, Le, φ))
        hξ = 1e-6
        dψ = (collect(shape_ψ(ξ + hξ, Le, φ)) .- collect(shape_ψ(ξ - hξ, Le, φ))) ./ (2hξ * Le)
        γ = dw .- Nψ
        Kq .+= (w * Le) .* (s.EI .* (dψ * dψ') .+ s.κGA .* (γ * γ'))
        Mq .+= (w * Le) .* (s.ρA .* (Nw * Nw') .+ s.ρI .* (Nψ * Nψ'))
    end
    Ke, Me = beam_element(Le, s.EI, s.ρA)
    Kh = (s.EI / Le^3) .* [12 6Le -12 6Le; 6Le 4Le^2 -6Le 2Le^2; -12 -6Le 12 -6Le; 6Le 2Le^2 -6Le 4Le^2]
    Mh = (s.ρA * Le / 420) .* [156 22Le 54 -13Le; 22Le 4Le^2 13Le -3Le^2; 54 13Le 156 -22Le; -13Le -3Le^2 -22Le 4Le^2]
    u = K[3:4, 3:4] \ [1.0, 0.0]                       # console d'un élément, effort unité en bout
    w_exact = Le^3 / (3 * s.EI) + Le / s.κGA
    @printf("  κ = %.3f ; φ = %.3f à %d éléments\n", s.κ, φ, N_elements)
    @printf("  forme fermée contre intégration : écart relatif K %.0e, M %.0e\n",
            norm(K - Kq) / norm(K), norm(M - Mq) / norm(M))
    @printf("  limite d'Euler-Bernoulli (φ = 0, ρI = 0) contre Hermite : K %.0e, M %.0e\n",
            norm(Ke - Kh) / norm(Kh), norm(Me - Mh) / norm(Mh))
    @printf("  console d'un élément, effort en bout : flèche %.6e m, exacte %.6e m\n", u[1], w_exact)
    ok = norm(K - Kq) / norm(K) < 1e-9 && norm(M - Mq) / norm(M) < 1e-12 &&
         norm(Ke - Kh) / norm(Kh) < 1e-12 && norm(Me - Mh) / norm(Mh) < 1e-12 &&
         abs(u[1] / w_exact - 1) < 1e-10
    ok || error("beam_element.jl ne passe plus son contrôle")
end

function freqs_pub(m, d; theorie = :timoshenko)
    BEAM_THEORY[] = theorie
    try
        Ka, Ma = build_system(m, tuner_inertia(m); d_overhang = d)
        r = simulate_shot(m; d_overhang = d, h_offset = H_OFFSET_EFF, verbose = false)
        return sort(sqrt.(eigen(Symmetric(Ka), Symmetric(Ma)).values) ./ 2π)[1:7], r.θdot_MOAms, r.θ_at_tb
    finally
        BEAM_THEORY[] = :timoshenko
    end
end

function main()
    println("="^78)
    println(" Poutre de Timoshenko du modèle publié : contrôle, et écart avec Euler-Bernoulli")
    println("="^78)

    println("\n[0] Élément de beam_element.jl")
    controle_element()

    println("\n[1] Fréquences (Hz) et θ̇(t_b) (MOA/ms)")
    @printf("    référence : %d éléments linéaires, %d modes ; κ (Cowper) = %.3f ; G = %.1f GPa\n",
            NT, N_MODES, κ_COWPER, G_ACIER / 1e9)
    for (lab, m, d) in (("canon nu", 0.0, 0.0), ("200 g à la bouche", 0.2, 0.0),
                        ("100 g à 100 mm", 0.1, 0.100), ("200 g à 50 mm", 0.2, 0.050))
        fT, θT, _ = freqs_pub(m, d)
        fE, θE, _ = freqs_pub(m, d; theorie = :euler_bernoulli)
        t = tir(m; d = d)
        println("  $lab")
        @printf("    %-24s %s   θ̇ %+6.3f\n", "simulation.jl", join([@sprintf("%8.1f", x) for x in fT]), θT)
        @printf("    %-24s %s   θ̇ %+6.3f (ψ) %+6.3f (w')\n", "référence (400 él.)",
                join([@sprintf("%8.1f", x) for x in t.f[1:7]]), t.θ̇ψ, t.θ̇w)
        @printf("    %-24s %s   θ̇ %+6.3f\n", "Euler-Bernoulli", join([@sprintf("%8.1f", x) for x in fE]), θE)
        @printf("    %-24s %s\n", "Timoshenko / E-B (%)", join([@sprintf("%8.2f", 100(fT[k] / fE[k] - 1)) for k in 1:7]))
    end

    println("\n[2] Balayages en porte-à-faux (pas de 5 mm ; maximum par parabole)")
    ds = collect(0.0:0.005:0.20)
    for m in (0.1, 0.2)
        pt = [freqs_pub(m, d) for d in ds]
        pe = [freqs_pub(m, d; theorie = :euler_bernoulli) for d in ds]
        rf = [tir(m; d = d) for d in ds]
        yt = [x[2] for x in pt]; ye = [x[2] for x in pe]; yr = [x.θ̇ψ for x in rf]
        a = reperes(ds, yt, [x[3] for x in pt]); b = reperes(ds, ye, [x[3] for x in pe])
        c = reperes(ds, yr, [x.θψ for x in rf])
        @printf("  %.0f g  Timoshenko (publié) : θ̇ max %+.2f à %5.1f mm ; θ = 0 à %5.1f mm ; débattement %5.2f\n",
                1e3m, a[2], 1e3a[1], 1e3a[3], maximum(yt) - minimum(yt))
        @printf("        référence (400 él.) : θ̇ max %+.2f à %5.1f mm ; θ = 0 à %5.1f mm ; écart au publié ≤ %.3f\n",
                c[2], 1e3c[1], 1e3c[3], maximum(abs.(yr .- yt)))
        @printf("        Euler-Bernoulli     : θ̇ max %+.2f à %5.1f mm ; θ = 0 à %5.1f mm ; débattement %5.2f\n",
                b[2], 1e3b[1], 1e3b[3], maximum(ye) - minimum(ye))
        @printf("        écart point à point des deux poutres : jusqu'à %.2f MOA/ms\n", maximum(abs.(yt .- ye)))
        @printf("        lecture ψ ou w' (référence) : écart ≤ %.3f MOA/ms\n",
                maximum(abs(x.θ̇ψ - x.θ̇w) for x in rf))
    end

    println("\n[3] Sensibilité au coefficient de cisaillement, 100 g (référence)")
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
