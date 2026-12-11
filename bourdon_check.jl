# =============================================================================
# DEUX EFFETS ABSENTS DU MODÈLE : LA PRESSION DANS UNE ÂME COURBÉE (EFFET
# BOURDON) ET LA BALLE EN MASSE MOBILE
#
# POURQUOI (2026-12-10). simulation.jl n'excite le canon que par le moment de
# recul et par le poids de la balle. La dynamique des tubes d'arme connaît deux
# autres termes, que ni le modèle ni les pages ne mentionnaient :
#   (a) l'effet Bourdon : dans une âme courbée, la pression pousse la paroi vers
#       l'extérieur de la courbure. Le canon se comporte comme une poutre
#       comprimée par P = p·A_âme, de la culasse au culot de la balle ;
#   (b) la balle en masse mobile : elle suit l'âme, qui bouge, et la paroi doit
#       lui fournir m_p·(ẅ + 2v·ẇ' + v²·w'') (inertie transverse, Coriolis,
#       centripète). Le terme m_p·a·w' s'annule avec la composante transverse
#       de la poussée du gaz sur le culot.
# Les deux agissent aussi sur la flèche statique du canon sous son poids, qui
# devient alors une excitation.
#
# MÉTHODE. Le système de simulation.jl, intégré par le même Newmark (γ = 1/2,
# β = 1/4), sur la même grille de 1 µs jusqu'à la sortie, lu de la même façon
# (interpolation à t_b), mais avec des matrices qui varient dans le temps :
#     M(t) = M + m_p·N·Nᵀ
#     C(t) = C + 2·m_p·v·N·N'ᵀ
#     K(t) = K − p·A_âme·K_G(x_p) + m_p·v²·N·N''ᵀ
# où N, N', N'' sont les fonctions de forme et leurs dérivées au culot (x_p), et
# K_G(x_p) la raideur géométrique des éléments sous pression, intégrée exactement
# sur l'élément que le culot coupe. La pression de culasse est appliquée à toute
# la colonne de gaz : c'est un majorant, la pression décroissant vers le culot.
#
# CONTRÔLE D'IMPLÉMENTATION. Termes coupés, l'intégrateur doit redonner
# simulate_shot à 1e-6 MOA/ms près ; le script s'arrête en erreur sinon.
#
# CE QU'IL ÉTABLIT (sortie du 2026-12-10, poutre de Timoshenko ; mêmes
# conclusions sous Euler-Bernoulli). Pression de crête 99 MPa, soit
# 2,4 kN, 13 % de la charge d'Euler de la console. Mais au pic, la balle n'a
# parcouru que 2,6 mm : la colonne sous pression ne couvre que le pied du canon,
# où l'encastrement annule presque la pente des modes. Effet Bourdon : θ̇(t_b)
# change de 0,005 MOA/ms au plus, flèche statique comprise ; optimum et nœud
# bougent de 0,1 mm au plus. Balle mobile : 0,03 à 0,09 MOA/ms ; optimum déplacé
# de 0,4 mm au plus, nœud de 0,6 mm. Plus de trente fois moins que l'écart entre poutres
# d'Euler-Bernoulli et de Timoshenko (timoshenko_check.jl : 2,5 à 2,8 MOA/ms,
# optimum déplacé de 14 à 15 mm).
#
# NON COUVERT. Un défaut de rectitude du canon, inconnu, qui agirait comme la
# flèche statique (0,24 mm à la bouche pour le canon nu, 0,28 mm avec 100 g à
# 100 mm), à proportion de sa courbure ; la pression qui reste dans l'âme après
# la sortie.
#
# Usage :   julia bourdon_check.jl          (moins d'une minute)
# =============================================================================

include(joinpath(@__DIR__, "simulation.jl"))
using LinearAlgebra, Printf

# Gauss-Legendre à 4 points : N'ᵀN' est de degré 4 (Hermite comme Timoshenko),
# intégré exactement.
const GP_B = (-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526)
const GW_B = (0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538)

# Pente de l'axe w' (fonctions de forme de beam_element.jl) : la pression agit
# sur l'axe de l'âme courbé, la balle suit cet axe.
dN_bourdon(ξ) = collect(shape_dw(ξ, L_e, barrel_phi()))

# ∫₀ˢ N'ᵀN' dx sur un élément : raideur géométrique pour une compression unité.
function kg_partial(s)
    K = zeros(4, 4)
    for (g, w) in zip(GP_B, GW_B)
        x = s / 2 * (g + 1)
        d = dN_bourdon(x / L_e)
        K .+= (w * s / 2) .* (d * d')
    end
    K
end

const KG_FULL = kg_partial(L_e)

# Raideur géométrique de la colonne de gaz [0, x_p], en d.d.l. actifs.
function KG_column(xp, nd)
    KG = zeros(nd, nd)
    xp <= 0 && return KG
    xp = min(xp, L)
    for e in 1:N_elements
        x0 = (e - 1) * L_e
        x0 >= xp && break
        s = min(xp - x0, L_e)
        Kg = s >= L_e * (1 - 1e-12) ? KG_FULL : kg_partial(s)
        ig = (2 * e - 1, 2 * e, 2 * e + 1, 2 * e + 2)
        for a in 1:4, b in 1:4
            ia, ib = ig[a] - 2, ig[b] - 2
            (1 <= ia <= nd && 1 <= ib <= nd) && (KG[ia, ib] += Kg[a, b])
        end
    end
    KG
end

# N, N', N'' en d.d.l. actifs, à l'abscisse x.
function shape_vectors(x, nd)
    e = clamp(Int(floor(x / L_e)) + 1, 1, N_elements)
    ξ = (x - (e - 1) * L_e) / L_e
    Ns = shape_w(ξ, L_e, barrel_phi())
    d1 = dN_bourdon(ξ)
    d2 = shape_d2w(ξ, L_e, barrel_phi())
    N = zeros(nd); D1 = zeros(nd); D2 = zeros(nd)
    for (k, ig) in enumerate((2 * e - 1, 2 * e, 2 * e + 1, 2 * e + 2))
        ia = ig - 2
        if 1 <= ia <= nd
            N[ia] = Ns[k]; D1[ia] = d1[k]; D2[ia] = d2[k]
        end
    end
    N, D1, D2
end

# Flèche statique sous le poids (canon et tuner) : w0 = K⁻¹·F_g, F_g = −g·M·r,
# r valant 1 sur les translations et 0 sur les rotations.
function fleche_statique(Ka, Ma)
    r = [isodd(i) ? 1.0 : 0.0 for i in 1:size(Ka, 1)]
    Ka \ (-g_accel .* (Ma * r))
end

function shot_tv(m; d = 0.0, h = H_OFFSET_EFF, bourdon = false, mobile = false, fleche = false)
    Ka, Ma = build_system(m, tuner_inertia(m); d_overhang = d)
    _, ωs, _ = modal_analysis(Ka, Ma; n_modes = 5)
    Ca, _, _ = rayleigh_damping(Ma, Ka, ωs[1], ωs[2], ZETA_DEFAULT, ZETA_DEFAULT)
    kin = projectile_kinematics(v_muzzle, L)
    nd = size(Ka, 1)
    w0 = fleche ? fleche_statique(Ka, Ma) : zeros(nd)
    function mats(t)
        M = copy(Ma); C = copy(Ca); K = copy(Ka); Fx = zeros(nd)
        xp = kin.x(t)
        if bourdon && xp > 0
            P = kin.p(t) * A_bore
            KG = KG_column(xp, nd)
            K .-= P .* KG
            Fx .+= P .* (KG * w0)
        end
        if mobile && 0 < xp < L
            vp = kin.v(t)
            N, D1, D2 = shape_vectors(xp, nd)
            M .+= m_p .* (N * N')
            C .+= (2 * m_p * vp) .* (N * D1')
            K .+= (m_p * vp^2) .* (N * D2')
            Fx .-= (m_p * vp^2 * dot(D2, w0)) .* N
        end
        M, C, K, Fx
    end
    Fo(t) = force_vector(t, kin.x, nd, h; p_of_t = kin.p)
    hs = 1e-6
    ts = collect(0:hs:(kin.t_b + hs))
    u = zeros(nd); v = zeros(nd)
    M, C, K, Fx = mats(0.0)
    a = M \ (Fo(0.0) .+ Fx .- C * v .- K * u)
    θ = zeros(length(ts)); θd = zeros(length(ts))
    γ, β = 0.5, 0.25
    for i in 1:length(ts)-1
        t1 = ts[i+1]
        up = u .+ hs .* v .+ (hs^2 * (0.5 - β)) .* a
        vp = v .+ (hs * (1 - γ)) .* a
        M, C, K, Fx = mats(t1)
        a = (M .+ (γ * hs) .* C .+ (β * hs^2) .* K) \ (Fo(t1) .+ Fx .- C * vp .- K * up)
        u = up .+ (β * hs^2) .* a
        v = vp .+ (γ * hs) .* a
        θ[i+1] = u[end]; θd[i+1] = v[end]
    end
    ib = clamp(searchsortedlast(ts, kin.t_b), 1, length(ts) - 1)
    w = (kin.t_b - ts[ib]) / (ts[ib+1] - ts[ib])
    (θdot = moa_per_ms(θd[ib] + w * (θd[ib+1] - θd[ib])), θ = θ[ib] + w * (θ[ib+1] - θ[ib]))
end

# Maximum par parabole sur trois points ; nœud par interpolation linéaire.
function sommet_parabole(xs, ys)
    i = argmax(ys)
    (i == 1 || i == length(ys)) && return (xs[i], ys[i])
    y0, y1, y2 = ys[i-1], ys[i], ys[i+1]
    δ = 0.5 * (y0 - y2) / (y0 - 2y1 + y2)
    (xs[i] + δ * (xs[i] - xs[i-1]), y1 - 0.25 * (y0 - y2) * δ)
end
function premier_noeud(xs, θs)
    for i in 1:length(xs)-1
        sign(θs[i]) != sign(θs[i+1]) && return xs[i] + (xs[i+1] - xs[i]) * θs[i] / (θs[i] - θs[i+1])
    end
    NaN
end

function main()
    println("="^78)
    println(" Effet Bourdon et balle en masse mobile, absents de simulation.jl")
    println("="^78)
    kin = projectile_kinematics(v_muzzle, L)
    tg = 0:1e-6:kin.t_b
    ipk = argmax([kin.p(t) for t in tg])
    @printf("\nPression de crête %.0f MPa à t = %.3f ms, balle à %.1f mm de son départ ;\n",
            kin.p(tg[ipk]) / 1e6, tg[ipk] * 1e3, kin.x(tg[ipk]) * 1e3)
    @printf("p·A_âme = %.0f N, charge d'Euler de la console π²EI/4L² = %.0f N (%.0f %%) ;\n",
            kin.p(tg[ipk]) * A_bore, π^2 * EI / (4L^2), 100 * kin.p(tg[ipk]) * A_bore / (π^2 * EI / (4L^2)))
    @printf("m_p·v² à la sortie = %.0f N.\n", m_p * v_muzzle^2)
    for (m, d) in ((0.0, 0.0), (0.100, 0.100))
        Ka, Ma = build_system(m, tuner_inertia(m); d_overhang = d)
        @printf("Flèche statique à la bouche, %3.0f g à %3.0f mm : %.3f mm.\n",
                m * 1e3, d * 1e3, -fleche_statique(Ka, Ma)[end-1] * 1e3)
    end

    println("\nContrôle d'implémentation (termes coupés) contre simulate_shot :")
    for (m, d) in ((0.0, 0.0), (0.100, 0.100), (0.200, 0.050), (0.200, 0.0))
        r0 = simulate_shot(m; d_overhang = d, h_offset = H_OFFSET_EFF, verbose = false)
        r1 = shot_tv(m; d = d)
        @printf("  %3.0f g à %3.0f mm : simulate_shot %+.6f ; ici %+.6f MOA/ms\n",
                m * 1e3, d * 1e3, r0.θdot_MOAms, r1.θdot)
        abs(r1.θdot - r0.θdot_MOAms) < 1e-6 ||
            error("l'intégrateur ne redonne plus simulate_shot : contrôle à refaire")
    end

    variantes = (("modèle publié", (;)),
                 ("+ Bourdon", (; bourdon = true)),
                 ("+ Bourdon et flèche statique", (; bourdon = true, fleche = true)),
                 ("+ balle mobile et flèche", (; mobile = true, fleche = true)),
                 ("les deux", (; bourdon = true, mobile = true, fleche = true)))

    for (m, ds) in ((0.100, 0.0:0.005:0.200), (0.200, 0.0:0.005:0.150))
        @printf("\nBalayage en porte-à-faux, %.0f g (θ̇ en MOA/ms) :\n", m * 1e3)
        base = Float64[]
        for (lab, kw) in variantes
            rs = [shot_tv(m; d = d, kw...) for d in ds]
            y = [r.θdot for r in rs]; th = [r.θ for r in rs]
            isempty(base) && (base = y)
            xo, yo = sommet_parabole(collect(ds) .* 1e3, y)
            @printf("  %-29s max %+.3f à %5.1f mm ; nœud %5.1f mm ; écart au publié ≤ %.3f\n",
                    lab, yo, xo, premier_noeud(collect(ds) .* 1e3, th), maximum(abs.(y .- base)))
        end
    end

    println("\nBalayage en masse, sans porte-à-faux (0 à 400 g) :")
    let ms = 0.0:0.025:0.400, base = Float64[]
        for (lab, kw) in variantes
            y = [shot_tv(m; kw...).θdot for m in ms]
            isempty(base) && (base = y)
            @printf("  %-29s θ̇ de %+.3f à %+.3f ; écart au publié ≤ %.3f\n",
                    lab, minimum(y), maximum(y), maximum(abs.(y .- base)))
        end
    end
    println("\n" * "-"^78)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
