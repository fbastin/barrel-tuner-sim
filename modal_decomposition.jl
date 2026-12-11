# =============================================================================
# QUEL MODE PORTE L'ACCORD ? — décomposition modale exacte de θ̇(L, t_b)
#
# POURQUOI CE SCRIPT (2026-12-10). Les pages du site affirmaient depuis le
# 2026-07-19 que l'accord d'un tuner se joue sur des modes à 2-3 kHz (« modes 5
# et 6, 28 % du débattement chacun »). Ces parts n'avaient jamais été calculées
# par un script du dépôt : elles sont entrées le 2026-07-19 (commit cc12a986)
# avec une « décomposition modale » dont aucun script n'a été versé, et des
# fréquences (281, 2333, 3009 Hz) qu'aucune version du modèle ne produit. La
# correction du 2026-07-27 a remplacé ces fréquences par celles des modes 5 et 6
# du canon NU, sans recalculer les parts. Le calcul est refait ici sur le modèle
# publié, de façon exacte et vérifiable.
#
# MÉTHODE. L'amortissement de Rayleigh est proportionnel (C = αM + βK) : la base
# modale normalisée en masse diagonalise M, C et K, et le schéma de Newmark,
# linéaire, commute avec ce changement de base. θ̇(L, t_b) est donc EXACTEMENT la
# somme de contributions modales, intégrées chacune par le même schéma, sur la
# même grille (1 µs jusqu'à la sortie), lues par la même interpolation à t_b. Le
# script le vérifie avant toute chose : la somme doit redonner simulate_shot à
# 1e-6 MOA/ms près, sinon il s'arrête.
#
# « PART DU DÉBATTEMENT » d'un mode, sur un balayage : sa contribution à l'écart
# entre le réglage où θ̇(t_b) est le plus haut et celui où il est le plus bas.
# Les parts somment à 100 % ; une part négative freine le basculement. La part
# « cov. » (covariance avec θ̇ sur tout le balayage) est donnée en contrôle.
#
# CE QU'IL ÉTABLIT, sur le modèle publié (poutre de Timoshenko depuis le
# 2026-12-10, Rayleigh 1 % sur les modes 1-2) :
#   • l'accord est porté par les modes 3 et 4 — vers 0,5 et 1 kHz une fois le
#     tuner monté et réglé (0,7 et 1,3 kHz canon nu), vus 1,4 et 2,6 fois avant la
#     sortie : ensemble 89 % du débattement en masse et 98 % en porte-à-faux à
#     100 g. À 200 g, le mode 4 porte seul 92 % du balayage en porte-à-faux, le
#     mode 3 le freine (−36 %) et les modes 2 et 5 apportent 23 et 22 % ; ce
#     balayage-là ne fait plus changer θ̇ de signe. Le mode 5 (2,2 kHz canon nu,
#     1,5 à 1,7 kHz tuner monté) apporte de +5 à +22 % ; le fondamental rien ; les
#     modes 6 et suivants à peine plus de 1 %. Les « 28 % » des modes 5 et 6 ne se
#     retrouvent pas ;
#   • ce partage tient à l'amortissement SUPPOSÉ autant qu'au canon : Rayleigh fait
#     croître ζ avec la fréquence (≈2,3 % au mode 3, 4,3 % au mode 4, 7 % au mode 5,
#     11 % au-delà de 2,5 kHz). Plus amortis, les modes 3 et 4 s'éteindraient ;
#     moins amortis, les modes 5 à 7 participeraient. Le tableau [D] chiffre les
#     deux sens, à 100 et à 200 g : c'est la table de décision du protocole de
#     mesure publié. À 200 g, le θ̇ maximal suit celui de 100 g à 0,3 MOA/ms près
#     pour chaque ζ des modes 3-4 ; des modes 5-7 peu amortis n'y relèvent pas le
#     maximum, et l'optimum reste large ([G] : une quarantaine de millimètres,
#     contre deux bandes de 2,5 et 15 mm à 100 g).
# Sous la poutre d'Euler-Bernoulli (jusqu'au 2026-12-10), les modes 3 et 4
# portaient 85 à 105 % du débattement sur les trois balayages, le mode 5 de −2 à
# +17 %, et le mode 3 dominait le balayage à 200 g (77 %). La poutre plus souple
# en cisaillement abaisse les modes 4 et 5 de 1,7 et 2,8 % au réglage (2,5 et
# 3,9 % canon nu) : de quoi décaler leurs phases de sortie de 16 et 46 degrés
# (timoshenko_check.jl).
#
# CE QU'IL N'ÉTABLIT PAS : que le partage soit celui d'un canon réel. Il dépend
# de l'amortissement, que rien ne mesure encore, et, comme le montre l'écart entre
# les deux poutres, de la finesse du modèle dans la bande des modes 4 et 5.
#
# Usage :   julia modal_decomposition.jl          (moins d'une minute)
# =============================================================================

include(joinpath(@__DIR__, "simulation.jl"))
using Printf, LinearAlgebra, Statistics

# Données modales d'un montage : pulsations, composante θ de bouche des modes
# normalisés, forces modales sur la grille, ζ de Rayleigh tel que simulate_shot
# le construit (1 % sur les deux premiers modes DE CE MONTAGE).
struct Montage
    ω::Vector{Float64}
    Φθ::Vector{Float64}
    Φy::Vector{Float64}
    fq::Matrix{Float64}
    ζR::Vector{Float64}
    ts::Vector{Float64}
    ib::Int
    wb::Float64
end

function montage(m_tuner; d_overhang = 0.0, h_offset = H_OFFSET_EFF)
    Ka, Ma = build_system(m_tuner, tuner_inertia(m_tuner); d_overhang = d_overhang)
    dec = eigen(Symmetric(Ka), Symmetric(Ma))
    o = sortperm(dec.values)
    ω = sqrt.(dec.values[o])
    Φ = Matrix(dec.vectors)[:, o]
    for k in axes(Φ, 2)
        Φ[:, k] ./= sqrt(Φ[:, k]' * Ma * Φ[:, k])
    end
    _, α, β = rayleigh_damping(Ma, Ka, ω[1], ω[2], ZETA_DEFAULT, ZETA_DEFAULT)
    ζR = α ./ (2 .* ω) .+ β .* ω ./ 2
    kin = projectile_kinematics(v_muzzle, L)
    ts = collect(0:1e-6:(kin.t_b + 1e-6))        # grille fine de simulate_shot
    n = size(Ka, 1)
    F = reduce(hcat, [force_vector(t, kin.x, n, h_offset; p_of_t = kin.p) for t in ts])
    ib = clamp(searchsortedlast(ts, kin.t_b), 1, length(ts) - 1)
    wb = (kin.t_b - ts[ib]) / (ts[ib+1] - ts[ib])
    return Montage(ω, Φ[end, :], Φ[end-1, :], Φ' * F, ζR, ts, ib, wb)
end

# θ̇(L, t_b) en MOA/ms et contributions modales, pour un jeu de ζ modaux.
# Newmark γ = 1/2, β = 1/4, comme newmark_solve, mode par mode.
function θdot_modal(c::Montage, ζ)
    contrib = zeros(length(c.ω))
    for k in eachindex(c.ω)
        cc = 2ζ[k] * c.ω[k]; kk = c.ω[k]^2
        q = 0.0; qd = 0.0; a = c.fq[k, 1]; qd_b = 0.0
        for i in 1:c.ib
            h = c.ts[i+1] - c.ts[i]
            up = q + h * qd + 0.25h^2 * a
            vp = qd + 0.5h * a
            an = (c.fq[k, i+1] - cc * vp - kk * up) / (1 + 0.5h * cc + 0.25h^2 * kk)
            qn = vp + 0.5h * an
            i == c.ib && (qd_b = qd + (qn - qd) * c.wb)
            q = up + 0.25h^2 * an; qd = qn; a = an
        end
        contrib[k] = moa_per_ms(c.Φθ[k] * qd_b)
    end
    return sum(contrib), contrib
end
θdot_modal(c::Montage) = θdot_modal(c, c.ζR)

# Variantes d'amortissement : ζ imposé à un groupe de modes, Rayleigh ailleurs.
bande(ζh, ks) = c -> [k in ks ? ζh : c.ζR[k] for k in eachindex(c.ω)]

const T_B = projectile_kinematics(v_muzzle, L).t_b
const COURSE = collect(0.0:0.005:0.20)
const MASSES = collect(0.0:0.01:0.40)

function parts(montages)
    rs = [θdot_modal(c) for c in montages]
    tot = first.(rs)
    imax, imin = argmax(tot), argmin(tot)
    D = tot[imax] - tot[imin]
    groupes = [1:1, 2:2, 3:3, 4:4, 5:5, 6:6, 7:7, 8:length(rs[1][2])]
    lignes = map(groupes) do g
        cg = [sum(r[2][g]) for r in rs]
        (g = g, ext = (cg[imax] - cg[imin]) / D, cov = cov(cg, tot) / var(tot))
    end
    return tot, imax, imin, lignes
end

function main()
    println("="^78)
    println(" Décomposition modale exacte de θ̇(L, t_b) — modèle publié (simulation.jl)")
    println("="^78)
    @printf("t_b = %.4f ms ; cible de compensation %.2f MOA/ms\n\n", 1e3T_B, θdot_optimum_MOAms)

    # [0] Garde : la décomposition doit redonner simulate_shot.
    for (m, d) in ((0.0, 0.0), (0.2, 0.0), (0.1, 0.100), (0.2, 0.050))
        a = θdot_modal(montage(m; d_overhang = d))[1]
        b = simulate_shot(m; d_overhang = d, h_offset = H_OFFSET_EFF, verbose = false).θdot_MOAms
        abs(a - b) < 1e-6 || error(@sprintf("décomposition ≠ simulate_shot (%.0f g, %.0f mm) : %+.6f contre %+.6f",
                                            1e3m, 1e3d, a, b))
    end
    println("[0] Somme des contributions modales = simulate_shot à 1e-6 MOA/ms près (4 montages).\n")

    println("[A] Modes aux réglages publiés (ζ : Rayleigh du modèle)")
    for (lab, m, d) in (("canon nu", 0.0, 0.0), ("200 g à la bouche", 0.2, 0.0),
                        ("100 g à 100 mm", 0.1, 0.100), ("200 g à 50 mm", 0.2, 0.050))
        c = montage(m; d_overhang = d)
        tot, con = θdot_modal(c)
        @printf("  %s — θ̇(t_b) = %+.3f MOA/ms\n", lab, tot)
        for k in 1:7
            @printf("    mode %d : %7.1f Hz  %5.2f cycles avant sortie  ζ %5.2f %%  contribution %+7.3f\n",
                    k, c.ω[k] / 2π, T_B * c.ω[k] / 2π, 100c.ζR[k], con[k])
        end
    end

    println("\n[B] Part de chaque mode dans le débattement")
    balayages = (("masse 0-400 g, sans porte-à-faux", [montage(m) for m in MASSES], 1e3 .* MASSES, "g"),
                 ("100 g, porte-à-faux 0-200 mm", [montage(0.1; d_overhang = d) for d in COURSE], 1e3 .* COURSE, "mm"),
                 ("200 g, porte-à-faux 0-200 mm", [montage(0.2; d_overhang = d) for d in COURSE], 1e3 .* COURSE, "mm"))
    for (nom, ms, xs, u) in balayages
        tot, imax, imin, lignes = parts(ms)
        @printf("  %s : θ̇ de %+.2f (%.0f %s) à %+.2f (%.0f %s), débattement %.2f MOA/ms\n",
                nom, tot[imin], xs[imin], u, tot[imax], xs[imax], u, tot[imax] - tot[imin])
        for l in lignes
            nomg = length(l.g) == 1 ? "mode $(first(l.g))" : "modes ≥ $(first(l.g))"
            @printf("    %-10s part %+6.1f %%   (cov. %+6.1f %%)   f : %7.1f → %7.1f Hz\n", nomg,
                    100l.ext, 100l.cov, ms[1].ω[first(l.g)] / 2π, ms[end].ω[first(l.g)] / 2π)
        end
    end

    println("\n[C] Ce que la course du tuner fait à chaque mode (0 → 200 mm)")
    for m in (0.1, 0.2)
        c0 = montage(m); c1 = montage(m; d_overhang = 0.2)
        @printf("  %.0f g :", 1e3m)
        for k in 1:6
            f0 = c0.ω[k] / 2π; f1 = c1.ω[k] / 2π
            @printf("  m%d %+3.0f %% (%.2f cycle)", k, 100(f1 / f0 - 1), T_B * (f0 - f1))
        end
        println()
    end
    println("  (entre parenthèses : recul de la phase de sortie, t_b·Δf)")

    println("\n[D] Sensibilité à l'amortissement — balayages en porte-à-faux, 100 g et 200 g")
    ms100 = balayages[2][2]; ms200 = balayages[3][2]
    stats(ms, fz) = (y = [θdot_modal(c, fz(c))[1] for c in ms];
                     (maximum(y) - minimum(y), maximum(y), 1e3COURSE[argmax(y)], minimum(y)))
    println("  ", " "^24, "100 g : débatt.  θ̇ max (à)      | 200 g : débatt.  θ̇ max (à)      θ̇ min")
    ligne(lab, fz) = begin
        a = stats(ms100, fz); b = stats(ms200, fz)
        @printf("  %-24s        %5.2f   %+5.2f (%3.0f mm) |         %5.2f   %+5.2f (%3.0f mm)  %+5.2f\n",
                lab, a[1], a[2], a[3], b[1], b[2], b[3], b[4])
    end
    ligne("modèle publié (Rayleigh)", c -> c.ζR)
    for ζh in (0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30)
        ligne(@sprintf("modes 3-4 à %4.1f %%", 100ζh), bande(ζh, 3:4))
    end
    for ζh in (0.01, 0.02, 0.03, 0.05)
        ligne(@sprintf("modes 5-7 à %4.1f %%", 100ζh), bande(ζh, 5:7))
    end
    println("  Rayleigh mis à l'échelle (ζ₁ = ζ₂), balayage 200 g et canon nu :")
    nu = montage(0.0)
    for s in (1.0, 2.0, 5.0)
        y = [θdot_modal(c, s .* c.ζR)[1] for c in ms200]
        @printf("    ζ₁ = ζ₂ = %.0f %% : θ̇ max %+.2f (200 g) ; canon nu %+.2f\n", s, maximum(y),
                θdot_modal(nu, s .* nu.ζR)[1])
    end

    println("\n[E] Amplitude restante d'une vibration LIBRE après t_b, exp(−ζ·ω·t_b) — 100 g à 100 mm")
    c = montage(0.1; d_overhang = 0.100)
    @printf("  %-8s", "ζ")
    for k in 3:5; @printf(" | mode %d (%4.0f Hz)", k, c.ω[k] / 2π); end
    println()
    for ζ in (0.01, 0.025, 0.05, 0.10, 0.20)
        @printf("  %5.1f %% ", 100ζ)
        for k in 3:5; @printf(" | %14.0f %%", 100exp(-ζ * c.ω[k] * T_B)); end
        println()
    end

    println("\n[F] Canon nu, taux angulaire commun de 5 MOA/ms : θ = θ̇/ω, y = θ·(y/θ)_mode, a = ω²·y")
    θd = 5 / moa_per_ms(1.0)
    for k in 1:5
        θa = θd / nu.ω[k]; y = θa * abs(nu.Φy[k] / nu.Φθ[k])
        @printf("  mode %d : %7.1f Hz   θ %5.0f µrad   y %8.1f µm   a %5.1f g\n", k, nu.ω[k] / 2π,
                1e6θa, 1e6y, nu.ω[k]^2 * y / 9.80665)
    end

    println("\n[G] Zone à moins de 1 MOA/ms de la cible, 100 g et 200 g, pas de 2,5 mm")
    fin = collect(0.0:0.0025:0.20)
    for m in (0.1, 0.2), (lab0, fz) in (("modèle publié", c -> c.ζR), ("modes 5-7 à 3 %", bande(0.03, 5:7)),
                                         ("modes 5-7 à 1 %", bande(0.01, 5:7)))
        msf = [montage(m; d_overhang = d) for d in fin]
        lab = @sprintf("%3.0f g, %s", 1e3m, lab0)
        y = [θdot_modal(c, fz(c))[1] for c in msf]
        ok = abs.(y .- θdot_optimum_MOAms) .<= 1.0
        zones = String[]; i = 1
        while i <= length(ok)
            if ok[i]
                j = i
                while j < length(ok) && ok[j+1]; j += 1; end
                push!(zones, @sprintf("%.1f-%.1f mm", 1e3fin[i], 1e3fin[j])); i = j + 1
            else
                i += 1
            end
        end
        @printf("  %-23s θ̇ max %+6.2f ; zones : %s\n", lab, maximum(y), isempty(zones) ? "aucune" : join(zones, ", "))
    end
    println("-"^78)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
