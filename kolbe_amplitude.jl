# =============================================================================
# AMPLITUDE DU TAUX ANGULAIRE DE BOUCHE — le fusil libre atteint-il l'ordre de Kolbe ?
#
# Contexte. Le modèle à culasse ENCASTRÉE (harral_a22lr.jl, simulation.jl) donne
# le bon SIGNE de θ̇(t_b) mais une amplitude ~3× trop faible pour les 6 MOA/ms
# mesurés par Kolbe. La roadmap l'attribuait à « la rotation de corps rigide
# manquante ». Ce script teste cette hypothèse quantitativement, sur le modèle
# FUSIL LIBRE de harral_rifle_sweep.jl (canon + boîte + crosse + avant-bras sur
# deux sacs), avec :
#   - excitation par le moment de recul PHYSIQUE, p(t)·A_bore·h_bore, la
#     pression venant de la balistique intérieure couplée (depuis le
#     2026-12-12 ; auparavant un gabarit rééchelonné sur (1+β)·m_p·v) ;
#   - amortissement d'acier léger calé sur les modes de WHIP (pas les sacs).
#
# Ce qu'on lit : θ̇(L, t_b) et le PIC de |θ̇|, canon nu vs tuner, en MOA/ms.
# Référence Kolbe (canon 26", 50 m) : −9,4 MOA/ms nu, +6,0 tuned.
#
# RÉSULTAT (voir BILAN en fin) : l'amplitude (le PIC) est de l'ordre de Kolbe,
# et h_bore la commande. Mais la rotation de corps rigide seule n'y contribue
# que ~0,15 MOA/ms : c'est le WHIP élastique qu'elle EXCITE qui porte l'amplitude.
# En revanche θ̇ À t_b (ce qui fixe le lancement) reste petit et de structure
# opposée à Kolbe : la sortie tombe près d'un rebroussement du whip, et caler
# cet instant exige la géométrie/le t_b réels, non publiés.
#
# Usage :  julia kolbe_amplitude.jl
# =============================================================================

include(joinpath(@__DIR__, "harral_rifle_sweep.jl"))
using Printf

const V0 = 318.0                 # m/s, la vitesse de simulation.jl et rifle_coupled.jl
                                 # (320 jusqu'au 2026-12-12)
const MOAms = (180*60/π) * 1e-3  # rad/s → MOA/ms

# Config d'arme représentative (milieu des plages plausibles du balayage)
const CFG = (x_breech = 0.5, L_fore = 0.25, x_rear = 0.038,
             EI_stock = 1e4, k_rest = 1e5)

# -----------------------------------------------------------------------------
# (0) Estimation analytique : taux angulaire de CORPS RIGIDE dû au recul
#   ω = J·h / I,  I = inertie /CG,  J = impulsion transmise à la culasse AVANT
#   la sortie de la balle, tirée de la balistique couplée (≈ m_p·v, plus la part
#   de la charge). Le jet des gaz, ~30 % de l'impulsion totale de recul, n'agit
#   qu'après la sortie : il ne compte pas pour θ̇(t_b). Jusqu'au 2026-12-12,
#   J valait (1+β)·m_p·v avec β = 0,3, jet compris.
# -----------------------------------------------------------------------------
function rigid_body_rate(; h_bore = 0.0254, m_rifle = M_RIFLE_TOTAL, L_rifle = 1.1)
    J = bore_kinematics(V0).J
    I = m_rifle * L_rifle^2 / 12
    return J * h_bore / I * MOAms          # MOA/ms
end

# -----------------------------------------------------------------------------
# (1) Fusil libre : θ̇(t_b) et pic de |θ̇|, via shoot_rifle (excitation physique
#     + amortissement de whip déjà intégrés).
# -----------------------------------------------------------------------------
shoot(m_tuner; h_bore = 0.0254) =
    shoot_rifle(V0; m_tuner = m_tuner, h_bore = h_bore, CFG...)

function main()
    println("="^76)
    println(" Amplitude du taux angulaire de bouche — fusil libre vs Kolbe")
    println("="^76)

    ω_rig = rigid_body_rate()
    @printf("\n(0) Corps rigide SEUL (analytique), h_bore = 1\" : ω = %.2f MOA/ms\n", ω_rig)
    println("    ⇒ négligeable devant les 6-9 de Kolbe : la rotation de corps rigide")
    println("      n'est pas une source directe d'amplitude, elle EXCITE le whip.\n")

    println("(1) Fusil libre sur deux sacs, recul physique, amortissement d'acier :")
    @printf("    %-8s | %-10s | %-15s | %s\n",
            "tuner", "f_whip Hz", "θ̇(t_b) MOA/ms", "pic |θ̇| MOA/ms")
    println("    " * "-"^58)
    for (lbl, m) in (("nu", 0.0), ("100 g", 0.1), ("200 g", 0.2), ("300 g", 0.3))
        r = shoot(m)
        if r === nothing
            @printf("    %-8s | (config instable — l'arme bascule)\n", lbl)
        else
            @printf("    %-8s | %-10.0f | %+-15.2f | %.1f\n",
                    lbl, r.f1, r.θdot_tb, r.θdot_peak)
        end
    end
    println("\n    Kolbe (mesuré) : nu −9,4 / 200 g +6,0 MOA/ms.")
    # Repère : le même canon ENCASTRÉ (harral_a22lr.jl), amplitude calée sur un
    # pic de projection dynamique de 0,15 in — paramètre libre, pas une mesure.
    # Calculé ici plutôt qu'écrit : la valeur codée en dur jusqu'au 2026-12-12
    # (« nu −1,1 / 200 g +1,8, pic ~10 ») venait de la première version de
    # harral_a22lr.jl, qui calait l'amplitude sur une projection de 1,5 in,
    # c'est-à-dire sur la flèche statique. Ce calage, abandonné le 2026-07-16,
    # gonflait la réponse d'un ordre de grandeur.
    let h = calibrate_h_offset(verbose = false),
        rate(m) = simulate_shot(m, V_LO; h_offset = h).θdot_tb * (180*60/π) * 1e-3
        @printf("    Encastré (harral_a22lr, amplitude calée) : nu %+.2f / 200 g %+.2f MOA/ms.\n",
                rate(0.0), rate(0.2))
    end

    println("\n(2) Sensibilité du PIC de |θ̇| à la hauteur d'âme h_bore (canon nu) :")
    pics = Dict{Float64,Float64}()
    for hb in (0.0254, 0.038, 0.0508)
        r = shoot(0.0; h_bore = hb)
        r === nothing && continue
        pics[hb] = r.θdot_peak
        @printf("    h_bore = %.0f mm : pic |θ̇| = %.1f MOA/ms\n", hb*1e3, r.θdot_peak)
    end

    println("\n" * "-"^76)
    println("BILAN")
    @printf("  • Le PIC de |θ̇| atteint l'ORDRE de Kolbe (%.1f MOA/ms à h_bore = 1\",\n",
            pics[0.0254])
    @printf("    %.1f à 2\"), à partir du seul recul physique : l'amplitude n'est plus\n",
            pics[0.0508])
    println("    un mystère ni un paramètre de calage.")
    @printf("  • Mécanisme précisé : la rotation de corps rigide (%.2f MOA/ms) ne\n", ω_rig)
    println("    fournit pas l'amplitude ; elle EXCITE le whip élastique, qui l'amplifie.")
    println("  • MAIS θ̇ À t_b reste petit et de structure opposée à Kolbe (sortie près")
    println("    d'un rebroussement du whip). Caler cet instant exige la fréquence de")
    println("    whip ET le t_b réels — donc la géométrie de l'arme, non publiée.")
    println("    ⇒ l'amplitude est récupérable ; le calage EXACT sur Kolbe ne l'est pas.")
    println("="^76)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
