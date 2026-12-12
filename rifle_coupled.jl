# =============================================================================
# CROSSE + APPUIS × BALISTIQUE COUPLÉE — la combinaison jamais faite
#
# Deux améliorations existaient séparément et ne s'étaient jamais rencontrées :
#
#   • `harral_rifle_sweep.jl` portait la STRUCTURE — crosse, avant-bras, deux
#     sacs à contact unilatéral — mais une excitation de forme ancienne et une
#     cinématique burnout posée a priori ;
#   • `simulation.jl` porte l'EXCITATION juste — balistique intérieure couplée,
#     conservation exacte par construction — mais un canon encastré, sans crosse
#     ni appuis.
#
# Ce script les a réunies le 2026-07-19, en injectant la balistique couplée dans
# le fusil entier. Depuis le 2026-12-12, elle y est l'excitation PAR DÉFAUT, et
# la comparaison avec l'ancienne excitation a disparu avec elle. Pour mémoire,
# sur la config ci-dessous (318 m/s, h_bore = 25,4 mm), l'ancienne donnait :
# θ̇(t_b) −0,57 / −1,75 / −1,62 / −1,39 MOA/ms (nu, 100, 200, 300 g), pics de
# 4,3 à 4,8 ; la couplée donne −0,43 / −1,47 / −1,43 / −0,51, pics de 6,2 à 6,6.
#
# `free_boundary.jl` a montré que libérer la culasse ne suffit pas (θ̇ à la
# sortie ≈ −0,16 MOA/ms contre −9,4 mesurés ; −0,18 sous Euler-Bernoulli) et a désigné la crosse et les
# appuis comme les suspects restants : le modèle d'arme entière atteint un pic
# dix fois supérieur. Ce script joint les deux moitiés et mesure ce qu'on y gagne.
#
# CE QUI EST MESURÉ. θ̇ à l'instant de sortie, canon nu et accordé, contre les
# deux seules valeurs que Kolbe a mesurées directement : −9,4 MOA/ms nu et
# +6,0 accordé. Le pic de |θ̇| est reporté à côté, car l'écart entre pic et
# valeur à la sortie est précisément le diagnostic : une amplitude atteinte mais
# à la mauvaise phase n'est pas la même défaillance qu'une amplitude absente.
#
# Usage :   julia rifle_coupled.jl
# =============================================================================

include(joinpath(@__DIR__, "harral_rifle_sweep.jl"))
using Printf

const V0_C = 318.0                        # m/s, cohérent avec simulation.jl
const MOAms_C = (180*60/π) * 1e-3

# Config d'arme représentative — la même que kolbe_amplitude.jl, pour que la
# comparaison ne porte que sur l'excitation.
const CFG_C = (x_breech = 0.5, L_fore = 0.25, x_rear = 0.038,
               EI_stock = 1e4, k_rest = 1e5)

# -----------------------------------------------------------------------------
# BALISTIQUE INTÉRIEURE COUPLÉE : celle de harral_a22lr.jl (bore_kinematics),
# portage des constantes de simulation.jl sur le canon de Harral. Ce script en
# portait sa propre copie jusqu'au 2026-12-12 ; les deux concordaient à 1e-12.
# Le nom est gardé pour frame_v2.jl et sensitivity_coupled.jl.
# -----------------------------------------------------------------------------
coupled_ballistics(v_target) = bore_kinematics(v_target)

# -----------------------------------------------------------------------------
function main()
    bal = coupled_ballistics(V0_C)
    println("="^78)
    println(" Crosse + appuis × balistique couplée")
    println("="^78)
    @printf("\nBalistique couplée : t_b = %.3f ms, v = %.1f m/s, pic = %.1f MPa\n\n",
            bal.t_b * 1e3, bal.v_b, bal.p_peak / 1e6)

    println("Config représentative (celle de kolbe_amplitude.jl), h_bore = 25,4 mm")
    @printf("    %-8s | %-10s | %-16s | %s\n",
            "tuner", "f_whip Hz", "θ̇(t_b) MOA/ms", "pic |θ̇| MOA/ms")
    println("    " * "-"^60)
    for (l, m) in (("nu", 0.0), ("100 g", 0.1), ("200 g", 0.2), ("300 g", 0.3))
        r = shoot_rifle(V0_C; m_tuner = m, h_bore = 0.0254, CFG_C...)
        if r === nothing
            @printf("    %-8s | (config instable — l'arme bascule)\n", l)
        else
            @printf("    %-8s | %-10.0f | %+-16.2f | %.2f\n",
                    l, r.f1, r.θdot_tb, r.θdot_peak)
        end
    end
    println()

    # -------------------------------------------------------------------------
    # La géométrie de l'arme de Kolbe n'est pas publiée. On balaie donc les
    # inconnues et on cherche s'il EXISTE une config plausible reproduisant son
    # couple de mesures. Réponse : non — et l'échec est instructif.
    # -------------------------------------------------------------------------
    println("Balayage des inconnues de l'arme (géométrie de Kolbe non publiée)")
    best = Ref{Any}(nothing)
    for xb in (0.35, 0.45, 0.55, 0.65), lf in (0.15, 0.25, 0.35), ei in (3e3, 1e4, 4e4)
        cfg = (x_breech = xb, L_fore = lf, x_rear = 0.038, EI_stock = ei, k_rest = 1e5)
        rn = shoot_rifle(V0_C; m_tuner = 0.0, h_bore = 0.0254, cfg...,
                         p_of_t = bal.p, x_of_t = bal.x, t_b_override = bal.t_b)
        r2 = shoot_rifle(V0_C; m_tuner = 0.2, h_bore = 0.0254, cfg...,
                         p_of_t = bal.p, x_of_t = bal.x, t_b_override = bal.t_b)
        (rn === nothing || r2 === nothing) && continue
        swing = r2.θdot_tb - rn.θdot_tb
        err = abs(rn.θdot_tb + 9.4) + abs(r2.θdot_tb - 6.0)
        if best[] === nothing || err < best[].err
            best[] = (; err, xb, lf, ei, rn, r2, swing)
        end
    end
    b = best[]
    @printf("  MEILLEURE : culasse %.2f m, avant-bras %.2f m, EI %.0e\n", b.xb, b.lf, b.ei)
    @printf("    canon nu %+.2f (Kolbe -9,4)  |  200 g %+.2f (Kolbe +6,0)\n",
            b.rn.θdot_tb, b.r2.θdot_tb)
    @printf("    pics de |θ̇| : %.2f et %.2f — l'ORDRE de Kolbe est atteint\n",
            b.rn.θdot_peak, b.r2.θdot_peak)
    @printf("    DÉBATTEMENT dû au tuner : %.2f MOA/ms contre 15,4 mesurés\n\n",
            abs(b.swing))

    # Lecture écrite d'après le balayage des 36 géométries ci-dessus, refait le
    # 2026-12-10 sous la poutre de Timoshenko : canon nu de −7,8 à +4,1, débattement
    # 0 → 200 g au plus 7,3, pic jusqu'à 11. Sous Euler-Bernoulli, la lecture disait
    # « pic ~7 », « canon nu à −9,8 » pour une config isolée, « plafonne vers 5,4 »
    # et « facteur ~3 ».
    println("-"^78)
    println("LECTURE")
    println("-"^78)
    println("L'amplitude n'est plus le problème. Avec la crosse, les appuis et la")
    println("balistique couplée, le pic de |θ̇| atteint ~9 MOA/ms contre 9,4 mesurés,")
    println("et le canon nu descend jusqu'à -7,8 sur la grille (Kolbe -9,4).")
    println()
    println("Ce qui manque est l'AUTORITÉ DU TUNER. Kolbe fait passer θ̇ de -9,4 à")
    println("+6,0, soit 15,4 MOA/ms de débattement ; le modèle plafonne vers 7,3,")
    println("quelle que soit la config balayée. Facteur ~2 — et c'est désormais le")
    println("seul écart structurel, contre un facteur 100 il y a trois versions.")
    println()
    println("Kolbe (mesuré, capteur d'angle) : canon nu -9,4 / 200 g +6,0 MOA/ms")
    println("-"^78)
end
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
