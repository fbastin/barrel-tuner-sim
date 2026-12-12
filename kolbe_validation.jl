# =============================================================================
# CONTRÔLE de la chaîne de G. Kolbe (Border Barrels) contre le modèle
#   « Using barrel vibrations to tune a barrel »
#   http://www.geoffrey-kolbe.com/articles/rimfire_accuracy/tuning_a_barrel.htm
#
# La chaîne de Kolbe pour la compensation positive COMPLÈTE à 50 m :
#   (a) chute naturelle               : 0.016 MOA par ft/s de vitesse
#       (son programme de trajectoire : hausse de 9,3 MOA à 1010 ft/s et de
#       8,5 MOA à 1060 ft/s pour toucher à la même hauteur) ;
#   (b) sensibilité du temps de sortie : 375 ft/s par ms, mesurée sur un canon
#       de 26 pouces — « The barrel in this case was 26 inches long. » ;
#   (c) taux requis = (a) × (b)        : 6.0 MOA/ms.
# Ses mesures sur banc : canon nu −9,4 MOA/ms (bouche descendante, vertical
# marqué) ; réglé avec 200 g jusqu'à lire +6,0 à la sortie → groupements ronds.
#
# CE QUE CE SCRIPT ÉTABLIT, maillon par maillon :
#   (a) la formule sans traînée g·D²/v³ rend 0,016 MOA par ft/s à v = 317,8 m/s.
#       simulation.jl a pris v₀ = 318 m/s POUR retrouver ce chiffre : l'accord
#       fixe v₀, il ne valide rien. Ce qui se vérifie en revanche, c'est que la
#       traînée (coefficient de l'Eley Tenex mesuré au BRL, BRL-MR-3877) ne
#       change ce maillon que de 1,4 % à cette vitesse.
#   (b) le τ_v PRÉDIT par la balistique intérieure couplée de simulation.jl,
#       comparé à celui de Kolbe À LONGUEUR ÉGALE (26" = 660 mm) : c'est le seul
#       maillon où le modèle est réellement mis à l'épreuve.
#   (c) la cible qui en découle, θ̇* = g·D/(v₀³·τ_v), avec l'un et l'autre τ_v.
#       Avec celui de Kolbe, la formule rend son 6,0 par construction : elle
#       fait le même produit des deux mêmes nombres.
#
# Jusqu'au 2026-12-12, le maillon (b) reposait sur une cinématique « burnout »
# (accélération constante sur 35 % du canon) dont le paramètre avait été choisi
# pour reproduire les 375 ft/s par ms de Kolbe : le script retrouvait donc la
# valeur sur laquelle il était calé, et concluait à une chaîne « entièrement
# reproduite ». Le modèle couplé, lui, PRÉDIT τ_v.
#
# Usage :  julia kolbe_validation.jl
# =============================================================================

include(joinpath(@__DIR__, "simulation.jl"))   # balistique intérieure couplée
using Printf

const IN    = 0.0254
const FPS   = 0.3048              # 1 ft/s → m/s
const G     = 9.80665             # m/s²
const D50M  = 50.0                # portée de référence de Kolbe : 50 MÈTRES
const MOA   = (1/60) * π/180      # 1 MOA en radians
const L26   = 26.0 * IN           # canon de Kolbe = canon du modèle (0,6604 m)
const TAU_KOLBE = 1e-3 / (375.0 * FPS)   # 1 ms pour 375 ft/s → s/(m/s)

moa_at(d) = d * MOA               # taille d'1 MOA à la distance d (m)

# -----------------------------------------------------------------------------
# (a) CHUTE NATURELLE, sans traînée : t = d/v, chute = ½gt² ⇒ d(chute)/dv = −g·d²/v³
# -----------------------------------------------------------------------------
drop_sensitivity_moa_per_fps(v, d) = (G * d^2 / v^3) * FPS / moa_at(d)

# -----------------------------------------------------------------------------
# (a') LA MÊME, AVEC TRAÎNÉE. Masse ponctuelle, tir horizontal, air normal.
#   Eley Tenex : 2,59 g, 5,69 mm ; C_D0(Mach) relevé dans BRL-MR-3877 (McCoy,
#   1990), table 2. Au voisinage de Mach 0,93 la traînée croît vite avec la
#   vitesse : les balles rapides perdent davantage, ce qui RÉDUIT un peu la
#   sensibilité de la chute à v₀.
# -----------------------------------------------------------------------------
const RHO_AIR  = 1.225            # kg/m³
const A_SON    = 340.3            # m/s
const D_TENEX  = 5.69e-3
const M_TENEX  = 2.59e-3
const S_TENEX  = π * D_TENEX^2 / 4
const CD_TENEX = [(0.865, 0.250), (0.875, 0.248), (0.886, 0.252), (0.900, 0.256),
                  (0.913, 0.261), (0.930, 0.276), (0.941, 0.289), (0.946, 0.304)]

function cd_tenex(M)
    pts = CD_TENEX
    M <= pts[1][1] && return pts[1][2]
    if M >= pts[end][1]           # prolongement linéaire au-delà du dernier point
        (m1, c1), (m2, c2) = pts[end-1], pts[end]
        return c2 + (M - m2) * (c2 - c1) / (m2 - m1)
    end
    for k in 1:length(pts)-1
        (m1, c1), (m2, c2) = pts[k], pts[k+1]
        m1 <= M <= m2 && return c1 + (M - m1) * (c2 - c1) / (m2 - m1)
    end
end

# Hauteur au plan x = d d'un tir horizontal à v₀ (RK2, interpolation au plan).
function height_at(v0, d; drag = true, dt = 1e-5)
    x, y, vx, vy = 0.0, 0.0, v0, 0.0
    acc(vx, vy) = begin
        v = hypot(vx, vy)
        k = drag ? 0.5 * RHO_AIR * S_TENEX * cd_tenex(v / A_SON) * v / M_TENEX : 0.0
        (-k * vx, -k * vy - G)
    end
    while true
        ax, ay = acc(vx, vy)
        vxm, vym = vx + ax * dt / 2, vy + ay * dt / 2
        axm, aym = acc(vxm, vym)
        xn, yn = x + vxm * dt, y + vym * dt
        if xn >= d
            return y + (yn - y) * (d - x) / (xn - x)
        end
        x, y, vx, vy = xn, yn, vx + axm * dt, vy + aym * dt
    end
end

dh_dv_mm(v0; drag) = (height_at(v0 + 1, D50M; drag) - height_at(v0 - 1, D50M; drag)) / 2 * 1e3

# =============================================================================
function main()
println("="^78)
println(" Chaîne de G. Kolbe (50 m, .22 LR) confrontée au modèle")
println("="^78)

# --- (a) ---------------------------------------------------------------------
println("\n(a) CHUTE NATURELLE — Kolbe : 0.016 MOA par ft/s à 50 m")
@printf("    %-10s | %-10s | %s\n", "v (ft/s)", "v (m/s)", "MOA par ft/s (sans traînée)")
println("    " * "-"^52)
for vfps in (1000.0, 1035.0, 1043.0, 1085.0, 1100.0)
    v = vfps * FPS
    @printf("    %-10.0f | %-10.1f | %.4f\n", vfps, v, drop_sensitivity_moa_per_fps(v, D50M))
end
let lo = 200.0, hi = 500.0
    for _ in 1:200
        mid = 0.5*(lo+hi)
        drop_sensitivity_moa_per_fps(mid, D50M) > 0.016 ? (lo = mid) : (hi = mid)
    end
    v = 0.5*(lo+hi)
    @printf("    0.0160 MOA par ft/s ⇔ v = %.1f m/s (%.0f ft/s).\n", v, v/FPS)
end
@printf("    Le modèle prend v₀ = %.0f m/s POUR retrouver ce chiffre : l'accord fixe v₀,\n", v_muzzle)
println("    il ne valide rien.")

println("\n(a') LA MÊME, AVEC LA TRAÎNÉE MESURÉE DE L'ELEY TENEX (BRL-MR-3877)")
@printf("    %-8s | %-22s | %-22s | %s\n", "v₀ (m/s)", "sans traînée mm/(m/s)",
        "avec traînée mm/(m/s)", "écart")
println("    " * "-"^70)
for v0 in (308.0, 318.0, 330.0)
    a = dh_dv_mm(v0; drag = false); b = dh_dv_mm(v0; drag = true)
    @printf("    %-8.0f | %-22.3f | %-22.3f | %+.1f %%\n", v0, a, b, 100 * (b / a - 1))
end
e318 = 100 * (dh_dv_mm(v_muzzle; drag = true) / dh_dv_mm(v_muzzle; drag = false) - 1)
@printf("    À %.0f m/s la formule sans traînée tient à %.1f %% près ; elle se dégrade\n",
        v_muzzle, abs(e318))
println("    vite au-delà (montée transsonique de la traînée).")

# --- (b) ---------------------------------------------------------------------
println("\n(b) SENSIBILITÉ DU TEMPS DE SORTIE — prédite par la balistique couplée")
@printf("    Kolbe : 375 ft/s par ms sur 26\", soit τ_v = %.2f µs/(m/s)\n", TAU_KOLBE * 1e6)
@printf("    %-12s | %-10s | %-16s | %s\n", "canon", "t_b (ms)", "τ_v µs/(m/s)", "ft/s par ms")
println("    " * "-"^56)
for (lbl, Lx) in (("610 mm (24\")", 0.610), ("660 mm (26\")", L26),
                  ("711 mm (28\")", 0.711), ("762 mm (30\")", 0.762))
    k = projectile_kinematics(v_muzzle, Lx)
    @printf("    %-12s | %-10.3f | %-16.2f | %.0f\n", lbl, k.t_b * 1e3, k.τ_v * 1e6,
            1e-3 / k.τ_v / FPS)
end
k26 = projectile_kinematics(v_muzzle, L26)
@printf("    À longueur égale (26\") : modèle %.2f contre %.2f mesuré, soit %+.0f %%.\n",
        k26.τ_v * 1e6, TAU_KOLBE * 1e6, 100 * (k26.τ_v / TAU_KOLBE - 1))
println("    L'écart ne tient pas à la longueur : c'est celle du banc de Kolbe.")

# --- (c) ---------------------------------------------------------------------
println("\n(c) TAUX REQUIS POUR COMPENSATION COMPLÈTE À 50 m : θ̇* = g·D/(v₀³·τ_v)")
@printf("    τ_v du modèle (%.2f) : θ̇* = %.2f MOA/ms\n", k26.τ_v * 1e6, θdot_target_MOAms(k26.τ_v))
@printf("    τ_v de Kolbe  (%.2f) : θ̇* = %.2f MOA/ms   [Kolbe : 0.016 × 375 = 6.0]\n",
        TAU_KOLBE * 1e6, θdot_target_MOAms(TAU_KOLBE))
println("    Le second accord est acquis par construction : même produit des deux")
println("    mêmes nombres, et v₀ choisi en (a) pour retrouver le premier.")

println("\n" * "-"^78)
println("BILAN")
@printf("  (a) chute     : reproduite, mais par le choix de v₀ ; traînée : %+.1f %% à %.0f m/s\n",
        e318, v_muzzle)
@printf("  (b) τ_v       : PRÉDIT %.2f contre %.2f mesuré sur la même longueur (%+.0f %%)\n",
        k26.τ_v * 1e6, TAU_KOLBE * 1e6, 100 * (k26.τ_v / TAU_KOLBE - 1))
@printf("  (c) cible     : %.2f MOA/ms avec le modèle, %.2f avec la mesure de Kolbe\n",
        θdot_target_MOAms(k26.τ_v), θdot_target_MOAms(TAU_KOLBE))
println()
println("  La cible de compensation n'est donc connue qu'à ~13 % près : l'écart sur")
println("  τ_v se reporte tel quel sur elle. La confirmation expérimentale du critère")
println("  est l'essai de Kolbe au banc (canon réglé à 6,0, groupements ronds), non")
println("  l'accord numérique des maillons (a) et (c).")
println("="^78)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
