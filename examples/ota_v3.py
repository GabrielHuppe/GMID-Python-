import numpy as np
from gmid_python.gmid_lookup import list_luts, load_model

results_dir = "~/sky130_work/gmid_lut"


n = load_model(
    "nfet_01v8",
    corner="tt",
    results_dir=results_dir,
    alias="n",
)
p = load_model(
    "pfet_01v8",
    corner="tt",
    results_dir=results_dir,
    alias="p",
)

# Design constraints
cl = 1e-12  # F
cc = 0.5e-12 #F
sr = 1.5e7  # V/s
gbw = 2e7  # Hz
gain = 40   #dB
vdd = 1.8  # V
cm_min = 0.2    #V
cm_max = 1.0    #V
Itail = 16.66e-6

# Design Parameters
gmid1 = 15  # gm/Id of input pair
gmid3 = 10  # gm/Id of the loaded pair
gmid5 = 10  # gm/id of the tail current
gmid6 = 10  # gm/Id of second stage
gmid7 = 10  # gm/Id of the bias second stage

l1 = 1      # input pair length
l3 = 1.2    # loaded pair length
l5 = 1      # tail current length
l6 = 1.2    # output TX length
l7 = 1      # bias second stage length

k_p2 = 2.2  # p2 = 2.2 * GBW -> 60° PM


if __name__ == "__main__":
    
    gm1  = 2 * np.pi * gbw * cc
    id   = Itail / 2
    gmid_req = gm1 / id                     
    print(f"GBW needs gm/id = {gmid_req:.1f} at Itail/2 (you chose {gmid1})")

    # you can either fix gmid_in and let gm follow, or enforce gm1 -> Id = gm1/gmid_in
    Id_in = gm1 / gmid1                    # current implied by GBW + chosen gm/id
    W_in  = id / p.lookup("ID_W", GM_ID=gmid1, L=l1)
    Vsg1   = p.lookup("VGS", GM_ID=gmid1, L=l1)
    A_in  = p.lookup("GM_GDS", GM_ID=gmid1, L=l1)
    gm_in = gmid1 * id

    # ---------- NMOS mirror load ----------
    W_ld  = id / n.lookup("ID_W", GM_ID=gmid3, L=l3)
    Vgs3 = n.lookup("VGS", GM_ID=gmid3, L=l3)      # = drain voltage of the input pair (diode-connected)
    A_ld  = n.lookup("GM_GDS", GM_ID=gmid3, L=l3)

    # ---------- Bias / headroom checks ----------
    VCM_max = vdd - 0.2 - Vsg1
    Vsd_in  = (vdd - 0.2) - Vgs3     # worst case, vs at its max
    gds_in, gds_ld = gm_in / A_in, (gmid3 * id) / A_ld
    Av1 = gm_in / (gds_in + gds_ld)

    #----------- Tail Current ---------------
    gm5 = gmid5 * Itail
    itail_min = sr*cc
    w5 = Itail / p.lookup("ID_W", GM_ID=gmid5, L=l5)



    # ---------NMOS Second Stage------------------
    gm6   = k_p2 * gm1 * cl / cc            # p2 ~ gm6/CL = k_p2 * GBW
    Id6   = gm6 / gmid6

    # Systematic-offset condition: Vgs6 = Vgs3. Same L and gm/id make Vgs equal,
    # so the current ratio must equal the width ratio.
    W6    = Id6 / n.lookup("ID_W", GM_ID=gmid6, L=l6)
    W3_chk = W6 * id / Id6                 # what W3 should be for zero systematic offset
    Vgs6  = n.lookup("VGS", GM_ID=gmid6, L=l6)

    W7    = Id6 / p.lookup("ID_W", GM_ID=gmid7, L=l7)
    A6    = n.lookup("GM_GDS", GM_ID=gmid6, L=l6)
    A7    = p.lookup("GM_GDS", GM_ID=gmid7, L=l7)
    gds6  = gm6 / A6
    gds7  = gmid7 * Id6 / A7
    Av2   = gm6 / (gds6)

    # ================= Compensation =================
    Rz = (cl + cc) / (gm6 * cc)             # LHP zero placed on p2 (cancels it)
    p2 = gm6 / cl / (2 * np.pi)
    z_rhp_no_Rz = gm6 / cc / (2 * np.pi)

    # ================= Checks =================
    VCM_max = vdd - 0.2 - Vsg1
    Vsd1    = (vdd - 0.2) - Vgs3     # input pair Vsd at max vs
    Vdsat1  = 2 / gmid1
    Vdsat6, Vdsat7 = 2 / gmid6, 2 / gmid7
    Av_tot  = Av1 * Av2
    Itot    = Itail + Id6
    
    l5 = 1
    W5 =30


print("--- Stage 1 ---")
print(f"gm1={id*gmid1*1e6:.1f} uS  gm3={gmid3*id*1e6:.1f} uS  Itail={Itail*1e6:.2f} uA  Id1={id*1e6:.2f} uA")
print(f"M1/M2 PMOS: W={W_in:.2f} um L={l1}  |Vsg|={Vsg1:.3f} V")
print(f"M3/M4 NMOS: W={W_ld:.2f} um L={l3}  Vgs={Vgs3:.3f} V")
print(f"Av1={20*np.log10(Av1):.1f} dB")
print("--- Tail Current ---")
print(f"id5={Itail*1e6:.1f} uA  Id5_SR={itail_min*1e6:.2f} uA   gm5={gm5*1e6:.2f} uS")
print(f"M5 PMOS: W={w5:.2f} um L={l5}")
print("--- Stage 2 ---")
print(f"gm6={gm6*1e6:.1f} uS  Id6={Id6*1e6:.2f} uA")
print(f"M6 NMOS CS: W={W6:.2f} um L={l6}")
print(f"M7 PMOS src: W={W7:.2f} um L={l7}")
print(f"Av2={20*np.log10(Av2):.1f} dB")
print("--- Compensation ---")
print(f"Cc={cc*1e12:.2f} pF  Rz={Rz/1e3:.1f} kOhm  p2={p2/1e6:.1f} MHz  RHP zero (no Rz)={z_rhp_no_Rz/1e6:.1f} MHz")
print("--- Totals ---")
print(f"DC gain={20*np.log10(Av_tot):.1f} dB  Itot={Itot*1e6:.1f} uA  P={Itot*vdd*1e6:.1f} uW")
print("--- Headroom ---")
print(f"Max input CM = {VCM_max:.3f} V")
print(f"M1/M2 Vsd = {Vsd1:.3f} V (Vdsat ~ {Vdsat1:.2f} V) -> {'OK' if Vsd1 > Vdsat1 else 'TRIPLE-CHECK: triode'}")
print(f"M6 Vds = {vdd/2:.2f} V (Vdsat ~ {Vdsat6:.2f}) | M7 Vsd = {vdd-vdd/2:.2f} V (Vdsat ~ {Vdsat7:.2f})")
print(f"Systematic offset: W3 should be {W3_chk:.2f} um (you have {W_ld:.2f}) -> use W3_chk if different")
print(f"Equilibrium equation: S6/S4= {W6*l3/(l6*W_ld):.2f} 2*S7/S5= {2*W7*l5/(W5*l7):.2f}. If exact the design is stable.")
if VCM_max < 0.3:
    print("WARNING: tiny CM range, reduce gm/id_in or accept a low VCM")