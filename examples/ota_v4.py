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


# ---------- Specs ----------
VDD  = 1.8
CL   = 2e-12
GBW  = 20e6
Cc   = 1e-12
k_p2 = 2.2
VOUT = VDD / 2
VCM  = 0.5            # input common-mode you intend to use
Iref = 10e-6           # reference current (ideal sink into M8)

# ---------- Device choices (L in um, gm/id in 1/V) ----------
L_in, gmid_in = 1.0, 12     # M1/M2 PMOS pair
L_ld, gmid_ld = 1.2, 8      # M3/M4 NMOS mirror
L_cs, gmid_cs = 1.2, 8      # M6   NMOS CS
L_b,  gmid_b  = 1.0, 8      # M5/M7/M8 PMOS mirror (SAME L and gm/id -> same Vsg)

vds_cs = VOUT
vds_7 = VDD - VOUT
vds_in = 1
vds_ld = 0.8


# ================= Stage 1 =================
gm1   = 2 * np.pi * GBW * Cc
Id1   = gm1 / gmid_in
Itail = 2 * Id1
W1    = Id1 / p.lookup("ID_W", GM_ID=gmid_in, L=L_in, VDS=vds_in,VBS=0)
Vsg1  = p.lookup("VGS", GM_ID=gmid_in, L=L_in, VDS=vds_in, VBS=0)
A1_in = p.lookup("GM_GDS", GM_ID=gmid_in, L=L_in, VDS=vds_in, VBS=0)
W3    = Id1 / n.lookup("ID_W", GM_ID=gmid_ld, L=L_ld, VDS=vds_ld, VBS=0)
Vgs3  = n.lookup("VGS", GM_ID=gmid_ld, L=L_ld, VDS=vds_ld, VBS=0)
vds_ld = Vgs3
A1_ld = n.lookup("GM_GDS", GM_ID=gmid_ld, L=L_ld, VDS=vds_ld, VBS=0)
Av1   = gm1 / (gm1 / A1_in + gmid_ld * Id1 / A1_ld)

# ================= Stage 2 =================
gm6   = k_p2 * gm1 * CL / Cc
Id6   = gm6 / gmid_cs
W6    = Id6 / n.lookup("ID_W", GM_ID=gmid_cs, L=L_cs, VDS=vds_cs, VBS=0)
W3_chk = W6 * Id1 / Id6                      # zero systematic offset (Vgs6 = Vgs3)
A6    = n.lookup("GM_GDS", GM_ID=gmid_cs, L=L_cs, VDS=vds_cs, VBS=0)

# ================= Bias mirror: M8 (ref), M5 (tail), M7 (2nd-stage load) =================
jd_b   = p.lookup("ID_W", GM_ID=gmid_b, L=L_b)
Vsg_b  = p.lookup("VGS", GM_ID=gmid_b, L=L_b)
A_b    = p.lookup("GM_GDS", GM_ID=gmid_b, L=L_b)
Vdsat_b = 2 / gmid_b                         # replace with LUT Vdsat

W8 = Iref  / jd_b
W5 = Itail / jd_b                            # = W8 * Itail/Iref
W7 = Id6   / jd_b                            # = W8 * Id6/Iref
m5, m7 = Itail / Iref, Id6 / Iref
Vb = VDD - Vsg_b                             # gate voltage of M5/M7/M8

# Second-stage gain and compensation
Av2 = gm6 / (gm6 / A6 + gmid_b * Id6 / A_b)
Rz  = (CL + Cc) / (gm6 * Cc)
p2  = gm6 / CL / (2 * np.pi)

# ================= Headroom checks =================
vs       = VCM + Vsg1                        # tail node voltage
Vsd5     = VDD - vs
VCM_max  = VDD - Vdsat_b - Vsg1
Vsd_in   = vs - Vgs3                         # M1/M2 source-drain
Vdsat_in = 2 / gmid_in
Itot     = Itail + Id6 + Iref

vgs6 = n.lookup("VGS", GM_ID=gmid_cs, L=L_cs, VDS=vds_cs, VBS=0)
vdsat6 = n.lookup("VDSAT", GM_ID=gmid_cs, L=L_cs, VDS=vds_cs, VBS=0)

gm5 = gmid_b*Itail
gm7 = gmid_b*Id6
gm8 = gmid_b*Iref

print("--- Stage 1 ---")
print(f"gm1={gm1*1e6:.1f} uS  Id1={Id1*1e6:.2f} uA  Itail={Itail*1e6:.2f} uA")
print(f"M1/M2 PMOS: W={W1:.2f} um  |Vsg|={Vsg1:.3f} V")
print(f"M3/M4 NMOS: W={W3:.2f} um  Vgs={Vgs3:.3f} V   Av1={20*np.log10(Av1):.1f} dB")
print("--- Stage 2 ---")
print(f"gm6={gm6*1e6:.1f} uS  Id6={Id6*1e6:.2f} uA")
print(f"M6 NMOS: W={W6:.2f} um   (W3 for zero offset = {W3_chk:.2f} um)   Av2={20*np.log10(Av2):.1f} dB")
print("--- Bias mirror (L=%.1f um, gm/id=%g) ---" % (L_b, gmid_b))
print(f"Iref={Iref*1e6:.2f} uA  M8: W={W8:.2f} um  |Vsg|={Vsg_b:.3f} V  -> Vb={Vb:.3f} V")
print(f"M5 (tail): W={W5:.2f} um (x{m5:.2f} of M8)   M7: W={W7:.2f} um (x{m7:.2f} of M8)")
print(f"gm5={gm5*1e6:.1f} uS   gm7={gm7*1e6:.1f} uS   gm8={gm8*1e6:.1f} uS")
print("--- Compensation ---")
print(f"Cc={Cc*1e12:.2f} pF  Rz={Rz/1e3:.1f} kOhm  p2={p2/1e6:.1f} MHz")
print("--- Totals ---")
print(f"DC gain={20*np.log10(Av1*Av2):.1f} dB  Itot={Itot*1e6:.1f} uA  P={Itot*VDD*1e6:.1f} uW ")
print("--- Headroom ---")
print(f"vs={vs:.3f} V at VCM={VCM}  | max VCM={VCM_max:.3f} V")
print(f"M5 Vsd={Vsd5:.3f} V (Vdsat~{Vdsat_b:.2f}) -> {'OK' if Vsd5 > Vdsat_b else 'TRIODE: lower VCM'}")
print(f"M1/M2 Vsd={Vsd_in:.3f} V (Vdsat~{Vdsat_in:.2f}) -> {'OK' if Vsd_in > Vdsat_in else 'TRIODE'}")
print(f"M6 Vgs={vgs6:.2f} V  M6 Vdssat={vdsat6:.2f} V")
print(f"M5 vs M8 Vsd mismatch: {Vsd5:.2f} V vs {Vsg_b:.2f} V -> copy error ~ {abs(Vsd5-Vsg_b)/(A_b/gmid_b)*100:.1f} %")

# ================= Netlist (ngspice, sky130) =================
nf = "sky130_fd_pr__nfet_01v8"; pf = "sky130_fd_pr__pfet_01v8"
print(f"""
* --- netlist ---
Vdd vdd 0 {VDD}
Iref vb 0 {Iref:.3e}
XM8 vb vb vdd vdd {pf} w={W8:.2f} l={L_b}
XM5 vs vb vdd vdd {pf} w={W5:.2f} l={L_b}
XM1 d1 inm vs vdd {pf} w={W1:.2f} l={L_in}
XM2 o1 inp vs vdd {pf} w={W1:.2f} l={L_in}
XM3 d1 d1 0 0 {nf} w={W3_chk:.2f} l={L_ld}
XM4 o1 d1 0 0 {nf} w={W3_chk:.2f} l={L_ld}
XM6 out o1 0 0 {nf} w={W6:.2f} l={L_cs}
XM7 out vb vdd vdd {pf} w={W7:.2f} l={L_b}
Rz o1 nz {Rz:.0f}
Cc nz out {Cc:.3e}
CL out 0 {CL:.3e}""")