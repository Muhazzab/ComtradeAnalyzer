"""Simulated local / remote travelling-wave fault records (COMTRADE 1999, ASCII, 200 kHz) for the Bewley section (sheet SN 53.4).
A 100 km, 132 kV line between two sources. The 50 Hz part is a phasor fault model (each end sees the same fault from its side);
the travelling waves are added on top: the fault launches a voltage step equal to minus the faulted-phase voltage at inception,
split into Clarke modes (ground mode slower and more damped), and each mode runs a Bewley lattice with reflections at both buses
and at the fault. Both recorders are GPS synchronised: same start time, same sample grid; the CFG trigger time is the first
wave's arrival at that end."""
import cmath, math, sys, os, random
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
fs = 200000; f = 50; PRE = 0.05; DUR = 0.12; n = int(DUR * fs); TF = PRE   # fault at 50 ms after the record start (absolute clock)
L = 100.0; z1 = complex(0.03, 0.3); z0 = complex(0.1, 1.0)
v1 = 294.0; v0 = 270.0                 # km/ms: aerial and ground mode
Zc1 = 300.0; Zc0 = 500.0               # surge impedances (ohm)
att1 = 0.0008; att0 = 0.004            # amplitude loss per km
ZB = 60.0                              # bus surge impedance (other lines on the bus)
ZS1 = complex(1, 10); ZS0 = complex(2, 20); ZR1 = complex(2, 15); ZR0 = complex(3, 30)
ES = 132e3 / math.sqrt(3); ER = ES * cmath.rect(1, math.radians(-10))
a = cmath.rect(1, math.radians(120)); w = 2 * math.pi * f
def seq2ph(s0, s1, s2): return [s0 + s1 + s2, s0 + a * a * s1 + a * s2, s0 + a * s1 + a * a * s2]
def par(x, y): return x * y / (x + y)
def phasors(typ, m, Rf, Es, Er, Zs1, Zs0, Zr1, Zr0):
    """pre and post fault V, I phasors (RMS) at the bus of source Es, fault m km from it"""
    ZL1 = z1 * L; ZL0 = z0 * L
    Iload = (Es - Er) / (Zs1 + ZL1 + Zr1); Vf = Es - Iload * (Zs1 + m / L * ZL1)
    Z1 = par(Zs1 + m / L * ZL1, Zr1 + (1 - m / L) * ZL1); Z2 = Z1; Z0 = par(Zs0 + m / L * ZL0, Zr0 + (1 - m / L) * ZL0)
    base, rot = {'AG': ('LG', 0), 'BG': ('LG', 1), 'CG': ('LG', 2), 'BC': ('LL', 0), 'CA': ('LL', 1), 'AB': ('LL', 2),
                 'BCG': ('LLG', 0), 'CAG': ('LLG', 1), 'ABG': ('LLG', 2), 'ABC': ('3P', 0)}[typ]
    if base == 'LG': I1 = Vf / (Z1 + Z2 + Z0 + 3 * Rf); I2 = I1; I0 = I1
    elif base == 'LL': I1 = Vf / (Z1 + Z2 + Rf); I2 = -I1; I0 = 0
    elif base == 'LLG': Zg = Z0 + 3 * Rf; I1 = Vf / (Z1 + par(Z2, Zg)); I2 = -I1 * Zg / (Z2 + Zg); I0 = -I1 * Z2 / (Z2 + Zg)
    else: I1 = Vf / (Z1 + Rf); I2 = 0; I0 = 0
    sh1 = (Zr1 + (1 - m / L) * ZL1) / (Zs1 + ZL1 + Zr1); sh0 = (Zr0 + (1 - m / L) * ZL0) / (Zs0 + ZL0 + Zr0)
    r1 = a ** rot; r2 = a ** (-rot)
    dI1 = I1 * sh1; dI2 = I2 * sh1 * r2 / r1; dI0 = I0 * sh0 / r1
    I1r = Iload + dI1
    V1 = Es - Zs1 * I1r; V2 = -Zs1 * dI2; V0 = -Zs0 * dI0
    return (seq2ph(0, Es - Zs1 * Iload, 0), seq2ph(0, Iload, 0), seq2ph(V0, V1, V2), seq2ph(dI0, I1r, dI2))
def lattice(d, v, tmax, gb, gf, tf):
    """arrivals at the L bus (x = 0) of a unit voltage step launched both ways at x = d: [(time, amplitude of the incident wave)]"""
    out = []; q = [(d, 0.0, -1, 1.0), (d, 0.0, 1, 1.0)]
    while q:
        x, t, dr, A = q.pop()
        if abs(A) < 0.01 or t > tmax: continue
        if dr < 0: x1 = d if x > d + 1e-9 else 0.0
        else: x1 = d if x < d - 1e-9 else L
        dist = abs(x1 - x); t1 = t + dist / v / 1000; A1 = A * math.exp(-dist * (att1 if v == v1 else att0))
        if x1 == 0.0: out.append((t1, A1)); q.append((0.0, t1, 1, A1 * gb))
        elif x1 == L: q.append((L, t1, -1, A1 * gb))
        else: q.append((x1, t1, -dr, A1 * gf)); q.append((x1, t1, dr, A1 * tf))
    return sorted(out)
def case(name, typ, d, Rf, inc_deg):
    # fault inception: phase A voltage angle inc_deg at TF (absolute)
    t_inc = TF; th = math.radians(inc_deg) - w * t_inc
    rot = lambda P: P * cmath.exp(1j * th)
    inst = lambda P, t: (rot(P) * math.sqrt(2) * cmath.exp(1j * w * t)).real
    ends = {'L': (d, ES, ER, ZS1, ZS0, ZR1, ZR0), 'R': (L - d, ER, ES, ZR1, ZR0, ZS1, ZS0)}
    for end, (m, Es, Er, Zs1, Zs0, Zr1, Zr0) in ends.items():
        preV, preI, postV, postI = phasors(typ, m, Rf, Es, Er, Zs1, Zs0, Zr1, Zr0)
        # the voltage step launched at the fault (phase domain), from the pre-fault voltage at the fault point (about the bus voltage)
        Vp = [inst(x, t_inc) for x in preV]
        if typ.endswith('G') and len(typ) == 2: k = 'ABC'.index(typ[0]); dV = [0, 0, 0]; dV[k] = -Vp[k]
        elif typ.endswith('G'): ph = ['ABC'.index(c) for c in typ[:2]]; dV = [0, 0, 0]; [dV.__setitem__(k, -Vp[k]) for k in ph]
        elif typ == 'ABC': dV = [-x for x in Vp]
        else:
            p, q2 = ['ABC'.index(c) for c in typ]; dd = (Vp[p] - Vp[q2]) / 2; dV = [0, 0, 0]; dV[p] = -dd; dV[q2] = dd
        # Clarke modes: 0, alpha, beta (amplitude invariant)
        m0 = sum(dV) / 3; ma = (2 * dV[0] - dV[1] - dV[2]) / 3; mb = (dV[1] - dV[2]) / math.sqrt(3)
        ground = typ.endswith('G')
        surges = []   # (t, [dV_a, dV_b, dV_c], [dI_a, dI_b, dI_c]) at this bus
        for amp, v, Zc, kind in ((m0, v0, Zc0, 0), (ma, v1, Zc1, 1), (mb, v1, Zc1, 2)):
            if abs(amp) < 1: continue
            Zf = Rf if (ground or kind) else 1e9
            gf = -Zc / (Zc + 2 * Zf) if Zf < 1e8 else 0.0; tf = 1 + gf
            gb = (ZB - Zc) / (ZB + Zc)
            for t, A in lattice(m, v, 0.004, gb, gf, tf):
                Vm = amp * A * (1 + gb); Im = -amp * A * (1 - gb) / Zc   # current measured into the line (towards the fault)
                vec = {0: [1, 1, 1], 1: [1, -0.5, -0.5], 2: [0, math.sqrt(3) / 2, -math.sqrt(3) / 2]}[kind]
                surges.append((t_inc + t, [Vm * c for c in vec], [Im * c for c in vec]))
        t_arr = min(s[0] for s in surges)
        rows = []; random.seed(hash(name + end) & 0xffff)
        for kk in range(n):
            t = kk / fs
            if t < t_arr: V = [inst(x, t) for x in preV]; I = [inst(x, t) for x in preI]
            else:
                V = [inst(x, t) for x in postV]
                # 50 Hz part: the fault current builds from the pre-fault value with a DC offset (40 ms)
                I = [inst(postI[j], t) - (inst(postI[j], t_arr) - inst(preI[j], t_arr)) * math.exp(-(t - t_arr) / 0.04) for j in range(3)]
                V = [V[j] - (inst(postV[j], t_arr) - inst(preV[j], t_arr)) * math.exp(-(t - t_arr) / 0.0005) for j in range(3)]
            for ts, dv, di in surges:
                if t >= ts:
                    e = math.exp(-(t - ts) / 0.0003)
                    for j in range(3): V[j] += dv[j] * e; I[j] += di[j] * e
            V = [x + random.gauss(0, 30) for x in V]; I = [x + random.gauss(0, 0.5) for x in I]
            rows.append(f"{kk + 1},{int(round(t * 1e6))}," + ','.join(str(round(x / 1e3 / 0.01)) for x in V) + ',' + ','.join(str(round(x)) for x in I))
        trig = t_arr; ts = lambda s: f"18/12/2026,10:00:{s:09.6f}"
        cfg = f"""{'Local' if end == 'L' else 'Remote'} Sub,{name}_{end},1999
6,6A,0D
1,VA,A,,kV,0.01,0,0,-32767,32767,132000,110,P
2,VB,B,,kV,0.01,0,0,-32767,32767,132000,110,P
3,VC,C,,kV,0.01,0,0,-32767,32767,132000,110,P
4,IA,A,,A,1,0,0,-32767,32767,1200,1,P
5,IB,B,,A,1,0,0,-32767,32767,1200,1,P
6,IC,C,,A,1,0,0,-32767,32767,1200,1,P
50
1
{fs},{n}
{ts(0)}
{ts(trig)}
ASCII
1
"""
        base = f"{out}/{name}_{end}"
        open(base + '.cfg', 'w').write(cfg.replace('\n', '\r\n')); open(base + '.dat', 'w').write('\r\n'.join(rows) + '\r\n')
        print(f"{name}_{end}: {typ} at {d} km from L (Rf {Rf} ohm, inception {inc_deg} deg), first wave at this end {1e3 * (t_arr - TF):.4f} ms after the fault")
CASES = [('AG_10km', 'AG', 10, 0, 90), ('AG_30km', 'AG', 30, 0, 90), ('AG_50km', 'AG', 50, 0, 90), ('AG_70km', 'AG', 70, 0, 90),
         ('AG_90km', 'AG', 90, 0, 90), ('AG_40km_Rf20', 'AG', 40, 20, 60), ('BG_25km', 'BG', 25, 0, -30), ('CA_60km', 'CA', 60, 0, 0), ('BC_30km', 'BC', 30, 0, 0),
         ('BCG_50km', 'BCG', 50, 0, 0), ('ABC_80km', 'ABC', 80, 0, 90)]
for c in (CASES if len(sys.argv) < 3 else [c for c in CASES if c[0] in sys.argv[2:]]): case(*c)
