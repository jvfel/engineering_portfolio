"""Composite girder in sagging bending: NBR 8800 (Annex O) hand check against Eurocode 4.

Illustrative comparison prepared for a portfolio. Not the project's official calculation.
Scope: bending resistance only. Web shear, shear connection, fatigue, serviceability and the
European traffic load model are outside it. Recommended values, no National Annex.
Run:  python composite_girder_eurocode.py
"""
import json, math, os

# ---------------------------------------------------------------- input
INP = dict(
    d=1550.0, bf=650.0, tw=12.5,                      # welded plate girder, mm
    sections={'1-1': dict(tft=12.5, tfb=19.0),        # outer thirds
              '2-2': dict(tft=16.0, tfb=31.5)},       # middle third
    b_slab=1650.0, hc=200.0,                          # slab width as used in the NBR check, thickness, mm
    fy=345.0, fck=40.0,                               # MPa: ASTM A572 Gr. 50 (S355 equivalent), C40/50
    Mg={'1-1': 2741.0, '2-2': 3650.0}, Mq=2667.0,     # characteristic moments, kN.m
    # NBR 8800 results, as printed in the hand check (not recomputed here)
    nbr=dict(Ec=31876.0, aE=6.27, fyd=313.6, fcd=28.6, gG=1.40, gQ=1.50,
             MRd={'1-1': 9130.0, '2-2': 12881.0}, MSd={'1-1': 7838.0, '2-2': 9111.0}),
)
EC = dict(Ea=210000.0, gM0=1.0, gC=1.5, gG=1.35, gQ=1.35)   # EN 1993-1-1, EN 1992-1-1, EN 1990 Annex A2

# ---------------------------------------------------------------- helpers
def steel(tft, tfb):
    d, bf, tw = INP['d'], INP['bf'], INP['tw']
    hw = d - tft - tfb
    parts = [(bf*tfb, tfb/2, bf*tfb**3/12), (tw*hw, tfb + hw/2, tw*hw**3/12), (bf*tft, d - tft/2, bf*tft**3/12)]
    A = sum(p[0] for p in parts)
    y = sum(p[0]*p[1] for p in parts)/A
    Ia = sum(p[2] + p[0]*(p[1] - y)**2 for p in parts)
    return A, y, Ia, hw

def run():
    fcm = INP['fck'] + 8.0
    Ecm = 22000.0*(fcm/10.0)**0.3                     # EN 1992-1-1
    n0 = EC['Ea']/Ecm
    fyd = INP['fy']/EC['gM0']
    fcd = INP['fck']/EC['gC']
    eps = math.sqrt(235.0/INP['fy'])
    res = dict(Ecm=Ecm, n0=n0, fyd=fyd, fcd=fcd, eps=eps, sections={})
    d, bf, tw, b, hc = INP['d'], INP['bf'], INP['tw'], INP['b_slab'], INP['hc']
    for name, s in INP['sections'].items():
        tft, tfb = s['tft'], s['tfb']
        A, ya, Ia, hw = steel(tft, tfb)
        # plastic neutral axis, sagging: slab fully compressed at 0.85 fcd
        Nc = 0.85*fcd*b*hc
        Npla = A*fyd
        Ntf = bf*tft*fyd
        assert Npla > Nc, 'neutral axis in the slab: case not covered'
        if (Npla - Nc)/2 <= Ntf:
            zf, zw, where = (Npla - Nc)/(2*bf*fyd), 0.0, 'top flange'
        else:
            zf, zw, where = tft, ((Npla - Nc)/2 - Ntf)/(tw*fyd), 'web'
        # plastic moment, taken about the top of the steel section
        M = Nc*hc/2 + Npla*(d - ya) - 2*fyd*bf*zf*zf/2 - 2*fyd*tw*zw*(tft + zw/2)
        Mpl = M/1e6
        # web class from the compressed part of the web (EN 1993-1-1, internal part in bending and compression)
        alpha = zw/hw
        ct = hw/tw                                    # weld size not deducted: conservative
        if alpha == 0:
            lim1 = lim2 = float('inf'); cls = 1
        else:
            lim1 = 396*eps/(13*alpha - 1) if alpha > 0.5 else 36*eps/alpha
            lim2 = 456*eps/(13*alpha - 1) if alpha > 0.5 else 41.5*eps/alpha
            cls = 1 if ct <= lim1 else (2 if ct <= lim2 else 3)
        # elastic resistance with the short-term modular ratio, for a like-for-like figure
        btr = b/n0
        Ac = btr*hc
        ytr = (A*ya + Ac*(d + hc/2))/(A + Ac)
        I = Ia + A*(ytr - ya)**2 + btr*hc**3/12 + Ac*(d + hc/2 - ytr)**2
        Wb, Wt = I/ytr, I/(d + hc - ytr)
        Mel_s, Mel_c = Wb*fyd/1e6, n0*Wt*fcd/1e6
        MEd_same = INP['nbr']['MSd'][name]
        MEd_ec = EC['gG']*INP['Mg'][name] + EC['gQ']*INP['Mq']
        MRd_nbr = INP['nbr']['MRd'][name]
        res['sections'][name] = dict(
            A_cm2=A/100, Ia_cm4=Ia/1e4, pna=where, web_comp_mm=zw, alpha=alpha, c_over_t=ct,
            class1_limit=lim1, class2_limit=lim2, web_class=cls, Mpl_Rd=Mpl,
            Mel_Rd=min(Mel_s, Mel_c), Mel_governs='steel' if Mel_s <= Mel_c else 'concrete',
            MRd_nbr=MRd_nbr, MEd_same=MEd_same, MEd_en1990=MEd_ec,
            gain_plastic_pct=(Mpl/MRd_nbr - 1)*100, gain_elastic_pct=(min(Mel_s, Mel_c)/MRd_nbr - 1)*100,
            util_nbr=MEd_same/MRd_nbr, util_ec_same=MEd_same/Mpl, util_ec_en1990=MEd_ec/Mpl,
            MEd_change_pct=(MEd_ec/MEd_same - 1)*100)
    return res

if __name__ == '__main__':
    r = run()
    print(f"Ecm {r['Ecm']:.0f} MPa | n0 {r['n0']:.2f} | fyd {r['fyd']:.1f} | fcd {r['fcd']:.2f}")
    for k, v in r['sections'].items():
        print(f"{k}: web class {v['web_class']} (c/t {v['c_over_t']:.1f}, limit {v['class1_limit']:.0f}) | "
              f"Mpl,Rd {v['Mpl_Rd']:,.0f} | Mel,Rd {v['Mel_Rd']:,.0f} ({v['Mel_governs']}) | NBR {v['MRd_nbr']:,.0f} | "
              f"gain {v['gain_plastic_pct']:+.1f}% | utilisation NBR {v['util_nbr']:.2f}, EC {v['util_ec_same']:.2f}, EC+EN1990 {v['util_ec_en1990']:.2f}")
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'composite_girder_eurocode.json')
    json.dump(r, open(out, 'w'), indent=1)
