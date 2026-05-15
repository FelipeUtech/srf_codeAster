"""
Generador del Code Aster .comm con N materiales Mohr-Coulomb (uno por estrato).

Combina:
  - Lista de estratos del parse_excel (con c, phi, gamma, E, nu, psi, is_elastic)
  - Group_MA del mallador (SUELO_<NOMBRE>)
  - F_LIST configurable
  - Output: .comm (Aster 13.4, Python 2.7 safe)
"""
import argparse
import json
import os
import sys


TEMPLATE_HEADER = '''#
# SRF Code Aster - Talud multi-estrato (generado automaticamente)
# Caso: {case_name}
# Estratos: {n_estratos}  ({list_estratos})
#

DEBUT(LANG='EN', PAR_LOT='NON')

import math

# ============================================================
# PARAMETROS GLOBALES
# ============================================================
GACC = 9.81

F_LIST = {f_list}

# ============================================================
# MALLA
# ============================================================
PRE_IDEAS(UNITE_IDEAS=19, UNITE_MAILLAGE=20)
mesh = LIRE_MAILLAGE(FORMAT='ASTER', UNITE=20)

# En multi-estrato, los bordes internos (interfaces) se comparten
# entre 2 superficies -> ORIE_PEAU_2D falla sin GROUP_MA_SURF.
# Como los bordes nombrados BASE/IZQ/DER/TERRENO son externos, no
# necesitan reorientacion para gravedad+roller, asi que omitimos
# MODI_MAILLAGE.
# mesh = MODI_MAILLAGE(reuse=mesh, MAILLAGE=mesh, ...)

mesh = DEFI_GROUP(reuse=mesh, MAILLAGE=mesh,
                  CREA_GROUP_NO=({crea_group_no},
                                 _F(GROUP_MA='TERRENO', NOM='N_TERR')))

# Modelo plane-strain
model = AFFE_MODELE(MAILLAGE=mesh,
                    AFFE=_F(GROUP_MA=({all_estratos_tuple}),
                            PHENOMENE='MECANIQUE',
                            MODELISATION='D_PLAN'))

# Condiciones de contorno (BC tipo roller)
clim = AFFE_CHAR_MECA(MODELE=model,
                      DDL_IMPO=(_F(GROUP_MA='BASE', DX=0.0, DY=0.0),
                                _F(GROUP_MA='IZQ',  DX=0.0),
                                _F(GROUP_MA='DER',  DX=0.0)))

gravity = AFFE_CHAR_MECA(MODELE=model,
                         PESANTEUR=_F(GRAVITE=GACC,
                                      DIRECTION=(0.0, -1.0, 0.0)))

ramp = DEFI_FONCTION(NOM_PARA='INST',
                     VALE=(0.0, 0.0, 1.0, 1.0),
                     PROL_DROITE='CONSTANT')

listR = DEFI_LIST_REEL(DEBUT=0.0,
                       INTERVALLE=_F(JUSQU_A=1.0, NOMBRE=20))
listI = DEFI_LIST_INST(DEFI_LIST=_F(LIST_INST=listR),
                       ECHEC=_F(EVENEMENT='ERREUR',
                                ACTION='DECOUPE',
                                SUBD_METHODE='MANUEL',
                                SUBD_PAS=4,
                                SUBD_NIVEAU=5))
'''


TEMPLATE_LOOP = '''
# ============================================================
# BUCLE SRF
# ============================================================
log_path = '/work/srf_results.txt'
fout = open(log_path, 'w')
fout.write("# F   converged   u_max[m]\\n")
fout.close()

last_F_ok = 0.0
diverged_F = None

# Propiedades por estrato (constantes durante todo el bucle):
{estrato_dict_code}

for F in F_LIST:
    # Reducir solo materiales no-elasticos
{material_block}

    chmF = AFFE_MATERIAU(MAILLAGE=mesh,
                         AFFE=({affe_list}))

    converged = True
    try:
        resuF = STAT_NON_LINE(MODELE=model,
                              CHAM_MATER=chmF,
                              EXCIT=(_F(CHARGE=clim),
                                     _F(CHARGE=gravity, FONC_MULT=ramp)),
                              COMPORTEMENT=({comportement_list}),
                              INCREMENT=_F(LIST_INST=listI),
                              NEWTON=_F(MATRICE='TANGENTE', REAC_ITER=1),
                              CONVERGENCE=_F(RESI_GLOB_RELA=1.0e-4,
                                             ITER_GLOB_MAXI=60),
                              SOLVEUR=_F(METHODE='MUMPS', NPREC=10, PCENT_PIVOT=50))
    except Exception as e:
        converged = False
        print("[SRF] F={{0:.3f}}  DIVERGE  ({{1}})".format(F, type(e).__name__))
        diverged_F = F

    u_max = -1.0
    if converged:
        try:
            uname = 'U%03d' % int(round(F*100))
            uTab = POST_RELEVE_T(ACTION=_F(OPERATION='EXTRACTION',
                                           INTITULE=uname,
                                           RESULTAT=resuF,
                                           NOM_CHAM='DEPL',
                                           GROUP_NO='N_TERR',
                                           NOM_CMP=('DX','DY'),
                                           INST=1.0))
            tab = uTab.EXTR_TABLE()
            dx_vals = tab.values()['DX']
            dy_vals = tab.values()['DY']
            u_max = 0.0
            for ix in range(len(dx_vals)):
                u_mag = math.sqrt(dx_vals[ix]**2 + dy_vals[ix]**2)
                if u_mag > u_max:
                    u_max = u_mag
            DETRUIRE(CONCEPT=_F(NOM=uTab), INFO=1)
        except Exception as ex2:
            print("[SRF] Warn u_max: {{0}}".format(ex2))

        last_F_ok = F
        print("[SRF] F={{0:.3f}}  CONV  u_max = {{1:.3f}} mm".format(F, u_max*1000))

        try:
            DETRUIRE(CONCEPT=_F(NOM=resuF), INFO=1)
        except Exception:
            pass

    fout = open(log_path, 'a')
    fout.write("{{0:.3f}}  {{1}}  {{2:.6e}}\\n".format(F, 1 if converged else 0, u_max))
    fout.close()

    # Liberar materiales y chmat para siguiente iteracion
    try:
        DETRUIRE(CONCEPT=({destruir_mat}), INFO=1)
    except Exception:
        pass
    try:
        DETRUIRE(CONCEPT=_F(NOM=chmF), INFO=1)
    except Exception:
        pass

    if not converged:
        break

print("")
print("=" * 60)
print("[SRF] FACTOR DE SEGURIDAD (FS) = {{0:.3f}}".format(last_F_ok))
if diverged_F is not None:
    print("      Primera divergencia en F = {{0:.3f}}".format(diverged_F))
print("=" * 60)

FIN()
'''


def _safe_name(s, maxlen=6):
    """Genera un nombre <=8 chars seguro para Aster."""
    out = "".join(c for c in str(s).upper() if c.isalnum())
    return out[:maxlen]


def build_comm(estratos_props, *, case_name="case",
               f_list=None, out_path="srf_talud.comm",
               use_associated=True):
    """
    estratos_props : list of dicts con {horizonte, c_kpa, phi_deg, gamma_kn_m3,
                                         E_mpa, nu, psi_deg, is_elastic}
    """
    if f_list is None:
        f_list = [1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30,
                  1.35, 1.40, 1.45, 1.50, 1.60, 1.70, 1.80, 2.00]

    list_estratos = ", ".join(e["horizonte"] for e in estratos_props)
    n = len(estratos_props)

    # Tuples de grupos
    suelo_groups = [f"'SUELO_{e['horizonte']}'" for e in estratos_props]
    all_estratos_tuple = ", ".join(suelo_groups)

    # ORIE_PEAU: bordes que esperamos
    orie_peau_list = "'BASE','IZQ','DER','TERRENO'"

    # GROUP_NO para extraer u_max en el terreno
    crea_group_no = "_F(GROUP_MA='TERRENO', NOM='N_TERR2')"  # dummy para mantener sintaxis

    # Diccionario en Python con propiedades
    lines_props = []
    for e in estratos_props:
        h = e["horizonte"]
        cval  = (e.get("c_kpa") or 0.0) * 1000.0  # kPa -> Pa
        phi   = e.get("phi_deg") or 0.0
        psi   = e.get("psi_deg") or 0.0
        gamma = e.get("gamma_kn_m3") or 20.0
        rho   = gamma * 1000.0 / 9.81       # kN/m3 -> kg/m3
        E     = (e.get("E_mpa") or 50.0) * 1e6
        nu    = e.get("nu") or 0.30
        is_el = bool(e.get("is_elastic"))
        if not use_associated:
            psi = 0.0
        lines_props.append(
            f"PROP_{_safe_name(h)} = dict(c={cval}, phi={phi}, psi={psi}, "
            f"E={E}, nu={nu}, rho={rho}, is_elastic={is_el})"
        )
    estrato_dict_code = "\n".join(lines_props)

    # Bloque de DEFI_MATERIAU + AFFE_MATERIAU dentro del loop
    material_block_lines = []
    affe_lines = []
    comportement_lines = []
    destruir_lines = []
    for e in estratos_props:
        h = e["horizonte"]
        var_mat = f"M_{_safe_name(h)}"
        prop = f"PROP_{_safe_name(h)}"
        if e.get("is_elastic"):
            # Elastico puro: no se reduce con F
            material_block_lines.append(
                f"    {var_mat} = DEFI_MATERIAU(\n"
                f"        ELAS=_F(E={prop}['E'], NU={prop}['nu'], RHO={prop}['rho'], ALPHA=0.0))"
            )
            comportement_lines.append(
                f"_F(RELATION='ELAS', GROUP_MA='SUELO_{h}', DEFORMATION='PETIT')"
            )
        else:
            material_block_lines.append(
                f"    cF_{_safe_name(h)}   = {prop}['c'] / F\n"
                f"    phiF_{_safe_name(h)} = math.degrees(math.atan(math.tan(math.radians({prop}['phi'])) / F))\n"
                f"    psiF_{_safe_name(h)} = math.degrees(math.atan(math.tan(math.radians({prop}['psi'])) / F))\n"
                f"    {var_mat} = DEFI_MATERIAU(\n"
                f"        ELAS=_F(E={prop}['E'], NU={prop}['nu'], RHO={prop}['rho'], ALPHA=0.0),\n"
                f"        MOHR_COULOMB=_F(PHI=phiF_{_safe_name(h)}, ANGDIL=psiF_{_safe_name(h)}, COHESION=cF_{_safe_name(h)}))"
            )
            comportement_lines.append(
                f"_F(RELATION='MOHR_COULOMB', GROUP_MA='SUELO_{h}', "
                f"DEFORMATION='PETIT', RESI_INTE_RELA=1.0e-6, ITER_INTE_MAXI=100)"
            )
        affe_lines.append(
            f"_F(GROUP_MA='SUELO_{h}', MATER={var_mat})"
        )
        destruir_lines.append(f"_F(NOM={var_mat})")

    material_block = "\n".join(material_block_lines)
    affe_list = ",\n                              ".join(affe_lines)
    comportement_list = ",\n                                            ".join(comportement_lines)
    destruir_mat = ", ".join(destruir_lines)

    body = TEMPLATE_HEADER.format(
        case_name=case_name,
        n_estratos=n,
        list_estratos=list_estratos,
        f_list=list(f_list),
        orie_peau_list=orie_peau_list,
        crea_group_no=crea_group_no,
        all_estratos_tuple=all_estratos_tuple,
    ) + TEMPLATE_LOOP.format(
        estrato_dict_code=estrato_dict_code,
        material_block=material_block,
        affe_list=affe_list,
        comportement_list=comportement_list,
        destruir_mat=destruir_mat,
    )

    with open(out_path, "w") as f:
        f.write(body)
    print(f"[OK] .comm escrito: {out_path}")
    return out_path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--estratos-json", required=True,
                    help="JSON producido por parse_excel.py --out")
    ap.add_argument("--out", default="srf_talud.comm")
    ap.add_argument("--case-name", default="case")
    ap.add_argument("--f-list", default=None,
                    help="Lista coma-separada: 1.0,1.1,1.2,...")
    ap.add_argument("--associated", action="store_true", default=True)
    ap.add_argument("--non-associated", action="store_false", dest="associated")
    args = ap.parse_args()

    with open(args.estratos_json) as f:
        data = json.load(f)
    estratos = data["estratos"]
    f_list = None
    if args.f_list:
        f_list = [float(x) for x in args.f_list.split(",")]
    build_comm(estratos, case_name=args.case_name, f_list=f_list,
               out_path=args.out, use_associated=args.associated)


if __name__ == "__main__":
    main()
