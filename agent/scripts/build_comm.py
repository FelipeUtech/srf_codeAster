"""
Generador del Code Aster .comm con N materiales Mohr-Coulomb (uno por estrato).

Estrategia robusta para taludes criticos:
  1. F_BASE (default 0.5): material reforzado, aplica gravedad desde cero
  2. Para cada F siguiente: ETAT_INIT = resultado anterior, solo se cambia el material
  3. Clip de PHI a 59.5deg (limite Aster 60deg)

Esto permite atravesar taludes que con material original divergen.
"""
import argparse
import json
import os
import sys


TEMPLATE_HEADER = '''#
# SRF Code Aster - Talud multi-estrato (generado automaticamente)
# Caso: {case_name}
# Estratos: {n_estratos}  ({list_estratos})
# Estrategia: ETAT_INIT incremental con F_BASE = {f_base}
#

DEBUT(LANG='EN', PAR_LOT='NON')

import math

# ============================================================
# PARAMETROS GLOBALES
# ============================================================
GACC = 9.81
F_BASE = {f_base}   # Factor base: corrida inicial con material reforzado
F_LIST = {f_list}   # Lista incremental desde F_BASE

PHI_MAX_DEG = 59.5  # limite Aster MC < 60deg

# ============================================================
# MALLA
# ============================================================
PRE_IDEAS(UNITE_IDEAS=19, UNITE_MAILLAGE=20)
mesh = LIRE_MAILLAGE(FORMAT='ASTER', UNITE=20)

mesh = DEFI_GROUP(reuse=mesh, MAILLAGE=mesh,
                  CREA_GROUP_NO=_F(GROUP_MA='TERRENO', NOM='N_TERR'))

# Modelo plane-strain (todos los estratos)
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

# Lista de pasos para rampa de gravedad (etapa BASE)
listR = DEFI_LIST_REEL(DEBUT=0.0,
                       INTERVALLE=_F(JUSQU_A=1.0, NOMBRE=20))
listI = DEFI_LIST_INST(DEFI_LIST=_F(LIST_INST=listR),
                       ECHEC=_F(EVENEMENT='ERREUR',
                                ACTION='DECOUPE',
                                SUBD_METHODE='MANUEL',
                                SUBD_PAS=4,
                                SUBD_NIVEAU=5))

# Lista para etapas posteriores: re-equilibrar entre INST=1.0 y 2.0
# (gravedad ya esta totalmente aplicada, solo cambia el material)
listR2 = DEFI_LIST_REEL(DEBUT=1.0,
                        INTERVALLE=_F(JUSQU_A=2.0, NOMBRE=10))
listI2 = DEFI_LIST_INST(DEFI_LIST=_F(LIST_INST=listR2),
                        ECHEC=_F(EVENEMENT='ERREUR',
                                 ACTION='DECOUPE',
                                 SUBD_METHODE='MANUEL',
                                 SUBD_PAS=4,
                                 SUBD_NIVEAU=5))

# Funcion rampa que mantiene gravedad=1.0 entre INST=1.0 y N+1.0
ramp2 = DEFI_FONCTION(NOM_PARA='INST',
                      VALE=(0.0, 0.0, 1.0, 1.0, 100.0, 1.0),
                      PROL_DROITE='CONSTANT')

# Lista global de instantes para todas las etapas:
# INST=0..1 -> etapa BASE
# INST=1..2 -> etapa F[1]
# INST=2..3 -> etapa F[2]  ...
# Generamos suficientes pasos para todas las etapas previstas (max ~30 etapas)
lstRall = DEFI_LIST_REEL(DEBUT=0.0,
                         INTERVALLE=(_F(JUSQU_A=1.0,  NOMBRE=20),
                                     _F(JUSQU_A=30.0, PAS=0.1)))
lstIall = DEFI_LIST_INST(DEFI_LIST=_F(LIST_INST=lstRall),
                         ECHEC=_F(EVENEMENT='ERREUR',
                                  ACTION='DECOUPE',
                                  SUBD_METHODE='MANUEL',
                                  SUBD_PAS=4,
                                  SUBD_NIVEAU=5))
'''


TEMPLATE_BODY = '''
# ============================================================
# PROPIEDADES POR ESTRATO
# ============================================================
{estrato_dict_code}

# Helper para reducir parametros (sin DEFI_MATERIAU - solo escala numerica)
def reduce_params(F, props):
    if props['is_elastic']:
        return None
    cF   = props['c']  / F
    phiF = math.degrees(math.atan(math.tan(math.radians(props['phi'])) / F))
    psiF = math.degrees(math.atan(math.tan(math.radians(props['psi'])) / F))
    if phiF > PHI_MAX_DEG:
        phiF = PHI_MAX_DEG
    if psiF > PHI_MAX_DEG:
        psiF = PHI_MAX_DEG
    return cF, phiF, psiF


# ============================================================
# LOG DE RESULTADOS
# ============================================================
log_path = '/work/srf_results.txt'
fout = open(log_path, 'w')
fout.write("# F   converged   u_max[m]   nota\\n")
fout.close()

last_F_ok  = 0.0
diverged_F = None
resu_prev  = None     # se actualiza con el ultimo resultado convergido

# ============================================================
# ETAPA 1: F = F_BASE  (material reforzado, gravedad desde cero)
# ============================================================
print("")
print("=" * 60)
print("[SRF] Etapa BASE: F = {{0:.3f}}".format(F_BASE))
print("=" * 60)

{material_block_base}

chmBASE = AFFE_MATERIAU(MAILLAGE=mesh, AFFE=({affe_list_base}))

try:
    resu = STAT_NON_LINE(MODELE=model,
                         CHAM_MATER=chmBASE,
                         EXCIT=(_F(CHARGE=clim),
                                _F(CHARGE=gravity, FONC_MULT=ramp)),
                         COMPORTEMENT=({comportement_list}),
                         INCREMENT=_F(LIST_INST=listI),
                         NEWTON=_F(MATRICE='TANGENTE', REAC_ITER=1),
                         CONVERGENCE=_F(RESI_GLOB_RELA=1.0e-4,
                                        ITER_GLOB_MAXI=60),
                         SOLVEUR=_F(METHODE='MUMPS', NPREC=10, PCENT_PIVOT=50))
    last_F_ok = F_BASE
    resu_prev = resu
    print("[SRF] F={{0:.3f}}  CONV  (etapa BASE)".format(F_BASE))
    fout = open(log_path, 'a')
    fout.write("{{0:.3f}}  1  0.0  BASE\\n".format(F_BASE))
    fout.close()
except Exception as e:
    print("[SRF] F={{0:.3f}}  DIVERGE BASE ({{1}}) - PROYECTO INESTABLE BAJO PROPIA GRAVEDAD".format(F_BASE, type(e).__name__))
    fout = open(log_path, 'a')
    fout.write("{{0:.3f}}  0  -1  BASE_FAIL\\n".format(F_BASE))
    fout.close()
    print("[SRF] FACTOR DE SEGURIDAD (FS) < {{0:.3f}}".format(F_BASE))
    FIN()

# ============================================================
# ETAPA 2..N: ETAT_INIT incremental, subir F hasta divergencia
# ============================================================
T_PREV = 1.0
for idx, F in enumerate(F_LIST):
    if F <= F_BASE + 1e-6:
        continue   # F_BASE ya esta hecho

    T_NEW = T_PREV + 1.0   # cada nueva F avanza INST en 1.0

{material_block_step}

    chmF = AFFE_MATERIAU(MAILLAGE=mesh, AFFE=({affe_list_step}))

    converged = True
    try:
        resu = STAT_NON_LINE(reuse=resu_prev,
                             MODELE=model,
                             CHAM_MATER=chmF,
                             EXCIT=(_F(CHARGE=clim),
                                    _F(CHARGE=gravity, FONC_MULT=ramp2)),
                             ETAT_INIT=_F(EVOL_NOLI=resu_prev,
                                          INST=T_PREV),
                             COMPORTEMENT=({comportement_list}),
                             INCREMENT=_F(LIST_INST=lstIall,
                                          INST_INIT=T_PREV,
                                          INST_FIN=T_NEW),
                             NEWTON=_F(MATRICE='TANGENTE', REAC_ITER=1),
                             CONVERGENCE=_F(RESI_GLOB_RELA=1.0e-4,
                                            ITER_GLOB_MAXI=60),
                             SOLVEUR=_F(METHODE='MUMPS', NPREC=10, PCENT_PIVOT=50))
        resu_prev = resu
    except Exception as e:
        converged = False
        print("[SRF] F={{0:.3f}}  DIVERGE ({{1}})".format(F, type(e).__name__))
        diverged_F = F

    u_max = -1.0
    if converged:
        try:
            uname = 'U%03d' % int(round(F*100))
            uTab = POST_RELEVE_T(ACTION=_F(OPERATION='EXTRACTION',
                                           INTITULE=uname,
                                           RESULTAT=resu,
                                           NOM_CHAM='DEPL',
                                           GROUP_NO='N_TERR',
                                           NOM_CMP=('DX','DY'),
                                           INST=T_NEW))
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
        T_PREV = T_NEW
        print("[SRF] F={{0:.3f}}  CONV  u_max = {{1:.3f}} mm".format(F, u_max*1000))

    fout = open(log_path, 'a')
    fout.write("{{0:.3f}}  {{1}}  {{2:.6e}}  step{{3}}\\n".format(
        F, 1 if converged else 0, u_max, idx))
    fout.close()

    # Liberar materiales y chmat
    try:
        DETRUIRE(CONCEPT=({destruir_mat_step}), INFO=1)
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
    out = "".join(c for c in str(s).upper() if c.isalnum())
    return out[:maxlen]


def build_comm(estratos_props, *, case_name="case",
               f_list=None, out_path="srf_talud.comm",
               use_associated=True, f_base=0.5):
    """
    estratos_props : list of dicts con {horizonte, c_kpa, phi_deg, gamma_kn_m3,
                                         E_mpa, nu, psi_deg, is_elastic}
    f_base         : factor para la corrida base (debe converger con seguridad)
    f_list         : lista creciente desde f_base hasta el FS esperado
    """
    if f_list is None:
        f_list = [f_base, 0.7, 0.85, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0]
    # asegurar que f_base es el primero
    if f_list[0] != f_base:
        f_list = [f_base] + [f for f in f_list if f > f_base + 1e-6]

    list_estratos = ", ".join(e["horizonte"] for e in estratos_props)
    n = len(estratos_props)

    suelo_groups = [f"'SUELO_{e['horizonte']}'" for e in estratos_props]
    all_estratos_tuple = ", ".join(suelo_groups)

    # Diccionario con propiedades (creado UNA vez)
    lines_props = []
    for e in estratos_props:
        h = e["horizonte"]
        cval  = (e.get("c_kpa") or 0.0) * 1000.0   # kPa -> Pa
        phi   = e.get("phi_deg") or 0.0
        psi   = e.get("psi_deg") or 0.0
        if not use_associated:
            psi = 0.0
        gamma = e.get("gamma_kn_m3") or 20.0
        rho   = gamma * 1000.0 / 9.81
        E     = (e.get("E_mpa") or 50.0) * 1e6
        nu    = e.get("nu") or 0.30
        is_el = bool(e.get("is_elastic"))
        lines_props.append(
            f"PROP_{_safe_name(h)} = dict(c={cval}, phi={phi}, psi={psi}, "
            f"E={E}, nu={nu}, rho={rho}, is_elastic={is_el})"
        )
    estrato_dict_code = "\n".join(lines_props)

    # Bloque BASE: define materiales con F_BASE inline
    mat_lines_base = []
    affe_lines_base = []
    comportement_lines = []
    for e in estratos_props:
        h = e["horizonte"]
        sh = _safe_name(h)
        var = f"M_{sh}_B"
        prop = f"PROP_{sh}"
        if e.get("is_elastic"):
            mat_lines_base.append(
                f"{var} = DEFI_MATERIAU(\n"
                f"    ELAS=_F(E={prop}['E'], NU={prop}['nu'], RHO={prop}['rho'], ALPHA=0.0))"
            )
            comportement_lines.append(
                f"_F(RELATION='ELAS', GROUP_MA='SUELO_{h}', DEFORMATION='PETIT')"
            )
        else:
            mat_lines_base.append(
                f"_v_{sh} = reduce_params(F_BASE, {prop})\n"
                f"{var} = DEFI_MATERIAU(\n"
                f"    ELAS=_F(E={prop}['E'], NU={prop}['nu'], RHO={prop}['rho'], ALPHA=0.0),\n"
                f"    MOHR_COULOMB=_F(PHI=_v_{sh}[1], ANGDIL=_v_{sh}[2], COHESION=_v_{sh}[0]))"
            )
            comportement_lines.append(
                f"_F(RELATION='MOHR_COULOMB', GROUP_MA='SUELO_{h}', "
                f"DEFORMATION='PETIT', RESI_INTE_RELA=1.0e-6, ITER_INTE_MAXI=100)"
            )
        affe_lines_base.append(f"_F(GROUP_MA='SUELO_{h}', MATER={var})")
    material_block_base = "\n".join(mat_lines_base)
    affe_list_base = ",\n                              ".join(affe_lines_base)
    comportement_list = ",\n                                       ".join(comportement_lines)

    # Bloque STEP: dentro del loop, recibe F
    mat_lines_step = []
    affe_lines_step = []
    destruir_step = []
    for e in estratos_props:
        h = e["horizonte"]
        sh = _safe_name(h)
        var = f"M_{sh}_S"
        prop = f"PROP_{sh}"
        if e.get("is_elastic"):
            mat_lines_step.append(
                f"    {var} = DEFI_MATERIAU(\n"
                f"        ELAS=_F(E={prop}['E'], NU={prop}['nu'], RHO={prop}['rho'], ALPHA=0.0))"
            )
        else:
            mat_lines_step.append(
                f"    _v_{sh} = reduce_params(F, {prop})\n"
                f"    {var} = DEFI_MATERIAU(\n"
                f"        ELAS=_F(E={prop}['E'], NU={prop}['nu'], RHO={prop}['rho'], ALPHA=0.0),\n"
                f"        MOHR_COULOMB=_F(PHI=_v_{sh}[1], ANGDIL=_v_{sh}[2], COHESION=_v_{sh}[0]))"
            )
        affe_lines_step.append(f"_F(GROUP_MA='SUELO_{h}', MATER={var})")
        destruir_step.append(f"_F(NOM={var})")
    material_block_step = "\n".join(mat_lines_step)
    affe_list_step = ",\n                                 ".join(affe_lines_step)
    destruir_mat_step = ", ".join(destruir_step)

    body = TEMPLATE_HEADER.format(
        case_name=case_name,
        n_estratos=n,
        list_estratos=list_estratos,
        f_base=f_base,
        f_list=list(f_list),
        all_estratos_tuple=all_estratos_tuple,
    ) + TEMPLATE_BODY.format(
        estrato_dict_code=estrato_dict_code,
        material_block_base=material_block_base,
        affe_list_base=affe_list_base,
        material_block_step=material_block_step,
        affe_list_step=affe_list_step,
        comportement_list=comportement_list,
        destruir_mat_step=destruir_mat_step,
    )

    with open(out_path, "w") as f:
        f.write(body)
    print(f"[OK] .comm escrito: {out_path}")
    return out_path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--estratos-json", required=True)
    ap.add_argument("--out", default="srf_talud.comm")
    ap.add_argument("--case-name", default="case")
    ap.add_argument("--f-list", default=None)
    ap.add_argument("--f-base", type=float, default=0.5)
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
               f_base=args.f_base,
               out_path=args.out, use_associated=args.associated)


if __name__ == "__main__":
    main()
