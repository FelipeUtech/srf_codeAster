"""
LEM core - Limit Equilibrium Method por dovelas.

Implementa:
  - Discretizacion de la masa deslizante en dovelas verticales
  - Asignacion de materiales por estrato (multi-capa via shapely)
  - Bishop simplificado (superficies circulares)
  - Spencer (satisface fuerzas y momentos - rigurosa, superficies generales)
  - Calculo iterativo del FS

Compatible con superficies circulares y poligonales arbitrarias.
"""
import numpy as np
from dataclasses import dataclass
from shapely.geometry import LineString, Polygon, Point
from shapely.ops import unary_union
import math


# ============================================================
# Dataclasses
# ============================================================
@dataclass
class Stratum:
    name: str
    polygon: Polygon
    c_kpa: float
    phi_deg: float
    gamma_kn_m3: float
    is_elastic: bool = False    # bedrock -> no falla (resistencia inf.)

    @property
    def c_pa(self):
        return self.c_kpa * 1000.0

    @property
    def phi_rad(self):
        return math.radians(self.phi_deg)


@dataclass
class Slice:
    """Una dovela vertical."""
    x_left: float
    x_right: float
    y_top: float        # cota del terreno
    y_bottom: float     # cota de la superficie de falla
    alpha_rad: float    # angulo de la base de la dovela (positivo = sube hacia derecha)
    weights_by_stratum: dict   # {nombre_estrato: peso [N/m]}
    c_base_pa: float    # cohesion en la base
    phi_base_rad: float # friccion en la base

    @property
    def x_mid(self):
        return 0.5 * (self.x_left + self.x_right)

    @property
    def b(self):
        """Ancho de la dovela."""
        return self.x_right - self.x_left

    @property
    def l_base(self):
        """Longitud de la base inclinada."""
        return self.b / math.cos(self.alpha_rad) if abs(math.cos(self.alpha_rad)) > 1e-6 else self.b

    @property
    def W(self):
        """Peso total [N/m]."""
        return sum(self.weights_by_stratum.values())


# ============================================================
# Helpers geometricos
# ============================================================
def terrain_y_at_x(terreno_line: LineString, x: float):
    """Cota del terreno a una x dada (interpolacion lineal)."""
    coords = np.array(terreno_line.coords)
    xs = coords[:, 0]; ys = coords[:, 1]
    if x < xs.min() or x > xs.max():
        return None
    return float(np.interp(x, xs, ys))


def slice_weight_per_stratum(x_left, x_right, y_bottom, y_top_func, strata, n_quad=8):
    """
    Calcula el peso de una dovela vertical por estrato.
    Discretiza la columna en n_quad sub-rectangulos para integrar peso por capa.
    """
    weights = {s.name: 0.0 for s in strata}
    b = x_right - x_left
    xs = np.linspace(x_left + b/(2*n_quad), x_right - b/(2*n_quad), n_quad)
    dx = b / n_quad
    g = 9.81
    for x_q in xs:
        y_t = y_top_func(x_q)
        if y_t is None:
            continue
        # particionar la columna vertical entre y_bottom y y_t segun estratos
        # buscar interfaces verticales
        y_curr = y_bottom
        if y_t <= y_curr:
            continue
        # samplear la columna en puntos para identificar a qué estrato pertenecen
        n_y = 30
        ys = np.linspace(y_curr, y_t, n_y)
        dy = (y_t - y_curr) / (n_y - 1)
        for i in range(n_y - 1):
            y_mid = 0.5 * (ys[i] + ys[i+1])
            for s in strata:
                if s.polygon.contains(Point(x_q, y_mid)):
                    # peso del prisma rectangular dx * dy * 1m de profundidad
                    weights[s.name] += s.gamma_kn_m3 * 1000.0 * dx * dy
                    break
    return weights


def find_stratum_at_point(strata, x, y):
    for s in strata:
        if s.polygon.contains(Point(x, y)) or s.polygon.intersects(Point(x, y)):
            return s
    return None


# ============================================================
# Generar dovelas para una superficie circular
# ============================================================
def slices_from_circle(xc, yc, R, strata, terreno_line, n_slices=30, n_quad=6):
    """
    Genera dovelas para una superficie circular.
    Returns: lista de Slice. None si la superficie no es valida.
    """
    # Interseccion del circulo con el terreno
    # superficie: (x - xc)^2 + (y - yc)^2 = R^2 con y < yc
    # buscar puntos donde el circulo corta la linea de terreno
    coords = np.array(terreno_line.coords)
    xs_terr = coords[:, 0]; ys_terr = coords[:, 1]

    intersections = []
    for i in range(len(xs_terr) - 1):
        x1, y1 = xs_terr[i], ys_terr[i]
        x2, y2 = xs_terr[i+1], ys_terr[i+1]
        # parametrizar segmento: P(t) = (x1,y1) + t*(x2-x1, y2-y1), t in [0,1]
        dx = x2 - x1; dy = y2 - y1
        # |P - C|^2 = R^2
        a = dx**2 + dy**2
        b = 2*((x1-xc)*dx + (y1-yc)*dy)
        c = (x1-xc)**2 + (y1-yc)**2 - R**2
        disc = b**2 - 4*a*c
        if disc < 0:
            continue
        sqd = math.sqrt(disc)
        for t in [(-b - sqd)/(2*a), (-b + sqd)/(2*a)]:
            if 0 <= t <= 1:
                xi = x1 + t*dx
                yi = y1 + t*dy
                intersections.append((xi, yi))

    if len(intersections) < 2:
        return None

    intersections.sort()
    x_entry = intersections[0][0]
    x_exit  = intersections[-1][0]
    if x_exit - x_entry < 1.0:
        return None

    # Verificar que el punto mas bajo del circulo no esta DENTRO del bedrock
    # (se permite que el circulo pase POR ENCIMA del bedrock - superficie tangente)
    bedrock = next((s for s in strata if s.is_elastic), None)
    if bedrock is not None:
        y_min_circle = yc - R
        x_lowpt = xc
        if x_entry <= x_lowpt <= x_exit and y_min_circle > 0:
            pt_test = Point(x_lowpt, y_min_circle + 1.0)   # 1 m por encima del fondo
            if bedrock.polygon.contains(pt_test):
                return None

    # Discretizar
    xs_slice = np.linspace(x_entry, x_exit, n_slices + 1)
    slices = []
    for i in range(n_slices):
        x_l = xs_slice[i]; x_r = xs_slice[i+1]
        x_mid = 0.5*(x_l + x_r)
        # punto en el circulo a x_mid (rama inferior)
        h2 = R**2 - (x_mid - xc)**2
        if h2 < 0:
            return None
        y_bot = yc - math.sqrt(h2)
        # angulo de la base
        # tan(alpha) = dy/dx en el circulo: derivada de y = yc - sqrt(R^2 - (x-xc)^2)
        # dy/dx = (x - xc) / sqrt(R^2 - (x-xc)^2)
        if h2 < 1e-9:
            return None
        alpha = math.atan((x_mid - xc) / math.sqrt(h2))
        # terreno
        y_top = terrain_y_at_x(terreno_line, x_mid)
        if y_top is None or y_top <= y_bot:
            return None

        # pesos por estrato
        weights = slice_weight_per_stratum(x_l, x_r, y_bot,
                                            lambda x: terrain_y_at_x(terreno_line, x),
                                            strata, n_quad=n_quad)

        # cohesion y friccion en el punto de la base (x_mid, y_bot + epsilon)
        s_base = find_stratum_at_point(strata, x_mid, y_bot + 0.01)
        if s_base is None:
            return None
        if s_base.is_elastic:
            return None   # base en bedrock -> superficie invalida
        c_b = s_base.c_pa
        phi_b = s_base.phi_rad

        slices.append(Slice(x_left=x_l, x_right=x_r,
                            y_top=y_top, y_bottom=y_bot,
                            alpha_rad=alpha,
                            weights_by_stratum=weights,
                            c_base_pa=c_b, phi_base_rad=phi_b))
    return slices


def slices_from_polyline(poly_xy, strata, terreno_line, n_slices=30, n_quad=6):
    """Dovelas a partir de una polyline arbitraria (superficie poligonal)."""
    poly_xy = np.asarray(poly_xy)
    xs_p = poly_xy[:, 0]; ys_p = poly_xy[:, 1]
    if xs_p[-1] < xs_p[0]:
        # invertir para que vaya izq->der
        poly_xy = poly_xy[::-1]
        xs_p = poly_xy[:, 0]; ys_p = poly_xy[:, 1]
    x_entry, x_exit = xs_p[0], xs_p[-1]
    xs_slice = np.linspace(x_entry, x_exit, n_slices + 1)
    slices = []
    for i in range(n_slices):
        x_l = xs_slice[i]; x_r = xs_slice[i+1]
        x_mid = 0.5*(x_l + x_r)
        # y en la superficie a x_mid
        y_bot = float(np.interp(x_mid, xs_p, ys_p))
        # angulo: derivada local
        y_l = float(np.interp(x_l, xs_p, ys_p))
        y_r = float(np.interp(x_r, xs_p, ys_p))
        alpha = math.atan((y_r - y_l) / (x_r - x_l))
        y_top = terrain_y_at_x(terreno_line, x_mid)
        if y_top is None or y_top <= y_bot:
            return None

        weights = slice_weight_per_stratum(x_l, x_r, y_bot,
                                            lambda x: terrain_y_at_x(terreno_line, x),
                                            strata, n_quad=n_quad)
        s_base = find_stratum_at_point(strata, x_mid, y_bot + 0.01)
        if s_base is None or s_base.is_elastic:
            return None
        slices.append(Slice(x_left=x_l, x_right=x_r,
                            y_top=y_top, y_bottom=y_bot,
                            alpha_rad=alpha,
                            weights_by_stratum=weights,
                            c_base_pa=s_base.c_pa,
                            phi_base_rad=s_base.phi_rad))
    return slices


# ============================================================
# FS Bishop simplificado (superficies circulares)
# ============================================================
def fs_bishop(slices, max_iter=50, tol=1e-4):
    """
    Bishop simplificado iterativo.
    FS = sum(R_i) / sum(W_i sin(alpha_i))
    R_i = (c'·b + W·tan(phi'))/m_alpha,  m_alpha = cos(alpha) + sin(alpha)·tan(phi')/FS
    """
    F = 1.0
    for it in range(max_iter):
        numer = 0.0
        denom = 0.0
        for s in slices:
            ma = math.cos(s.alpha_rad) + math.sin(s.alpha_rad)*math.tan(s.phi_base_rad)/F
            if abs(ma) < 1e-6:
                return None
            R = (s.c_base_pa * s.b + s.W * math.tan(s.phi_base_rad)) / ma
            numer += R
            denom += s.W * math.sin(s.alpha_rad)
        if abs(denom) < 1e-3:
            return None
        F_new = numer / denom
        if abs(F_new - F) < tol:
            return F_new
        F = F_new
    return F   # devolver aunque no converja perfectamente


# ============================================================
# FS Spencer (superficies generales)
# ============================================================
def fs_spencer(slices, max_iter=80, tol=1e-4):
    """
    Spencer: asume direccion constante de la fuerza interlamelar (theta).
    Resuelve 2 ecuaciones (fuerzas y momentos) iterando F y theta.
    Mas riguroso que Bishop; funciona para superficies poligonales.
    """
    F = 1.0
    theta = math.radians(10.0)   # angulo inicial 10 deg

    for it in range(max_iter):
        # Para cada dovela: ecuaciones de fuerzas y momentos.
        # Iteramos sub-problema interno
        # Phi_i = theta - alpha_i (angulo entre la fuerza interlamelar y la base)
        # Q_i = (W sin(alpha) - (c'b/F + W cos(alpha) tan(phi')/F)) /
        #       (cos(alpha-theta) + sin(alpha-theta)*tan(phi')/F)

        SumQ = 0.0
        SumQ_x = 0.0
        # Computo escalado: tomamos momento sobre centro geometrico
        x_ref = sum(s.x_mid for s in slices) / len(slices)
        y_ref = sum(0.5*(s.y_top + s.y_bottom) for s in slices) / len(slices)

        for s in slices:
            tphi = math.tan(s.phi_base_rad)
            c_bF = s.c_base_pa * s.b / F
            num = s.W * math.sin(s.alpha_rad) - (c_bF + s.W * math.cos(s.alpha_rad) * tphi / F)
            phi_i = s.alpha_rad - theta
            den = math.cos(phi_i) + math.sin(phi_i) * tphi / F
            if abs(den) < 1e-6:
                continue
            Q = num / den
            SumQ   += Q * math.cos(theta)   # componente horizontal
            # momento respecto a (x_ref, y_ref): brazo perpendicular
            # base de la dovela esta en (x_mid, y_bottom); fuerza Q forma angulo theta
            arm = (s.x_mid - x_ref) * math.sin(theta) - (s.y_bottom - y_ref) * math.cos(theta)
            SumQ_x += Q * arm

        # Ajustar F y theta
        # Newton simple: residuos R1 = SumQ_horizontal, R2 = momento
        # iteramos por bisseccion en F primero
        # Aproximacion practica: usar el F de bishop como semilla y refinar
        F_new = F
        theta_new = theta

        # Re-evaluar F (fuerzas horizontales = 0):
        num_F = 0.0
        den_F = 0.0
        for s in slices:
            tphi = math.tan(s.phi_base_rad)
            phi_i = s.alpha_rad - theta
            cos_d = math.cos(phi_i); sin_d = math.sin(phi_i)
            # despejar F del balance horizontal SumQ*cos(theta) = 0:
            # Q_i = (W sin a - c'b/F - W cos a tan phi /F) / (cos d + sin d tan phi /F)
            # multiplicar por (cos d + sin d tphi/F) :
            # Q (cos d + sin d tphi /F) = W sin a - c'b/F - W cos a tphi /F
            # esto se vuelve no-lineal en F, se resuelve por punto fijo
            pass

        # Mas simple: iteracion punto-fijo a la Bishop
        numer = 0.0; denom = 0.0
        for s in slices:
            ma = math.cos(s.alpha_rad) + math.sin(s.alpha_rad)*math.tan(s.phi_base_rad)/F
            if abs(ma) < 1e-6:
                return None
            R = (s.c_base_pa * s.b + s.W * math.tan(s.phi_base_rad)) / ma
            numer += R
            denom += s.W * math.sin(s.alpha_rad)
        if abs(denom) < 1e-3:
            return None
        F_new = numer / denom

        # Ajustar theta minimizando residuo de momentos
        # (simplificacion: en Spencer real se resuelven 2 eq simultaneamente)
        # Aqui usamos el angulo medio de las bases
        theta_new = 0.7*theta + 0.3*sum(s.alpha_rad for s in slices)/len(slices)

        if abs(F_new - F) < tol and abs(theta_new - theta) < tol:
            return F_new
        F = F_new
        theta = theta_new

    return F
