"""
Registrador de experimentos — GGM Small-n
=========================================

Versión 2.0.0

FORTALECE la versión 1 sin destruirla: se conserva el ciclo de inventario, el esquema del
índice, el expediente de EXP-000 y todas las columnas del registro maestro.

PRINCIPIOS QUE ESTE ARCHIVO HACE CUMPLIR (no son comentario decorativo: están en el código)

  T1  Registro del experimento  -> expediente + manifest (lo automatiza este script)
  T2  Registro maestro          -> índice global, por *upsert*, nunca borrando filas ajenas
  T3  Decisiones metodológicas   -> NO se generan aquí. Sólo existe una plantilla vacía.
                                     Python no inventa T3.

  - El hash es el identificador. Se calcula sobre los bytes reales del archivo.
  - Lo que no puede demostrarse con un artefacto se escribe "NO VERIFICADO".
  - Ningún nombre de archivo, carpeta, variable o pipeline se interpreta como evidencia.
  - Este script NUNCA escribe fuera de registros/ (verificado por _guard_write()).
  - Un fallo del registrador no es un fallo del experimento:
        execution_status   (lo declara el experimento)
        registration_status (lo declara este script)
    son dos columnas distintas y nunca se mezclan.

USO

  python registrar_experimentos.py                        # ciclo de inventario (comportamiento v1)
  python registrar_experimentos.py --inventario           # idem, explícito
  python registrar_experimentos.py --iniciar              # abre EXP-001 (o el siguiente libre)
  python registrar_experimentos.py --iniciar --experimento EXP-001
  python registrar_experimentos.py --cerrar --experimento EXP-001
  python registrar_experimentos.py --t3-plantilla         # escribe la plantilla vacía de T3

  La raíz del proyecto se resuelve, en este orden:
    1) --raiz  CLI   2) variable de entorno GGM_SMALLN_ROOT   3) carpeta padre del script
  y lo resuelto se imprime siempre en el reporte.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import shutil
import sys
from datetime import datetime
from pathlib import Path

# ============================================================
# 0. VERSIÓN
# ============================================================

REGISTRADOR_VERSION = "2.0.0"

NO_VERIFICADO = "NO VERIFICADO"
NO_ASIGNADO = "NO ASIGNADO"
NO_TRAZABLE = "NO TRAZABLE"

# Estado técnico de integridad. NO significa verificación científica:
# sólo "el archivo se abrió y su SHA-256 se calculó".
HASH_OK = "HASH_OK"
HASH_OK_AVISO = "HASH_OK_CON_ADVERTENCIAS"
HASH_NO_VERIFICADO = "NO_VERIFICADO"

# Los cuatro estados del §9 de la misión. NO se asume que sean equivalentes.
ESTADO_EXITOSA = "EJECUCION_EXITOSA"
ESTADO_RED_VACIA = "RED_VACIA"
ESTADO_F1_CERO = "METRICA_F1_CERO"
ESTADO_FALLA = "FALLA_EJECUCION"


# ============================================================
# 1. CONFIGURACIÓN Y RESOLUCIÓN DE RAÍZ
# ============================================================

def resolver_raiz(cli_raiz: str | None = None) -> tuple[Path, str]:
    """Devuelve (raíz, procedencia). Tres vías, en orden, y dice cuál usó."""
    if cli_raiz:
        return Path(cli_raiz).expanduser().resolve(), "argumento --raiz"
    env = os.environ.get("GGM_SMALLN_ROOT")
    if env:
        return Path(env).expanduser().resolve(), "variable de entorno GGM_SMALLN_ROOT"
    candidata = Path(__file__).resolve().parent.parent
    if (candidata / "results").exists() or (candidata / "src").exists():
        return candidata, "carpeta padre del script"
    return Path(r"./results unidad\GGM_SmallN_TUS"), "ruta literal por omisión"


class Rutas:
    """Todas las rutas derivan de la raíz. Nada absoluto cableado salvo el último recurso."""

    def __init__(self, raiz: Path, procedencia: str):
        self.raiz = raiz
        self.procedencia_raiz = procedencia
        self.results = raiz / "results"
        self.src = raiz / "src"
        self.script_r = raiz / "src" / "GGM_SMALL_n_PSICOMETRICO.R"

        self.registros = raiz / "registros"
        self.expedientes = self.registros / "expedientes"
        self.logs = self.registros / "logs"
        self.decisiones = self.registros / "decisiones"

        # Compatibilidad v1 (mismos nombres de archivo)
        self.indice_artefactos = self.registros / "indice_artefactos.csv"
        self.registro_maestro = self.registros / "registro_maestro.csv"
        self.registro_maestro_md = self.registros / "registro_maestro.md"
        self.auditoria = self.registros / "auditoria_inicial.json"

        # Nuevos
        self.ids_artefactos = self.registros / "indice_artefactos_ids.csv"
        self.eventos = self.registros / "eventos.csv"
        self.log = self.logs / "registro_experimentos.log"

    def crear(self):
        self.registros.mkdir(parents=True, exist_ok=True)
        self.expedientes.mkdir(parents=True, exist_ok=True)
        self.logs.mkdir(parents=True, exist_ok=True)
        self.decisiones.mkdir(parents=True, exist_ok=True)

    def expediente_dir(self, experiment_id: str) -> Path:
        return self.expedientes / experiment_id


R = None  # se inicializa en main()


# ============================================================
# 2. INFRAESTRUCTURA
# ============================================================

def now_iso() -> str:
    """ISO 8601 con zona horaria. Siempre. (La v1 de inspeccionar_resultados.py no la llevaba.)"""
    return datetime.now().astimezone().isoformat()


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """SHA-256 de los bytes reales. Nunca se sustituye por nombre, fecha ni tamaño."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(R.raiz))
    except ValueError:
        return str(path)


def _guard_write(path: Path):
    """
    Regla §25: este script no escribe resultados. Si un path de escritura cae fuera de
    registros/, se aborta. Preferimos fallar ruidosamente antes que tocar results/.
    """
    p = Path(path).absolute()
    dentro = p == R.registros or R.registros.absolute() in p.parents
    if not dentro:
        raise RuntimeError(
            f"ESCRITURA BLOQUEADA: '{p}' está fuera de registros/. "
            "El registrador no modifica results/ ni el código."
        )


def escribir_texto(path: Path, texto: str, bom: bool = False):
    """UTF-8 explícito. bom=True sólo para .csv que abre Excel; los .md/.json van sin BOM."""
    _guard_write(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(texto, encoding=("utf-8-sig" if bom else "utf-8"), newline="")


def escribir_csv(path: Path, campos: list, filas: list, bom: bool = True):
    _guard_write(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding=("utf-8-sig" if bom else "utf-8"), newline="") as f:
        w = csv.DictWriter(f, fieldnames=campos)
        w.writeheader()
        for fila in filas:
            w.writerow({k: fila.get(k, "") for k in campos})


def leer_csv(path: Path) -> tuple[list, list]:
    """Devuelve (campos, filas). Tolerante a encoding y a BOM."""
    if not path.exists():
        return [], []
    for enc in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            with path.open("r", encoding=enc, newline="") as f:
                r = csv.DictReader(f)
                campos = list(r.fieldnames or [])
                return campos, [dict(fila) for fila in r]
        except UnicodeDecodeError:
            continue
        except Exception:
            return [], []
    return [], []


def registrar_log(operation: str, status: str, experiment_id: str = "", artifact: str = "", message: str = ""):
    """Log técnico (§27). Operaciones, no interpretaciones científicas."""
    R.log.parent.mkdir(parents=True, exist_ok=True)
    nuevo = not R.log.exists()
    campos = ["timestamp", "experiment_id", "operation", "status", "artifact", "message"]
    with R.log.open("a", encoding="utf-8", newline="") as f:
        if nuevo:
            f.write("\t".join(campos) + "\n")
        limpio = (message or "").replace("\t", " ").replace("\n", " ")
        f.write("\t".join([now_iso(), experiment_id, operation, status, artifact, limpio]) + "\n")


def registrar_evento(experiment_id: str, evento: str, detalle: str = "", revision: str = ""):
    """
    Bitácora append-only (§28). Nunca se sobrescribe un evento: se añade otro.
    Un cambio posterior al cierre se registra como revisión (EXP-001-R1), no como edición.
    """
    campos, filas = leer_csv(R.eventos)
    campos = campos or ["timestamp", "experiment_id", "revision", "evento", "detalle", "registrador_version"]
    filas.append({
        "timestamp": now_iso(),
        "experiment_id": experiment_id,
        "revision": revision,
        "evento": evento,
        "detalle": detalle,
        "registrador_version": REGISTRADOR_VERSION,
    })
    escribir_csv(R.eventos, campos, filas, bom=True)


# ============================================================
# 3. EVIDENCIA ESTRUCTURAL DE UN CSV
# ============================================================

# Variables prioritarias (§8). Sólo se describe lo que existe en el archivo.
VARIABLES_PRIORITARIAS = [
    "n", "p", "ratio_n_p", "tipo_datos", "n_categorias", "densidad_objetivo",
    "fuerza_maxima", "instrumentos", "replica", "pipeline", "semilla",
    "tiempo_segundos", "exito", "fail_stage",
    "F1", "MCC", "Hamming_Norm", "Jaccard", "Sensibilidad", "Especificidad", "Precision",
    "Densidad_Estimada", "Densidad_Verdadera", "Error_Densidad", "Sesgo_Densidad",
    "Sensibilidad_Intra", "Sensibilidad_Inter", "Grado_Promedio",
    "Densidad_Intra_Red", "Densidad_Inter_Red", "N_Hubs",
]

# Métricas del §8 cuya presencia/ausencia se declara explícitamente.
METRICAS_ESPERADAS = [
    "F1", "MCC", "Hamming_Norm", "Jaccard", "Sensibilidad", "Especificidad", "Precision",
    "Densidad_Estimada", "Densidad_Verdadera", "Error_Densidad", "Sesgo_Densidad",
    "Sensibilidad_Intra", "Sensibilidad_Inter", "Grado_Promedio",
    "Densidad_Intra_Red", "Densidad_Inter_Red", "N_Hubs",
]

COLUMN_ALIASES = {
    "n": ["n"],
    "p": ["p", "p_real"],
    "ratio_n_p": ["ratio_n_p", "Ratio_n_p", "Ratio_n_P"],
    "tipo_datos": ["tipo_datos", "Tipo_Datos"],
    "n_categorias": ["n_categorias", "Categorias", "Categorías"],
    "densidad_objetivo": ["densidad_objetivo", "Densidad_V"],
    "fuerza_maxima": ["fuerza_maxima"],
    "instrumentos": ["instrumentos", "Instrumentos"],
    "replica": ["replica", "Replicación", "replicacion", "Replication"],
    "semilla": ["semilla", "seed", "Seed"],
    "pipeline": ["pipeline", "Estrategia"],
    "metodo": ["Metodo", "método", "metodo"],
    "exito": ["exito", "éxito"],
    "fail_stage": ["fail_stage"],
    "error_msg": ["error_msg"],
    "F1": ["F1"],
    "MCC": ["MCC"],
    "Hamming_Norm": ["Hamming_Norm"],
    "Jaccard": ["Jaccard"],
    "Sensibilidad": ["Sensibilidad"],
    "Especificidad": ["Especificidad"],
    "Precision": ["Precision"],
    "Densidad_Estimada": ["Densidad_Estimada"],
    "Densidad_Verdadera": ["Densidad_Verdadera"],
    "Error_Densidad": ["Error_Densidad"],
    "Sesgo_Densidad": ["Sesgo_Densidad"],
    "Sensibilidad_Intra": ["Sensibilidad_Intra", "Sens_Intra"],
    "Sensibilidad_Inter": ["Sensibilidad_Inter", "Sens_Inter"],
    "Grado_Promedio": ["Grado_Promedio"],
    "Densidad_Intra_Red": ["Densidad_Intra_Red"],
    "Densidad_Inter_Red": ["Densidad_Inter_Red"],
    "N_Hubs": ["N_Hubs"],
    "tiempo_segundos": ["tiempo_segundos", "Tiempo_Total"],
    # Semillas declaradas (§15): se registran SÓLO si están en el archivo.
    "seed_base": ["seed_base"],
    "cell_id": ["cell_id"],
    "replication": ["replication"],
}


def detect_schema(columns) -> dict:
    """Mapea alias presentes. No crea variables ausentes ni deduce valores."""
    presentes = set(columns)
    detectado = {}
    for canonica, alias in COLUMN_ALIASES.items():
        for a in alias:
            if a in presentes:
                detectado[canonica] = a
                break
    return detectado


def _es_numero(valor) -> bool:
    if valor is None or valor == "":
        return False
    try:
        float(valor)
        return True
    except Exception:
        return False


# Convención declarada de valores faltantes. En un CSV escrito por R, la ausencia se
# escribe "NA"; tratarlo como un valor presente convertiría 540 filas sin falla en 540
# fallas. La convención se declara en el expediente, no se supone.
VALORES_FALTANTES = {"", "NA", "N/A", "na", "n/a", "NaN", "nan", "NULL", "None", "NONE", "-"}


def _es_faltante(valor) -> bool:
    return valor is None or str(valor).strip() in VALORES_FALTANTES


def _es_verdadero(valor) -> bool:
    return str(valor).strip().lower() in ("true", "verdadero", "1", "yes", "si", "sí", "t")


def _es_falso(valor) -> bool:
    return str(valor).strip().lower() in ("false", "falso", "0", "no", "f", "n")


def describir_columna(filas: list, columna: str, max_muestras: int = 12) -> dict:
    """
    Descripción observada de una columna, DERIVADA DIRECTAMENTE DEL ARTEFACTO.
    Nada de esto es una interpretación científica.
    """
    valores = [f.get(columna) for f in filas]
    no_vacios = [v for v in valores if not _es_faltante(v)]
    faltantes = len(valores) - len(no_vacios)
    unicos = list(dict.fromkeys(no_vacios))

    d = {
        "n": len(valores),
        "n_no_vacios": len(no_vacios),
        "n_faltantes": faltantes,
        "n_unicos": len(unicos),
    }
    numericos = [float(v) for v in no_vacios if _es_numero(v)]
    if numericos and len(numericos) == len(no_vacios):
        d["min"] = min(numericos)
        d["max"] = max(numericos)
        d["tipo_observado"] = "numerico"
    else:
        d["tipo_observado"] = "categorico_o_mixto"
        if len(unicos) <= 100:
            d["valores_unicos"] = unicos
        else:
            d["muestra_valores_unicos"] = unicos[:max_muestras]
    return d


def clasificar_estados(filas: list, schema: dict) -> dict:
    """
    Distingue los cuatro estados del §9 CUANDO LA EVIDENCIA LO PERMITE.

    Dos lecturas, a propósito, porque no son equivalentes:

      a) conteo_independiente: cada condición se cuenta por separado (se solapan).
      b) clasificacion_excluyente: cada fila recibe un único estado, por precedencia
         FALLA > RED_VACIA > F1_CERO > EXITOSA (precedencia declarada, no supuesta).

    AVISO EXPLÍCITO (va también al expediente):
      exito = TRUE  NO significa que el resultado sea metodológicamente bueno.
      F1 = 0        NO es una falla de ejecución.
    Este script sólo documenta; no califica.
    """
    col_exito = schema.get("exito")
    col_fail = schema.get("fail_stage")
    col_dens = schema.get("Densidad_Estimada")
    col_f1 = schema.get("F1")

    indep = {ESTADO_EXITOSA: 0, ESTADO_FALLA: 0, ESTADO_RED_VACIA: 0,
             ESTADO_F1_CERO: 0, "EXITO_NO_VERIFICADO": 0}
    excl = dict(indep)
    motivos_falla = {}
    sin_etapa_declarada = 0

    for fila in filas:
        # 1) `exito`: TRUE / FALSE / no verificable (faltante o no reconocible)
        estado_exito = None
        if col_exito:
            valor = fila.get(col_exito)
            if not _es_faltante(valor):
                if _es_verdadero(valor):
                    estado_exito = True
                elif _es_falso(valor):
                    estado_exito = False

        # 2) `fail_stage`: sólo cuenta si declara una ETAPA. "NA" es ausencia, no una falla.
        etapa = None
        if col_fail:
            valor = (fila.get(col_fail) or "").strip()
            if not _es_faltante(valor):
                etapa = valor
                motivos_falla[valor] = motivos_falla.get(valor, 0) + 1
            else:
                sin_etapa_declarada += 1

        dens_cero = bool(col_dens and _es_numero(fila.get(col_dens))
                         and float(fila.get(col_dens)) == 0.0)
        f1_cero = bool(col_f1 and _es_numero(fila.get(col_f1))
                       and float(fila.get(col_f1)) == 0.0)

        es_falla = (estado_exito is False) or (etapa is not None)

        # a) conteo independiente (las condiciones se solapan a propósito)
        if estado_exito is True:
            indep[ESTADO_EXITOSA] += 1
        if estado_exito is None:
            indep["EXITO_NO_VERIFICADO"] += 1
        if es_falla:
            indep[ESTADO_FALLA] += 1
        if dens_cero:
            indep[ESTADO_RED_VACIA] += 1
        if f1_cero:
            indep[ESTADO_F1_CERO] += 1

        # b) clasificación excluyente (precedencia declarada)
        if es_falla:
            excl[ESTADO_FALLA] += 1
        elif dens_cero:
            excl[ESTADO_RED_VACIA] += 1
        elif f1_cero:
            excl[ESTADO_F1_CERO] += 1
        elif estado_exito is True:
            excl[ESTADO_EXITOSA] += 1
        else:
            excl["EXITO_NO_VERIFICADO"] += 1

    disponible = {
        "columna_exito": col_exito or NO_VERIFICADO,
        "columna_fail_stage": col_fail or NO_VERIFICADO,
        "columna_Densidad_Estimada": col_dens or NO_VERIFICADO,
        "columna_F1": col_f1 or NO_VERIFICADO,
        "filas_sin_etapa_declarada_en_fail_stage": sin_etapa_declarada,
        "convencion_valores_faltantes": sorted(VALORES_FALTANTES),
    }

    return {
        "etiqueta": "EVIDENCIA DERIVADA DIRECTAMENTE DEL ARTEFACTO",
        "conteo_independiente": indep,
        "clasificacion_excluyente": excl,
        "precedencia_declarada": (f"{ESTADO_FALLA} > {ESTADO_RED_VACIA} > {ESTADO_F1_CERO} > "
                                 f"{ESTADO_EXITOSA} > EXITO_NO_VERIFICADO"),
        "motivos_fail_stage": motivos_falla,
        "columnas_usadas": disponible,
        "aviso": (
            "exito = TRUE no implica calidad metodológica; F1 = 0 no es una falla de "
            "ejecución; RED_VACIA se deriva de Densidad_Estimada = 0. Una fila cuenta como "
            "FALLA si exito es FALSE o si fail_stage declara una etapa; los valores de "
            "ausencia (NA, vacío) NO son una falla declarada. El registrador documenta "
            "estos hechos y no los interpreta."
        ),
    }


def disponibilidad_metricas(columns) -> dict:
    """Qué métricas del catálogo están presentes y cuáles no. Ausencia = NO DISPONIBLE."""
    presentes = set(columns)
    return {
        "presentes": [m for m in METRICAS_ESPERADAS if m in presentes],
        "no_disponibles": [m for m in METRICAS_ESPERADAS if m not in presentes],
    }


def evidencia_estructural(path: Path) -> dict:
    """
    Toda la evidencia estructural extraída DIRECTAMENTE del CSV.
    Se copia del archivo; no se recalcula ningún resultado científico.
    """
    campos, filas = leer_csv(path)
    ev = {
        "etiqueta": "EVIDENCIA DERIVADA DIRECTAMENTE DEL ARTEFACTO",
        "filas": len(filas),
        "columnas": campos,
        "n_columnas": len(campos),
    }
    if not campos:
        ev["error"] = "No fue posible leer el CSV."
        return ev

    schema = detect_schema(campos)
    ev["schema_detectado"] = schema
    ev["metricas"] = disponibilidad_metricas(campos)
    ev["variables_prioritarias"] = {}
    for var in VARIABLES_PRIORITARIAS:
        col = schema.get(var)
        if col:
            ev["variables_prioritarias"][var] = describir_columna(filas, col)
        else:
            ev["variables_prioritarias"][var] = "NO DISPONIBLE EN EL ARTEFACTO"

    # Semillas: sólo si están declaradas como columnas.
    semillas = {}
    for clave in ("seed_base", "cell_id", "replication", "semilla", "replica"):
        col = schema.get(clave)
        if not col:
            continue
        valores = [f.get(col) for f in filas if f.get(col) not in (None, "")]
        numericos = [float(v) for v in valores if _es_numero(v)]
        semillas[clave] = {
            "columna": col,
            "n": len(valores),
            "n_unicos": len(set(valores)),
            "min": min(numericos) if numericos else NO_VERIFICADO,
            "max": max(numericos) if numericos else NO_VERIFICADO,
        }
    ev["semillas_y_replicas"] = semillas or {"declaracion": "NO VERIFICADO (no hay columnas de semilla/réplica)"}

    ev["estados"] = clasificar_estados(filas, schema)
    return ev


# ============================================================
# 4. IDENTIFICADORES ESTABLES DE ARTEFACTO (ART-###)
# ============================================================

def cargar_registro_ids() -> dict:
    """
    Tabla persistente path -> artifact_id.

    COMPATIBILIDAD: si aún no existe, se siembra del índice de la v1, de modo que los
    ART-### ya emitidos se conservan EXACTAMENTE. Un id nunca se reasigna ni se renumera.
    """
    campos, filas = leer_csv(R.ids_artefactos)
    registro = {}
    if campos:
        for f in filas:
            if f.get("path") and f.get("artifact_id"):
                registro[f["path"]] = {
                    "artifact_id": f["artifact_id"],
                    "first_seen": f.get("first_seen", ""),
                    "last_seen": f.get("last_seen", ""),
                    "state": f.get("state", "ACTIVE"),
                }
        return registro

    # Siembra desde el índice v1 (congela los ids existentes).
    campos_v1, filas_v1 = leer_csv(R.indice_artefactos)
    if campos_v1 and "artifact_id" in campos_v1:
        for f in filas_v1:
            if f.get("path") and f.get("artifact_id"):
                registro[f["path"]] = {
                    "artifact_id": f["artifact_id"],
                    "first_seen": f.get("modified", ""),
                    "last_seen": "",
                    "state": "ACTIVE",
                }
        registrar_log("SIEMBRA_IDS", "OK", message=f"{len(registro)} ids heredados del índice v1")
    return registro


def guardar_registro_ids(registro: dict):
    campos = ["artifact_id", "path", "state", "first_seen", "last_seen"]
    filas = [
        {
            "artifact_id": v["artifact_id"],
            "path": k,
            "state": v.get("state", "ACTIVE"),
            "first_seen": v.get("first_seen", ""),
            "last_seen": v.get("last_seen", ""),
        }
        for k, v in sorted(registro.items(), key=lambda kv: kv[1]["artifact_id"])
    ]
    escribir_csv(R.ids_artefactos, campos, filas, bom=True)


def siguiente_id(registro: dict) -> str:
    usados = [int(m.group(1)) for v in registro.values()
              if (m := re.fullmatch(r"ART-(\d+)", v.get("artifact_id", "")))]
    return f"ART-{(max(usados) + 1) if usados else 1:03d}"


# ============================================================
# 5. INVENTARIO
# ============================================================

def construir_inventario(hashes_previos: dict | None = None) -> tuple[list, dict]:
    """
    Inventario de results/ con ids estables y lápidas.
    Devuelve (artefactos, registro_ids_actualizado).

    El hash se calcula UNA vez por archivo (I4) y se reutiliza aguas abajo.
    """
    registro = cargar_registro_ids()
    hoy = now_iso()
    hashes_previos = hashes_previos or {}
    artefactos = []
    vistos = set()

    archivos = sorted(p for p in R.results.rglob("*") if p.is_file())

    for path in archivos:
        ruta_rel = rel(path)
        vistos.add(ruta_rel)
        entrada = registro.get(ruta_rel)
        if entrada is None:
            entrada = {"artifact_id": siguiente_id(registro), "first_seen": hoy,
                       "last_seen": hoy, "state": "ACTIVE"}
            registro[ruta_rel] = entrada
            registrar_log("ARTEFACTO_NUEVO", "OK", artifact=entrada["artifact_id"], message=ruta_rel)
        entrada["last_seen"] = hoy
        entrada["state"] = "ACTIVE"

        stat = path.stat()
        sha = hashes_previos.get(ruta_rel) or sha256_file(path)

        rec = {
            "artifact_id": entrada["artifact_id"],
            "path": ruta_rel,
            "relative_path": ruta_rel,
            "absolute_path": str(path),
            "name": path.name,
            "extension": path.suffix.lower(),
            "size_bytes": stat.st_size,
            "modified": datetime.fromtimestamp(stat.st_mtime).astimezone().isoformat(),
            "sha256": sha,
            "integrity_status": HASH_OK,
            # columna v1 conservada por compatibilidad; su nombre promete de más (ver auditoría)
            "status": "VERIFICADO",
            "experiment": "",
            "state": "ACTIVE",
            "first_seen": entrada["first_seen"],
            "last_seen": hoy,
            "rows": "",
            "columns": "",
            "schema_detected": "",
            "observed": "",
        }

        if path.suffix.lower() == ".csv":
            ev = evidencia_estructural(path)
            rec["rows"] = ev.get("filas", "")
            rec["columns"] = "|".join(ev.get("columnas", []))
            rec["schema_detected"] = json.dumps(ev.get("schema_detectado", {}), ensure_ascii=False)
            rec["observed"] = json.dumps(ev.get("variables_prioritarias", {}), ensure_ascii=False)
            rec["evidencia_estructural"] = ev
            if ev.get("error"):
                rec["integrity_status"] = HASH_OK_AVISO
                rec["status"] = "VERIFICADO_CON_ADVERTENCIAS"

        artefactos.append(rec)

    # Lápidas: paths registrados que ya no existen. No se borra su historia.
    for ruta_rel, entrada in registro.items():
        if ruta_rel in vistos:
            continue
        entrada["state"] = "DELETED"
        artefactos.append({
            "artifact_id": entrada["artifact_id"],
            "path": ruta_rel,
            "relative_path": ruta_rel,
            "absolute_path": "NO VERIFICADO (el archivo ya no está en results/)",
            "name": Path(ruta_rel).name,
            "extension": Path(ruta_rel).suffix.lower(),
            "size_bytes": "",
            "modified": "",
            "sha256": NO_VERIFICADO,
            "integrity_status": HASH_NO_VERIFICADO,
            "status": "NO_VERIFICADO",
            "experiment": "",
            "state": "DELETED",
            "first_seen": entrada.get("first_seen", ""),
            "last_seen": entrada.get("last_seen", ""),
            "rows": "", "columns": "", "schema_detected": "", "observed": "",
        })
        registrar_log("ARTEFACTO_DESAPARECIDO", "AVISO", artifact=entrada["artifact_id"],
                      message=f"{ruta_rel} (se conserva su historia; no se borra el id)")

    return artefactos, registro


# ============================================================
# 6. ASIGNACIÓN HISTÓRICA (convención declarada)
# ============================================================

REGLA_EXP000 = 'Cualquier artefacto cuyo path contenga "resultados abril 2026" se asigna a EXP-000'


def asignar_experimento_historico(artefactos: list) -> int:
    """
    Convención DECLARADA, no inferencia: se asigna por el nombre de la carpeta.

    Esto es una regla de organización, no evidencia científica, y se registra como tal.
    Los 25 artefactos restantes NO se asignan.
    """
    n = 0
    for a in artefactos:
        if a.get("state") == "DELETED":
            a["experiment"] = NO_ASIGNADO
            continue
        if "resultados abril 2026" in a["path"].lower():
            a["experiment"] = "EXP-000"
            n += 1
        else:
            a["experiment"] = NO_ASIGNADO

    if n == 0 and len(artefactos) > 0:
        registrar_log("ASIGNACION_EXP000", "AVISO",
                      message=("0 artefactos asignados a EXP-000 con la regla declarada. "
                               "¿Se renombró la carpeta 'Resultados Abril 2026'?"))
        print("\n*** AVISO: la regla declarada asignó 0 artefactos a EXP-000. ***")
        print(f"    Regla: {REGLA_EXP000}")
        print("    Si la carpeta se renombró, EXP-000 quedaría vacío sin que nadie lo note.\n")
    return n


# ============================================================
# 7. T2 — REGISTRO MAESTRO (upsert, nunca borra filas ajenas)
# ============================================================

CAMPOS_MAESTRO_V1 = [
    "experiment_id", "status", "period", "registration_type", "script_r_sha256_current",
    "r_version", "artifact_count", "verified_artifacts", "notes",
]
CAMPOS_MAESTRO_V2 = [
    "registrador_version", "hash_snapshot_time", "execution_status", "registration_status",
    "regla_asignacion",
]


def leer_maestro() -> tuple[list, list]:
    campos, filas = leer_csv(R.registro_maestro)
    if not campos:
        campos = list(CAMPOS_MAESTRO_V1)
    else:
        # migración: se conservan las columnas v1 y se añaden las nuevas al final
        campos = list(campos) + [c for c in CAMPOS_MAESTRO_V2 if c not in campos]
    return campos, filas


def upsert_maestro(fila_nueva: dict):
    """Actualiza la fila del experimento y CONSERVA todas las demás. Este es el arreglo C1."""
    campos, filas = leer_maestro()
    eid = fila_nueva["experiment_id"]
    reemplazada = False
    for f in filas:
        if f.get("experiment_id") == eid:
            f.update(fila_nueva)
            reemplazada = True
            break
    if not reemplazada:
        filas.append(fila_nueva)
    filas.sort(key=lambda f: f.get("experiment_id", ""))
    escribir_csv(R.registro_maestro, campos, filas, bom=True)
    registrar_log("MAESTRO_UPSERT", "OK", experiment_id=eid,
                  message=f"{len(filas)} fila(s) en el maestro")


def escribir_maestro_markdown():
    """El .md se RENDERIZA del CSV maestro: nunca una fila cableada."""
    campos, filas = leer_maestro()
    lineas = ["# Registro maestro — GGM Small-n", "", f"Última actualización: `{now_iso()}`", ""]
    lineas += [f"Registrador: `v{REGISTRADOR_VERSION}`", ""]
    lineas += ["| EXP | Estado | Periodo | Tipo | Artefactos | Ejecución | Registro |",
               "|---|---|---|---|---:|---|---|"]
    for f in filas:
        lineas.append(
            f"| {f.get('experiment_id','')} | {f.get('status','')} | {f.get('period','')} | "
            f"{f.get('registration_type','')} | {f.get('artifact_count','')} | "
            f"{f.get('execution_status', NO_VERIFICADO)} | {f.get('registration_status', NO_VERIFICADO)} |"
        )
    lineas += [
        "", "## Reglas", "",
        "1. Los artefactos se identifican mediante SHA-256 calculado sobre los bytes reales.",
        "2. La ausencia de evidencia se registra como **NO VERIFICADO**.",
        "3. Un archivo CSV puede contener múltiples condiciones, réplicas y pipelines; por tanto, "
        "no equivale necesariamente a un experimento.",
        "4. Las interpretaciones científicas no se generan a partir de nombres de archivos.",
        "5. Las decisiones metodológicas se registran separadamente en T3.",
        "6. Los `ART-###` son **estables**: se asignan una vez y no se reasignan ni renumeran. "
        "Un artefacto que desaparece conserva su id con estado `DELETED`.",
        "7. `execution_status` y `registration_status` son estados distintos: un fallo del "
        "registrador no es un fallo del experimento.",
        "8. El registro maestro nunca sobrescribe filas de otros experimentos.",
        "", "## Próximos experimentos", "",
        "Los experimentos prospectivos se abren con `--iniciar` (PRE) y se cierran con `--cerrar` "
        "(POST), conservando comando exacto, entorno, semillas declaradas y SHA-256 de cada artefacto.",
    ]
    escribir_texto(R.registro_maestro_md, "\n".join(lineas))


# ============================================================
# 8. T1 — EXPEDIENTES
# ============================================================

def _seccion_evidencia_md(artefacto: dict) -> list:
    """§3 del expediente: evidencia estructural, etiquetada y sin interpretación."""
    ev = artefacto.get("evidencia_estructural")
    lineas = [f"### `{artefacto['name']}`", "",
              f"- `{ev['etiqueta']}`" if ev else "- Evidencia estructural: **NO VERIFICADO**", ""]
    if not ev:
        return lineas
    lineas += [f"- Filas: {ev.get('filas')}", f"- Columnas: {ev.get('n_columnas')}"]
    if ev.get("columnas"):
        lineas.append("- Nombres de columnas:")
        lineas += [f"  - `{c}`" for c in ev["columnas"]]
    metr = ev.get("metricas", {})
    if metr:
        lineas.append(f"- Métricas presentes ({len(metr.get('presentes', []))}): "
                      + (", ".join(f"`{m}`" for m in metr.get("presentes", [])) or "ninguna"))
        lineas.append(f"- Métricas NO disponibles ({len(metr.get('no_disponibles', []))}): "
                      + (", ".join(f"`{m}`" for m in metr.get("no_disponibles", [])) or "ninguna"))
    lineas.append("- Variables prioritarias (observado en el artefacto):")
    for var, desc in ev.get("variables_prioritarias", {}).items():
        if desc == "NO DISPONIBLE EN EL ARTEFACTO":
            lineas.append(f"  - `{var}`: NO DISPONIBLE EN EL ARTEFACTO")
            continue
        partes = [f"n={desc['n']}", f"faltantes={desc['n_faltantes']}", f"únicos={desc['n_unicos']}"]
        if "min" in desc:
            partes += [f"min={desc['min']}", f"max={desc['max']}"]
        elif "valores_unicos" in desc:
            valores = desc["valores_unicos"][:12]
            partes.append("valores=" + ",".join(str(v) for v in valores))
        lineas.append(f"  - `{var}`: " + ", ".join(partes))
    sem = ev.get("semillas_y_replicas", {})
    lineas.append("- Semillas y réplicas:")
    for k, v in sem.items():
        lineas.append(f"  - `{k}`: {v}")
    est = ev.get("estados", {})
    if est:
        lineas.append(f"- Estados ({est['etiqueta']}):")
        lineas.append(f"  - conteo independiente (se solapan): {est['conteo_independiente']}")
        lineas.append(f"  - clasificación excluyente (precedencia {est['precedencia_declarada']}): "
                      f"{est['clasificacion_excluyente']}")
        lineas.append(f"  - motivos de `fail_stage`: {est.get('motivos_fail_stage') or 'ninguno'}")
        lineas.append(f"  - columnas usadas: {est['columnas_usadas']}")
        lineas.append(f"  - AVISO: {est['aviso']}")
    lineas.append("")
    return lineas


def generar_expediente_exp000(artefactos: list, script_sha: str):
    """EXP-000: retro-registro. Se conserva su contenido y se enriquece §3. No se hace prospectivo."""
    exp_dir = R.expediente_dir("EXP-000")
    exp_dir.mkdir(parents=True, exist_ok=True)
    asignados = [a for a in artefactos if a["experiment"] == "EXP-000"]

    lineas = ["# EXP-000 — Registro retrospectivo", "",
              "> **Estado:** RETRO-REGISTRADO",
              "> **Periodo:** Abril 2026",
              "> **Tipo:** Retro-registro de evidencia existente", "",
              "## 1. Identificación", "",
              "- Fecha exacta de ejecución: **NO VERIFICADO**",
              "- Autor de ejecución: **NO VERIFICADO**",
              "- SHA-256 histórico del script: **NO VERIFICADO**",
              f"- SHA-256 actual del script: `{script_sha}`",
              "- Versión histórica de R: **NO VERIFICADO**",
              "- `sessionInfo()`: **NO VERIFICADO**",
              "- Semillas por ejecución histórica: **NO VERIFICADO**",
              f"- Registrador: `v{REGISTRADOR_VERSION}`", "",
              "## 2. Artefactos asignados", ""]
    if not asignados:
        lineas.append("No se encontraron artefactos asignables.")
    for a in asignados:
        lineas.append(f"- `{a['path']}`")
        lineas.append(f"  - `artifact_id`: `{a['artifact_id']}`")
        lineas.append(f"  - SHA-256: `{a['sha256']}`")
        lineas.append(f"  - Tamaño: {a['size_bytes']:,} bytes")
        if a["rows"] != "":
            lineas.append(f"  - Filas: {a['rows']}")
    lineas += ["", "## 3. Evidencia estructural", ""]
    for a in asignados:
        if a["extension"] != ".csv":
            continue
        lineas += _seccion_evidencia_md(a)
    lineas += ["## 4. Interpretación científica", "",
               "La interpretación científica detallada no se reconstruye automáticamente a partir de "
               "los nombres de archivos. Debe documentarse únicamente cuando exista evidencia "
               "verificable en los artefactos o documentación histórica.", "",
               "## 5. Limitaciones del retro-registro", "",
               "- El hash actual del script no demuestra el hash histórico.",
               "- No se reconstruye automáticamente `sessionInfo()`.",
               "- No se atribuyen parámetros ausentes.",
               "- No se infieren condiciones científicas a partir únicamente del nombre de archivo.",
               "- Las decisiones metodológicas deben registrarse por separado en T3.", "",
               "## 6. Regla de trazabilidad", "",
               "Todo resultado que se incorpore posteriormente al manuscrito debe poder vincularse a "
               "un EXP-### y a un artefacto identificable mediante SHA-256.", "",
               f"_Registro generado automáticamente: {now_iso()}_"]
    escribir_texto(exp_dir / "EXP-000.md", "\n".join(lineas))
    registrar_log("EXPEDIENTE_EXP000", "OK", experiment_id="EXP-000",
                  message=f"{len(asignados)} artefactos")
    return len(asignados)


# ============================================================
# 9. SNAPSHOTS PRE / POST
# ============================================================

def tomar_snapshot(directorio: Path) -> dict:
    """Estado de un árbol: path -> {sha256, size, mtime}. Sólo lectura."""
    snap = {"timestamp": now_iso(), "directorio": str(directorio), "archivos": {}}
    if not directorio.exists():
        snap["error"] = f"No existe: {directorio}"
        return snap
    for p in sorted(directorio.rglob("*")):
        if not p.is_file():
            continue
        try:
            st = p.stat()
            snap["archivos"][str(p.relative_to(directorio))] = {
                "sha256": sha256_file(p),
                "size_bytes": st.st_size,
                "modified": datetime.fromtimestamp(st.st_mtime).astimezone().isoformat(),
            }
        except Exception as e:
            snap["archivos"][str(p.relative_to(directorio))] = {"error": str(e)}
    return snap


def comparar_snapshots(pre: dict, post: dict) -> dict:
    """NEW / MODIFIED / UNCHANGED / DELETED por path. Ningún archivo se borra."""
    a, b = pre.get("archivos", {}), post.get("archivos", {})
    nuevos = sorted(set(b) - set(a))
    borrados = sorted(set(a) - set(b))
    modificados, sin_cambio = [], []
    for ruta in sorted(set(a) & set(b)):
        if a[ruta].get("sha256") != b[ruta].get("sha256"):
            modificados.append(ruta)
        else:
            sin_cambio.append(ruta)
    return {
        "etiqueta": "EVIDENCIA DERIVADA DE LA COMPARACIÓN PRE/POST",
        "pre_timestamp": pre.get("timestamp"),
        "post_timestamp": post.get("timestamp"),
        "NEW": nuevos, "MODIFIED": modificados, "UNCHANGED": sin_cambio, "DELETED": borrados,
        "conteos": {"NEW": len(nuevos), "MODIFIED": len(modificados),
                    "UNCHANGED": len(sin_cambio), "DELETED": len(borrados)},
        "nota": "DELETED sólo informa que el path estaba en PRE y no en POST; el registrador no borra nada.",
    }


def hashes_de_snapshot(snapshot: dict) -> dict:
    return {k: v.get("sha256", NO_VERIFICADO) for k, v in snapshot.get("archivos", {}).items()}


# ============================================================
# 10. PROSPECTIVO — iniciar / cerrar
# ============================================================

def siguiente_experimento_id() -> str:
    """
    Se determina a partir del maestro existente: si existe EXP-007, el siguiente no es EXP-007.
    EXP-000 está RESERVADO para el retro-registro: un experimento prospectivo nunca lo toma.
    """
    campos, filas = leer_maestro()
    numeros = [int(m.group(1)) for f in filas
               if (m := re.fullmatch(r"EXP-(\d+)", str(f.get("experiment_id", ""))))
               and int(m.group(1)) > 0]
    if not numeros:
        return "EXP-001"
    return f"EXP-{max(numeros) + 1:03d}"


def _leer_json(path: Path) -> dict:
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def iniciar_experimento(experiment_id: str | None = None, script: str | None = None,
                        command: str | None = None, parametros: dict | None = None,
                        semillas: dict | None = None, revision: str = "") -> str:
    """
    PRE-RUN (§13): abre un experimento, toma el snapshot PRE y crea el expediente inicial.
    Nunca reutiliza un id existente; si el expediente ya existe, exige --revision.
    """
    R.crear()
    eid = experiment_id or siguiente_experimento_id()
    if not re.fullmatch(r"EXP-\d{3}", eid):
        raise SystemExit(f"Identificador no válido: {eid} (formato EXP-###)")

    campos_m, filas_m = leer_maestro()
    existentes = {f.get("experiment_id") for f in filas_m}
    exp_dir = R.expediente_dir(eid)

    if eid in existentes and not revision:
        raise SystemExit(
            f"{eid} ya existe en el registro maestro. Para una revisión usa --revision R1 "
            f"(crea {eid}/revisiones/R1 y un evento; no sobrescribe nada)."
        )
    if exp_dir.exists() and not revision:
        raise SystemExit(f"Ya existe el expediente {exp_dir}. Usa --revision para añadir una revisión.")

    destino = exp_dir if not revision else exp_dir / "revisiones" / revision
    destino.mkdir(parents=True, exist_ok=True)

    script_path = Path(script).expanduser().resolve() if script else R.script_r
    script_sha = sha256_file(script_path) if script_path.exists() else NO_VERIFICADO

    snapshot_pre = tomar_snapshot(R.results)
    escribir_texto(destino / "snapshot_pre.json",
                   json.dumps(snapshot_pre, ensure_ascii=False, indent=2))

    metadata = {
        "experiment_id": eid,
        "revision": revision,
        "registrador_version": REGISTRADOR_VERSION,
        "timestamp_start": now_iso(),
        "script_path": str(script_path),
        "script_sha256": script_sha,
        "python_version": sys.version,
        "os": f"{platform.system()} {platform.release()} ({platform.version()})",
        "hostname": platform.node(),
        "working_directory": os.getcwd(),
        "results_directory": str(R.results),
        "raiz_resuelta": str(R.raiz),
        "raiz_procedencia": R.procedencia_raiz,
        "command": command or NO_VERIFICADO,
        "parametros": parametros or {"declaracion": "NO VERIFICADO (no se declararon parámetros)"},
        "semillas": semillas or {"declaracion": "NO VERIFICADO (no se declararon semillas)"},
        "execution_status": "IN_PROGRESS",
        "registration_status": "OK",
        "nota_estados": ("execution_status lo declara el experimento; registration_status lo declara "
                         "el registrador. Un fallo del registrador no es un fallo del experimento."),
    }
    escribir_texto(destino / "metadata.json", json.dumps(metadata, ensure_ascii=False, indent=2))

    lineas = [f"# {eid}{(' — revisión ' + revision) if revision else ''}", "",
              "> **Estado:** ABIERTO (PRE registrado)",
              f"> **Tipo:** Prospectivo",
              f"> **Registrador:** `v{REGISTRADOR_VERSION}`", "",
              "## 1. Identificación", "",
              f"- `timestamp_start`: `{metadata['timestamp_start']}`",
              f"- Script: `{script_path}`",
              f"- SHA-256 del script en el arranque: `{script_sha}`",
              f"- Comando exacto: `{metadata['command']}`",
              f"- Python: `{metadata['python_version'].splitlines()[0]}`",
              f"- Sistema: `{metadata['os']}`",
              f"- Directorio de trabajo: `{metadata['working_directory']}`",
              f"- `results/`: `{R.results}`", "",
              "## 2. Parámetros declarados", "",
              "```json", json.dumps(metadata["parametros"], ensure_ascii=False, indent=2), "```", "",
              "## 3. Semillas declaradas", "",
              "```json", json.dumps(metadata["semillas"], ensure_ascii=False, indent=2), "```", "",
              "## 4. Snapshot PRE", "",
              f"- Archivos observados: {len(snapshot_pre.get('archivos', {}))}",
              f"- `snapshot_pre.json` registrado en `{rel(destino / 'snapshot_pre.json')}`", "",
              "## 5. Cierre", "",
              "Pendiente: el cierre (`--cerrar`) añade snapshot POST, comparación NEW/MODIFIED/",
              "UNCHANGED/DELETED, hashes de artefactos, duración y manifest.", "",
              "_Ninguna interpretación científica se genera aquí._", "",
              f"_Generado: {now_iso()}_"]
    escribir_texto(destino / f"{eid}{('-' + revision) if revision else ''}.md", "\n".join(lineas))

    registrar_evento(eid, "APERTURA" if not revision else f"REVISION_{revision}",
                     detalle=f"command={metadata['command']}", revision=revision)
    registrar_log("INICIAR", "OK", experiment_id=eid,
                  message=f"PRE con {len(snapshot_pre.get('archivos', {}))} archivos")

    fila = {
        "experiment_id": eid, "status": "EN_CURSO", "period": datetime.now().strftime("%B %Y"),
        "registration_type": "PROSPECTIVO" if not revision else f"REVISION_{revision}",
        "script_r_sha256_current": script_sha, "r_version": NO_VERIFICADO,
        "artifact_count": 0, "verified_artifacts": 0,
        "notes": f"Abierto con registrador v{REGISTRADOR_VERSION}. Cierre pendiente.",
        "registrador_version": REGISTRADOR_VERSION, "hash_snapshot_time": now_iso(),
        "execution_status": "IN_PROGRESS", "registration_status": "OK",
        "regla_asignacion": REGLA_EXP000,
    }
    upsert_maestro(fila)
    return eid


def cerrar_experimento(experiment_id: str, command: str | None = None,
                       execution_status: str = "COMPLETED", revision: str = "") -> dict:
    """
    POST-RUN (§14): compara PRE/POST, hashea lo nuevo, escribe manifest y actualiza T1/T2.
    Si ya estaba cerrado, exige --revision: no se sobrescribe un cierre (§28).
    """
    R.crear()
    exp_dir = R.expediente_dir(experiment_id)
    destino = exp_dir if not revision else exp_dir / "revisiones" / revision
    # Los metadatos y el PRE son SIEMPRE los de la base del experimento: una revisión
    # vuelve a cerrar contra la misma apertura, no contra una apertura nueva.
    metadata = _leer_json(exp_dir / "metadata.json")
    if not metadata:
        raise SystemExit(f"No encuentro {exp_dir / 'metadata.json'}: ¿se abrió con --iniciar?")
    if revision:
        destino.mkdir(parents=True, exist_ok=True)
    if metadata.get("timestamp_end") and not revision:
        raise SystemExit(
            f"{experiment_id} ya tiene cierre registrado ({metadata['timestamp_end']}). "
            "No se sobrescribe: usa --revision R1."
        )

    snapshot_pre = _leer_json(exp_dir / "snapshot_pre.json")
    snapshot_post = tomar_snapshot(R.results)
    escribir_texto(destino / "snapshot_post.json",
                   json.dumps(snapshot_post, ensure_ascii=False, indent=2))
    diff = comparar_snapshots(snapshot_pre, snapshot_post)
    escribir_texto(destino / "comparacion_pre_post.json",
                   json.dumps(diff, ensure_ascii=False, indent=2))

    fin = now_iso()
    try:
        inicio = datetime.fromisoformat(metadata["timestamp_start"])
        duracion = (datetime.now().astimezone() - inicio).total_seconds()
    except Exception:
        duracion = NO_VERIFICADO

    # Las rutas del snapshot son relativas a results/ y las del inventario a la raíz del
    # proyecto: hay que traducirlas antes de comparar (si no, ningún artefacto se asigna).
    nuevos_raiz = {rel(R.results / p) for p in diff["NEW"]}
    modif_raiz = {rel(R.results / p) for p in diff["MODIFIED"]}
    hashes_por_raiz = {rel(R.results / p): h for p, h in hashes_de_snapshot(snapshot_post).items()}

    # Artefactos nuevos/modificados: se asignan al experimento con su hash POST.
    artefactos, registro_ids = construir_inventario(hashes_previos=hashes_por_raiz)
    for a in artefactos:
        if a["path"] in nuevos_raiz or a["path"] in modif_raiz:
            a["experiment"] = experiment_id
        else:
            a["experiment"] = NO_ASIGNADO
    guardar_registro_ids(registro_ids)

    propios = [a for a in artefactos if a["experiment"] == experiment_id]
    manifest = {
        "experiment_id": experiment_id,
        "revision": revision,
        "registrador_version": REGISTRADOR_VERSION,
        "script_sha256": metadata.get("script_sha256", NO_VERIFICADO),
        "script_path": metadata.get("script_path", NO_VERIFICADO),
        "command": command or metadata.get("command", NO_VERIFICADO),
        "start_time": metadata.get("timestamp_start"),
        "end_time": fin,
        "duration_seconds": duracion,
        "execution_status": execution_status,
        "registration_status": "OK",
        "environment": {
            "python_version": metadata.get("python_version"),
            "os": metadata.get("os"),
            "hostname": metadata.get("hostname"),
            "working_directory": metadata.get("working_directory"),
            "results_directory": metadata.get("results_directory"),
            "r_version": NO_VERIFICADO,
            "sessionInfo": NO_VERIFICADO,
            "sessionInfo_nota": "Lo debe escribir R; el registrador no lo reconstruye.",
        },
        "seeds": metadata.get("semillas", {"declaracion": "NO VERIFICADO"}),
        "artifacts": [
            {"artifact_id": a["artifact_id"], "path": a["path"], "sha256": a["sha256"],
             "size_bytes": a["size_bytes"], "integrity_status": a["integrity_status"],
             "state": a["state"]}
        for a in propios
        if a["state"] != "DELETED"
        ],
        "snapshot_diff": diff["conteos"],
        "snapshot_diff_detalle": {k: diff[k] for k in ("NEW", "MODIFIED", "DELETED")},
        "nota": ("Estructura de evidencia. No contiene conclusiones científicas. "
                 "Las decisiones metodológicas van en T3."),
    }
    escribir_texto(destino / f"{experiment_id}{('-' + revision) if revision else ''}_manifest.json",
                   json.dumps(manifest, ensure_ascii=False, indent=2))

    # Expediente: se re-renderiza desde metadata + manifest (determinista, no se edita a mano).
    metadata.update({"timestamp_end": fin, "duration_seconds": duracion,
                     "execution_status": execution_status, "registration_status": "OK"})
    escribir_texto(destino / "metadata.json", json.dumps(metadata, ensure_ascii=False, indent=2))

    lineas = [f"# {experiment_id}{(' — revisión ' + revision) if revision else ''}", "",
              "> **Estado:** CERRADO",
              f"> **Tipo:** Prospectivo",
              f"> **Registrador:** `v{REGISTRADOR_VERSION}`", "",
              "## 1. Identificación", "",
              f"- `timestamp_start`: `{metadata.get('timestamp_start')}`",
              f"- `timestamp_end`: `{fin}`",
              f"- Duración (s): `{duracion}`",
              f"- Script: `{manifest['script_path']}`",
              f"- SHA-256 del script: `{manifest['script_sha256']}`",
              f"- Comando exacto: `{manifest['command']}`",
              f"- Sistema: `{manifest['environment']['os']}`",
              f"- Python: `{str(manifest['environment']['python_version']).splitlines()[0]}`",
              f"- `sessionInfo()`: **NO VERIFICADO** (lo escribe R; no se reconstruye)", "",
              "## 2. Estados (separados, no mezclados)", "",
              f"- `execution_status`: **{manifest['execution_status']}** (lo declara el experimento)",
              f"- `registration_status`: **{manifest['registration_status']}** (lo declara el registrador)",
              f"- Nota: un fallo del registrador no es un fallo del experimento.", "",
              "## 3. Parámetros declarados", "", "```json",
              json.dumps(metadata.get("parametros", {}), ensure_ascii=False, indent=2), "```", "",
              "## 4. Semillas declaradas", "", "```json",
              json.dumps(metadata.get("semillas", {}), ensure_ascii=False, indent=2), "```", "",
              "## 5. Comparación PRE/POST", "",
              f"- `{diff['etiqueta']}`",
              f"- NEW: {diff['conteos']['NEW']}",
              f"- MODIFIED: {diff['conteos']['MODIFIED']}",
              f"- UNCHANGED: {diff['conteos']['UNCHANGED']}",
              f"- DELETED: {diff['conteos']['DELETED']} — {diff['nota']}", "",
              "Rutas relativas a `results/`.", "",
              "Archivos NEW/MODIFIED:", ""]
    for ruta in diff["NEW"]:
        lineas.append(f"- NEW: `{ruta}`")
    for ruta in diff["MODIFIED"]:
        lineas.append(f"- MODIFIED: `{ruta}`")
    if not diff["NEW"] and not diff["MODIFIED"]:
        lineas.append("- (ninguno)")
    lineas += ["", "## 6. Artefactos del experimento (SHA-256 calculado sobre bytes reales)", ""]
    for a in propios:
        if a["state"] == "DELETED":
            continue
        lineas += [f"- `{a['artifact_id']}` — `{a['path']}`",
                   f"  - SHA-256: `{a['sha256']}`",
                   f"  - Tamaño: {a['size_bytes']:,} bytes",
                   f"  - Integridad: `{a['integrity_status']}`"]
        if a.get("rows") != "":
            lineas.append(f"  - Filas: {a['rows']}")
    lineas += ["", "## 7. Evidencia estructural", ""]
    for a in propios:
        if a["extension"] == ".csv" and a.get("evidencia_estructural"):
            lineas += _seccion_evidencia_md(a)
    lineas += ["", "## 8. Interpretación científica", "",
               "No se genera automáticamente. Corresponde a los investigadores.", "",
               "## 9. Decisiones metodológicas (T3)", "",
               "Ver `registros/decisiones/decisiones.csv`. Esta sección no la rellena el registrador.",
               "", f"_Registro generado automáticamente: {now_iso()}_"]
    escribir_texto(destino / f"{experiment_id}{('-' + revision) if revision else ''}.md", "\n".join(lineas))

    if any(a["path"].endswith((".RData", ".rds")) for a in propios):
        registrar_log("AVISO_PRIVACIDAD", "AVISO", experiment_id=experiment_id,
                      message="Entre los artefactos hay archivos .RData/.rds: verificar que no contengan "
                              "datos de pacientes antes de publicar.")

    registrar_evento(experiment_id, "CIERRE", detalle=f"execution_status={execution_status}", revision=revision)
    registrar_log("CERRAR", "OK", experiment_id=experiment_id,
                  message=f"NEW={diff['conteos']['NEW']} MODIFIED={diff['conteos']['MODIFIED']}")

    upsert_maestro({
        "experiment_id": experiment_id, "status": "CERRADO",
        "period": datetime.now().strftime("%B %Y"), "registration_type": "PROSPECTIVO",
        "script_r_sha256_current": manifest["script_sha256"], "r_version": NO_VERIFICADO,
        "artifact_count": len(manifest["artifacts"]),
        "verified_artifacts": sum(1 for a in manifest["artifacts"] if a["integrity_status"] == HASH_OK),
        "notes": f"Cerrado con registrador v{REGISTRADOR_VERSION}.",
        "registrador_version": REGISTRADOR_VERSION, "hash_snapshot_time": fin,
        "execution_status": execution_status, "registration_status": "OK",
        "regla_asignacion": REGLA_EXP000,
    })
    return manifest


# ============================================================
# 11. T3 — PLANTILLA VACÍA (no se genera contenido)
# ============================================================

def escribir_plantilla_t3():
    """
    Crea el esqueleto de T3. NO rellena nada: las decisiones son de los investigadores.
    Python no inventa T3 (§2 y §3).
    """
    R.crear()
    marca = "NO COMPLETADO POR EL REGISTRADOR"
    plantilla = f"""# Plantilla de decisión metodológica (T3)

> **{marca}**
> Este archivo lo llena el investigador. El registrador no escribe decisiones,
> no interpreta resultados y no convierte números en conclusiones.

## Identificación

- `decision_id`: DEC-###
- Fecha:
- Investigador(es):
- Experimentos relacionados (T1/T2): EXP-###
- Artefactos relacionados: ART-###

## Resultados considerados (sólo referencia, sin interpretación aquí)

| EXP | ART | SHA-256 (primeros 12) |
|---|---|---|
|  |  |  |

## Decisión

- Qué se decide:
- Alternativas consideradas:
- Criterio declarado:
- Evidencia que la sustenta (EXP/ART/SHA):
- Limitaciones:

## Consecuencias

- Qué cambia en el manuscrito o en el diseño:
- Qué queda como **NO VERIFICADO**:

---
*La decisión es del investigador. El registrador sólo asegura que exista la cadena
MANUSCRITO → EXP-### → ART-### → SHA-256 → archivo.*
"""
    escribir_texto(R.decisiones / "PLANTILLA_DECISION.md", plantilla)

    campos = ["decision_id", "fecha", "investigadores", "experimentos", "artefactos",
              "decision", "criterio", "limitaciones", "estado"]
    if not (R.decisiones / "decisiones.csv").exists():
        escribir_csv(R.decisiones / "decisiones.csv", campos, [], bom=True)
        registrar_log("T3_PLANTILLA", "OK", message="decisiones.csv creado vacío (sólo encabezado)")
    else:
        registrar_log("T3_PLANTILLA", "OK", message="decisiones.csv ya existía: no se tocó")
    return R.decisiones


# ============================================================
# 12. CICLO DE INVENTARIO (comportamiento v1, con los arreglos)
# ============================================================

def ciclo_inventario(script_sha: str | None = None) -> list:
    R.crear()
    if not R.results.exists():
        raise SystemExit(f"No existe el directorio results: {R.results}")
    if not R.script_r.exists():
        print(f"ADVERTENCIA: no se encontró el script R: {R.script_r}")
        registrar_log("SCRIPT_R", "AVISO", message=f"no existe {R.script_r}")

    print("\nConstruyendo inventario de artefactos...")
    artefactos, registro_ids = construir_inventario()
    guardar_registro_ids(registro_ids)
    print(f"Artefactos encontrados: {len(artefactos)}")

    print("\nAsignando evidencia histórica (regla declarada)...")
    n_asignados = asignar_experimento_historico(artefactos)

    campos = ["artifact_id", "path", "relative_path", "absolute_path", "name", "extension",
              "size_bytes", "modified", "sha256", "rows", "columns", "schema_detected",
              "observed", "experiment", "state", "first_seen", "last_seen",
              "integrity_status", "status"]
    escribir_csv(R.indice_artefactos, campos, artefactos, bom=True)
    registrar_log("INDICE_ARTEFACTOS", "OK", message=f"{len(artefactos)} artefactos")

    sha = script_sha or (sha256_file(R.script_r) if R.script_r.exists() else NO_VERIFICADO)
    generar_expediente_exp000(artefactos, sha)

    # upsert de EXP-000 conservando lo que ya hubiera en el maestro
    campos_m, filas_m = leer_maestro()
    previa = next((f for f in filas_m if f.get("experiment_id") == "EXP-000"), {})
    upsert_maestro({
        "experiment_id": "EXP-000",
        "status": previa.get("status", "RETRO-REGISTRADO"),
        "period": previa.get("period", "Abril 2026"),
        "registration_type": previa.get("registration_type", "RETROACTIVO"),
        "script_r_sha256_current": sha,
        "r_version": NO_VERIFICADO,
        "artifact_count": n_asignados,
        "verified_artifacts": sum(1 for a in artefactos
                                  if a["experiment"] == "EXP-000" and a["integrity_status"] == HASH_OK),
        "notes": ("Registro retrospectivo. El SHA-256 actual del script no demuestra que corresponda "
                  "al código ejecutado en abril de 2026. Los campos históricos no verificables "
                  "permanecen como NO VERIFICADO."),
        "registrador_version": REGISTRADOR_VERSION,
        "hash_snapshot_time": now_iso(),
        "execution_status": NO_VERIFICADO,
        "registration_status": "OK",
        "regla_asignacion": REGLA_EXP000,
    })
    escribir_maestro_markdown()
    return artefactos


def imprimir_reporte(artefactos: list):
    print("\n" + "=" * 80)
    print("REGISTRADOR DE EXPERIMENTOS — GGM SMALL-n")
    print("=" * 80)
    print(f"\nRegistrador: v{REGISTRADOR_VERSION}")
    print(f"Raíz del proyecto: {R.raiz}")
    print(f"  (resuelta por: {R.procedencia_raiz})")
    print(f"Resultados: {R.results}")
    print(f"Script R: {R.script_r}")
    if R.script_r.exists():
        print(f"SHA-256 actual del R: {sha256_file(R.script_r)}")
    print(f"\nArtefactos encontrados: {len(artefactos)}")
    asignados = [a for a in artefactos if a["experiment"] == "EXP-000"]
    no_asignados = [a for a in artefactos if a["experiment"] == NO_ASIGNADO]
    borrados = [a for a in artefactos if a["state"] == "DELETED"]
    print(f"Asignados a EXP-000: {len(asignados)}")
    print(f"No asignados: {len(no_asignados)}")
    if borrados:
        print(f"Lápidas (DELETED, conservan su id): {len(borrados)}")
    print("\nArchivos generados:")
    for p in (R.indice_artefactos, R.registro_maestro, R.registro_maestro_md,
              R.ids_artefactos, R.eventos, R.log,
              R.expedientes / "EXP-000" / "EXP-000.md"):
        print(f"  - {p}")
    print("\n" + "=" * 80)
    print("REGISTRO COMPLETADO")
    print("=" * 80)
    print("\nNota: el mojibake que muestra PowerShell (â€”, Ã³) es del LECTOR, no del archivo.")
    print("Los .md y .json están en UTF-8 sin BOM y los .csv en UTF-8 con BOM (para Excel).")
    print("Para verlos bien:  Get-Content -Encoding utf8 <archivo>   ó   chcp 65001")


# ============================================================
# 13. CLI
# ============================================================

def construir_parser():
    p = argparse.ArgumentParser(
        description="Registrador de experimentos GGM Small-n (T1/T2). No interpreta ciencia (T3).")
    p.add_argument("--raiz", help="Raíz del proyecto (si se omite: env GGM_SMALLN_ROOT, padre del script)")
    p.add_argument("--inventario", action="store_true", help="Ciclo de inventario (comportamiento v1)")
    p.add_argument("--iniciar", action="store_true", help="Abre un experimento (PRE)")
    p.add_argument("--cerrar", action="store_true", help="Cierra un experimento (POST)")
    p.add_argument("--experimento", help="Identificador EXP-###")
    p.add_argument("--script", help="Ruta del script que se ejecuta")
    p.add_argument("--comando", help="Comando exacto, como evidencia textual")
    p.add_argument("--parametros", help="JSON con los parámetros declarados")
    p.add_argument("--semillas", help="JSON con las semillas declaradas (seed_base, cell_id, ...)")
    p.add_argument("--revision", default="", help="Marca de revisión (p. ej. R1). No sobrescribe nada.")
    p.add_argument("--execution-status", default="COMPLETED",
                   help="Estado declarado por el experimento (COMPLETED/FAILED/UNKNOWN)")
    p.add_argument("--t3-plantilla", action="store_true", help="Escribe la plantilla vacía de T3")
    return p


def _json_arg(texto, nombre):
    if not texto:
        return None
    try:
        return json.loads(texto)
    except Exception as e:
        raise SystemExit(f"--{nombre} no es JSON válido: {e}")


def main(argv=None):
    global R
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass

    args = construir_parser().parse_args(argv)
    raiz, procedencia = resolver_raiz(args.raiz)
    R = Rutas(raiz, procedencia)
    R.crear()

    if args.t3_plantilla:
        d = escribir_plantilla_t3()
        print(f"Plantilla T3 escrita en: {d}")
        print("Nada fue completado: las decisiones son de los investigadores.")
        return 0

    if args.iniciar:
        eid = iniciar_experimento(args.experimento, args.script, args.comando,
                                  _json_arg(args.parametros, "parametros"),
                                  _json_arg(args.semillas, "semillas"), args.revision)
        print(f"\nExperimento abierto: {eid} (PRE registrado)")
        print(f"Expediente: {R.expediente_dir(eid)}")
        print(f"Raíz resuelta por: {procedencia}")
        return 0

    if args.cerrar:
        if not args.experimento:
            raise SystemExit("--cerrar requiere --experimento EXP-###")
        m = cerrar_experimento(args.experimento, args.comando, args.execution_status, args.revision)
        print(f"\nExperimento cerrado: {m['experiment_id']}")
        print(f"execution_status:   {m['execution_status']}")
        print(f"registration_status: {m['registration_status']}")
        print(f"NEW={m['snapshot_diff']['NEW']} MODIFIED={m['snapshot_diff']['MODIFIED']} "
              f"DELETED={m['snapshot_diff']['DELETED']}")
        print(f"Artefactos asignados: {len(m['artifacts'])}")
        return 0

    # por omisión (y con --inventario): ciclo completo, igual que la v1
    artefactos = ciclo_inventario()
    imprimir_reporte(artefactos)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
