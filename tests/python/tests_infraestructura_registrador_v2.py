"""
Pruebas de infraestructura del registrador v2 — NO ejecutan ningún experimento real.

Construyen un proyecto sintético en una carpeta temporal (results/ + src/ + registros/)
y ejercitan el CLI real con GGM_SMALLN_ROOT. Nada de esto toca el proyecto verdadero.

Árbol sintético (6 archivos, 4 dentro de "Resultados Abril 2026" -> 4 asignados a EXP-000):

  1 Resultados Abril 2026/condiciones_problematicas.csv       (asignado)
  2 Resultados Abril 2026/F1_por_p.png                        (asignado)
  3 Resultados Abril 2026/Guía_de_redes_psicométricas_pequeñas.png  (asignado, nombre con acentos)
  4 Resultados Abril 2026/resultados_grid_faseA_con_n30.csv   (asignado, 4 filas x 31 columnas)
  5 figuras/GGM small n.png                                   (no asignado)
  6 figuras/Otro_resultado.txt                                (no asignado)

Uso:  python tests_infraestructura_registrador_v2.py
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

AQUI = Path(__file__).resolve().parent
REGISTRADOR = AQUI.parent.parent / "code" / "python" / "registrar_experimentos.py"

RESULTADOS = []

# 31 variables prioritarias del §8 + condicion_id + error_msg = 33 columnas reales.
# En el CSV sintético se OMITEN a propósito N_Hubs y Hamming_Norm para probar la rama
# "NO DISPONIBLE EN EL ARTEFACTO": quedan 31 columnas.
COLUMNAS_SINTETICAS = [
    "condicion_id", "n", "p", "ratio_n_p", "tipo_datos", "n_categorias", "densidad_objetivo",
    "fuerza_maxima", "instrumentos", "replica", "pipeline", "semilla", "tiempo_segundos",
    "exito", "fail_stage", "F1", "MCC", "Jaccard", "Sensibilidad", "Especificidad", "Precision",
    "Densidad_Estimada", "Densidad_Verdadera", "Error_Densidad", "Sesgo_Densidad",
    "Sensibilidad_Intra", "Sensibilidad_Inter", "Grado_Promedio", "Densidad_Intra_Red",
    "Densidad_Inter_Red", "error_msg",
]

FILAS_SINTETICAS = [
    # id, n, p,  ratio, tipo, cat, dens, fuerza, inst, rep, pipeline, sem, t, exito, fail, F1, MCC, Jac, Sens, Esp, Prec, DEst, DVer, ED, SD, SIntra, SInter, Grado, DIRed, DIRed, error
    ["c1", "30", "6", "5.0", "continuos", "5", "0.2", "0.5", "BIS11", "1", "estandar", "101", "8.9",
     "TRUE", "", "0.6", "0.2", "0.5", "0.7", "0.8", "0.6", "0.15", "0.20", "0.05", "0.02",
     "0.9", "0.4", "3.2", "0.5", "0.1", ""],
    ["c2", "30", "6", "5.0", "continuos", "5", "0.2", "0.5", "BIS11", "2", "moderada", "102", "7.1",
     "FALSE", "estimacion", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "fallo"],
    ["c3", "30", "6", "5.0", "continuos", "5", "0.2", "0.5", "BIS11", "3", "estandar", "103", "6.2",
     "TRUE", "", "0.0", "0.0", "", "", "", "", "0.0", "0.20", "0.20", "", "", "", "", "", "", ""],
    ["c4", "30", "6", "5.0", "continuos", "5", "0.2", "0.5", "BIS11", "4", "estandar", "104", "5.5",
     "TRUE", "", "", "0.1", "", "", "", "", "0.1", "", "", "", "", "", "", "", "", "", ""],
    # c5: fail_stage = "NA" (ausencia escrita por R). NO debe contar como falla.
    ["c5", "30", "6", "5.0", "continuos", "5", "0.2", "0.5", "BIS11", "5", "conservadora", "105", "4.9",
     "TRUE", "NA", "0.5", "0.15", "", "", "", "", "0.4", "", "", "", "", "", "", "", "", "", ""],
]


def check(nombre: str, condicion: bool, detalle: str = ""):
    RESULTADOS.append((nombre, bool(condicion), detalle))
    print(f"[{'PASA' if condicion else 'FALLA'}] {nombre}" + (f"  — {detalle}" if detalle else ""))
    return bool(condicion)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def construir_proyecto_sintetico(base: Path) -> dict:
    (base / "src").mkdir(parents=True, exist_ok=True)
    abril = base / "results" / "Resultados Abril 2026"
    figuras = base / "results" / "figuras"
    abril.mkdir(parents=True, exist_ok=True)
    figuras.mkdir(parents=True, exist_ok=True)

    (base / "src" / "GGM_SMALL_n_PSICOMETRICO.R").write_text(
        "# script R sintético de prueba\ncat('hola')\n", encoding="utf-8")

    csv_abril = abril / "resultados_grid_faseA_con_n30.csv"
    with csv_abril.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLUMNAS_SINTETICAS)
        w.writerows(FILAS_SINTETICAS)

    (abril / "condiciones_problematicas.csv").write_text("pipeline,n\nmoderada,30\n", encoding="utf-8-sig")
    (abril / "F1_por_p.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"1" * 64)
    (abril / "Guía_de_redes_psicométricas_pequeñas.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"2" * 64)
    (figuras / "GGM small n.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"3" * 64)
    (figuras / "Otro_resultado.txt").write_text("sin relación\n", encoding="utf-8")
    return {"csv_grande": csv_abril}


def correr(raiz: Path, *args) -> subprocess.CompletedProcess:
    entorno = dict(os.environ)
    entorno["GGM_SMALLN_ROOT"] = str(raiz)
    return subprocess.run([sys.executable, str(REGISTRADOR), *args],
                          capture_output=True, text=True, encoding="utf-8",
                          errors="replace", env=entorno)


def cargar_indice(raiz: Path):
    with (raiz / "registros" / "indice_artefactos.csv").open("r", encoding="utf-8-sig", newline="") as f:
        r = csv.DictReader(f)
        return r.fieldnames, list(r)


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="ggm_reg_test_") as tmp:
        base = Path(tmp) / "proyecto"
        base.mkdir()
        archivos = construir_proyecto_sintetico(base)
        csv_abril = archivos["csv_grande"]

        # ================= TEST 1 — Inventario =================
        r = correr(base, "--inventario")
        check("T1 inventario: el ciclo termina sin error", r.returncode == 0, f"código={r.returncode}")
        check("T1 inventario: se escribió el índice", (base / "registros" / "indice_artefactos.csv").exists())
        campos, filas = cargar_indice(base)
        check("T1 inventario: 6 artefactos", len(filas) == 6, f"n={len(filas)}")
        n_asig = sum(1 for f in filas if f["experiment"] == "EXP-000")
        check("T1 inventario: 4 asignados a EXP-000 y 2 no asignados",
              n_asig == 4 and sum(1 for f in filas if f["experiment"] == "NO ASIGNADO") == 2,
              f"asignados={n_asig}")
        check("T1 inventario: columnas nuevas presentes",
              all(c in campos for c in ("artifact_id", "relative_path", "absolute_path", "state",
                                        "first_seen", "last_seen", "integrity_status", "status")),
              f"columnas={len(campos)}")
        check("T1 inventario: nombre con acentos conservado tal cual",
              any("Guía_de_redes_psicométricas_pequeñas.png" in f["path"] for f in filas))

        # ================= TEST 2 — Hash =================
        h_real = sha256(csv_abril)
        h_reg = next(f["sha256"] for f in filas if f["path"].endswith("resultados_grid_faseA_con_n30.csv"))
        check("T2 hash: coincide con hashlib sobre los bytes reales", h_real == h_reg,
              f"{h_real[:12]}… vs {h_reg[:12]}…")
        check("T2 hash: no es el tamaño ni el nombre calculado",
              h_reg not in (str(csv_abril.stat().st_size), csv_abril.name))
        csv_abril.write_text("distinto\n", encoding="utf-8")
        check("T2 hash: cambia al cambiar el contenido", sha256(csv_abril) != h_real)
        construir_proyecto_sintetico(base)  # restaura el árbol
        check("T2 hash: el árbol vuelve a su estado original", sha256(csv_abril) == h_real)

        # ================= TEST 3 — CSV (evidencia estructural) =================
        spec = importlib.util.spec_from_file_location("registrador_mod", REGISTRADOR)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        ev = mod.evidencia_estructural(csv_abril)
        check("T3 CSV: filas y columnas", ev["filas"] == 5 and ev["n_columnas"] == 31,
              f"filas={ev['filas']} columnas={ev['n_columnas']}")
        vp = ev["variables_prioritarias"]
        check("T3 CSV: min/max observados en n", vp["n"]["min"] == 30.0 and vp["n"]["max"] == 30.0)
        check("T3 CSV: valores faltantes contados (F1: 2 faltantes)",
              vp["F1"]["n_faltantes"] == 2, f"faltantes={vp['F1']['n_faltantes']}")
        check("T3 CSV: variable ausente marcada como NO DISPONIBLE",
              vp["N_Hubs"] == "NO DISPONIBLE EN EL ARTEFACTO")
        check("T3 CSV: métricas no disponibles declaradas",
              set(ev["metricas"]["no_disponibles"]) >= {"N_Hubs", "Hamming_Norm"}
              and "F1" in ev["metricas"]["presentes"])
        check("T3 CSV: etiqueta de evidencia derivada correcta",
              ev["etiqueta"] == "EVIDENCIA DERIVADA DIRECTAMENTE DEL ARTEFACTO")
        check("T3 CSV: semillas y réplicas descritas desde el archivo",
              "semilla" in ev["semillas_y_replicas"] and ev["semillas_y_replicas"]["semilla"]["n"] == 5,
              f"{ev['semillas_y_replicas'].get('semilla')}")

        # ================= TEST 3-bis — Cuatro estados (§9) =================
        est = ev["estados"]
        ind, exc = est["conteo_independiente"], est["clasificacion_excluyente"]
        check("T3b estados: 1 falla declarada", ind["FALLA_EJECUCION"] == 1, f"{ind}")
        check("T3b estados: 4 ejecuciones exitosas (incluye la que produjo red vacía)",
              ind["EJECUCION_EXITOSA"] == 4, f"{ind}")
        check("T3b estados: 1 red vacía (Densidad_Estimada = 0)", ind["RED_VACIA"] == 1, f"{ind}")
        check("T3b estados: 1 con F1 = 0 (contada aparte, no como falla)", ind["METRICA_F1_CERO"] == 1, f"{ind}")
        check("T3b estados: clasificación excluyente = 3 exitosas / 1 vacía / 1 falla",
              exc["EJECUCION_EXITOSA"] == 3 and exc["RED_VACIA"] == 1 and exc["FALLA_EJECUCION"] == 1
              and sum(exc.values()) == 5, f"{exc}")
        check("T3b estados: motivo de fail_stage conservado", est["motivos_fail_stage"] == {"estimacion": 1},
              f"{est['motivos_fail_stage']}")
        check("T3b estados: 'NA' en fail_stage NO cuenta como falla (convención declarada)",
              est["columnas_usadas"]["filas_sin_etapa_declarada_en_fail_stage"] == 4
              and "NA" in est["columnas_usadas"]["convencion_valores_faltantes"],
              f"sin_etapa={est['columnas_usadas']['filas_sin_etapa_declarada_en_fail_stage']}")
        check("T3b estados: aviso explícito en el expediente",
              "no implica calidad" in est["aviso"] and "no es una falla" in est["aviso"])

        # ================= TEST 4 — UTF-8 =================
        md_exp = base / "registros" / "expedientes" / "EXP-000" / "EXP-000.md"
        check("T4 utf-8: .csv con BOM", (base / "registros" / "indice_artefactos.csv").read_bytes()[:3] == b"\xef\xbb\xbf")
        check("T4 utf-8: .md sin BOM y acentos intactos",
              md_exp.read_bytes()[:3] != b"\xef\xbb\xbf"
              and "retro-registro" in md_exp.read_text(encoding="utf-8"))
        md_maestro = base / "registros" / "registro_maestro.md"
        check("T4 utf-8: maestro .md sin BOM con acentos",
              md_maestro.read_bytes()[:3] != b"\xef\xbb\xbf"
              and "Última actualización" in md_maestro.read_text(encoding="utf-8"))
        ids_txt = (base / "registros" / "indice_artefactos_ids.csv").read_text(encoding="utf-8-sig")
        check("T4 utf-8: el índice de ids conserva el nombre acentuado", "psicométricas" in ids_txt)
        log_txt = (base / "registros" / "logs" / "registro_experimentos.log").read_text(encoding="utf-8")
        check("T4 utf-8: el log se lee como UTF-8 sin errores", "INVENTARIO" in log_txt.upper()
              or "INDICE_ARTEFACTOS" in log_txt.upper())

        # ================= TEST 5 — EXP-000 sigue siendo retro =================
        txt = md_exp.read_text(encoding="utf-8")
        check("T5 EXP-000: estado RETRO-REGISTRADO", "RETRO-REGISTRADO" in txt)
        check("T5 EXP-000: hash histórico NO VERIFICADO", "SHA-256 histórico del script: **NO VERIFICADO**" in txt)
        check("T5 EXP-000: hash actual etiquetado como actual", "SHA-256 actual del script:" in txt)
        check("T5 EXP-000: sessionInfo NO VERIFICADO", "`sessionInfo()`: **NO VERIFICADO**" in txt)
        check("T5 EXP-000: sin campos prospectivos inventados",
              "timestamp_end" not in txt and "snapshot_pre" not in txt)
        check("T5 EXP-000: los 4 artefactos con artifact_id y SHA-256",
              txt.count("- `artifact_id`:") == 4 and txt.count("- SHA-256: `") >= 4)

        # ================= TEST 6 — EXP-001 simulado (PRE) =================
        r6 = correr(base, "--iniciar", "--comando", 'Rscript "C:\\ruta\\GGM_SMALL_n.R"')
        check("T6 EXP-001: --iniciar sin --experimento no falla", r6.returncode == 0,
              f"código={r6.returncode} {(r6.stderr or '').strip()[:120]}")
        exp1 = base / "registros" / "expedientes" / "EXP-001"
        check("T6 EXP-001: expediente creado", exp1.exists())
        meta = json.loads((exp1 / "metadata.json").read_text(encoding="utf-8"))
        check("T6 EXP-001: metadata.json con los campos del §13",
              all(k in meta for k in ("experiment_id", "timestamp_start", "script_path", "script_sha256",
                                      "python_version", "os", "working_directory", "results_directory",
                                      "command", "execution_status", "registration_status")))
        check("T6 EXP-001: comando exacto conservado con rutas y comillas",
              meta["command"] == 'Rscript "C:\\ruta\\GGM_SMALL_n.R"')
        check("T6 EXP-001: expediente .md inicial", (exp1 / "EXP-001.md").exists())
        check("T6 EXP-001: semillas NO VERIFICADO (no se declararon, no se inventan)",
              "NO VERIFICADO" in json.dumps(meta["semillas"], ensure_ascii=False))
        r6b = correr(base, "--iniciar")
        check("T6 EXP-001: un nuevo --iniciar toma el SIGUIENTE id libre (EXP-002), sin reutilizar EXP-001",
              r6b.returncode == 0 and (base / "registros" / "expedientes" / "EXP-002" / "metadata.json").exists(),
              f"código={r6b.returncode}")
        r6c = correr(base, "--iniciar", "--experimento", "EXP-001")
        check("T6 EXP-001: se niega a reutilizar un id EXPLÍCITO ya existente",
              r6c.returncode != 0 and "ya existe" in (r6c.stdout + r6c.stderr))

        # ================= TEST 7 — Snapshot PRE =================
        pre = json.loads((exp1 / "snapshot_pre.json").read_text(encoding="utf-8"))
        check("T7 PRE: 6 archivos con sha256", len(pre["archivos"]) == 6
              and all("sha256" in v for v in pre["archivos"].values()), f"n={len(pre['archivos'])}")

        # ================= TEST 8 — NEW/MODIFIED + cierre =================
        nuevo = base / "results" / "Resultados Abril 2026" / "nuevo_resultado.csv"
        nuevo.write_text("n,F1\n30,0.7\n", encoding="utf-8-sig")
        csv_abril.write_text(csv_abril.read_text(encoding="utf-8-sig") + "extra\n", encoding="utf-8-sig")
        r8 = correr(base, "--cerrar", "--experimento", "EXP-001")
        check("T8 cierre: --cerrar termina sin error", r8.returncode == 0,
              f"código={r8.returncode} {(r8.stderr or '').strip()[:150]}")
        post = json.loads((exp1 / "snapshot_post.json").read_text(encoding="utf-8"))
        check("T8 POST: 7 archivos (uno más que PRE)", len(post["archivos"]) == 7, f"n={len(post['archivos'])}")
        comp = json.loads((exp1 / "comparacion_pre_post.json").read_text(encoding="utf-8"))
        check("T8 comparación: NEW=1, MODIFIED=1, UNCHANGED=5, DELETED=0",
              comp["conteos"] == {"NEW": 1, "MODIFIED": 1, "UNCHANGED": 5, "DELETED": 0}, f"{comp['conteos']}")
        check("T8 comparación: el NEW es el archivo nuevo",
              comp["NEW"] == ["Resultados Abril 2026\\nuevo_resultado.csv"] or
              comp["NEW"] == ["Resultados Abril 2026/nuevo_resultado.csv"], f"{comp['NEW']}")
        check("T8 comparación: nada fue borrado de results/", nuevo.exists() and csv_abril.exists())
        man = json.loads((exp1 / "EXP-001_manifest.json").read_text(encoding="utf-8"))
        check("T8 manifest: estructura del §23 completa",
              all(k in man for k in ("experiment_id", "script_sha256", "command", "start_time",
                                     "end_time", "artifacts", "environment", "seeds")))
        check("T8 manifest: artefactos con SHA-256 real de 64 caracteres",
              len(man["artifacts"]) >= 2 and all(len(a["sha256"]) == 64 for a in man["artifacts"]))
        check("T8 manifest: el nuevo artefacto está dentro", any(a["path"].endswith("nuevo_resultado.csv")
              for a in man["artifacts"]))
        check("T8 manifest: declara que no contiene conclusiones científicas",
              "No contiene conclusiones científicas" in man["nota"])
        check("T8 manifest: semillas NO VERIFICADO y sessionInfo NO VERIFICADO",
              "NO VERIFICADO" in json.dumps(man["seeds"], ensure_ascii=False)
              and man["environment"]["sessionInfo"] == "NO VERIFICADO")
        r8b = correr(base, "--cerrar", "--experimento", "EXP-001")
        check("T8 cierre: se niega a sobrescribir un cierre (§28)",
              r8b.returncode != 0 and "No se sobrescribe" in (r8b.stdout + r8b.stderr))
        r8c = correr(base, "--cerrar", "--experimento", "EXP-001", "--revision", "R1")
        check("T8 cierre: la revisión R1 sí se registra", r8c.returncode == 0,
              f"código={r8c.returncode} {(r8c.stderr or '').strip()[:120]}")
        check("T8 cierre: la revisión no pisa el expediente previo",
              (exp1 / "EXP-001.md").exists() and (exp1 / "revisiones" / "R1").exists())

        # ================= TEST 9 — Fallo controlado =================
        try:
            mod.R = mod.Rutas(base, "prueba")
            mod.escribir_texto(base / "results" / "prohibido.txt", "no")
            bloqueado = False
        except RuntimeError as e:
            bloqueado = "ESCRITURA BLOQUEADA" in str(e)
        check("T9 fallo controlado: escritura fuera de registros/ bloqueada", bloqueado)
        antes = {str(p): sha256(p) for p in (base / "results").rglob("*") if p.is_file()}
        r9 = correr(base, "--cerrar", "--experimento", "EXP-999")
        despues = {str(p): sha256(p) for p in (base / "results").rglob("*") if p.is_file()}
        check("T9 fallo controlado: cierre de un experimento inexistente falla con mensaje claro",
              r9.returncode != 0 and "No encuentro" in (r9.stdout + r9.stderr))
        check("T9 fallo controlado: results/ intacto tras el fallo", antes == despues)
        check("T9 fallo controlado: el experimento bueno sigue intacto",
              (exp1 / "EXP-001_manifest.json").exists())

        # ================= TEST 10 — Separación de estados =================
        with (base / "registros" / "registro_maestro.csv").open("r", encoding="utf-8-sig", newline="") as f:
            rr = csv.DictReader(f)
            campos_m, filas_m = rr.fieldnames, list(rr)
        check("T10 maestro: las 9 columnas de la v1 se conservan",
              all(c in campos_m for c in ("experiment_id", "status", "period", "registration_type",
                                          "script_r_sha256_current", "r_version", "artifact_count",
                                          "verified_artifacts", "notes")))
        check("T10 maestro: columnas nuevas añadidas",
              all(c in campos_m for c in ("registrador_version", "execution_status",
                                          "registration_status", "hash_snapshot_time", "regla_asignacion")))
        check("T10 maestro: EXP-000 y EXP-001 conviven (no se borra ninguna fila)",
              {f["experiment_id"] for f in filas_m} >= {"EXP-000", "EXP-001"},
              f"ids={[f['experiment_id'] for f in filas_m]}")
        f1 = next(f for f in filas_m if f["experiment_id"] == "EXP-001")
        check("T10 estados: execution_status y registration_status separados",
              f1["execution_status"] == "COMPLETED" and f1["registration_status"] == "OK",
              f"execution={f1['execution_status']} registration={f1['registration_status']}")
        f0 = next(f for f in filas_m if f["experiment_id"] == "EXP-000")
        check("T10 EXP-000 en el maestro: sigue retro-registrado con 4 artefactos",
              f0["status"] == "RETRO-REGISTRADO" and f0["artifact_count"] == "4",
              f"status={f0['status']} count={f0['artifact_count']}")
        check("T10 maestro: versión del registrador registrada",
              f1["registrador_version"] == mod.REGISTRADOR_VERSION == "2.0.0")

        # ================= EXTRA — ids estables, lápidas, log, T3 =================
        ids_csv = base / "registros" / "indice_artefactos_ids.csv"
        with ids_csv.open("r", encoding="utf-8-sig", newline="") as f:
            ids = list(csv.DictReader(f))
        mapa1 = {i["path"]: i["artifact_id"] for i in ids}
        check("X ids: tabla persistente con los 7 artefactos", len(ids) == 7, f"n={len(ids)}")
        correr(base, "--inventario")
        with ids_csv.open("r", encoding="utf-8-sig", newline="") as f:
            mapa2 = {i["path"]: i["artifact_id"] for i in csv.DictReader(f)}
        check("X ids: estables entre corridas (no se renumeran)",
              all(mapa2.get(k) == v for k, v in mapa1.items()))
        victima = base / "results" / "figuras" / "Otro_resultado.txt"
        id_victima = mapa1[str(victima.relative_to(base))]
        victima.unlink()
        correr(base, "--inventario")
        with ids_csv.open("r", encoding="utf-8-sig", newline="") as f:
            ids3 = {i["path"]: i for i in csv.DictReader(f)}
        check("X ids: el desaparecido conserva su id con lápida DELETED",
              ids3[str(victima.relative_to(base))]["artifact_id"] == id_victima
              and ids3[str(victima.relative_to(base))]["state"] == "DELETED",
              f"{ids3[str(victima.relative_to(base))]}")
        _, filas_tras = cargar_indice(base)
        check("X lápidas: el índice marca NO VERIFICADO su hash (no se inventa)",
              any(f["state"] == "DELETED" and f["sha256"] == "NO VERIFICADO" for f in filas_tras))
        log = base / "registros" / "logs" / "registro_experimentos.log"
        check("X log: existe con encabezado y operaciones",
              log.exists() and log.read_text(encoding="utf-8").splitlines()[0].startswith("timestamp\t"))
        eventos = (base / "registros" / "eventos.csv").read_text(encoding="utf-8-sig")
        check("X eventos: bitácora append-only con APERTURA y CIERRE",
              "APERTURA" in eventos and "CIERRE" in eventos)
        r_t3 = correr(base, "--t3-plantilla")
        dec = base / "registros" / "decisiones"
        check("X T3: plantilla con la marca NO COMPLETADO POR EL REGISTRADOR",
              r_t3.returncode == 0 and (dec / "PLANTILLA_DECISION.md").exists()
              and "NO COMPLETADO POR EL REGISTRADOR" in (dec / "PLANTILLA_DECISION.md").read_text(encoding="utf-8"))
        with (dec / "decisiones.csv").open("r", encoding="utf-8-sig", newline="") as f:
            check("X T3: decisiones.csv vacío (Python no inventa decisiones)",
                  list(csv.DictReader(f)) == [])

    print("\n" + "=" * 78)
    pasan = sum(1 for _, ok, _ in RESULTADOS if ok)
    fallan = [n for n, ok, _ in RESULTADOS if not ok]
    print(f"RESULTADO: {pasan}/{len(RESULTADOS)} pruebas pasan")
    for n in fallan:
        print(f"  FALLA: {n}")
    print("=" * 78)
    return 0 if not fallan else 1


if __name__ == "__main__":
    raise SystemExit(main())
