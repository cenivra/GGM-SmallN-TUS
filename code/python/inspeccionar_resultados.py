from pathlib import Path
import csv
import hashlib
import json
from datetime import datetime

ROOT = Path(r"./results unidad\GGM_SmallN_TUS")
RESULTS = ROOT / "results"
SCRIPT_R = ROOT / "src" / "GGM_SMALL_n_PSICOMETRICO.R"

def sha256_file(path, chunk_size=1024 * 1024):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()

def inspect_csv(path):
    info = {
        "columns": [],
        "rows": None,
        "encoding": "unknown"
    }

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as f:
            reader = csv.reader(f)
            header = next(reader, [])
            info["columns"] = header

            rows = 0
            for _ in reader:
                rows += 1

            info["rows"] = rows

    except Exception as e:
        info["error"] = str(e)

    return info

def main():

    if not RESULTS.exists():
        raise SystemExit(f"No existe: {RESULTS}")

    print("=" * 80)
    print("AUDITORÍA INICIAL DE RESULTADOS — GGM SMALL-n")
    print("=" * 80)

    print(f"\nProyecto:")
    print(ROOT)

    print(f"\nScript R:")
    print(SCRIPT_R)

    if SCRIPT_R.exists():
        print(f"SHA-256: {sha256_file(SCRIPT_R)}")
        print(f"Tamaño: {SCRIPT_R.stat().st_size:,} bytes")
        print(
            f"Modificado: "
            f"{datetime.fromtimestamp(SCRIPT_R.stat().st_mtime).isoformat()}"
        )

    records = []

    for path in sorted(RESULTS.rglob("*")):

        if not path.is_file():
            continue

        relative = path.relative_to(ROOT)

        record = {
            "path": str(relative),
            "name": path.name,
            "extension": path.suffix.lower(),
            "size_bytes": path.stat().st_size,
            "modified": datetime.fromtimestamp(
                path.stat().st_mtime
            ).isoformat(),
            "sha256": sha256_file(path)
        }

        if path.suffix.lower() == ".csv":
            record["csv"] = inspect_csv(path)

        records.append(record)

    print(f"\nArchivos encontrados: {len(records)}")

    for r in records:

        print("\n" + "-" * 80)

        print(f"Archivo: {r['path']}")
        print(f"Tipo: {r['extension']}")
        print(f"Tamaño: {r['size_bytes']:,} bytes")
        print(f"SHA256: {r['sha256']}")

        if "csv" in r:

            csv_info = r["csv"]

            print(f"Filas: {csv_info.get('rows')}")

            columns = csv_info.get("columns", [])

            print(f"Columnas ({len(columns)}):")

            for col in columns:
                print(f"  - {col}")

            if "error" in csv_info:
                print(f"ERROR CSV: {csv_info['error']}")

    output = ROOT / "registros" / "auditoria_inicial.json"

    output.write_text(
        json.dumps(
            {
                "generated": datetime.now().isoformat(),
                "project": str(ROOT),
                "script_r": {
                    "path": str(SCRIPT_R.relative_to(ROOT)),
                    "sha256": sha256_file(SCRIPT_R)
                    if SCRIPT_R.exists()
                    else None
                },
                "files": records
            },
            ensure_ascii=False,
            indent=2
        ),
        encoding="utf-8"
    )

    print("\n" + "=" * 80)
    print("AUDITORÍA TERMINADA")
    print("=" * 80)

    print(f"\nArchivo generado:")
    print(output)

if __name__ == "__main__":
    main()