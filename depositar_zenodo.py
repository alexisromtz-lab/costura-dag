#!/usr/bin/env python3
"""Deposita/verifica la release v1.0.0 de costura-dag en Zenodo.

Seguridad:
1. Por defecto es ensayo: valida manifiestos y muestra el plan sin red.
2. Sólo envia si se pasa --ejecutar y ZENODO_TOKEN está en el entorno.
3. Nunca imprime el token.
4. Fail-closed si falta el archivo, el manifiesto no cuadra o el metadata no
   tiene licencia/ORCID esperados.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path
from urllib.request import Request, urlopen

AQUI = Path(__file__).resolve().parent
ARCHIVO = AQUI / "costura_dag-v1.0.0.tar.gz"
MANIFIESTO_BUNDLE = AQUI / "costura_dag" / "SHA256SUMS.txt"
META = AQUI / ".zenodo.json"
ORCID = "0009-0001-9116-075X"
LICENCIA = "cc-by-4.0"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def leer_meta() -> dict:
    try:
        doc = json.loads(META.read_text(encoding="utf-8"))
    except Exception as exc:
        raise SystemExit(f"FAIL-CLOSED: .zenodo.json inválido: {exc}")
    if doc.get("license") != LICENCIA:
        raise SystemExit("FAIL-CLOSED: licencia inesperada en .zenodo.json")
    if not any(c.get("orcid") == ORCID for c in doc.get("creators", [])):
        raise SystemExit("FAIL-CLOSED: falta ORCID en creators")
    return doc


def validar() -> dict:
    if not MANIFIESTO_BUNDLE.exists():
        raise SystemExit("FAIL-CLOSED: falta manifiesto del bundle")
    lineas = [l for l in MANIFIESTO_BUNDLE.read_text().splitlines() if l.strip()]
    if len(lineas) != 184:
        raise SystemExit(f"FAIL-CLOSED: manifiesto {len(lineas)} != 184")
    if not ARCHIVO.exists():
        raise SystemExit(f"FAIL-CLOSED: falta {ARCHIVO.name}; corre primero el empaquetado")
    return {
        "archivo": ARCHIVO.name,
        "bytes": ARCHIVO.stat().st_size,
        "sha256": sha256(ARCHIVO),
        "manifiesto_entradas": len(lineas),
        "meta": leer_meta(),
    }


def publicar(meta: dict) -> dict:
    token = os.environ.get("ZENODO_TOKEN", "")
    if not token:
        raise SystemExit("NO_MEDIDO: --ejecutar exige ZENODO_TOKEN en el entorno")
    ctx = validar()
    cab = {"Authorization": f"Bearer {token}", "Content-Type": "application/json",
           "Accept": "application/json"}

    def peticion(url: str, datos: bytes | None = None, metodo: str = "POST",
                 tipo: str = "application/json") -> dict:
        headers = dict(cab)
        headers["Content-Type"] = tipo
        req = Request(url, data=datos, headers=headers, method=metodo)
        with urlopen(req, timeout=60) as r:
            cuerpo = r.read().decode("utf-8")
        return json.loads(cuerpo) if cuerpo.strip() else {}

    dep = peticion("https://zenodo.org/api/deposit/depositions",
                   json.dumps({"metadata": meta}).encode("utf-8"))
    links = dep.get("links") or {}
    bucket = links.get("bucket")
    if not bucket:
        raise SystemExit("FAIL-CLOSED: respuesta sin links.bucket")
    with ARCHIVO.open("rb") as f:
        peticion(f"{bucket.rstrip('/')}/{ARCHIVO.name}", f.read(),
                 metodo="PUT", tipo="application/octet-stream")
    pub = peticion(
        f"https://zenodo.org/api/deposit/depositions/{dep['id']}/actions/publish",
        b"{}")
    return {"id": dep.get("id"), "doi": pub.get("doi") or dep.get("doi"),
            "sha256": ctx["sha256"]}


def main() -> int:
    ejecutar = "--ejecutar" in sys.argv[1:]
    ctx = validar()
    if not ejecutar:
        print(json.dumps({
            "modo": "ensayo",
            "archivo": ctx["archivo"],
            "bytes": ctx["bytes"],
            "sha256": ctx["sha256"],
            "manifiesto_entradas": ctx["manifiesto_entradas"],
            "title": ctx["meta"].get("title"),
            "orcid": ORCID,
            "licencia_registro": LICENCIA,
            "nota": "Sin red. Para depositar: ZENODO_TOKEN=... python3 depositar_zenodo.py --ejecutar",
        }, ensure_ascii=False, indent=2))
        return 0
    print(json.dumps(publicar(ctx["meta"]), ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
