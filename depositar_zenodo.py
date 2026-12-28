#!/usr/bin/env python3
"""Deposita/verifica la release v1.2.0 de costura-dag en Zenodo.

Seguridad:
1. Por defecto es ensayo: valida manifiestos y muestra el plan sin red.
2. Sólo envia si se pasa --ejecutar y ZENODO_TOKEN está en el entorno.
3. Nunca imprime el token.
4. Fail-closed si falta el archivo, el manifiesto no cuadra o el metadata no
   tiene licencia/ORCID esperados.

Modos:
  python3 depositar_zenodo.py                    # ensayo
  ZENODO_TOKEN=... python3 depositar_zenodo.py --ejecutar
  ZENODO_TOKEN=... python3 depositar_zenodo.py --ejecutar --nueva-version 25538056
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen

AQUI = Path(__file__).resolve().parent
ARCHIVO = AQUI / "costura_dag-v1.2.0.tar.gz"
MANIFIESTO_BUNDLE = AQUI / "costura_dag" / "SHA256SUMS.txt"
META = AQUI / ".zenodo.json"
ORCID = "0009-0001-9116-075X"
LICENCIA = "cc-by-4.0"
ENTRADAS_ESPERADAS = 233
BASE = "https://zenodo.org/api"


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
    if doc.get("version") != "1.2.0":
        raise SystemExit("FAIL-CLOSED: version inesperada en .zenodo.json")
    if not doc.get("publication_date"):
        raise SystemExit("FAIL-CLOSED: falta publication_date en .zenodo.json")
    creators = doc.get("creators") or []
    if not any(c.get("orcid") == ORCID for c in creators):
        raise SystemExit("FAIL-CLOSED: falta ORCID en creators")
    for c in creators:
        if str(c.get("orcid") or "").startswith(("http://", "https://")):
            raise SystemExit("FAIL-CLOSED: ORCID en .zenodo.json no debe llevar prefijo HTTP")
    texto = json.dumps(doc, ensure_ascii=False).lower()
    if "pendiente de depósito" in texto or "doi-v1.2.0" in texto:
        raise SystemExit("FAIL-CLOSED: metadata con DOI pendiente/placeholder")
    return doc


def validar() -> dict:
    if not MANIFIESTO_BUNDLE.exists():
        raise SystemExit("FAIL-CLOSED: falta manifiesto del bundle")
    lineas = [l for l in MANIFIESTO_BUNDLE.read_text().splitlines() if l.strip()]
    if len(lineas) != ENTRADAS_ESPERADAS:
        raise SystemExit(f"FAIL-CLOSED: manifiesto {len(lineas)} != {ENTRADAS_ESPERADAS}")
    if not ARCHIVO.exists():
        raise SystemExit(f"FAIL-CLOSED: falta {ARCHIVO.name}; corre primero el empaquetado")
    return {
        "archivo": ARCHIVO.name,
        "bytes": ARCHIVO.stat().st_size,
        "sha256": sha256(ARCHIVO),
        "manifiesto_entradas": len(lineas),
        "meta": leer_meta(),
    }


def publicar(meta: dict, parent_id: int | None = None) -> dict:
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

    def borrador_existente() -> tuple[int, dict] | None:
        parent = peticion(f"{BASE}/deposit/depositions/{parent_id}", metodo="GET")
        concept = str(parent.get("conceptrecid") or "")
        if not concept:
            return None
        try:
            deps = peticion(
                f"{BASE}/deposit/depositions?q={quote('conceptrecid:' + concept)}&size=50&sort=mostrecent",
                metodo="GET",
            )
        except Exception:
            deps = peticion(f"{BASE}/deposit/depositions?size=100&sort=mostrecent", metodo="GET")
        if isinstance(deps, dict):
            if isinstance(deps.get("hits"), dict):
                deps = deps["hits"].get("hits") or []
            elif isinstance(deps.get("depositions"), list):
                deps = deps["depositions"]
            else:
                deps = []
        borradores = []
        for d in deps or []:
            if str(d.get("conceptrecid") or "") != concept:
                continue
            if d.get("submitted") is False or d.get("state") in ("unsubmitted", "inprogress", "draft"):
                borradores.append(d)
        if len(borradores) > 1:
            ids = ", ".join(str(d.get("id")) for d in borradores)
            raise SystemExit(
                f"FAIL-CLOSED: hay {len(borradores)} borradores del concepto {concept}: {ids}; "
                "elimina los sobrantes en Zenodo antes de reintentar"
            )
        if not borradores:
            return None
        did = int(borradores[0]["id"])
        draft = peticion(f"{BASE}/deposit/depositions/{did}", metodo="GET")
        return did, draft

    if parent_id is not None:
        reanudado = borrador_existente()
        if reanudado is not None:
            did, draft = reanudado
            modo = "nueva-version-reanudada"
        else:
            resp = peticion(f"{BASE}/deposit/depositions/{parent_id}/actions/newversion", b"{}")
            latest = (resp.get("links") or {}).get("latest_draft")
            draft = peticion(latest, metodo="GET") if latest else resp
            did = draft.get("id") or resp.get("id")
            if not did:
                raise SystemExit("FAIL-CLOSED: newversion sin id de borrador")
            modo = "nueva-version"
        for f in draft.get("files") or []:
            if f.get("id") is not None:
                try:
                    peticion(f"{BASE}/deposit/depositions/{did}/files/{f['id']}", metodo="DELETE")
                except Exception:
                    pass
        links = draft.get("links") or {}
        bucket = links.get("bucket")
        if not bucket:
            raise SystemExit("FAIL-CLOSED: borrador sin links.bucket")
        with ARCHIVO.open("rb") as fh:
            peticion(f"{bucket.rstrip('/')}/{ARCHIVO.name}", fh.read(),
                     metodo="PUT", tipo="application/octet-stream")
        peticion(f"{BASE}/deposit/depositions/{did}", json.dumps({"metadata": meta}).encode("utf-8"),
                 metodo="PUT")
        pub = peticion(f"{BASE}/deposit/depositions/{did}/actions/publish", b"{}")
        doi = pub.get("doi") or draft.get("doi")
        if not str(doi or "").startswith("10.5281/zenodo."):
            raise SystemExit("FAIL-CLOSED: publish sin DOI válido")
        return {"id": did, "doi": doi, "sha256": ctx["sha256"],
                "modo": modo, "estado": "published"}
    dep = peticion(f"{BASE}/deposit/depositions",
                   json.dumps({"metadata": meta}).encode("utf-8"))
    links = dep.get("links") or {}
    bucket = links.get("bucket")
    if not bucket:
        raise SystemExit("FAIL-CLOSED: respuesta sin links.bucket")
    with ARCHIVO.open("rb") as fh:
        peticion(f"{bucket.rstrip('/')}/{ARCHIVO.name}", fh.read(),
                 metodo="PUT", tipo="application/octet-stream")
    pub = peticion(f"{BASE}/deposit/depositions/{dep['id']}/actions/publish", b"{}")
    doi = pub.get("doi") or dep.get("doi")
    if not str(doi or "").startswith("10.5281/zenodo."):
        raise SystemExit("FAIL-CLOSED: publish sin DOI válido")
    return {"id": dep.get("id"), "doi": doi, "sha256": ctx["sha256"],
            "modo": "nuevo-deposito", "estado": "published"}


def main() -> int:
    args = sys.argv[1:]
    ejecutar = "--ejecutar" in args
    parent_id = None
    if "--nueva-version" in args:
        parent_id = int(args[args.index("--nueva-version") + 1])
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
            "nueva_version_de": parent_id,
            "nota": "Sin red. Para depositar: ZENODO_TOKEN=... python3 depositar_zenodo.py --ejecutar",
        }, ensure_ascii=False, indent=2))
        return 0
    print(json.dumps(publicar(ctx["meta"], parent_id), ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
