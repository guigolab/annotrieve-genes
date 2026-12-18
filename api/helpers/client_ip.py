"""The client's IP behind the proxy chain (Traefik -> nginx -> API)."""
from __future__ import annotations

import hashlib

from fastapi import Request

from settings import settings


def client_ip(request: Request) -> str:
    """Address of the visitor, taken as in Annotrieve (its nginx log and ``track_users`` use it too):
    the first entry of ``X-Forwarded-For``, which the proxy in front of Traefik fills with the
    visitor. With no header, the socket peer is used.

    shortcut: a client can write its own first entry, so the quota and limits can be dodged by
    forging it; Annotrieve accepts the same. Upgrade: take the entry before the last (the proxy that
    Traefik appends) once the proxy chain is fixed.
    """
    first = request.headers.get("x-forwarded-for", "").split(",")[0].strip()
    if first:
        return first
    return request.client.host if request.client else "unknown"


def owner_key(ip: str) -> str:
    """What is stored next to a result: a hash, not the address."""
    return hashlib.sha256(("annotrieve-xrefs|" + ip).encode()).hexdigest()[:16]
