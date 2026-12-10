"""A polite client for the public Overpass API, used through osmnx.

The public Overpass server (overpass-api.de) bans IP addresses that send
too many queries or retry too fast. This module follows the rules of
https://overpass.ch/guides/overpass-api-ip-banned ("Retries that keep you
within the rules"):

- Retry only the "try later" answers: HTTP 429, 502, 503 and 504. Never
  retry 400 (bad query) or 406 (blocked).
- Wait 30 s before the first retry, and double the wait for each retry
  (or wait as long as a ``Retry-After`` header says, if longer). Stop after
  ``MAX_ATTEMPTS`` attempts.
- Send one query at a time (a lock), and cache the results (the osmnx
  cache: the same query is never sent twice).
- Send a ``User-Agent`` that names the application.
- Use a long request timeout (200 s, longer than the 180 s server timeout
  of the osmnx queries).
- If the server cannot be reached (connection refused or connect timeout,
  the signs of an IP ban), or the status page says that the address is
  banned, or the server answers 406: **stop**. Do not retry, and do not
  send more queries for ``COOLDOWN`` seconds, also in later runs (a marker
  file in the cache folder).

Before each query, the status page (``/api/status``) is read. It shows a
ban, and when the next query slot is free.

osmnx sends its queries with ``osmnx._overpass._overpass_request``, which
retries 429, 502 and 504 forever after 55 s, and retries no other errors.
:func:`prepare_osmnx` replaces that function with :func:`overpass_request`.
osmnx still builds the queries and reads the results.
"""

from __future__ import annotations

import json
import logging
import re
import threading
import time
from collections import OrderedDict
from importlib import metadata
from pathlib import Path
from typing import Any

import osmnx as ox
import requests
from osmnx import _http as ox_http
from osmnx import _overpass as ox_overpass

log = logging.getLogger(__name__)

RETRY_STATUS = frozenset({429, 502, 503, 504})
"""HTTP status codes that mean "try later"."""
BLOCKED_STATUS = 406
FIRST_WAIT = 30.0
"""Wait [s] before the first retry; doubled for each retry."""
MAX_ATTEMPTS = 4
"""Attempts for one query (the first one and three retries)."""
REQUEST_TIMEOUT = 200.0
"""HTTP request timeout [s]. It is longer than the server timeout of the
query (``osmnx.settings.requests_timeout``, 180 s by default, which is part
of the query text), so the server ends a slow query before the client does.
The osmnx setting is not changed, because a change of the query text would
make all cached responses unusable."""
MAX_SLOT_WAIT = 300.0
"""Longest wait [s] for a free slot from the status page."""
COOLDOWN = 3600.0
"""After a sign of a ban, no queries for this time [s], also in later runs."""
GUIDE = "https://overpass.ch/guides/overpass-api-ip-banned"

_lock = threading.Lock()
_sleep = time.sleep  # replaced in tests
_post = requests.post
_get = requests.get


class OverpassError(requests.RequestException):
    """The Overpass server did not give a result."""


class OverpassUnavailableError(OverpassError):
    """The server cannot be reached, or it says that this address is banned
    or blocked. No more queries are sent for a while."""


def user_agent() -> str:
    """``User-Agent`` that names the application."""
    try:
        version = metadata.version("vind")
    except metadata.PackageNotFoundError:  # pragma: no cover
        version = "dev"
    return f"vind/{version} (cycling wind model; Python osmnx {ox.__version__})"


def _marker() -> Path:
    return Path(ox.settings.cache_folder) / "overpass_unavailable.json"


def _check_cooldown() -> None:
    """Raise if a ban was seen less than ``COOLDOWN`` seconds ago."""
    path = _marker()
    if not path.exists():
        return
    try:
        info = json.loads(path.read_text())
        since = time.time() - float(info["time"])
    except (ValueError, KeyError, OSError):
        return
    if since < COOLDOWN:
        wait = int(COOLDOWN - since)
        raise OverpassUnavailableError(
            f"Overpass was unavailable {int(since)} s ago ({info.get('reason')}); "
            f"no queries for another {wait} s. Delete {path} to try earlier. See {GUIDE}"
        )


def _stop(reason: str, error: Exception | None = None) -> OverpassUnavailableError:
    """Write the marker file and return the error to raise."""
    path = _marker()
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"time": time.time(), "reason": reason}))
    except OSError:  # pragma: no cover
        pass
    msg = (f"{reason}. The address may be banned by the Overpass server; "
           f"no more queries are sent for {int(COOLDOWN)} s. See {GUIDE}")
    err = OverpassUnavailableError(msg)
    if error is not None:
        err.__cause__ = error
    return err


def _headers() -> dict[str, str]:
    return {"User-Agent": user_agent(), "Accept": "application/json"}


def _slot_wait(base_url: str) -> float:
    """Seconds until a query slot is free, from the status page.

    Raises :class:`OverpassUnavailableError` if the server cannot be reached
    or says that the address is banned.
    """
    url = base_url.rstrip("/") + "/status"
    try:
        response = _get(url, headers=_headers(), timeout=30)
    except (requests.ConnectionError, requests.ConnectTimeout) as e:
        raise _stop(f"cannot reach {url}", e) from e
    text = response.text
    if "banned" in text.lower():
        raise _stop(f"{url} says: {text.strip()[:200]}")
    if response.status_code == BLOCKED_STATUS:
        raise _stop(f"{url} answered 406 (blocked)")
    if re.search(r"\d+ slots? available now", text):
        return 0.0
    waits = [int(s) for s in re.findall(r"in (-?\d+) seconds", text)]
    if waits:
        return float(min(max(min(waits), 0), MAX_SLOT_WAIT))
    return 0.0  # unknown format: do not wait (the retries handle 429)


def _retry_after(response: requests.Response) -> float:
    value = response.headers.get("Retry-After", "")
    try:
        return float(value)
    except ValueError:
        return 0.0


def overpass_request(data: OrderedDict[str, Any]) -> dict[str, Any]:
    """Send one Overpass query (``data``: the form fields of osmnx).

    Uses the osmnx cache. See the module docstring for the rules.
    """
    url = ox.settings.overpass_url.rstrip("/") + "/interpreter"
    prepared = str(requests.Request("GET", url, params=data).prepare().url)
    cached = ox_http._retrieve_from_cache(prepared)
    if isinstance(cached, dict):
        return cached

    with _lock:  # one query at a time
        _check_cooldown()
        wait = FIRST_WAIT
        for attempt in range(1, MAX_ATTEMPTS + 1):
            slot = _slot_wait(ox.settings.overpass_url)
            if slot > 0:
                log.info("Overpass: waiting %.0f s for a free slot", slot)
                _sleep(slot)
            try:
                response = _post(url, data=data, headers=_headers(), timeout=REQUEST_TIMEOUT)
            except (requests.ConnectionError, requests.ConnectTimeout) as e:
                raise _stop(f"cannot connect to {url}", e) from e
            if response.status_code == 200:
                result = ox_http._parse_response(response)
                if not isinstance(result, dict):
                    raise OverpassError("Overpass did not return a JSON object")
                ox_http._save_to_cache(prepared, result, True)
                return result
            if response.status_code == BLOCKED_STATUS:
                raise _stop(f"{url} answered 406 (blocked)")
            if response.status_code not in RETRY_STATUS:
                raise OverpassError(
                    f"{url} answered {response.status_code} {response.reason}: "
                    f"{response.text.strip()[:300]}"
                )
            if attempt == MAX_ATTEMPTS:
                break
            pause = max(wait, _retry_after(response))
            log.warning("Overpass answered %s; retry %d of %d in %.0f s",
                        response.status_code, attempt, MAX_ATTEMPTS - 1, pause)
            _sleep(pause)
            wait *= 2
        raise OverpassError(
            f"{url} answered {response.status_code} {MAX_ATTEMPTS} times; try again later"
        )


def prepare_osmnx(cache_folder: str | None = None) -> None:
    """Set up osmnx for vind: cache folder, user agent, and the polite
    Overpass client. Safe to call more than once."""
    if cache_folder is not None:
        ox.settings.cache_folder = cache_folder
    ox.settings.use_cache = True
    ox.settings.http_user_agent = user_agent()
    if not hasattr(ox_overpass, "_overpass_request"):  # pragma: no cover
        raise RuntimeError(
            "osmnx._overpass._overpass_request is missing; this osmnx version is "
            "not supported by vind.overpass"
        )
    ox_overpass._overpass_request = overpass_request
