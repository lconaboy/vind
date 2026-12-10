import json
import time
from collections import OrderedDict

import osmnx as ox
import pytest
import requests
from osmnx import _overpass as ox_overpass

from vind import overpass as op

FREE = "Connected as: 1\nCurrent time: x\nAnnounced endpoint: none\nRate limit: 2\n2 slots available now.\n"
BANNED = '{"error": "Your queries are permanently banned from overpass-api.de."}'


class Resp:
    def __init__(self, status=200, payload=None, text=None, headers=None):
        self.status_code = status
        self.payload = payload if payload is not None else {"elements": []}
        self.text = text if text is not None else json.dumps(self.payload)
        self.content = self.text.encode()
        self.headers = headers or {}
        self.reason = "reason"
        self.ok = status < 400
        self.url = "https://overpass-api.de/api/interpreter"

    def json(self):
        return self.payload


class FakeServer:
    """Answers POSTs from a list, and the status page with ``status``."""

    def __init__(self, posts, status=FREE, status_error=None):
        self.posts = list(posts)
        self.status = status
        self.status_error = status_error
        self.post_calls = []
        self.get_calls = []
        self.sleeps = []

    def post(self, url, data, headers, timeout):
        self.post_calls.append((url, data, headers, timeout))
        item = self.posts.pop(0)
        if isinstance(item, Exception):
            raise item
        return item

    def get(self, url, headers, timeout):
        self.get_calls.append(url)
        if self.status_error:
            raise self.status_error
        return Resp(200, text=self.status)


@pytest.fixture
def server(monkeypatch, tmp_path):
    def make(posts, **kwargs):
        s = FakeServer(posts, **kwargs)
        monkeypatch.setattr(op, "_post", s.post)
        monkeypatch.setattr(op, "_get", s.get)
        monkeypatch.setattr(op, "_sleep", s.sleeps.append)
        return s

    monkeypatch.setattr(ox.settings, "cache_folder", str(tmp_path))
    monkeypatch.setattr(ox.settings, "use_cache", True)
    return make


def query(text="[out:json];node(1);out;"):
    return OrderedDict(data=text)


def test_success_is_cached(server):
    s = server([Resp(200, {"elements": [1]})])
    assert op.overpass_request(query()) == {"elements": [1]}
    assert op.overpass_request(query()) == {"elements": [1]}  # from the cache
    assert len(s.post_calls) == 1
    _, _, headers, timeout = s.post_calls[0]
    assert headers["User-Agent"].startswith("vind/")
    assert timeout == op.REQUEST_TIMEOUT


@pytest.mark.parametrize("status", [429, 502, 503, 504])
def test_retry_later_codes_with_doubling_wait(server, status):
    s = server([Resp(status), Resp(status), Resp(200)])
    assert op.overpass_request(query()) == {"elements": []}
    assert s.sleeps == [30.0, 60.0]
    assert len(s.post_calls) == 3


def test_retry_after_header_is_respected(server):
    s = server([Resp(429, headers={"Retry-After": "90"}), Resp(200)])
    op.overpass_request(query())
    assert s.sleeps == [90.0]


def test_gives_up_after_max_attempts(server):
    s = server([Resp(504)] * op.MAX_ATTEMPTS)
    with pytest.raises(op.OverpassError, match="4 times"):
        op.overpass_request(query())
    assert s.sleeps == [30.0, 60.0, 120.0]
    assert len(s.post_calls) == op.MAX_ATTEMPTS


def test_bad_query_is_not_retried(server):
    s = server([Resp(400, text="syntax error")])
    with pytest.raises(op.OverpassError, match="400"):
        op.overpass_request(query())
    assert s.sleeps == [] and len(s.post_calls) == 1
    assert not op._marker().exists()


def test_blocked_stops_all_queries(server):
    s = server([Resp(406)])
    with pytest.raises(op.OverpassUnavailableError, match="406"):
        op.overpass_request(query())
    assert op._marker().exists()
    # Later queries (also another query) are not sent at all.
    with pytest.raises(op.OverpassUnavailableError, match="no queries for another"):
        op.overpass_request(query("[out:json];node(2);out;"))
    assert len(s.post_calls) == 1


def test_connection_refused_is_not_retried(server):
    s = server([requests.ConnectionError("refused")])
    with pytest.raises(op.OverpassUnavailableError, match="cannot connect"):
        op.overpass_request(query())
    assert s.sleeps == [] and len(s.post_calls) == 1
    assert op._marker().exists()


def test_banned_status_page_stops_before_query(server):
    s = server([Resp(200)], status=BANNED)
    with pytest.raises(op.OverpassUnavailableError, match="banned"):
        op.overpass_request(query())
    assert s.post_calls == []


def test_unreachable_status_page_stops_before_query(server):
    s = server([Resp(200)], status_error=requests.ConnectionError("refused"))
    with pytest.raises(op.OverpassUnavailableError, match="cannot reach"):
        op.overpass_request(query())
    assert s.post_calls == []


def test_waits_for_free_slot(server):
    status = FREE.replace("2 slots available now.", "Slot available after: 2026-12-10T10:00:12Z, in 12 seconds.")
    s = server([Resp(200)], status=status)
    op.overpass_request(query())
    assert s.sleeps == [12.0]


def test_cooldown_expires(server, monkeypatch):
    s = server([Resp(406), Resp(200)])
    with pytest.raises(op.OverpassUnavailableError):
        op.overpass_request(query())
    later = time.time() + op.COOLDOWN + 1
    monkeypatch.setattr(op.time, "time", lambda: later)
    assert op.overpass_request(query()) == {"elements": []}
    assert len(s.post_calls) == 2


def test_errors_are_request_exceptions():
    # The CLI and the scripts catch requests.RequestException.
    assert issubclass(op.OverpassUnavailableError, requests.RequestException)


def test_prepare_osmnx_installs_client(monkeypatch, tmp_path):
    monkeypatch.setattr(ox_overpass, "_overpass_request", ox_overpass._overpass_request)
    monkeypatch.setattr(ox.settings, "http_user_agent", ox.settings.http_user_agent)
    monkeypatch.setattr(ox.settings, "requests_timeout", ox.settings.requests_timeout)
    monkeypatch.setattr(ox.settings, "cache_folder", ox.settings.cache_folder)
    op.prepare_osmnx(str(tmp_path))
    assert ox_overpass._overpass_request is op.overpass_request
    assert ox.settings.http_user_agent == op.user_agent()
    # The server timeout in the query text is not changed (cache keys).
    assert ox.settings.requests_timeout == 180
    assert ox.settings.cache_folder == str(tmp_path)
