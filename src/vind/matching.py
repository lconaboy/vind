"""Match a sequence of GPS points to a path on the road network.

The matcher is a hidden Markov model after Newson and Krumm (2009),
"Hidden Markov map matching through noise and sparseness". Each input point
has a set of candidate positions on nearby edges. The emission probability
of a candidate falls with its distance from the point (Gaussian GPS error).
The transition probability between two candidates falls with a cost that
has two terms, both in metres:

- ``|route - gap|``: the difference between the distance along the network
  and the straight-line distance between the observed points. This is the
  term of Newson and Krumm. It penalises moves that do not agree with the
  observed movement, e.g. a move backwards along a straight road.
- ``route - straight``: the detour, i.e. the distance along the network minus
  the straight-line distance between the two candidate positions.

The first term alone rewards small detours in dense, noisy tracks: when
noise makes two points further apart than the true move, a short spur into a
side street "explains" the extra distance. A spur of length L reduces the
first term by at most 2 L but adds 2 L to the second, so the sum never
rewards it.

The Viterbi algorithm gives the most probable sequence of candidates, and
shortest paths join consecutive candidates.

The same method matches dense, noisy GPS tracks and sparse waypoints: with
sparse points the matched route is the shortest path through the waypoints.

All distances are in metres, in the projected CRS of the graph.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import IntEnum

import networkx as nx
import numpy as np
import shapely
from pyproj import Transformer
from scipy.ndimage import uniform_filter1d
from shapely.geometry import LineString, Point
from shapely.ops import substring

from vind.gpx import RoutePoints

WEIGHT = "proj_length"


class MatchingError(RuntimeError):
    """The points could not be matched to the network."""


@dataclass(frozen=True)
class Candidate:
    """A possible position of a point on a directed edge ``(u, v, key)``."""

    u: int
    v: int
    key: int
    offset: float
    """Distance from ``u`` along the edge [m]."""
    distance: float
    """Distance from the observed point [m]."""
    length: float
    """Length of the edge [m]."""
    x: float
    """Projected x coordinate of the position on the edge [m]."""
    y: float
    """Projected y coordinate of the position on the edge [m]."""

    @property
    def edge(self) -> tuple[int, int, int]:
        return (self.u, self.v, self.key)


@dataclass(frozen=True)
class EdgeTraversal:
    """The part ``[start, end]`` of edge ``(u, v, key)`` that the route uses."""

    u: int
    v: int
    key: int
    start: float
    end: float

    @property
    def edge(self) -> tuple[int, int, int]:
        return (self.u, self.v, self.key)

    @property
    def length(self) -> float:
        return self.end - self.start


@dataclass(frozen=True)
class MatchedRoute:
    """A route on the network, as an ordered list of edge traversals."""

    graph: nx.MultiDiGraph
    traversals: list[EdgeTraversal]
    matched_points: np.ndarray
    """Indices of the input points that were used for matching."""

    @property
    def length(self) -> float:
        """Length of the route [m]."""
        return sum(t.length for t in self.traversals)

    def edge_data(self, traversal: EdgeTraversal) -> dict:
        return self.graph.edges[traversal.edge]

    def traversal_geometry(self, traversal: EdgeTraversal) -> LineString:
        """Geometry of one traversal, in the direction of travel."""
        line = self.edge_data(traversal)["geometry"]
        return substring(line, traversal.start, traversal.end)

    def geometry(self) -> LineString:
        """The whole route as one line, in the projected CRS of the graph."""
        coords: list[tuple[float, float]] = []
        for t in self.traversals:
            part = list(self.traversal_geometry(t).coords)
            if coords and np.allclose(coords[-1], part[0]):
                part = part[1:]
            coords.extend(part)
        return LineString(coords)


class _Move(IntEnum):
    """How the route goes from one candidate to the next."""

    SAME_EDGE = 0  # forward along the same edge
    U_TURN = 1  # turn around part way along the edge, onto the reverse edge
    PATH = 2  # to the end of the edge, a shortest path, then onto the next edge


def _thin(x: np.ndarray, y: np.ndarray, spacing: float) -> np.ndarray:
    """Indices of points about ``spacing`` apart along the track.

    Points are chosen by distance along the track, not by distance from the
    last chosen point: the latter prefers outliers, because a point that
    noise moves far away passes the distance test before its neighbours do.
    The first and last points are always kept.
    """
    # Point-to-point jitter makes a track look longer than it is; measure
    # distance along a lightly smoothed copy.
    xs = uniform_filter1d(x, size=5, mode="nearest")
    ys = uniform_filter1d(y, size=5, mode="nearest")
    along = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xs), np.diff(ys)))])
    bins = np.floor(along / spacing).astype(int)
    keep = np.flatnonzero(np.diff(bins, prepend=-1) > 0)
    if keep[-1] != len(x) - 1:
        keep = np.append(keep, len(x) - 1)
    return keep


class _EdgeIndex:
    def __init__(self, G: nx.MultiDiGraph) -> None:
        self.edges = list(G.edges(keys=True, data=True))
        self.geoms = np.array([d["geometry"] for *_, d in self.edges], dtype=object)
        self.lengths = np.array([d[WEIGHT] for *_, d in self.edges])
        self.tree = shapely.STRtree(self.geoms)

    def candidates(
        self, x: float, y: float, radius: float, max_candidates: int
    ) -> list[Candidate]:
        point = Point(x, y)
        idx = self.tree.query(point, predicate="dwithin", distance=radius)
        if len(idx) == 0:
            return []
        dist = shapely.distance(self.geoms[idx], point)
        order = np.argsort(dist)[:max_candidates]
        idx, dist = idx[order], dist[order]
        offsets = shapely.line_locate_point(self.geoms[idx], point)
        snapped = shapely.line_interpolate_point(self.geoms[idx], offsets)
        xs, ys = shapely.get_x(snapped), shapely.get_y(snapped)
        return [
            Candidate(
                u=self.edges[i][0],
                v=self.edges[i][1],
                key=self.edges[i][2],
                offset=float(o),
                distance=float(d),
                length=float(self.lengths[i]),
                x=float(px),
                y=float(py),
            )
            for i, o, d, px, py in zip(idx, offsets, dist, xs, ys, strict=True)
        ]


@dataclass(frozen=True)
class MatchingOptions:
    """Tuning parameters of the map matcher."""

    sample_spacing: float = 30.0
    """Use input points at least this far apart [m]."""
    search_radius: float = 50.0
    """Find candidate edges within this distance of each point [m]."""
    max_candidates: int = 16
    """Keep at most this many of the nearest candidates per point."""
    gps_sigma: float = 10.0
    """Standard deviation of the GPS position error [m]."""
    beta: float = 10.0
    """Scale of the detour length in the transition probability [m]."""
    u_turn_penalty: float = 100.0
    """Extra detour length charged for turning around mid-edge [m]."""
    backtrack_tolerance: float = 20.0
    """Treat backward moves up to this distance on one edge as standing still [m]."""
    max_skipped: int = 10
    """Fail after this many consecutive points that cannot be reached."""


def _transitions(
    G: nx.MultiDiGraph,
    prev: list[Candidate],
    curr: list[Candidate],
    gap: float,
    opts: MatchingOptions,
) -> tuple[np.ndarray, np.ndarray]:
    """Log transition probabilities and moves, shape (len(prev), len(curr)).

    ``gap`` is the straight-line distance between the observed points.
    """
    log_p = np.full((len(prev), len(curr)), -np.inf)
    moves = np.full((len(prev), len(curr)), _Move.PATH, dtype=int)
    cutoff = 3 * gap + 2 * opts.search_radius + 200
    reach: dict[int, dict[int, float]] = {}
    for i, a in enumerate(prev):
        if a.v not in reach:
            reach[a.v] = nx.single_source_dijkstra_path_length(
                G, a.v, cutoff=cutoff, weight=WEIGHT
            )
        dist_from_v = reach[a.v]
        for j, b in enumerate(curr):
            straight = math.hypot(b.x - a.x, b.y - a.y)

            def cost(route: float, straight: float = straight) -> float:
                return max(0.0, route - straight) + abs(route - gap)

            options = []
            if a.edge == b.edge and b.offset >= a.offset - opts.backtrack_tolerance:
                route = max(0.0, b.offset - a.offset)
                options.append((cost(route), _Move.SAME_EDGE))
            if b.u == a.v and b.v == a.u and abs(a.length - b.length) < 1.0:
                turn = a.length - b.offset  # position of b in a's coordinates
                if turn <= a.offset + opts.backtrack_tolerance:
                    route = max(0.0, a.offset - turn)
                    options.append((cost(route) + opts.u_turn_penalty, _Move.U_TURN))
            if b.u in dist_from_v:
                route = (a.length - a.offset) + dist_from_v[b.u] + b.offset
                options.append((cost(route), _Move.PATH))
            if options:
                cost, move = min(options)
                log_p[i, j] = -cost / opts.beta
                moves[i, j] = move
    return log_p, moves


def _cheapest_key(G: nx.MultiDiGraph, u: int, v: int) -> int:
    return min(G[u][v].items(), key=lambda kv: kv[1][WEIGHT])[0]


def _reconstruct(
    G: nx.MultiDiGraph, chosen: list[Candidate], moves: list[_Move]
) -> list[EdgeTraversal]:
    first = chosen[0]
    out: list[EdgeTraversal] = []
    cur = [first.u, first.v, first.key, first.offset, first.offset]
    cur_length = first.length
    for prev, c, move in zip(chosen[:-1], chosen[1:], moves, strict=True):
        if move == _Move.SAME_EDGE:
            cur[4] = max(cur[4], c.offset)
        elif move == _Move.U_TURN:
            out.append(EdgeTraversal(*cur))
            start = c.length - cur[4]
            cur = [c.u, c.v, c.key, start, max(start, c.offset)]
            cur_length = c.length
        else:
            cur[4] = cur_length
            out.append(EdgeTraversal(*cur))
            path = nx.shortest_path(G, prev.v, c.u, weight=WEIGHT)
            for n1, n2 in zip(path, path[1:]):
                k = _cheapest_key(G, n1, n2)
                out.append(EdgeTraversal(n1, n2, k, 0.0, G.edges[n1, n2, k][WEIGHT]))
            cur = [c.u, c.v, c.key, 0.0, c.offset]
            cur_length = c.length
    out.append(EdgeTraversal(*cur))
    return [t for t in out if t.length > 1e-6]


def match_route(
    G: nx.MultiDiGraph,
    points: RoutePoints,
    options: MatchingOptions | None = None,
) -> MatchedRoute:
    """Find the path on network ``G`` that best follows ``points``.

    ``G`` must be a projected graph from :func:`vind.network.prepare_graph`.
    """
    opts = options or MatchingOptions()
    to_graph = Transformer.from_crs("EPSG:4326", G.graph["crs"], always_xy=True)
    x, y = to_graph.transform(points.lon, points.lat)
    x, y = np.asarray(x), np.asarray(y)

    index = _EdgeIndex(G)
    layers: list[tuple[int, list[Candidate]]] = []
    for i in _thin(x, y, opts.sample_spacing):
        cands = index.candidates(x[i], y[i], opts.search_radius, opts.max_candidates)
        if cands:
            layers.append((int(i), cands))
    if len(layers) < 2:
        raise MatchingError("fewer than two points are near the network")

    def emission(cands: list[Candidate]) -> np.ndarray:
        d = np.array([c.distance for c in cands])
        return -0.5 * (d / opts.gps_sigma) ** 2

    # Viterbi: keep the best log probability of each candidate in the last
    # accepted layer, with back pointers and the move that reached it.
    kept = [layers[0]]
    scores = emission(layers[0][1])
    back: list[np.ndarray] = []
    back_moves: list[np.ndarray] = []
    skipped = 0
    for i, cands in layers[1:]:
        j_prev, prev = kept[-1]
        gap = math.hypot(x[i] - x[j_prev], y[i] - y[j_prev])
        log_t, moves = _transitions(G, prev, cands, gap, opts)
        total = scores[:, None] + log_t
        best_prev = np.argmax(total, axis=0)
        best = total[best_prev, np.arange(len(cands))]
        if not np.isfinite(best).any():
            skipped += 1
            if skipped > opts.max_skipped:
                raise MatchingError(
                    f"no path on the network near point {i} "
                    f"(lat {points.lat[i]:.6f}, lon {points.lon[i]:.6f})"
                )
            continue
        skipped = 0
        new_scores = best + emission(cands)
        scores = new_scores - new_scores[np.isfinite(new_scores)].max()
        kept.append((i, cands))
        back.append(best_prev)
        back_moves.append(moves[best_prev, np.arange(len(cands))])

    # Backtrack.
    j = int(np.argmax(scores))
    chosen = [kept[-1][1][j]]
    chosen_moves: list[_Move] = []
    for layer in range(len(kept) - 1, 0, -1):
        chosen_moves.append(_Move(back_moves[layer - 1][j]))
        j = int(back[layer - 1][j])
        chosen.append(kept[layer - 1][1][j])
    chosen.reverse()
    chosen_moves.reverse()

    traversals = _reconstruct(G, chosen, chosen_moves)
    if not traversals:
        raise MatchingError("matched route has zero length")
    return MatchedRoute(
        graph=G,
        traversals=traversals,
        matched_points=np.array([i for i, _ in kept]),
    )
