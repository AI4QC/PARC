#!/usr/bin/env python3
# 改编自 nature-skills skills/nature-figure/scripts/audit_figure_collisions.py @9e2d90e（Apache-2.0），
# 已按 paper-* 规范修改：旋转文字改用有向矩形（不再用外接框）判断文字与文字、文字与线、
# 文字与填充的重叠，修正 45° 类别标签被误报 text-text FAIL 的问题；报告与安装提示改为本 skill。
"""Audit rendered PDF figures for probable text and graphic collisions.

The audit is backend-neutral: Python and R figures are both checked from their
final PDF geometry. Reliable collisions (text-text, text crossed by a stroked
path, and text clipped by the page) block delivery. Partial text overlap with a
filled shape or raster image is reported for review because in-bar labels,
heatmap values, microscopy annotations, and scale bars can be intentional.

Rotated text (for example 45 degree category labels) is measured with its
oriented rectangle, recovered from the text direction and font metrics, so two
neighbouring rotated labels whose axis-aligned bounding boxes overlap but whose
glyph boxes do not are no longer reported as a text-text collision.

Requirements: Python 3.9+ and PyMuPDF (only for auditing a real PDF; the
``--self-test`` geometry checks need no third-party package).
Install:      python3 -m pip install PyMuPDF
              (or: python3 -m pip install -r <skills>/paper-figures/requirements.txt)

Usage:
    python3 audit_figure_collisions.py figure.pdf \
        --json-out figure.collision-audit.json --overlay-pdf figure.collision-audit.pdf
    python3 audit_figure_collisions.py --self-test
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
from dataclasses import asdict, dataclass, field
from itertools import combinations
from pathlib import Path
from typing import Any, Iterable, Sequence


Rect = tuple[float, float, float, float]
Point = tuple[float, float]
Segment = tuple[Point, Point]
Quad = tuple[Point, Point, Point, Point]   # ul, ur, lr, ll (polygon order)

INSTALL_HINT = "python3 -m pip install PyMuPDF"
ROTATION_TOLERANCE_DEG = 0.5


@dataclass(frozen=True)
class TextBox:
    index: int
    text: str
    bbox: Rect
    quad: Quad | None = None      # oriented rectangle, only for rotated text


@dataclass(frozen=True)
class StrokePath:
    index: int
    bbox: Rect
    width: float
    segments: tuple[Segment, ...]


@dataclass(frozen=True)
class FilledRegion:
    index: int
    bbox: Rect
    source: str


@dataclass(frozen=True)
class TraceBox:
    index: int
    text: str
    bbox: Rect
    quad: Quad | None = None


@dataclass
class PageGeometry:
    page: int
    bbox: Rect
    texts: list[TextBox] = field(default_factory=list)
    traces: list[TraceBox] = field(default_factory=list)
    strokes: list[StrokePath] = field(default_factory=list)
    fills: list[FilledRegion] = field(default_factory=list)
    images: list[FilledRegion] = field(default_factory=list)


@dataclass(frozen=True)
class CollisionFinding:
    severity: str
    kind: str
    page: int
    message: str
    text: str
    text_bbox: Rect
    other_text: str | None = None
    other_bbox: Rect | None = None
    object_count: int = 1
    object_indexes: tuple[int, ...] = ()


# ------------------------------------------------------------------ rectangles
def normalize_rect(rect: Sequence[float]) -> Rect:
    x0, y0, x1, y1 = (float(value) for value in rect)
    return min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)


def rect_width(rect: Rect) -> float:
    return max(0.0, rect[2] - rect[0])


def rect_height(rect: Rect) -> float:
    return max(0.0, rect[3] - rect[1])


def rect_area(rect: Rect) -> float:
    return rect_width(rect) * rect_height(rect)


def rect_intersection(first: Rect, second: Rect) -> Rect | None:
    x0 = max(first[0], second[0])
    y0 = max(first[1], second[1])
    x1 = min(first[2], second[2])
    y1 = min(first[3], second[3])
    if x1 <= x0 or y1 <= y0:
        return None
    return x0, y0, x1, y1


def rect_overlap_ratio(first: Rect, second: Rect) -> float:
    intersection = rect_intersection(first, second)
    if intersection is None:
        return 0.0
    denominator = min(rect_area(first), rect_area(second))
    return rect_area(intersection) / denominator if denominator > 0 else 0.0


def rect_contains(outer: Rect, inner: Rect, tolerance: float = 0.0) -> bool:
    return (
        inner[0] >= outer[0] - tolerance
        and inner[1] >= outer[1] - tolerance
        and inner[2] <= outer[2] + tolerance
        and inner[3] <= outer[3] + tolerance
    )


def rect_inset(rect: Rect, amount: float) -> Rect:
    maximum = max(0.0, min(rect_width(rect), rect_height(rect)) * 0.2)
    inset = min(max(0.0, amount), maximum)
    return rect[0] + inset, rect[1] + inset, rect[2] - inset, rect[3] - inset


def rect_expand(rect: Rect, amount: float) -> Rect:
    pad = max(0.0, amount)
    return rect[0] - pad, rect[1] - pad, rect[2] + pad, rect[3] + pad


def union_rects(rectangles: Iterable[Rect]) -> Rect | None:
    rows = list(rectangles)
    if not rows:
        return None
    return (
        min(row[0] for row in rows),
        min(row[1] for row in rows),
        max(row[2] for row in rows),
        max(row[3] for row in rows),
    )


def rect_corners(rect: Rect) -> Quad:
    x0, y0, x1, y1 = rect
    return (x0, y0), (x1, y0), (x1, y1), (x0, y1)


def point_in_rect(point: Point, rect: Rect) -> bool:
    return rect[0] <= point[0] <= rect[2] and rect[1] <= point[1] <= rect[3]


def segment_intersects_rect(segment: Segment, rect: Rect) -> bool:
    """Return whether a line segment intersects a rectangle (Liang-Barsky)."""
    (x0, y0), (x1, y1) = segment
    if point_in_rect((x0, y0), rect) or point_in_rect((x1, y1), rect):
        return True
    dx = x1 - x0
    dy = y1 - y0
    p = (-dx, dx, -dy, dy)
    q = (x0 - rect[0], rect[2] - x0, y0 - rect[1], rect[3] - y0)
    lower, upper = 0.0, 1.0
    for denominator, numerator in zip(p, q):
        if abs(denominator) < 1e-12:
            if numerator < 0:
                return False
            continue
        ratio = numerator / denominator
        if denominator < 0:
            lower = max(lower, ratio)
        else:
            upper = min(upper, ratio)
        if lower > upper:
            return False
    return True


# ------------------------------------------------- oriented text rectangles
def is_rotated(direction: Sequence[float] | None, tolerance_deg: float = ROTATION_TOLERANCE_DEG) -> bool:
    """True when the text direction is not a multiple of 90 degrees."""
    if not direction:
        return False
    angle = math.degrees(math.atan2(float(direction[1]), float(direction[0]))) % 90.0
    return min(angle, 90.0 - angle) > tolerance_deg


def polygon_area(poly: Sequence[Point]) -> float:
    """Signed shoelace area (sign depends on vertex order)."""
    total = 0.0
    for (x0, y0), (x1, y1) in zip(poly, list(poly[1:]) + [poly[0]]):
        total += x0 * y1 - x1 * y0
    return total / 2.0


def clip_convex(subject: Sequence[Point], clipper: Sequence[Point]) -> list[Point]:
    """Sutherland-Hodgman clip of ``subject`` by the convex polygon ``clipper``."""
    if len(subject) < 3 or len(clipper) < 3:
        return []
    sign = 1.0 if polygon_area(clipper) >= 0 else -1.0
    output = [tuple(point) for point in subject]
    count = len(clipper)
    for index in range(count):
        a = clipper[index]
        b = clipper[(index + 1) % count]

        def inside(p: Point) -> bool:
            return sign * ((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])) >= -1e-9

        def crossing(p: Point, q: Point) -> Point:
            x1, y1 = p
            x2, y2 = q
            x3, y3 = a
            x4, y4 = b
            denominator = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
            if abs(denominator) < 1e-12:
                return q
            t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / denominator
            return x1 + t * (x2 - x1), y1 + t * (y2 - y1)

        points = output
        output = []
        if not points:
            break
        previous = points[-1]
        for current in points:
            if inside(current):
                if not inside(previous):
                    output.append(crossing(previous, current))
                output.append(current)
            elif inside(previous):
                output.append(crossing(previous, current))
            previous = current
    return output


def polygon_overlap_ratio(first: Sequence[Point], second: Sequence[Point]) -> float:
    """Intersection area divided by the smaller polygon area (convex polygons)."""
    smaller = min(abs(polygon_area(first)), abs(polygon_area(second)))
    if smaller <= 0:
        return 0.0
    overlap = clip_convex(first, second)
    return abs(polygon_area(overlap)) / smaller if len(overlap) >= 3 else 0.0


def quad_bbox(quad: Sequence[Point]) -> Rect:
    xs = [point[0] for point in quad]
    ys = [point[1] for point in quad]
    return min(xs), min(ys), max(xs), max(ys)


def oriented_quad(points: Iterable[Point], direction: Sequence[float]) -> Quad | None:
    """Smallest rectangle aligned with ``direction`` that encloses ``points``."""
    rows = list(points)
    if not rows:
        return None
    dx, dy = float(direction[0]), float(direction[1])
    norm = math.hypot(dx, dy)
    if norm <= 0:
        return None
    u = (dx / norm, dy / norm)
    v = (-u[1], u[0])
    us = [p[0] * u[0] + p[1] * u[1] for p in rows]
    vs = [p[0] * v[0] + p[1] * v[1] for p in rows]
    u0, u1, v0, v1 = min(us), max(us), min(vs), max(vs)

    def corner(a: float, b: float) -> Point:
        return a * u[0] + b * v[0], a * u[1] + b * v[1]

    return corner(u0, v0), corner(u1, v0), corner(u1, v1), corner(u0, v1)


def _quad_frame(quad: Quad) -> tuple[Point, Point, Point, float, float] | None:
    """Origin, unit axes and side lengths of a rectangular quad; None if skewed."""
    origin, right, _, left_bottom = quad
    ax, ay = right[0] - origin[0], right[1] - origin[1]
    bx, by = left_bottom[0] - origin[0], left_bottom[1] - origin[1]
    width, height = math.hypot(ax, ay), math.hypot(bx, by)
    if width <= 0 or height <= 0:
        return None
    u = (ax / width, ay / width)
    v = (bx / height, by / height)
    if abs(u[0] * v[0] + u[1] * v[1]) > 0.02:     # not a rectangle
        return None
    return origin, u, v, width, height


def _to_local(point: Point, origin: Point, u: Point, v: Point) -> Point:
    px, py = point[0] - origin[0], point[1] - origin[1]
    return px * u[0] + py * u[1], px * v[0] + py * v[1]


def text_polygon(text: TextBox | TraceBox) -> Quad:
    return text.quad if text.quad is not None else rect_corners(text.bbox)


def text_crossed_by(text: TextBox, stroke: StrokePath, text_inset_pt: float) -> bool:
    """Whether a stroked path enters the (inset) glyph rectangle of the text."""
    half_width = max(0.0, stroke.width) / 2
    if text.quad is None:
        inner = rect_inset(text.bbox, text_inset_pt)
        expanded = rect_expand(inner, half_width)
        if rect_intersection(expanded, rect_expand(stroke.bbox, half_width)) is None:
            return False
        return any(segment_intersects_rect(segment, expanded) for segment in stroke.segments)
    if rect_intersection(rect_expand(text.bbox, half_width), rect_expand(stroke.bbox, half_width)) is None:
        return False
    frame = _quad_frame(text.quad)
    if frame is None:
        expanded = rect_expand(rect_inset(text.bbox, text_inset_pt), half_width)
        return any(segment_intersects_rect(segment, expanded) for segment in stroke.segments)
    origin, u, v, width, height = frame
    local = rect_expand(rect_inset((0.0, 0.0, width, height), text_inset_pt), half_width)
    for start, end in stroke.segments:
        if segment_intersects_rect((_to_local(start, origin, u, v), _to_local(end, origin, u, v)), local):
            return True
    return False


def _point_in_convex(point: Point, poly: Sequence[Point]) -> bool:
    sign = 1.0 if polygon_area(poly) >= 0 else -1.0
    count = len(poly)
    for index in range(count):
        a, b = poly[index], poly[(index + 1) % count]
        if sign * ((b[0] - a[0]) * (point[1] - a[1]) - (b[1] - a[1]) * (point[0] - a[0])) < -1e-6:
            return False
    return True


# --------------------------------------------------------------- PDF parsing
def _point(value: Any) -> Point:
    return float(value.x), float(value.y)


def _segments_from_items(items: Sequence[Sequence[Any]]) -> tuple[Segment, ...]:
    segments: list[Segment] = []
    for item in items:
        if not item:
            continue
        operator = item[0]
        if operator == "l" and len(item) >= 3:
            segments.append((_point(item[1]), _point(item[2])))
        elif operator == "c" and len(item) >= 5:
            segments.extend(cubic_segments([_point(value) for value in item[1:5]]))
        elif operator == "re" and len(item) >= 2:
            segments.extend(rectangle_segments(normalize_rect(tuple(item[1]))))
        elif operator == "qu" and len(item) >= 2:
            quad = item[1]
            points = [_point(quad.ul), _point(quad.ur), _point(quad.lr), _point(quad.ll)]
            segments.extend(zip(points, points[1:] + points[:1]))
    return tuple(segments)


def cubic_segments(points: Sequence[Point], steps: int = 16) -> list[Segment]:
    if len(points) != 4:
        return []
    p0, p1, p2, p3 = points
    samples: list[Point] = []
    for index in range(steps + 1):
        t = index / steps
        u = 1.0 - t
        samples.append(
            (
                u**3 * p0[0] + 3 * u**2 * t * p1[0] + 3 * u * t**2 * p2[0] + t**3 * p3[0],
                u**3 * p0[1] + 3 * u**2 * t * p1[1] + 3 * u * t**2 * p2[1] + t**3 * p3[1],
            )
        )
    return list(zip(samples, samples[1:]))


def rectangle_segments(rect: Rect) -> tuple[Segment, ...]:
    x0, y0, x1, y1 = rect
    return (
        ((x0, y0), (x1, y0)),
        ((x1, y0), (x1, y1)),
        ((x1, y1), (x0, y1)),
        ((x0, y1), (x0, y0)),
    )


def _text_from_chars(chars: Sequence[Sequence[Any]]) -> str:
    output: list[str] = []
    for char in chars:
        try:
            codepoint = int(char[0])
            output.append(chr(codepoint) if codepoint >= 0 else "�")
        except (TypeError, ValueError, OverflowError):
            output.append("�")
    return "".join(output).strip()


def _import_fitz() -> Any:
    try:
        import pymupdf as fitz  # type: ignore
    except ImportError:
        try:
            import fitz  # type: ignore
        except ImportError as exc:
            raise RuntimeError(
                "PyMuPDF is required for rendered collision QA. Install it with: " + INSTALL_HINT
            ) from exc
    return fitz


def _recover_quad(fitz: Any, direction: Sequence[float], span: dict) -> Quad | None:
    """Oriented glyph rectangle of a span or text trace (rotated text only)."""
    try:
        quad = fitz.recover_quad(tuple(float(v) for v in direction), span)
    except Exception:  # older PyMuPDF or incomplete span metadata
        return None
    return _point(quad.ul), _point(quad.ur), _point(quad.lr), _point(quad.ll)


def extract_pdf_geometry(path: Path) -> list[PageGeometry]:
    fitz = _import_fitz()
    document = fitz.open(path)
    pages: list[PageGeometry] = []
    try:
        for page_index, page in enumerate(document, 1):
            geometry = PageGeometry(page=page_index, bbox=normalize_rect(tuple(page.rect)))

            trace_rows: list[TraceBox] = []
            trace_dirs: dict[int, tuple[float, float]] = {}
            for trace_index, trace in enumerate(page.get_texttrace()):
                text = _text_from_chars(trace.get("chars", ()))
                if not text:
                    continue
                direction = tuple(float(v) for v in trace.get("dir", (1.0, 0.0)))
                quad = _recover_quad(fitz, direction, trace) if is_rotated(direction) else None
                trace_dirs[trace_index] = direction
                trace_rows.append(
                    TraceBox(index=trace_index, text=text, bbox=normalize_rect(trace["bbox"]), quad=quad)
                )
            geometry.traces.extend(trace_rows)

            text_dict = page.get_text("dict")
            text_index = 0
            used_trace_indexes: set[int] = set()
            for block in text_dict.get("blocks", []):
                if block.get("type") != 0:
                    continue
                for line in block.get("lines", []):
                    spans = [span for span in line.get("spans", []) if span.get("text", "").strip()]
                    if not spans:
                        continue
                    text = "".join(span.get("text", "") for span in spans).strip()
                    direction = tuple(float(v) for v in line.get("dir", (1.0, 0.0)))
                    if is_rotated(direction):
                        span_quads = [_recover_quad(fitz, direction, span) for span in spans]
                        corners = [point for quad in span_quads if quad for point in quad]
                        line_quad = oriented_quad(corners, direction) if corners else None
                        if line_quad is not None:
                            matched = [
                                trace
                                for trace in trace_rows
                                if trace.index not in used_trace_indexes
                                and trace.quad is not None
                                and abs(trace_dirs[trace.index][0] * direction[0]
                                        + trace_dirs[trace.index][1] * direction[1]) > 0.999
                                and _point_in_convex(
                                    ((trace.bbox[0] + trace.bbox[2]) / 2, (trace.bbox[1] + trace.bbox[3]) / 2),
                                    line_quad,
                                )
                            ]
                            if matched:
                                line_quad = oriented_quad(
                                    [point for trace in matched for point in trace.quad], direction
                                ) or line_quad
                                used_trace_indexes.update(trace.index for trace in matched)
                            geometry.texts.append(
                                TextBox(index=text_index, text=text, bbox=quad_bbox(line_quad), quad=line_quad)
                            )
                            text_index += 1
                            continue
                    loose_bbox = union_rects(normalize_rect(span["bbox"]) for span in spans)
                    if loose_bbox is None:
                        continue
                    matched_traces = [
                        trace
                        for trace in trace_rows
                        if trace.index not in used_trace_indexes
                        and trace.quad is None
                        and rect_overlap_ratio(trace.bbox, loose_bbox) >= 0.3
                    ]
                    bbox = union_rects(trace.bbox for trace in matched_traces) or loose_bbox
                    used_trace_indexes.update(trace.index for trace in matched_traces)
                    geometry.texts.append(TextBox(index=text_index, text=text, bbox=bbox))
                    text_index += 1

            for trace in trace_rows:
                if trace.index in used_trace_indexes:
                    continue
                if rect_intersection(trace.bbox, geometry.bbox) is None:
                    continue
                bbox = quad_bbox(trace.quad) if trace.quad is not None else trace.bbox
                geometry.texts.append(TextBox(index=text_index, text=trace.text, bbox=bbox, quad=trace.quad))
                text_index += 1

            for drawing_index, drawing in enumerate(page.get_drawings()):
                drawing_type = str(drawing.get("type", ""))
                drawing_bbox = normalize_rect(tuple(drawing["rect"]))
                if "s" in drawing_type and drawing.get("stroke_opacity", 1.0) not in (None, 0):
                    segments = _segments_from_items(drawing.get("items", ()))
                    if segments:
                        geometry.strokes.append(
                            StrokePath(
                                index=drawing_index,
                                bbox=drawing_bbox,
                                width=float(drawing.get("width") or 0.0),
                                segments=segments,
                            )
                        )
                if "f" in drawing_type and drawing.get("fill_opacity", 1.0) not in (None, 0):
                    rectangle_items = [item for item in drawing.get("items", ()) if item and item[0] == "re"]
                    if rectangle_items:
                        for offset, item in enumerate(rectangle_items):
                            geometry.fills.append(
                                FilledRegion(
                                    index=drawing_index * 1000 + offset,
                                    bbox=normalize_rect(tuple(item[1])),
                                    source="fill",
                                )
                            )
                    else:
                        geometry.fills.append(
                            FilledRegion(index=drawing_index, bbox=drawing_bbox, source="fill")
                        )

            image_index = 0
            seen_images: set[tuple[int, int, int, int]] = set()
            for image in page.get_images(full=True):
                xref = int(image[0])
                for image_rect in page.get_image_rects(xref):
                    bbox = normalize_rect(tuple(image_rect))
                    key = tuple(round(value * 10) for value in bbox)
                    if key in seen_images:
                        continue
                    seen_images.add(key)
                    geometry.images.append(
                        FilledRegion(index=image_index, bbox=bbox, source="image")
                    )
                    image_index += 1

            pages.append(geometry)
    finally:
        document.close()
    return pages


# ------------------------------------------------------------------- audit
def _outside_distance(inner: Rect, outer: Rect) -> float:
    return max(
        outer[0] - inner[0],
        outer[1] - inner[1],
        inner[2] - outer[2],
        inner[3] - outer[3],
        0.0,
    )


def _finding_sort_key(finding: CollisionFinding) -> tuple[Any, ...]:
    severity_order = {"FAIL": 0, "WARN": 1}
    return severity_order.get(finding.severity, 2), finding.page, finding.kind, finding.text_bbox


def _text_overlap_ratio(first: TextBox, second: TextBox) -> float:
    if first.quad is None and second.quad is None:
        return rect_overlap_ratio(first.bbox, second.bbox)
    if rect_intersection(first.bbox, second.bbox) is None:
        return 0.0
    return polygon_overlap_ratio(text_polygon(first), text_polygon(second))


def _region_overlap(text: TextBox, region: Rect, tolerance: float = 0.25) -> tuple[float, bool]:
    """(overlap ratio, fully contained) of a text box against a filled rectangle."""
    if text.quad is None:
        return rect_overlap_ratio(text.bbox, region), rect_contains(region, text.bbox, tolerance)
    if rect_intersection(text.bbox, region) is None:
        return 0.0, False
    ratio = polygon_overlap_ratio(text.quad, rect_corners(region))
    padded = rect_expand(region, tolerance)
    return ratio, all(point_in_rect(point, padded) for point in text.quad)


def audit_page_geometry(
    page: PageGeometry,
    *,
    text_inset_pt: float = 0.6,
    min_overlap_ratio: float = 0.05,
    clipping_tolerance_pt: float = 0.5,
    background_area_ratio: float = 0.2,
) -> tuple[list[CollisionFinding], dict[str, int]]:
    findings: list[CollisionFinding] = []
    info = {"contained_fill_overlays": 0, "contained_image_overlays": 0}

    for first, second in combinations(page.texts, 2):
        ratio = _text_overlap_ratio(first, second)
        if ratio < min_overlap_ratio:
            continue
        rotated = first.quad is not None or second.quad is not None
        findings.append(
            CollisionFinding(
                severity="FAIL",
                kind="text-text",
                page=page.page,
                message=(f"{'Rotated text' if rotated else 'Text'} boxes overlap by "
                         f"{ratio:.1%} of the smaller box"),
                text=first.text,
                text_bbox=first.bbox,
                other_text=second.text,
                other_bbox=second.bbox,
            )
        )

    for text in page.texts:
        hit_indexes: list[int] = []
        hit_rectangles: list[Rect] = []
        for stroke in page.strokes:
            if text_crossed_by(text, stroke, text_inset_pt):
                hit_indexes.append(stroke.index)
                hit_rectangles.append(stroke.bbox)
        if hit_indexes:
            findings.append(
                CollisionFinding(
                    severity="FAIL",
                    kind="text-stroke",
                    page=page.page,
                    message=f"Text is crossed by {len(hit_indexes)} stroked path(s)",
                    text=text.text,
                    text_bbox=text.bbox,
                    other_bbox=union_rects(hit_rectangles),
                    object_count=len(hit_indexes),
                    object_indexes=tuple(hit_indexes),
                )
            )

    page_area = max(rect_area(page.bbox), 1.0)
    for regions, kind, info_key in (
        (page.fills, "text-fill-edge", "contained_fill_overlays"),
        (page.images, "text-image-edge", "contained_image_overlays"),
    ):
        for text in page.texts:
            partial_indexes: list[int] = []
            partial_rectangles: list[Rect] = []
            for region in regions:
                if rect_area(region.bbox) / page_area >= background_area_ratio:
                    continue
                ratio, contained = _region_overlap(text, region.bbox)
                if ratio < min_overlap_ratio:
                    continue
                if contained:
                    info[info_key] += 1
                    continue
                partial_indexes.append(region.index)
                partial_rectangles.append(region.bbox)
            if partial_indexes:
                label = "filled region" if kind == "text-fill-edge" else "raster image"
                findings.append(
                    CollisionFinding(
                        severity="WARN",
                        kind=kind,
                        page=page.page,
                        message=f"Text partially overlaps the edge of {len(partial_indexes)} {label}(s)",
                        text=text.text,
                        text_bbox=text.bbox,
                        other_bbox=union_rects(partial_rectangles),
                        object_count=len(partial_indexes),
                        object_indexes=tuple(partial_indexes),
                    )
                )

    clipped_seen: set[tuple[str, tuple[int, int, int, int]]] = set()
    for trace in page.traces:
        extent = quad_bbox(trace.quad) if trace.quad is not None else trace.bbox
        if _outside_distance(extent, page.bbox) <= clipping_tolerance_pt:
            continue
        key = (trace.text, tuple(round(value * 10) for value in trace.bbox))
        if key in clipped_seen:
            continue
        clipped_seen.add(key)
        findings.append(
            CollisionFinding(
                severity="FAIL",
                kind="text-page-clipping",
                page=page.page,
                message="Text extends beyond the final PDF page boundary",
                text=trace.text,
                text_bbox=trace.bbox,
                other_bbox=page.bbox,
                object_indexes=(trace.index,),
            )
        )

    return sorted(findings, key=_finding_sort_key), info


def audit_geometries(
    pages: Sequence[PageGeometry],
    *,
    text_inset_pt: float = 0.6,
    min_overlap_ratio: float = 0.05,
    clipping_tolerance_pt: float = 0.5,
) -> dict[str, Any]:
    findings: list[CollisionFinding] = []
    contained_fill_overlays = 0
    contained_image_overlays = 0
    for page in pages:
        page_findings, info = audit_page_geometry(
            page,
            text_inset_pt=text_inset_pt,
            min_overlap_ratio=min_overlap_ratio,
            clipping_tolerance_pt=clipping_tolerance_pt,
        )
        findings.extend(page_findings)
        contained_fill_overlays += info["contained_fill_overlays"]
        contained_image_overlays += info["contained_image_overlays"]

    fail_count = sum(finding.severity == "FAIL" for finding in findings)
    warn_count = sum(finding.severity == "WARN" for finding in findings)
    visible_text_count = sum(len(page.texts) for page in pages)
    trace_count = sum(len(page.traces) for page in pages)
    auditable = visible_text_count > 0 or trace_count > 0
    verdict = (
        "NOT AUDITABLE"
        if not auditable
        else "FIX BEFORE DELIVERY"
        if fail_count
        else "REVIEW REQUIRED"
        if warn_count
        else "PASS"
    )
    return {
        "auditable": auditable,
        "verdict": verdict,
        "page_count": len(pages),
        "visible_text_box_count": visible_text_count,
        "rotated_text_box_count": sum(text.quad is not None for page in pages for text in page.texts),
        "text_trace_count": trace_count,
        "stroke_path_count": sum(len(page.strokes) for page in pages),
        "filled_region_count": sum(len(page.fills) for page in pages),
        "image_region_count": sum(len(page.images) for page in pages),
        "summary": {
            "fail": fail_count,
            "warn": warn_count,
            "contained_fill_overlays": contained_fill_overlays,
            "contained_image_overlays": contained_image_overlays,
        },
        "thresholds": {
            "text_inset_pt": text_inset_pt,
            "min_overlap_ratio": min_overlap_ratio,
            "clipping_tolerance_pt": clipping_tolerance_pt,
            "rotation_tolerance_deg": ROTATION_TOLERANCE_DEG,
        },
        "findings": [asdict(finding) for finding in sorted(findings, key=_finding_sort_key)],
    }


def audit_pdf(
    path: Path,
    *,
    text_inset_pt: float = 0.6,
    min_overlap_ratio: float = 0.05,
    clipping_tolerance_pt: float = 0.5,
) -> dict[str, Any]:
    pages = extract_pdf_geometry(path)
    return {
        "pdf": str(path),
        **audit_geometries(
            pages,
            text_inset_pt=text_inset_pt,
            min_overlap_ratio=min_overlap_ratio,
            clipping_tolerance_pt=clipping_tolerance_pt,
        ),
    }


def write_overlay_pdf(source: Path, destination: Path, findings: Sequence[dict[str, Any]]) -> None:
    fitz = _import_fitz()
    if source.resolve() == destination.resolve():
        raise ValueError("overlay PDF must not overwrite the source PDF")
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.stem}.",
        suffix=".tmp.pdf",
        dir=destination.parent,
    )
    os.close(descriptor)
    temporary = Path(temporary_name)
    temporary.unlink()
    try:
        document = fitz.open(source)
        try:
            for finding in findings:
                page_number = int(finding["page"]) - 1
                if not 0 <= page_number < len(document):
                    continue
                page = document[page_number]
                color = (0.9, 0.05, 0.05) if finding["severity"] == "FAIL" else (1.0, 0.55, 0.0)
                page.draw_rect(fitz.Rect(finding["text_bbox"]), color=color, width=1.2, overlay=True)
                other_bbox = finding.get("other_bbox")
                if other_bbox:
                    page.draw_rect(
                        fitz.Rect(other_bbox),
                        color=color,
                        width=0.6,
                        dashes="[2 2] 0",
                        overlay=True,
                    )
            document.save(temporary)
        finally:
            document.close()
        temporary.replace(destination)
    finally:
        if temporary.exists():
            temporary.unlink()


def render_text(result: dict[str, Any], strict: bool = False) -> str:
    summary = result["summary"]
    lines = [
        "paper-figures rendered collision audit",
        f"pdf: {result.get('pdf', '<geometry fixture>')}",
        f"pages: {result['page_count']}",
        f"visible text boxes: {result['visible_text_box_count']} "
        f"(rotated, measured as oriented boxes: {result.get('rotated_text_box_count', 0)})",
        f"stroke paths: {result['stroke_path_count']}",
        "",
    ]
    for finding in result["findings"]:
        lines.append(
            f"[{finding['severity']}] page {finding['page']} {finding['kind']}: "
            f"{finding['message']}: {finding['text']!r}"
        )
        if finding.get("other_text"):
            lines.append(f"  other text: {finding['other_text']!r}")
        lines.append(f"  text bbox: {finding['text_bbox']}")
    lines.extend(
        [
            "",
            f"summary: {summary['fail']} fail, {summary['warn']} warn, "
            f"{summary['contained_fill_overlays']} contained fill overlays, "
            f"{summary['contained_image_overlays']} contained image overlays",
            f"verdict: {result['verdict']}",
            "note: contained overlays can be intentional; WARN findings need final-size visual review",
        ]
    )
    if strict and summary["warn"]:
        lines.append("strict verdict: FIX BEFORE DELIVERY (WARN is blocking)")
    return "\n".join(lines)


def exit_code(result: dict[str, Any], strict: bool = False) -> int:
    if not result["auditable"]:
        return 2
    summary = result["summary"]
    if summary["fail"] or (strict and summary["warn"]):
        return 1
    return 0


def _rotated_label(x: float, y: float, length: float, height: float, degrees: float = 45.0) -> Quad:
    """Quad of a label whose baseline starts at (x, y) and rises at ``degrees`` (PDF y down)."""
    angle = math.radians(degrees)
    u = (math.cos(angle), -math.sin(angle))
    v = (-u[1], u[0])
    return (
        (x - height * v[0], y - height * v[1]),
        (x + length * u[0] - height * v[0], y + length * u[1] - height * v[1]),
        (x + length * u[0], y + length * u[1]),
        (x, y),
    )


def run_self_tests() -> None:
    clean = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "Clear", (50, 20, 90, 32))],
        traces=[TraceBox(0, "Clear", (50, 20, 90, 32))],
        strokes=[StrokePath(0, (20, 70, 180, 70), 1.0, (((20, 70), (180, 70)),))],
    )
    clean_result = audit_geometries([clean])
    assert clean_result["verdict"] == "PASS", clean_result

    crossed = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "Crossed", (50, 40, 100, 54))],
        traces=[TraceBox(0, "Crossed", (50, 40, 100, 54))],
        strokes=[StrokePath(0, (20, 47, 180, 47), 1.0, (((20, 47), (180, 47)),))],
    )
    crossed_result = audit_geometries([crossed])
    assert crossed_result["verdict"] == "FIX BEFORE DELIVERY", crossed_result
    assert crossed_result["findings"][0]["kind"] == "text-stroke", crossed_result

    intentional_fill = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "Inside", (60, 40, 90, 52))],
        traces=[TraceBox(0, "Inside", (60, 40, 90, 52))],
        fills=[FilledRegion(0, (50, 30, 100, 60), "fill")],
    )
    fill_result = audit_geometries([intentional_fill])
    assert fill_result["verdict"] == "PASS", fill_result
    assert fill_result["summary"]["contained_fill_overlays"] == 1, fill_result

    # Two 45 degree tick labels 14 pt apart: their axis-aligned boxes overlap,
    # their glyph rectangles do not.  This used to be a text-text FAIL.
    first_quad = _rotated_label(60, 100, 24, 8)
    second_quad = _rotated_label(74, 100, 30, 8)
    assert rect_overlap_ratio(quad_bbox(first_quad), quad_bbox(second_quad)) > 0.05
    neighbours = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "*CO", quad_bbox(first_quad), first_quad),
               TextBox(1, "*CHO", quad_bbox(second_quad), second_quad)],
        traces=[TraceBox(0, "*CO", quad_bbox(first_quad), first_quad),
                TraceBox(1, "*CHO", quad_bbox(second_quad), second_quad)],
    )
    neighbour_result = audit_geometries([neighbours])
    assert neighbour_result["verdict"] == "PASS", neighbour_result

    # Rotated labels that really overlap still fail.
    third_quad = _rotated_label(64, 100, 30, 8)
    colliding = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "A", quad_bbox(first_quad), first_quad),
               TextBox(1, "B", quad_bbox(third_quad), third_quad)],
        traces=[TraceBox(0, "A", quad_bbox(first_quad), first_quad)],
    )
    colliding_result = audit_geometries([colliding])
    assert colliding_result["verdict"] == "FIX BEFORE DELIVERY", colliding_result
    assert colliding_result["findings"][0]["kind"] == "text-text", colliding_result

    # A stroke through the empty corner of a rotated label's bounding box is not a hit.
    box = quad_bbox(first_quad)
    corner_stroke = StrokePath(0, (box[0], box[1] + 1, box[0] + 4, box[1] + 1), 0.6,
                               (((box[0], box[1] + 1), (box[0] + 4, box[1] + 1)),))
    corner = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "*CO", box, first_quad)],
        traces=[TraceBox(0, "*CO", box, first_quad)],
        strokes=[corner_stroke],
    )
    assert audit_geometries([corner])["verdict"] == "PASS"

    # A stroke along the rotated label's centre line is still a hit.
    mid_start = ((first_quad[0][0] + first_quad[3][0]) / 2, (first_quad[0][1] + first_quad[3][1]) / 2)
    mid_end = ((first_quad[1][0] + first_quad[2][0]) / 2, (first_quad[1][1] + first_quad[2][1]) / 2)
    through = PageGeometry(
        page=1,
        bbox=(0, 0, 200, 120),
        texts=[TextBox(0, "*CO", box, first_quad)],
        traces=[TraceBox(0, "*CO", box, first_quad)],
        strokes=[StrokePath(0, normalize_rect((*mid_start, *mid_end)), 0.6, ((mid_start, mid_end),))],
    )
    through_result = audit_geometries([through])
    assert through_result["findings"][0]["kind"] == "text-stroke", through_result


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdf", nargs="?", type=Path, help="final exported PDF figure")
    parser.add_argument("--json", action="store_true", help="print the report as JSON")
    parser.add_argument("--json-out", type=Path, help="write a machine-readable JSON report")
    parser.add_argument("--overlay-pdf", type=Path, help="write a QA-only PDF with collision boxes")
    parser.add_argument("--strict", action="store_true", help="treat WARN findings as blocking")
    parser.add_argument("--text-inset-pt", type=float, default=0.6)
    parser.add_argument("--min-overlap-ratio", type=float, default=0.05)
    parser.add_argument("--clipping-tolerance-pt", type=float, default=0.5)
    parser.add_argument("--self-test", action="store_true", help="run dependency-free geometry tests")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.self_test:
        run_self_tests()
        print("audit_figure_collisions.py self-test: PASS")
        return 0
    if args.pdf is None:
        print("error: PDF path is required unless --self-test is used", file=sys.stderr)
        return 2
    for name, value in (
        ("--text-inset-pt", args.text_inset_pt),
        ("--min-overlap-ratio", args.min_overlap_ratio),
        ("--clipping-tolerance-pt", args.clipping_tolerance_pt),
    ):
        if value < 0 or not math.isfinite(value):
            print(f"error: {name} must be a finite non-negative number", file=sys.stderr)
            return 2
    if not 0 <= args.min_overlap_ratio <= 1:
        print("error: --min-overlap-ratio must be between 0 and 1", file=sys.stderr)
        return 2
    try:
        result = audit_pdf(
            args.pdf,
            text_inset_pt=args.text_inset_pt,
            min_overlap_ratio=args.min_overlap_ratio,
            clipping_tolerance_pt=args.clipping_tolerance_pt,
        )
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        if args.overlay_pdf and result["findings"]:
            write_overlay_pdf(args.pdf, args.overlay_pdf, result["findings"])
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, ensure_ascii=False) if args.json else render_text(result, args.strict))
    return exit_code(result, args.strict)


if __name__ == "__main__":
    raise SystemExit(main())
