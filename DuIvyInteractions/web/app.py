# -*- coding: utf-8 -*-
"""Web 传输层：FastAPI 路由 + Jinja 模板。"""

import csv
import gzip
import hashlib
import io
import json
import math
import os
from collections import OrderedDict
from dataclasses import asdict
from datetime import datetime
import secrets
import shutil
import tempfile
import threading
import time
import zipfile
from contextlib import asynccontextmanager
from pathlib import Path
from typing import (
    Any, AsyncIterator, Callable, Dict, List, Optional, Sequence, Tuple)
from urllib.parse import parse_qs, quote

import numpy as np
from fastapi import FastAPI, HTTPException, Request
from fastapi.exceptions import RequestValidationError
from fastapi.responses import (
    FileResponse, HTMLResponse, JSONResponse, RedirectResponse, Response)
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates
from jinja2 import TemplateNotFound
from starlette.background import BackgroundTask
from starlette.concurrency import run_in_threadpool
from starlette.exceptions import HTTPException as StarletteHTTPException
from starlette.middleware.gzip import GZipMiddleware

from .. import __version__
from ..analysis.water_chain import (
    MAX_WATERS_ALLOWED, WaterChainError, analyze_water_chain)
from ..core.constants import RUN_LOG_FILENAME
from ..core.datas import Interaction
from ..io.h5 import RunMeta, RunRecord, load_run_meta
from ..io.water_chain import load_water_chain, save_water_chain
from ..visualizers import (
    add_recent, aggregate_table, cell_values, export_table, fig_pair,
    frame_activity, frame_view, get_exporter, hotspot_segments,
    interaction_meta, load_recent,
    matrix_view, metric_stats, numeric_metrics, overview, pair_drilldown,
    pair_frames, pair_summary, pair_types, parse_datasource,
    residue_hotspots, run_meta,
    string_stats, type_summary,
)
# 聚合表首屏与 /api/rows 复用同一行组装/单位函数，避免两套格式化逻辑漂移。
from ..visualizers.data import (
    TABLE_PAGE_SIZE, _columns, _table_rows, _units, csv_safe_cell,
    merge_batches, pair_csv_table)
from ..visualizers.structure import (
    CIF_ATOM_SITE_COLUMNS, CIF_BLOCK, CIF_END, CIF_LOOP,
    _cif_atom_row, _entity_ids, alignment_errors, cached_cif,
    cached_cif_gzip, cached_chains, cached_classes,
    interaction_expressions, load_universe, preview_cif,
    structure_fingerprint,
)
from .fsbrowse import H5_SUFFIX, confine, list_directory
from .jobs import (
    ANY_PAIRING, DEFAULT_FF, DEFAULT_STRATEGY, FORCE_FIELDS, INTERACTIONS,
    PAIRINGS, STATUS_CANCELLED, STRATEGIES, Job, JobManager, parse_run_form,
)
from .picker import pick_directory, pick_file

_WEB_DIR = Path(__file__).parent
TEMPLATES = Jinja2Templates(directory=str(_WEB_DIR / "templates"))
FRAME_LIMIT_MAX = 2000  # 帧检查器单次最多返回的活跃对数
ROWS_LIMIT_MIN = 1      # /api/rows 单次最少返回行数
ROWS_LIMIT_MAX = 200    # /api/rows 单次最多返回行数
ROWS_OFFSET_MIN = 0     # /api/rows 起始行号下限
ROWS_DEFAULT_LIMIT = TABLE_PAGE_SIZE  # 首屏与聚合表分页大小一致
MATRIX_ROWS_DEFAULT = 200  # 矩阵页默认返回行数
MATRIX_ROWS_CHOICES = frozenset({0, 100, 200, 500, 1000})  # rows 合法档位
EXPORT_MAX_CELLS = 20_000_000  # pair × frame 导出上限
EXPORT_LIMIT_DETAIL = "export too large: {} pair-frames exceeds limit {}"
HOTSPOT_SORT_FIELDS = ("occupancy", "pairs", "partners", "residue")
HOTSPOT_DEFAULT_SORT = "occupancy"
SORT_ASC = "asc"
SORT_DESC = "desc"
HOTSPOT_FLAG_VALUES = frozenset({"1", "true", "on", "yes"})
HOTSPOT_CSV_COLUMNS = ("residue", "occupancy", "frames_active", "n_pairs",
                       "n_partners", "n_types", "types")
HOTSPOT_DATASET_REQUIRED = "dataset not specified"
CELL_DASH = "—"         # 聚合表空值占位（与页面渲染一致）
# 3D 结构面板沿用旧的 run/ 字段集合（类型页展示完整 payload）
PAIR_RUN_KEYS = ("topology", "trajectory", "ff", "strategy",
                 "created_at", "dii_version", "argv", "interactions")
TOKEN_COOKIE = "dii_token"
SERVER_BROWSE_HINT = ("native picker unavailable on this host; "
                      "use the server folder browser")
AUTH_PAGE = (
    "<!doctype html><html><head><meta charset=\"utf-8\">"
    "<title>token required</title></head><body>"
    "<h1>token required</h1>"
    "<p>append ?token=... to the URL to open this page.</p>"
    "</body></html>"
)
AUTH_FAIL_LIMIT = 20  # 单个来源在窗口内允许的 token 失败次数
AUTH_FAIL_WINDOW = 60.0  # 失败计数的滑动窗口（秒）
TOO_MANY_FAILURES = "too many failed attempts"
FORBIDDEN_HOST = "forbidden host"
UNSUPPORTED_PATH = "unsupported path (expect a directory or .h5 file)"
STRUCTURE_NOT_SELECTED = "structure not selected"
# 3D 页自动载入：h5 的 run/ 组记录不可用时的 reason（前端据此提示并回退手选）
AUTO_NO_RUN_META = "no-run-meta"      # h5 没有 run/ 组
AUTO_FILE_MISSING = "missing"         # 记录的文件不存在
AUTO_FILE_CHANGED = "changed"         # 记录的文件大小与指纹不符
AUTO_DETAIL_NO_RUN_META = "no run metadata in this h5"
AUTO_DETAIL_FILE_MISSING = "recorded file is missing"
AUTO_DETAIL_FILE_CHANGED = "recorded file changed"
AUTO_SOURCE_RUN = "run"               # 成功响应里的来源标记
STRUCTURE_SUFFIXES = frozenset({
    ".tpr", ".xtc", ".trr", ".gro", ".pdb", ".dcd", ".nc", ".itp", ".psf",
    ".prmtop", ".parm7", ".mol2"})
PICK_DIR = "dir"
PICK_FILE = "file"
DATASET_KIND = "dataset"
STRUCTURE_KIND = "structure"
RUN_LOG_LINES = 300  # 任务页最多展示的日志尾部行数
ELAPSED_DECIMALS = 1  # 页面/JSON 中秒数保留的小数位
JOB_NOT_FOUND = "job not found"
CANNOT_CANCEL = "job is not running"
PAIR_VIEW_CURVES = "curves"
PAIR_VIEW_3D = "3d"
PAIR_VIEWS = (PAIR_VIEW_CURVES, PAIR_VIEW_3D)
PAIR_API_KEYS = ("pair_label", "idx", "n_pairs", "n_frames", "flags",
                 "existence", "pt_types", "groups", "summary", "figure",
                 "topology", "structure_mismatch")
VIEW_CACHE_LIMIT = 32
WATER_CHAIN_DOWNLOAD_LIMIT = 8
WATER_CHAIN_TEMPLATE = "water_chain.html"
WATER_CHAIN_MEDIA_TYPE = "application/x-hdf5"
WATER_CHAIN_DOWNLOAD_NAME = "water_chain.h5"
WATER_CHAIN_PREVIEW_LIMIT = 2
WATER_CHAIN_PREVIEW_MEDIA_TYPE = "chemical/x-mmcif"
WATER_CHAIN_CIF_LIMIT = 2
WATER_CHAIN_FRAME_CIF_LIMIT = 8
WATER_CHAIN_ENDPOINT_MODE = "hbond"
_VIEW_CACHE_LOCK = threading.Lock()
_HOTSPOT_CACHE: "OrderedDict[Any, Any]" = OrderedDict()
_AGGREGATE_CACHE: "OrderedDict[Any, Any]" = OrderedDict()


def _cache_get(cache: "OrderedDict[Any, Any]", key: Any) -> Any:
    """命中时提升 LRU 并返回值；未命中 None。"""
    with _VIEW_CACHE_LOCK:
        value = cache.get(key)
        if value is not None:
            cache.move_to_end(key)
        return value


def _cache_put(cache: "OrderedDict[Any, Any]", key: Any, value: Any) -> None:
    with _VIEW_CACHE_LOCK:
        cache[key] = value
        cache.move_to_end(key)
        while len(cache) > VIEW_CACHE_LIMIT:
            cache.popitem(last=False)


def _clear_view_caches() -> None:
    """清空热点/聚合 LRU（测试或数据变更时使用）。"""
    with _VIEW_CACHE_LOCK:
        _HOTSPOT_CACHE.clear()
        _AGGREGATE_CACHE.clear()


def _mtime_key(path: str) -> Any:
    try:
        return os.stat(path).st_mtime_ns
    except OSError:
        return -1


# base.html / index.html 存在内联脚本且不在本次授权范围内，故允许 inline
# script；若将来把内联脚本外置，可收紧为 script-src 'self'。
SECURITY_HEADERS = {
    "X-Content-Type-Options": "nosniff",
    "X-Frame-Options": "DENY",
    "Referrer-Policy": "no-referrer",
    "Content-Security-Policy": (
        "default-src 'self'; script-src 'self' 'unsafe-inline'; "
        "style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; "
        "connect-src 'self'"),
}
# Mol* viewer bundle 在加载期使用 new Function；仅 3D 页需要 'unsafe-eval'。
# Mol* 内置 WASM 以 base64 data: URL 经 fetch 载入 → connect-src 需放行 data:。
STRUCTURE_CSP = (
    "default-src 'self'; script-src 'self' 'unsafe-inline' 'unsafe-eval'; "
    "style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; "
    "connect-src 'self' data:")
# 静态资源必须每次使用前向服务器校验：/static/* 由 StaticFiles 提供 ETag 与
# Last-Modified，未变更时回 304；若缺此头，浏览器启发式缓存会长期沿用旧 JS。
STATIC_PREFIX = "/static/"
STATIC_CACHE_CONTROL = "no-cache"
# 拓扑/轨迹按当前会话的结构动态生成，响应不得进入浏览器或代理缓存：
# 复用上一次会话的轨迹文件会让 Mol* 报 element count mismatch。
SESSION_CACHE_CONTROL = "no-store"
# 结构指纹匹配时拓扑/轨迹是 immutable 内容：可长期进入浏览器私有缓存
IMMUTABLE_CACHE_CONTROL = "private, max-age=31536000, immutable"
STRUCTURE_CHANGED_DETAIL = "structure changed; reload the page"
STRUCTURE_REGISTRY_LIMIT = 4
CACHE_CONTROL_HEADER = "Cache-Control"
_AUTH_FAILURES: Dict[str, List[float]] = {}
_AUTH_LOCK = threading.Lock()


def create_app(token: str = "", browse_mode: str = "picker", root: str = "",
               allowed_hosts: Optional[List[str]] = None) -> FastAPI:
    """创建 FastAPI 应用（数据源状态 = 服务端内存，单用户）。"""
    manager = JobManager(root=root)
    state: Dict[str, Any] = {"sources": [], "batch_items": {}, "items": [],
                             "structure": None,
                             "structures": OrderedDict(),
                             "structure_lock": threading.RLock(),
                             "batch_lock": threading.RLock(),
                             "structure_version": 0,
                             "water_chain_downloads": OrderedDict(),
                             "water_chain_tasks": OrderedDict(),
                             "water_chain_lock": threading.RLock(),
                             "water_chain_tasks_lock": threading.RLock(),
                             "water_chain_previews": OrderedDict(),
                             "water_chain_preview_lock": threading.RLock(),
                             "water_chain_cifs": OrderedDict(),
                             "water_chain_cif_lock": threading.RLock(),
                             "water_chain_frame_cifs": OrderedDict(),
                             "water_chain_frame_cif_lock": threading.RLock(),
                             "browse_mode": browse_mode,
                             "root": root,
                             "jobs": manager}
    app = FastAPI(title="DII Web", docs_url=None, redoc_url=None,
                  openapi_url=None, lifespan=_job_lifespan(manager))
    app.state.jobs = manager
    app.add_middleware(GZipMiddleware, minimum_size=1024)
    app.mount("/static", StaticFiles(directory=str(_WEB_DIR / "static")), name="static")
    if token:
        _install_token_guard(app, token)
    if allowed_hosts:
        _install_host_guard(app, allowed_hosts)
    _install_security_headers(app)
    _register_pages(app, state, browse_mode, root)
    _register_api(app, state, browse_mode, root)
    return app


def _job_lifespan(manager: JobManager) -> Callable[[FastAPI], Any]:
    """应用生命周期：退出时终止仍在运行的计算任务。"""

    @asynccontextmanager
    async def lifespan(_app: FastAPI) -> AsyncIterator[None]:
        yield
        manager.shutdown()

    return lifespan


def _install_token_guard(app: FastAPI, token: str) -> None:
    """安装 access token 校验中间件（query 或 cookie 通过，query 通过后写 cookie）。"""

    @app.middleware("http")
    async def guard(request: Request, call_next: Callable) -> Response:
        client = _client_host(request)
        if _auth_blocked(client):
            return Response(TOO_MANY_FAILURES, media_type="text/plain",
                            status_code=429)
        query_token = request.query_params.get("token")
        cookie_token = request.cookies.get(TOKEN_COOKIE)
        if not (_token_ok(token, query_token) or _token_ok(token, cookie_token)):
            _record_auth_failure(client)
            return _unauthorized(request)
        _clear_auth_failures(client)
        response = await call_next(request)
        if _token_ok(token, query_token):
            response.set_cookie(TOKEN_COOKIE, token, httponly=True,
                                samesite="lax", path="/")
        return response


def _install_host_guard(app: FastAPI, allowed_hosts: List[str]) -> None:
    """安装 Host 头校验中间件（防 DNS rebinding）。"""
    allowed = frozenset(host.lower() for host in allowed_hosts)

    @app.middleware("http")
    async def host_guard(request: Request, call_next: Callable) -> Response:
        host = _host_name(request.headers.get("host", ""))
        if host in allowed:
            return await call_next(request)
        return Response(FORBIDDEN_HOST, media_type="text/plain", status_code=403)


def _install_security_headers(app: FastAPI) -> None:
    """安装安全响应头中间件（不覆盖响应已有的同名头）；/static/ 追加缓存校验头。"""

    @app.middleware("http")
    async def security_headers(request: Request, call_next: Callable) -> Response:
        response = await call_next(request)
        for name, value in SECURITY_HEADERS.items():
            response.headers.setdefault(name, value)
        if request.url.path.startswith(STATIC_PREFIX):
            response.headers.setdefault(CACHE_CONTROL_HEADER,
                                        STATIC_CACHE_CONTROL)
        else:
            # HTML/API 默认不可复用：避免浏览器/bfcache 持有过期 structureConfig
            response.headers.setdefault(CACHE_CONTROL_HEADER,
                                        SESSION_CACHE_CONTROL)
        return response


def _host_name(value: str) -> str:
    """提取 Host 头中的主机名（去掉端口与 IPv6 方括号）。"""
    host = (value or "").strip().lower()
    if host.startswith("["):
        end = host.find("]")
        return host[1:end] if end > 0 else host
    if host.count(":") == 1:
        name, _, port = host.partition(":")
        return name if port.isdigit() else host
    return host


def _client_host(request: Request) -> str:
    """客户端来源地址（缺失时为空串）。"""
    return request.client.host if request.client else ""


def _auth_blocked(client: str) -> bool:
    """来源是否已达到失败次数上限（同时清理过期记录）。"""
    with _AUTH_LOCK:
        failures = _recent_failures(client)
        if failures:
            _AUTH_FAILURES[client] = failures
        else:
            _AUTH_FAILURES.pop(client, None)
        return len(failures) >= AUTH_FAIL_LIMIT


def _record_auth_failure(client: str) -> None:
    """记录一次 token 失败（窗口内最多保留 AUTH_FAIL_LIMIT 条）。"""
    with _AUTH_LOCK:
        failures = _recent_failures(client)
        failures.append(time.monotonic())
        _AUTH_FAILURES[client] = failures[-AUTH_FAIL_LIMIT:]


def _recent_failures(client: str) -> List[float]:
    """窗口内的失败时间戳（调用方需持有 _AUTH_LOCK）。"""
    cutoff = time.monotonic() - AUTH_FAIL_WINDOW
    return [stamp for stamp in _AUTH_FAILURES.get(client, ()) if stamp > cutoff]


def _clear_auth_failures(client: str) -> None:
    """清空来源的失败计数。"""
    with _AUTH_LOCK:
        _AUTH_FAILURES.pop(client, None)


def _token_ok(token: str, supplied: Optional[str]) -> bool:
    """判断请求携带的 token 是否与配置一致。"""
    if not (token and supplied):
        return False
    return secrets.compare_digest(token.encode("utf-8"), supplied.encode("utf-8"))


def _unauthorized(request: Request) -> Response:
    """未携带有效 token 时的响应选择（API JSON / 下载纯文本 / 页面 HTML）。"""
    if request.url.path.startswith("/api/"):
        return JSONResponse({"detail": "token required"}, status_code=401)
    if request.url.path.startswith("/download/"):
        return Response("token required", media_type="text/plain",
                        status_code=401)
    return HTMLResponse(AUTH_PAGE, status_code=401)


def _register_pages(app: FastAPI, state: Dict[str, Any], browse_mode: str,
                    root: str) -> None:
    """页面路由 + HTML 错误页。"""
    _register_home(app, state, browse_mode, root)
    _register_detail(app, state, browse_mode)
    _register_hotspot_pages(app, state)
    _register_structure_page(app, state)
    _register_run_page(app, state, browse_mode, root)
    _register_water_chain_page(app, state)
    _register_error_page(app, state)


def _register_home(app: FastAPI, state: Dict[str, Any], browse_mode: str,
                   root: str) -> None:
    """总览与数据源选择。"""

    @app.get("/", response_class=HTMLResponse)
    def index(request: Request, error: str = "", warn: str = "") -> Response:
        return _render_index(request, state, error, warn, browse_mode)

    @app.post("/select")
    async def select(request: Request) -> Response:
        body = await request.body()
        return await run_in_threadpool(_select, state,
                                       _form_value(body, "path"), root)

    @app.post("/select/reload")
    async def select_reload(request: Request) -> Response:
        body = await request.body()
        return await run_in_threadpool(_reload_batch, state,
                                       _form_value(body, "path"), root)

    @app.post("/select/remove")
    async def select_remove(request: Request) -> Response:
        body = await request.body()
        return await run_in_threadpool(_remove_batch, state,
                                       _form_value(body, "path"))

    @app.post("/select/clear")
    async def select_clear() -> Response:
        return await run_in_threadpool(_clear_batches, state)


def _register_detail(app: FastAPI, state: Dict[str, Any],
                     browse_mode: str) -> None:
    """类型页与单对下钻页（含 3D 视图开关）。"""

    @app.get("/type/{name}", response_class=HTMLResponse)
    def type_page(request: Request, name: str, search: str = "",
                  min_occupancy: str = "0", sort_by: str = "occupancy",
                  sort_dir: str = "desc", page: int = 1,
                  frame: int = 0, rows: str = str(MATRIX_ROWS_DEFAULT)) -> Response:
        sort_by, sort_dir = _parse_sort(sort_by, sort_dir)
        return _render_type(request, state, name, search,
                            _parse_occupancy(min_occupancy), sort_by,
                            sort_dir, page, frame, _matrix_rows_limit(rows))

    @app.get("/pair/{name}/{idx}", response_class=HTMLResponse)
    def pair_page(request: Request, name: str, idx: int,
                  view: str = PAIR_VIEW_CURVES,
                  frame: int = 0) -> Response:
        return _render_pair(request, state, name, idx, view, frame,
                            browse_mode)


def _register_water_chain_page(app: FastAPI,
                               state: Dict[str, Any]) -> None:
    """水链表单页（模板由前端并行提供；缺失时给最小可打开页）。"""

    @app.get("/water-chain", response_class=HTMLResponse)
    def water_chain_page(request: Request) -> Response:
        response = _render_water_chain_page(request, state)
        response.headers["Content-Security-Policy"] = STRUCTURE_CSP
        return response


def _render_water_chain_page(request: Request, state: Dict[str, Any]) -> Response:
    context = _water_chain_context(state)
    try:
        return TEMPLATES.TemplateResponse(
            request, WATER_CHAIN_TEMPLATE, context)
    except TemplateNotFound:
        return HTMLResponse(
            "<!doctype html><html><head><meta charset=\"utf-8\">"
            "<title>water chain</title></head><body>"
            "<h1>water chain</h1></body></html>")


def _water_chain_context(state: Dict[str, Any]) -> Dict[str, Any]:
    topology, trajectory = _water_chain_current_structure(state)
    return {"title": "water chain", **_page_nav(state),
            "current_topology": topology,
            "current_trajectory": trajectory,
            "max_frames": 0}


def _water_chain_current_structure(
        state: Dict[str, Any]) -> Tuple[str, str]:
    """当前结构优先；否则取 registry 最近一个（兼容 legacy structure）。"""
    with _structure_lock(state):
        structure = state.get("structure")
        if not structure:
            registry = state.get("structures") or {}
            if registry:
                structure = next(reversed(registry.values()))
        if not structure:
            return "", ""
        return (str(structure.get("topology", "")),
                str(structure.get("trajectory", "")))


def _register_hotspot_pages(app: FastAPI, state: Dict[str, Any]) -> None:
    """数据集级残基热点页与热点 CSV 下载。"""

    @app.get("/residues", response_class=HTMLResponse)
    def residues_page(request: Request, ds: str = "", type: str = "",
                      search: str = "", sort_by: str = "",
                      sort_dir: str = "", include_water: str = "") -> Response:
        return _render_hotspots(request, state, ds, type, search, sort_by,
                                sort_dir, _flag_enabled(include_water))

    @app.get("/download/residues.csv", response_model=None)
    def residues_csv(ds: str = "", type: str = "", search: str = "",
                     sort_by: str = "", sort_dir: str = "",
                     include_water: str = "") -> Response:
        return _hotspots_download(state, ds, type, search, sort_by, sort_dir,
                                  _flag_enabled(include_water))


def _register_structure_page(app: FastAPI, state: Dict[str, Any]) -> None:
    """旧 3D 独立页 → 单对页 3D 视图（302，保留调用方帧号）。"""

    @app.get("/structure/{name}/{idx}", response_class=HTMLResponse)
    def structure_page(request: Request, name: str, idx: int,
                       frame: int = 0) -> Response:
        requested = frame if "frame" in request.query_params else None
        return _structure_redirect(name, idx, requested)


def _register_run_page(app: FastAPI, state: Dict[str, Any], browse_mode: str,
                       root: str) -> None:
    """计算发起页、任务详情页与表单提交。"""

    @app.get("/run", response_class=HTMLResponse)
    def run_page(request: Request, error: str = "", job: str = "") -> Response:
        return _render_run(request, state, browse_mode, root, error, job)

    @app.get("/run/{job_id}", response_class=HTMLResponse)
    def job_page(request: Request, job_id: str) -> Response:
        return _render_job(request, state, job_id, browse_mode, root)

    @app.post("/run")
    async def start_run(request: Request) -> Response:
        body = await request.body()
        return await run_in_threadpool(_start_run, state["jobs"], root,
                                       _form_fields(body))


def _register_error_page(app: FastAPI, state: Dict[str, Any]) -> None:
    """未知类型 / 非法参数 / 未捕获异常 → API 返回 JSON，页面返回 HTML 错误页。"""
    _register_http_error(app, state)
    _register_validation_error(app, state)
    _register_unexpected_error(app, state)


def _register_http_error(app: FastAPI, state: Dict[str, Any]) -> None:
    """HTTP 异常处理（404 等）。"""

    @app.exception_handler(StarletteHTTPException)
    async def http_error(request: Request,
                         exc: StarletteHTTPException) -> Response:
        if request.url.path.startswith("/api/"):
            return JSONResponse({"detail": exc.detail}, status_code=exc.status_code)
        if request.url.path.startswith("/download/"):
            if exc.status_code == 413:
                return JSONResponse({"detail": exc.detail},
                                    status_code=413)
            return Response(str(exc.detail), media_type="text/plain",
                            status_code=exc.status_code)
        return _error_page(request, state, exc.status_code, str(exc.detail))


def _register_validation_error(app: FastAPI, state: Dict[str, Any]) -> None:
    """查询参数校验失败处理（422）。"""

    @app.exception_handler(RequestValidationError)
    async def invalid_query(request: Request,
                            exc: RequestValidationError) -> Response:
        message = "invalid parameters: " + ", ".join(
            str(item.get("loc")) for item in exc.errors())
        if request.url.path.startswith("/api/"):
            return JSONResponse({"detail": message}, status_code=422)
        return _error_page(request, state, 422, message)


def _register_unexpected_error(app: FastAPI, state: Dict[str, Any]) -> None:
    """未捕获异常处理（500）。"""

    @app.exception_handler(Exception)
    async def unexpected(request: Request, exc: Exception) -> Response:
        print(f"[ERROR] web: {exc!r}")
        if request.url.path.startswith("/api/"):
            return JSONResponse({"detail": "internal error"}, status_code=500)
        return _error_page(request, state, 500, "internal error")


def _error_page(request: Request, state: Dict[str, Any], status: int,
                message: str) -> HTMLResponse:
    """渲染错误页（保留侧栏与数据源上下文）。"""
    return TEMPLATES.TemplateResponse(
        request, "error.html",
        {"title": str(status), "status": status, "message": message,
         **_page_nav(state)},
        status_code=status)


def _register_api(app: FastAPI, state: Dict[str, Any],
                  browse_mode: str, root: str) -> None:
    """JSON 数据接口。"""
    _register_matrix_api(app, state)
    _register_rows_api(app, state)
    _register_cell_api(app, state)
    _register_pair_api(app, state)
    _register_csv_api(app, state)
    _register_list_api(app, browse_mode, root)
    _register_pick_api(app, browse_mode)
    _register_structure_select(app, state, root)
    _register_structure_auto(app, state, root)
    _register_structure_export(app, state)
    _register_structure_interactions(app, state)
    _register_run_api(app, state)
    _register_water_chain_api(app, state, root)


def _register_water_chain_api(app: FastAPI, state: Dict[str, Any],
                              root: str) -> None:
    """水链计算 JSON API 与临时 h5 下载。"""

    @app.post("/api/water-chain", response_model=None)
    async def post_water_chain(request: Request) -> Response:
        body = await request.body()
        try:
            payload = json.loads(body.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            return _water_chain_error("invalid JSON body", 400)
        if not isinstance(payload, dict):
            return _water_chain_error("JSON body must be an object", 400)
        return _water_chain_submit(payload, state, root)

    @app.get("/api/water-chain/status/{task_id}", response_model=None)
    def water_chain_status(task_id: str) -> Response:
        task = _water_chain_status(state, task_id)
        if task is None:
            return _water_chain_error("task not found", 404)
        body = {
            "ok": True, "state": task["state"], "done": int(task["done"]),
            "total": int(task["total"]),
            "current_frame": int(task["current_frame"]),
            "download": task["download"], "error": task["error"]}
        if task["state"] == "done" and task.get("payload"):
            body.update(task["payload"])
        return JSONResponse(body)

    @app.post("/api/water-chain/preview", response_model=None)
    async def post_water_chain_preview(request: Request) -> Response:
        body = await request.body()
        try:
            payload = json.loads(body.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            return _water_chain_error("invalid JSON body", 400)
        if not isinstance(payload, dict):
            return _water_chain_error("JSON body must be an object", 400)
        topology = payload.get("topology")
        trajectory = payload.get("trajectory")
        if not isinstance(topology, str) or not topology.strip():
            return _water_chain_error(
                "topology must be a non-empty string", 400)
        if not isinstance(trajectory, str) or not trajectory.strip():
            return _water_chain_error(
                "trajectory must be a non-empty string", 400)
        return await run_in_threadpool(
            _water_chain_preview_create, state, root, topology.strip(),
            trajectory.strip())

    @app.get("/api/water-chain/preview/{key}/cif", response_model=None)
    def get_water_chain_preview_cif(request: Request, key: str) -> Response:
        text = _water_chain_preview_lookup(state, key)
        if text is None:
            return _water_chain_error("preview not found", 404)
        return _water_chain_preview_response(request, text)

    @app.get("/api/water-chain/frame/{task_id}/{result_index}",
             response_model=None)
    def water_chain_frame_cif(task_id: str, result_index: int,
                              mode: str = "canonical") -> Response:
        task = _water_chain_done_task(state, task_id)
        if isinstance(task, Response):
            return task
        if mode not in ("canonical", "union"):
            return _water_chain_error(
                "mode must be canonical or union", 400)
        frames = (task.get("payload") or {}).get("frames") or []
        if result_index < 0 or result_index >= len(frames):
            return _water_chain_error("frame result index not found", 404)
        text = _water_chain_frame_cif(
            state, task, result_index, mode)
        return Response(text, media_type=WATER_CHAIN_PREVIEW_MEDIA_TYPE)

    @app.post("/api/water-chain/load", response_model=None)
    async def load_water_chain_task(request: Request) -> Response:
        body = await request.body()
        try:
            payload = json.loads(body.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            return _water_chain_error("invalid JSON body", 400)
        if not isinstance(payload, dict):
            return _water_chain_error("JSON body must be an object", 400)
        h5_path = payload.get("h5")
        if not isinstance(h5_path, str) or not h5_path.strip():
            return _water_chain_error("h5 must be a non-empty string", 400)
        return await run_in_threadpool(
            _water_chain_load_task, state, root, h5_path.strip())

    @app.post("/api/water-chain/cancel/{task_id}", response_model=None)
    def cancel_water_chain(task_id: str) -> Response:
        return _water_chain_cancel(state, task_id)

    @app.get("/api/water-chain/result/{task_id}/topology",
             response_model=None)
    def water_chain_result_topology(request: Request,
                                    task_id: str) -> Response:
        task = _water_chain_done_task(state, task_id)
        if isinstance(task, Response):
            return task
        return _water_chain_result_topology(task, state, request)

    @app.get("/api/water-chain/result/{task_id}/trajectory",
             response_model=None)
    def water_chain_result_trajectory(task_id: str) -> Response:
        task = _water_chain_done_task(state, task_id)
        if isinstance(task, Response):
            return task
        return FileResponse(task["trajectory"],
                            media_type="application/octet-stream")

    @app.get("/download/water-chain/{token}", response_model=None)
    def download_water_chain(token: str) -> Response:
        path = _water_chain_download_path(state, token)
        if path is None:
            return _water_chain_error("download not found", 404)
        return _attachment_response("", WATER_CHAIN_DOWNLOAD_NAME,
                                    WATER_CHAIN_MEDIA_TYPE, path=Path(path))


def _water_chain_selector(universe: Any, residue_id: int,
                          chains: Optional[Dict[int, str]] = None
                          ) -> Optional[str]:
    chains = cached_chains(universe) if chains is None else chains
    index = int(residue_id)
    try:
        residue = universe.residues[index]
        auth_id = int(residue.resid)
    except (IndexError, KeyError, TypeError, AttributeError):
        return None
    chain = str(chains.get(index, "") or "")
    return (f"chain {chain} and resi {auth_id}" if chain
            else f"resi {auth_id}")


def _water_chain_selectors(universe: Any,
                          residue_ids: Sequence[int]) -> List[str]:
    """残基全局 resindex → Mol* Pymol 选择器（仅可视化，不写 h5）。"""
    selectors = []
    for residue_id in residue_ids:
        selector = _water_chain_selector(universe, residue_id)
        if selector is not None:
            selectors.append(selector)
    return selectors


def _water_chain_participation_payload(universe: Any,
                                       rows: Sequence[Any]
                                       ) -> List[Dict[str, Any]]:
    """h5 participation → 带 selector/label 的 Web payload。"""
    chains = cached_chains(universe)
    payload = []
    for row in rows:
        selector = _water_chain_selector(universe, row.residue_id, chains)
        payload.append({
            "residue_id": int(row.residue_id),
            "selector": selector or f"resi {row.residue_id}",
            "label": _water_chain_residue_label(universe, row.residue_id),
            "frames": int(row.frames),
            "fraction": float(row.fraction),
            "max_run": int(row.max_run)})
    return payload


def _water_chain_residue_label(universe: Any, residue_id: int) -> str:
    """真实水残基名 + auth 编号（跨力场 HOH/WAT/TIP3/HO4...）。"""
    try:
        residue = universe.atoms.residues[int(residue_id)]
        return f"{str(residue.resname)}{int(residue.resid)}"
    except (IndexError, KeyError, TypeError, AttributeError):
        return f"residue {residue_id}"


def _water_chain_payload(universe: Any, saved: Any, path: str,
                         download: str) -> Dict[str, Any]:
    return {
        "query": asdict(saved.query),
        "summary": _water_chain_summary(saved.summary),
        "frames": [_water_chain_frame(frame) for frame in saved.frames],
        "from_selectors": _water_chain_selectors(
            universe, saved.query.from_residue_ids),
        "to_selectors": _water_chain_selectors(
            universe, saved.query.to_residue_ids),
        "frame_paths": {
            str(frame.frame): _water_chain_selectors(universe, frame.path)
            for frame in saved.frames},
        "frame_paths_union": {
            str(frame.frame): _water_chain_selectors(
                universe, frame.path_union)
            for frame in saved.frames},
        "water_participation": _water_chain_participation_payload(
            universe, saved.participation),
        "output_path": os.path.abspath(path),
        "download": download}


def _water_chain_load_task(state: Dict[str, Any], root: str,
                           h5_path: str) -> Response:
    try:
        path = _water_chain_preview_path(root, h5_path, "h5")
        saved = load_water_chain(str(path))
        record = saved.run
        if record is None:
            raise _WaterChainInputError("no run metadata in h5", 400)
        top_path, traj_path = _water_chain_record_paths(root, record)
        universe = _open_water_chain_result_universe(
            str(top_path), str(traj_path))
        task_id = _water_chain_create_task(state)
        token = _water_chain_remember(state, str(path))
        download = f"/download/water-chain/{token}"
        payload = _water_chain_payload(universe, saved, str(path), download)
        count = len(saved.frames)
        _water_chain_update_task(
            state, task_id, state="done", error=None, download=download,
            payload=payload, topology=str(top_path),
            trajectory=str(traj_path), output_dir=str(path.parent),
            done=count, total=count, current_frame=max(count - 1, 0))
    except _WaterChainInputError as error:
        return _water_chain_error(str(error), error.status)
    except (ValueError, OSError, RuntimeError) as error:
        return _water_chain_error(f"water-chain load failed: {error}", 400)
    except Exception as error:
        return _water_chain_error(f"water-chain load failed: {error}", 400)
    return JSONResponse({"ok": True, "task": task_id, "state": "done"})


def _water_chain_record_paths(root: str, record: Any) -> Tuple[Path, Path]:
    meta = record.meta
    paths = []
    for label, value in (("topology", meta.topology),
                         ("trajectory", meta.trajectory)):
        if not str(value).strip():
            raise _WaterChainInputError(f"no {label} in run metadata", 400)
        try:
            path = confine(root, str(value))
        except ValueError as error:
            raise _WaterChainInputError(str(error), 400) from None
        if not path.is_file():
            raise _WaterChainInputError(f"{label} not found: {path}", 400)
        if not os.access(path, os.R_OK):
            raise _WaterChainInputError(
                f"{label} is not readable: {path}", 400)
        paths.append(path)
    return paths[0], paths[1]


def _water_chain_frame_cif(state: Dict[str, Any], task: Dict[str, Any],
                           result_index: int, mode: str) -> str:
    key = (task["id"], int(result_index), mode)
    with _water_chain_frame_cif_lock(state):
        cache = _water_chain_frame_cifs(state)
        text = cache.get(key)
        if text is not None:
            cache.move_to_end(key)
            return text
    frame = task["payload"]["frames"][result_index]
    universe = _open_water_chain_result_universe(
        task["topology"], task["trajectory"])
    text = _build_water_chain_frame_cif(
        universe, task["payload"]["query"], frame, mode)
    with _water_chain_frame_cif_lock(state):
        cache = _water_chain_frame_cifs(state)
        cache[key] = text
        cache.move_to_end(key)
        while len(cache) > WATER_CHAIN_FRAME_CIF_LIMIT:
            cache.popitem(last=False)
    return text


def _water_chain_frame_cif_lock(state: Dict[str, Any]) -> Any:
    lock = state.get("water_chain_frame_cif_lock")
    if lock is None:
        lock = threading.RLock()
        state["water_chain_frame_cif_lock"] = lock
    return lock


def _water_chain_frame_cifs(state: Dict[str, Any]) -> OrderedDict:
    return state.setdefault("water_chain_frame_cifs", OrderedDict())


def _build_water_chain_frame_cif(universe: Any, query: Dict[str, Any],
                                 frame: Dict[str, Any], mode: str) -> str:
    from MDAnalysis.lib.distances import minimize_vectors

    universe.trajectory[int(frame["frame"])]
    positions = universe.atoms.positions
    box = universe.dimensions
    from_ids = [int(value) for value in query.get("from_residue_ids", [])]
    to_ids = [int(value) for value in query.get("to_residue_ids", [])]
    from_center = _residue_center(universe, from_ids, positions)
    to_center = _residue_center(universe, to_ids, positions)
    water_ids = ([int(value) for value in frame.get("path", [])]
                 if mode == "canonical"
                 else [int(value) for value in frame.get("path_union", [])])
    shifted = _unwrapped_water_positions(
        universe, water_ids, mode, from_center, to_center, positions, box,
        minimize_vectors)
    order = []
    seen = set()
    for residue_id in from_ids + to_ids + water_ids:
        if residue_id in seen:
            continue
        seen.add(residue_id)
        order.append(residue_id)
    chains = cached_chains(universe)
    classes = cached_classes(universe)
    entities = _entity_ids(chains, classes)
    rows = []
    serial = 1
    for residue_id in order:
        try:
            residue = universe.residues[residue_id]
        except (IndexError, KeyError, TypeError):
            continue
        chain = chains.get(residue_id, "")
        entity = entities.get((chain, classes.get(residue_id, "non-polymer")),
                              1)
        for atom in residue.atoms:
            xyz = shifted.get(int(atom.index), positions[atom.index])
            rows.append(_cif_atom_row(universe, serial, int(atom.index),
                                      chain, entity, xyz))
            serial += 1
    header = [CIF_BLOCK, CIF_END, CIF_LOOP]
    header += list(CIF_ATOM_SITE_COLUMNS)
    return "\n".join(header + rows + [CIF_END]) + "\n"


def _residue_center(universe: Any, residue_ids: Sequence[int],
                    positions: Any) -> Any:
    indices = []
    for residue_id in residue_ids:
        try:
            indices.extend(int(atom.index) for atom in
                           universe.residues[int(residue_id)].atoms)
        except (IndexError, KeyError, TypeError):
            continue
    return positions[indices].mean(axis=0) if indices else None


def _unwrapped_water_positions(
        universe: Any, water_ids: Sequence[int], mode: str,
        from_center: Any, to_center: Any, positions: Any, box: Any,
        minimizer: Any) -> Dict[int, Any]:
    shifted: Dict[int, Any] = {}
    if box is None or np.allclose(np.asarray(box)[:3], 0) or not water_ids:
        return shifted
    previous = from_center
    for residue_id in water_ids:
        try:
            residue = universe.residues[int(residue_id)]
        except (IndexError, KeyError, TypeError):
            continue
        oxygen = _residue_oxygen(residue)
        if oxygen is None:
            continue
        raw = positions[int(oxygen.index)]
        if mode == "union":
            anchor = _nearest_center(raw, from_center, to_center, box,
                                     minimizer)
        else:
            anchor = previous if previous is not None else from_center
        unwrapped = _nearest_image(anchor, raw, box, minimizer)
        if unwrapped is None:
            unwrapped = raw
        translation = unwrapped - raw
        for atom in residue.atoms:
            shifted[int(atom.index)] = positions[int(atom.index)] + translation
        previous = unwrapped
    return shifted


def _residue_oxygen(residue: Any) -> Any:
    for atom in residue.atoms:
        element = str(getattr(atom, "element", "") or "").upper()
        name = str(atom.name).upper()
        if element == "O" or name in ("OW", "OH2", "OT1", "O", "O1"):
            return atom
    return next(iter(residue.atoms), None)


def _nearest_center(point: Any, first: Any, second: Any, box: Any,
                    minimizer: Any) -> Any:
    candidates = [center for center in (first, second) if center is not None]
    if not candidates:
        return point
    def distance(center: Any) -> float:
        vector = np.asarray(center - point, dtype=np.float64).reshape(1, 3)
        return float(np.linalg.norm(minimizer(vector, box)[0]))
    return min(candidates, key=distance)


def _nearest_image(reference: Any, point: Any, box: Any,
                   minimizer: Any) -> Any:
    if reference is None:
        return point
    vector = np.asarray(reference - point, dtype=np.float64).reshape(1, 3)
    return reference - minimizer(vector, box)[0]


def _water_chain_done_task(state: Dict[str, Any],
                           task_id: str) -> Any:
    task = _water_chain_status(state, task_id)
    if task is None:
        return _water_chain_error("task not found", 404)
    if task["state"] != "done":
        return _water_chain_error("task not done", 409)
    for key in ("topology", "trajectory"):
        path = task.get(key)
        if not path or not os.path.isfile(path):
            return _water_chain_error(f"{key} not found", 404)
    return task


def _water_chain_cif_lock(state: Dict[str, Any]) -> Any:
    lock = state.get("water_chain_cif_lock")
    if lock is None:
        lock = threading.RLock()
        state["water_chain_cif_lock"] = lock
    return lock


def _water_chain_cif_cache(state: Dict[str, Any]) -> OrderedDict:
    return state.setdefault("water_chain_cifs", OrderedDict())


def _water_chain_cif_key(path: str) -> str:
    stat = os.stat(path)
    raw = f"{os.path.abspath(path)}|{stat.st_size}|{stat.st_mtime_ns}"
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16]


def _water_chain_cif_lookup(state: Dict[str, Any],
                            key: str) -> Optional[str]:
    with _water_chain_cif_lock(state):
        cache = _water_chain_cif_cache(state)
        text = cache.get(key)
        if text is not None:
            cache.move_to_end(key)
        return text


def _water_chain_cif_store(state: Dict[str, Any], key: str,
                           text: str) -> None:
    with _water_chain_cif_lock(state):
        cache = _water_chain_cif_cache(state)
        cache[key] = text
        cache.move_to_end(key)
        while len(cache) > WATER_CHAIN_CIF_LIMIT:
            cache.popitem(last=False)


def _water_chain_result_topology(task: Dict[str, Any],
                                 state: Dict[str, Any],
                                 request: Request) -> Response:
    key = _water_chain_cif_key(task["topology"])
    text = _water_chain_cif_lookup(state, key)
    if text is None:
        universe = _open_water_chain_result_universe(
            task["topology"], task["trajectory"])
        universe.trajectory[0]
        text = cached_cif(universe)
        _water_chain_cif_store(state, key, text)
    headers = {
        CACHE_CONTROL_HEADER: IMMUTABLE_CACHE_CONTROL,
        "Vary": "Accept-Encoding"}
    accept = request.headers.get("accept-encoding", "").lower()
    if "gzip" in accept:
        headers["Content-Encoding"] = "gzip"
        body = gzip.compress(text.encode("utf-8"))
    else:
        body = text.encode("utf-8")
    return Response(body, media_type=WATER_CHAIN_PREVIEW_MEDIA_TYPE,
                    headers=headers)


def _open_water_chain_result_universe(topology: str,
                                      trajectory: str) -> Any:
    """结果 3D 的完整 Universe（测试可替换）。"""
    import MDAnalysis as mda
    return mda.Universe(topology, trajectory)


class _WaterChainCancelled(Exception):
    """worker 内部取消信号（不暴露 traceback）。"""


def _water_chain_cancel(state: Dict[str, Any], task_id: str) -> Response:
    with _water_chain_task_lock(state):
        task = _water_chain_tasks(state).get(task_id)
        if task is None:
            return _water_chain_error("task not found", 404)
        if task["state"] == "running":
            task["cancel_requested"] = True
            task["cancel_event"].set()
            task["state"] = "cancelled"
            task["error"] = "cancelled"
            task["download"] = None
        return JSONResponse({"ok": True, "state": task["state"]})


def _water_chain_cancelled(state: Dict[str, Any], task_id: str) -> bool:
    with _water_chain_task_lock(state):
        task = _water_chain_tasks(state).get(task_id)
        return bool(task is not None and (
            task.get("state") == "cancelled"
            or task.get("cancel_event") is not None
            and task["cancel_event"].is_set()))


def _water_chain_error(message: str, status: int) -> JSONResponse:
    return JSONResponse({"error": str(message)}, status_code=status)


class _WaterChainInputError(ValueError):
    """请求参数/路径错误（携带 HTTP 状态）。"""

    def __init__(self, message: str, status: int = 400) -> None:
        super().__init__(message)
        self.status = status


def _water_chain_submit(payload: Dict[str, Any], state: Dict[str, Any],
                        root: str) -> Response:
    """校验请求并创建后台任务；分析在线程中执行。"""
    try:
        params = _water_chain_params(payload)
        top_path, traj_path = _water_chain_paths(root, params)
        output_path = _water_chain_output_path(
            root, params["output_dir"], top_path)
    except _WaterChainInputError as error:
        return _water_chain_error(str(error), error.status)
    except Exception as error:
        return _water_chain_error(f"water-chain failed: {error}", 400)
    task_id = _water_chain_create_task(state)
    _water_chain_update_task(
        state, task_id, topology=str(top_path), trajectory=str(traj_path),
        output_dir=str(output_path.parent) if output_path else None)
    params["output_path"] = str(output_path) if output_path else None
    thread = threading.Thread(
        target=_water_chain_worker,
        args=(task_id, params, top_path, traj_path, state),
        name=f"water-chain-{task_id}", daemon=True)
    try:
        thread.start()
    except _WaterChainCancelled:
        _water_chain_update_task(
            state, task_id, state="cancelled", error="cancelled",
            download=None, payload=None)
    except Exception as error:
        if _water_chain_cancelled(state, task_id):
            _water_chain_update_task(
                state, task_id, state="cancelled", error="cancelled",
                download=None, payload=None)
        else:
            _water_chain_update_task(state, task_id, state="failed",
                                     error=str(error))
        return _water_chain_error(f"water-chain failed: {error}", 400)
    return JSONResponse({"ok": True, "task": task_id, "state": "running"})


def _water_chain_worker(task_id: str, params: Dict[str, Any],
                        top_path: Path, traj_path: Path,
                        state: Dict[str, Any]) -> None:
    """后台线程：载入、逐帧分析、写 h5、更新任务状态。"""
    try:
        if _water_chain_cancelled(state, task_id):
            raise _WaterChainCancelled()
        universe = _open_water_chain_universe(str(top_path), str(traj_path))
        total = _water_chain_total(universe, params)
        _water_chain_update_task(state, task_id, total=total)
        report = _water_chain_progress(state, task_id)
        result = analyze_water_chain(
            universe, params["from_selection"], params["to_selection"],
            max_waters=params["max_waters"], start=params["start"],
            stop=params["stop"], stride=params["stride"],
            endpoint_mode=WATER_CHAIN_ENDPOINT_MODE, progress=report)
        if _water_chain_cancelled(state, task_id):
            raise _WaterChainCancelled()
        path = _write_water_chain_h5(result, top_path, traj_path, params)
        if _water_chain_cancelled(state, task_id):
            raise _WaterChainCancelled()
        saved = load_water_chain(path)
        count = len(saved.frames)
        if count:
            _water_chain_update_task(
                state, task_id, done=count, total=count,
                current_frame=count - 1)
        token = _water_chain_remember(state, path)
        download = f"/download/water-chain/{token}"
        payload = _water_chain_payload(universe, saved, path, download)
        _water_chain_update_task(
            state, task_id, output_dir=str(Path(path).parent))
        if _water_chain_cancelled(state, task_id):
            raise _WaterChainCancelled()
        _water_chain_update_task(
            state, task_id, state="done", error=None, download=download,
            payload=payload)
    except _WaterChainCancelled:
        _water_chain_update_task(
            state, task_id, state="cancelled", error="cancelled",
            download=None, payload=None)
    except Exception as error:
        if _water_chain_cancelled(state, task_id):
            _water_chain_update_task(
                state, task_id, state="cancelled", error="cancelled",
                download=None, payload=None)
        else:
            _water_chain_update_task(state, task_id, state="failed",
                                     error=str(error))


def _water_chain_progress(state: Dict[str, Any], task_id: str) -> Any:
    def report(done: int, total: int) -> None:
        if _water_chain_cancelled(state, task_id):
            raise _WaterChainCancelled()
        _water_chain_update_task(
            state, task_id, done=int(done), total=int(total),
            current_frame=max(int(done) - 1, 0))
    return report


def _water_chain_total(universe: Any, params: Dict[str, Any]) -> int:
    try:
        frames = int(len(universe.trajectory))
    except Exception:
        frames = params["stop"]
    end = min(params["stop"], frames)
    if end <= params["start"]:
        return 0
    return len(range(params["start"], end, params["stride"]))


def _water_chain_params(payload: Dict[str, Any]) -> Dict[str, Any]:
    required = ("topology", "trajectory", "from_selection", "to_selection",
                "stop")
    missing = [key for key in required if key not in payload]
    if missing:
        raise _WaterChainInputError(
            "missing field(s): " + ", ".join(missing), 400)
    params = {
        "topology": _water_chain_text(payload, "topology"),
        "trajectory": _water_chain_text(payload, "trajectory"),
        "from_selection": _water_chain_text(payload, "from_selection"),
        "to_selection": _water_chain_text(payload, "to_selection"),
        "max_waters": _water_chain_integer(payload, "max_waters", 8),
        "start": _water_chain_integer(payload, "start", 0),
        "stop": _water_chain_integer(payload, "stop"),
        "stride": _water_chain_integer(payload, "stride", 1),
        "output_dir": _water_chain_output_dir(payload)}
    _water_chain_frame_range(params)
    if params["max_waters"] < 0 or params["max_waters"] > MAX_WATERS_ALLOWED:
        raise _WaterChainInputError(
            f"max_waters must be between 0 and {MAX_WATERS_ALLOWED}", 422)
    return params


def _water_chain_text(payload: Dict[str, Any], key: str) -> str:
    value = payload.get(key)
    if not isinstance(value, str) or not value.strip():
        raise _WaterChainInputError(f"{key} must be a non-empty string", 400)
    return value.strip()


def _water_chain_integer(payload: Dict[str, Any], key: str,
                         default: Optional[int] = None) -> int:
    value = payload.get(key, default)
    if isinstance(value, bool) or not isinstance(value, int):
        raise _WaterChainInputError(f"{key} must be an integer", 422)
    return int(value)


def _water_chain_frame_range(params: Dict[str, Any]) -> None:
    start, stop, stride = params["start"], params["stop"], params["stride"]
    if start < 0 or stride < 1 or stop <= start:
        raise _WaterChainInputError(
            "invalid frame range: require 0 <= start < stop and stride >= 1",
            422)


def _water_chain_output_dir(payload: Dict[str, Any]) -> str:
    value = payload.get("output_dir", "")
    if value is None:
        return ""
    if not isinstance(value, str):
        raise _WaterChainInputError("output_dir must be a string", 400)
    return value.strip()


def _water_chain_output_path(root: str, output_dir: str,
                             topology: Path) -> Optional[Path]:
    if not output_dir:
        return None
    try:
        directory = confine(root, output_dir)
    except ValueError as error:
        raise _WaterChainInputError(str(error), 400) from None
    if directory.exists() and not directory.is_dir():
        raise _WaterChainInputError(
            f"output_dir is not a directory: {directory}", 400)
    try:
        directory.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        raise _WaterChainInputError(
            f"cannot create output_dir: {error}", 400) from None
    if not directory.is_dir():
        raise _WaterChainInputError(
            f"output_dir is not a directory: {directory}", 400)
    return directory / "water_chain.h5"


def _water_chain_paths(root: str, params: Dict[str, Any]
                       ) -> Tuple[Path, Path]:
    try:
        topology = confine(root, params["topology"])
        trajectory = confine(root, params["trajectory"])
    except ValueError as error:
        raise _WaterChainInputError(str(error), 400) from None
    for label, path in (("topology", topology), ("trajectory", trajectory)):
        if not path.is_file():
            raise _WaterChainInputError(f"{label} not found: {path}", 400)
        if not os.access(path, os.R_OK):
            raise _WaterChainInputError(
                f"{label} is not readable: {path}", 400)
    return topology, trajectory


def _write_water_chain_h5(result: Any, top_path: Path, traj_path: Path,
                          params: Dict[str, Any]) -> str:
    configured = params.get("output_path")
    if configured:
        path = str(configured)
    else:
        directory = tempfile.mkdtemp(prefix="dii-water-chain-")
        path = os.path.join(directory, "water_chain.h5")
    run = RunMeta(
        topology=str(top_path), trajectory=str(traj_path), output=path,
        ff="", strategy="water_chain",
        select=(params["from_selection"], params["to_selection"]),
        argv=("dii", "web", "water-chain"), cwd=os.getcwd(),
        created_at=datetime.now().astimezone().isoformat(timespec="seconds"),
        dii_version=__version__)
    save_water_chain(result, path, run=run)
    return path


def _open_water_chain_universe(topology: str, trajectory: str) -> Any:
    """载入轨迹（测试可替换，避免真实 tpr/xtc）。"""
    import MDAnalysis as mda
    return mda.Universe(topology, trajectory)


def _water_chain_summary(summary: Any) -> Dict[str, Any]:
    return {
        "n_frames": int(summary.n_frames),
        "occupancy": float(summary.occupancy),
        "disconnected_fraction": float(summary.disconnected_fraction),
        "mean_n_waters": float(summary.mean_n_waters),
        "truncated_fraction": float(summary.truncated_fraction),
        "n_truncated": int(summary.n_truncated),
        "n_waters_histogram": [int(value)
                               for value in summary.n_waters_histogram]}


def _water_chain_frame(frame: Any) -> Dict[str, Any]:
    return {
        "frame": int(frame.frame), "time": float(frame.time),
        "n_waters": int(frame.n_waters), "connected": bool(frame.connected),
        "n_shortest_paths": int(frame.n_shortest_paths),
        "path": [int(value) for value in frame.path],
        "path_union": [int(value) for value in frame.path_union],
        "max_waters_exceeded": bool(frame.max_waters_exceeded),
        "path_count_capped": bool(frame.path_count_capped)}


def _water_chain_task_lock(state: Dict[str, Any]) -> Any:
    lock = state.get("water_chain_tasks_lock")
    if lock is None:
        lock = threading.RLock()
        state["water_chain_tasks_lock"] = lock
    return lock


def _water_chain_tasks(state: Dict[str, Any]) -> OrderedDict:
    return state.setdefault("water_chain_tasks", OrderedDict())


def _water_chain_create_task(state: Dict[str, Any]) -> str:
    with _water_chain_task_lock(state):
        tasks = _water_chain_tasks(state)
        task_id = secrets.token_urlsafe(16)
        while task_id in tasks:
            task_id = secrets.token_urlsafe(16)
        tasks[task_id] = {
            "id": task_id, "state": "running", "done": 0, "total": 0,
            "current_frame": 0, "download": None, "error": None,
            "topology": None, "trajectory": None, "output_dir": None,
            "payload": None, "cancel_requested": False,
            "cancel_event": threading.Event()}
        _water_chain_trim_tasks(tasks)
        return task_id


def _water_chain_update_task(app_state: Dict[str, Any], task_id: str,
                             **values: Any) -> None:
    with _water_chain_task_lock(app_state):
        task = _water_chain_tasks(app_state).get(task_id)
        if task is not None:
            task.update(values)


def _water_chain_trim_tasks(tasks: OrderedDict) -> None:
    while len(tasks) > WATER_CHAIN_DOWNLOAD_LIMIT:
        victim = next((key for key, value in tasks.items()
                       if value.get("state") != "running"), None)
        if victim is None:
            break
        tasks.pop(victim)


def _water_chain_status(state: Dict[str, Any], task_id: str) -> Optional[Dict[str, Any]]:
    with _water_chain_task_lock(state):
        task = _water_chain_tasks(state).get(task_id)
        return dict(task) if task is not None else None


def _water_chain_lock(state: Dict[str, Any]) -> Any:
    lock = state.get("water_chain_lock")
    if lock is None:
        lock = threading.RLock()
        state["water_chain_lock"] = lock
    return lock


def _water_chain_remember(state: Dict[str, Any], path: str) -> str:
    token = secrets.token_urlsafe(16)
    with _water_chain_lock(state):
        downloads = state.setdefault("water_chain_downloads", OrderedDict())
        downloads[token] = path
        downloads.move_to_end(token)
        while len(downloads) > WATER_CHAIN_DOWNLOAD_LIMIT:
            downloads.popitem(last=False)
    return token


def _water_chain_download_path(state: Dict[str, Any],
                               token: str) -> Optional[str]:
    with _water_chain_lock(state):
        downloads = state.setdefault("water_chain_downloads", OrderedDict())
        path = downloads.get(token)
        if path is None:
            return None
        downloads.move_to_end(token)
        return path if os.path.isfile(path) else None


def _water_chain_preview_create(state: Dict[str, Any], root: str,
                                topology: str, trajectory: str) -> Response:
    """校验拓扑/轨迹、按文件指纹缓存 mmCIF（不碰 structures）。"""
    try:
        top_path = _water_chain_preview_path(root, topology, "topology")
        traj_path = _water_chain_preview_path(root, trajectory, "trajectory")
        key = _water_chain_preview_key(top_path, traj_path)
        if _water_chain_preview_lookup(state, key) is None:
            universe = _open_water_chain_preview_universe(
                str(top_path), str(traj_path))
            text = preview_cif(universe)
            _water_chain_preview_store(state, key, text)
    except _WaterChainInputError as error:
        return _water_chain_error(str(error), error.status)
    except (ValueError, OSError, RuntimeError) as error:
        return _water_chain_error(f"preview failed: {error}", 400)
    except Exception as error:
        return _water_chain_error(f"preview failed: {error}", 400)
    return JSONResponse({
        "ok": True, "preview": key,
        "cif_url": f"/api/water-chain/preview/{key}/cif"})


def _water_chain_preview_path(root: str, path: str, label: str) -> Path:
    try:
        resolved = confine(root, path)
    except ValueError as error:
        raise _WaterChainInputError(str(error), 400) from None
    if not resolved.is_file():
        raise _WaterChainInputError(f"{label} not found: {resolved}", 400)
    if not os.access(resolved, os.R_OK):
        raise _WaterChainInputError(
            f"{label} is not readable: {resolved}", 400)
    return resolved


def _water_chain_preview_key(topology: Path, trajectory: Path) -> str:
    parts = []
    for path in (topology, trajectory):
        stat = path.stat()
        parts.append(f"{os.path.abspath(path)}|{stat.st_size}|"
                     f"{stat.st_mtime_ns}")
    return hashlib.sha1("\n".join(parts).encode("utf-8")).hexdigest()[:16]


def _water_chain_preview_lock(state: Dict[str, Any]) -> Any:
    lock = state.get("water_chain_preview_lock")
    if lock is None:
        lock = threading.RLock()
        state["water_chain_preview_lock"] = lock
    return lock


def _water_chain_preview_cache(state: Dict[str, Any]) -> OrderedDict:
    return state.setdefault("water_chain_previews", OrderedDict())


def _water_chain_preview_lookup(state: Dict[str, Any],
                                key: str) -> Optional[str]:
    with _water_chain_preview_lock(state):
        cache = _water_chain_preview_cache(state)
        text = cache.get(key)
        if text is not None:
            cache.move_to_end(key)
        return text


def _water_chain_preview_store(state: Dict[str, Any], key: str,
                               text: str) -> None:
    with _water_chain_preview_lock(state):
        cache = _water_chain_preview_cache(state)
        cache[key] = text
        cache.move_to_end(key)
        while len(cache) > WATER_CHAIN_PREVIEW_LIMIT:
            cache.popitem(last=False)


def _water_chain_preview_response(request: Request, text: str) -> Response:
    headers = {
        CACHE_CONTROL_HEADER: IMMUTABLE_CACHE_CONTROL,
        "Vary": "Accept-Encoding"}
    accept = request.headers.get("accept-encoding", "").lower()
    if "gzip" in accept:
        headers["Content-Encoding"] = "gzip"
        return Response(gzip.compress(text.encode("utf-8")),
                        media_type=WATER_CHAIN_PREVIEW_MEDIA_TYPE,
                        headers=headers)
    return Response(text, media_type=WATER_CHAIN_PREVIEW_MEDIA_TYPE,
                    headers=headers)


def _open_water_chain_preview_universe(topology: str,
                                       trajectory: str) -> Any:
    """载入 topology + trajectory 并定位第 0 帧（测试可替换）。"""
    import MDAnalysis as mda
    universe = mda.Universe(topology, trajectory)
    universe.trajectory[0]
    return universe


def _register_matrix_api(app: FastAPI, state: Dict[str, Any]) -> None:
    """矩阵接口。"""

    @app.get("/api/matrix/{name}", response_model=None)
    def api_matrix(name: str, search: str = "", min_occupancy: float = 0.0,
                   sort_by: str = "occupancy", sort_dir: str = "desc",
                   limit: int = 0, offset: int = 0) -> Dict[str, Any]:
        if limit < 0 or offset < 0:
            raise HTTPException(
                status_code=422,
                detail="limit/offset must be non-negative")
        sort_by, sort_dir = _parse_sort(sort_by, sort_dir)
        payload = _guard(lambda: matrix_view(
            _get_interaction(state, name), search,
            _clamp_occupancy(min_occupancy), sort_by, sort_dir))
        return _matrix_window(payload, limit, offset)


def _register_rows_api(app: FastAPI, state: Dict[str, Any]) -> None:
    """聚合表行窗口接口（前端 load more 按需取数，不整页刷新）。"""

    @app.get("/api/rows/{name}", response_model=None)
    def api_rows(name: str, search: str = "", min_occupancy: str = "0",
                 sort_by: str = "occupancy", sort_dir: str = "desc",
                 offset: str = "", limit: str = "") -> Dict[str, Any]:
        sort_by, sort_dir = _parse_sort(sort_by, sort_dir)
        h5_path, interaction = _find_interaction(_source(state)[1], name)
        return _guard(lambda: _rows_view_cached(
            h5_path, interaction, search, _parse_occupancy(min_occupancy),
            sort_by, sort_dir, _parse_int(offset, ROWS_OFFSET_MIN),
            _parse_int(limit, ROWS_DEFAULT_LIMIT)))


def _matrix_rows_limit(raw: str) -> int:
    """矩阵页 rows：仅 0/100/200/500/1000 有效，其余回落默认 200。"""
    value = _parse_int(raw, MATRIX_ROWS_DEFAULT)
    return value if value in MATRIX_ROWS_CHOICES else MATRIX_ROWS_DEFAULT


def _matrix_window(payload: Dict[str, Any], limit: int,
                   offset: int) -> Dict[str, Any]:
    """矩阵行窗口：matched 为过滤后总数；limit=0/负数表示全部。"""
    rows = payload["rows"]
    start = max(offset, 0)
    capped = limit if limit > 0 else 0
    window = rows[start:start + capped] if capped else rows[start:]
    payload.update({"rows": window, "matched": len(rows), "offset": start,
                    "limit": capped, "returned": len(window)})
    return payload


def _rows_view_cached(h5_path: str, interaction: Interaction, search: str,
                     min_occupancy: float, sort_by: str, sort_dir: str,
                     offset: int, limit: int) -> Dict[str, Any]:
    """聚合行窗口缓存；键含 h5 mtime 与全部影响输出的参数。"""
    key = ("rows", h5_path, _mtime_key(h5_path), search, min_occupancy,
           sort_by, sort_dir, offset, limit)
    cached = _cache_get(_AGGREGATE_CACHE, key)
    if cached is not None:
        return cached
    view = _rows_view(interaction, search, min_occupancy, sort_by, sort_dir,
                      offset, limit)
    _cache_put(_AGGREGATE_CACHE, key, view)
    return view


def _rows_view(interaction: Interaction, search: str, min_occupancy: float,
               sort_by: str, sort_dir: str, offset: int,
               limit: int) -> Dict[str, Any]:
    """聚合表行窗口：与 /type 聚合表共用行组装与单元格格式化。"""
    rows = _table_rows(interaction, search, sort_by, sort_dir, min_occupancy)
    offset, limit = _clamp_rows_window(offset, limit)
    columns = _columns(interaction)
    return {"offset": offset, "limit": limit, "total": len(rows),
            "columns": columns, "units": _units(interaction),
            "rows": [_rows_entry(row, columns)
                     for row in rows[offset:offset + limit]]}


def _clamp_rows_window(offset: int, limit: int) -> Tuple[int, int]:
    """行窗口钳制：offset 不为负，limit 落在 [ROWS_LIMIT_MIN, ROWS_LIMIT_MAX]。"""
    return (max(offset, ROWS_OFFSET_MIN),
            min(max(limit, ROWS_LIMIT_MIN), ROWS_LIMIT_MAX))


def _parse_int(raw: str, default: int) -> int:
    """整数查询参数：空/非法值回落 default（随后由行窗口钳制）。"""
    try:
        return int(raw)
    except (TypeError, ValueError):
        return default


def _rows_entry(row: Dict[str, Any], columns: List[str]) -> Dict[str, Any]:
    """单个 pair 的行窗口条目（values 与 columns 逐列对齐）。"""
    return {"idx": row["index"], "label": row["pair_label"],
            "values": [_cell_text(column, row[column]) for column in columns]}


def _attach_display_cells(table: Dict[str, Any]) -> Dict[str, Any]:
    """给聚合表首屏行补显示文本（与 /api/rows 使用同一格式化）。"""
    table["cells"] = [[_cell_text(column, row[column])
                       for column in table["columns"]]
                      for row in table["rows"]]
    return table


def _cell_text(column: str, value: Any) -> str:
    """聚合表单元格文本：占有率/flags 百分比，avg/std 保留三位小数。"""
    if column == "occupancy" or column.startswith("flag_"):
        return CELL_DASH if value == "" else f"{float(value) * 100:.1f}%"
    if column.startswith("avg_") or column.startswith("std_"):
        return CELL_DASH if value == "" else f"{float(value):.3f}"
    return "" if value is None else str(value)


def _register_cell_api(app: FastAPI, state: Dict[str, Any]) -> None:
    """单元格与帧检查。"""

    @app.get("/api/cell/{name}/{pair}/{frame}", response_model=None)
    def api_cell(name: str, pair: int, frame: int) -> Dict[str, Any]:
        return _guard(lambda: cell_values(_get_interaction(state, name), pair, frame))

    @app.get("/api/frame/{name}/{frame}", response_model=None)
    def api_frame(name: str, frame: int, limit: int = 200) -> Dict[str, Any]:
        limit = min(max(limit, 1), FRAME_LIMIT_MAX)
        data = _guard(lambda: frame_view(_get_interaction(state, name),
                                         frame, limit))
        data["limit_max"] = FRAME_LIMIT_MAX
        return data


def _register_pair_api(app: FastAPI, state: Dict[str, Any]) -> None:
    """单对完整数据与逐帧明细。"""

    @app.get("/api/pair/{name}/{idx}", response_model=None)
    def api_pair(name: str, idx: int) -> Dict[str, Any]:
        return _pair_api_body(_pair_payload(state, name, idx))

    @app.get("/api/pair/{name}/{idx}/panels", response_model=None)
    def api_pair_panels(name: str, idx: int,
                        frame: int = 0) -> Dict[str, Any]:
        return _pair_panels(state, name, idx, frame)

    @app.get("/api/frames/{name}/{idx}", response_model=None)
    def api_frames(name: str, idx: int, start: int = 0) -> Dict[str, Any]:
        return _guard(lambda: pair_frames(_get_interaction(state, name), idx, start))


def _register_csv_api(app: FastAPI, state: Dict[str, Any]) -> None:
    """CSV 导出。"""

    @app.get("/download/csv/{name}", response_model=None)
    def download_csv(name: str, search: str = "", sort_by: str = "index",
                     sort_dir: str = "asc",
                     min_occupancy: str = "0") -> Response:
        sort_by, sort_dir = _parse_sort(sort_by, sort_dir)
        it = _get_interaction(state, name)
        table = _guard(lambda: export_table(
            it, search, sort_by, sort_dir, _parse_occupancy(min_occupancy)))
        return _attachment_response(_to_csv(table), f"{name}_summary.csv",
                                    "text/csv")

    @app.get("/download/pair-csv/{name}/{idx}", response_model=None)
    def download_pair_csv(name: str, idx: int) -> Response:
        it = _get_interaction(state, name)
        _check_export_size(
            it, int(it.n_frames) * (len(numeric_metrics(it)) + 3))
        if not 0 <= idx < it.n_pairs:
            raise HTTPException(status_code=404,
                                detail=f"pair index out of range: {idx}")
        columns, rows = pair_csv_table(it, idx)
        buffer = io.StringIO()
        writer = csv.writer(buffer)
        writer.writerow(columns)
        writer.writerows(rows)
        return _attachment_response(buffer.getvalue(),
                                    f"dii-pair-{name}-{idx}.csv", "text/csv")

    @app.get("/download/export/{name}", response_model=None)
    def download_export(name: str) -> Response:
        it = _get_interaction(state, name)
        _check_export_size(it)
        if it.n_pairs == 0 or it.n_frames == 0:
            return JSONResponse({"detail": "nothing to export"},
                                status_code=400)
        path, directory = _export_archive_file(it)
        return _attachment_response(
            "", f"dii-export-{name}.zip", "application/zip", path=path,
            background=BackgroundTask(shutil.rmtree, directory, True))


def _register_list_api(app: FastAPI, browse_mode: str, root: str) -> None:
    """服务端目录浏览（仅 server 模式启用；kind 切换数据源/结构文件过滤）。"""

    @app.get("/api/list", response_model=None)
    def api_list(path: str = "", kind: str = DATASET_KIND) -> dict:
        if browse_mode != "server":
            raise HTTPException(status_code=404,
                                detail="server browse disabled")
        if kind not in (DATASET_KIND, STRUCTURE_KIND):
            raise HTTPException(status_code=400,
                                detail=f"unsupported kind: {kind}")
        return _guard(lambda: _list_entries(path, kind, root))


def _list_entries(path: str, kind: str, root: str) -> dict:
    """目录列表：structure 只列结构后缀，dataset 只列 *.h5。"""
    suffixes = STRUCTURE_SUFFIXES if kind == STRUCTURE_KIND else None
    return list_directory(path, root=root, suffixes=suffixes)


def _register_pick_api(app: FastAPI, browse_mode: str) -> None:
    """原生目录/文件选择框（仅 picker 模式可用）。"""

    @app.post("/api/pick", response_model=None)
    async def pick(request: Request) -> Response:
        if browse_mode != "picker":
            return JSONResponse({"path": "", "error": SERVER_BROWSE_HINT},
                                status_code=400)
        body = await request.body()
        mode = _param(request, body, "mode", PICK_DIR)
        kind = _param(request, body, "kind", STRUCTURE_KIND)
        try:
            path = await run_in_threadpool(_picked_path, mode, kind)
        except (RuntimeError, ValueError, OSError) as e:
            return JSONResponse({"path": "", "error": str(e)}, status_code=400)
        return {"path": path}


def _picked_path(mode: str, kind: str) -> str:
    """按 mode 打开原生对话框（file → 文件；dir → 目录；其它报错）。"""
    if mode == PICK_FILE:
        return pick_file(kind)
    if mode == PICK_DIR:
        return pick_directory()
    raise ValueError(f"unsupported mode: {mode}")


def _param(request: Request, body: bytes, key: str, default: str) -> str:
    """表单体优先、其次查询参数的字符串参数（缺省用 default）。"""
    return _form_value(body, key) or request.query_params.get(key, default)


def _register_structure_select(app: FastAPI, state: Dict[str, Any],
                               root: str) -> None:
    """选择结构并记录拓扑/轨迹路径。"""

    @app.post("/api/structure/select", response_model=None)
    async def select_structure(request: Request) -> Response:
        body = await request.body()
        return await run_in_threadpool(
            _select_structure, state, root,
            _form_value(body, "topology"), _form_value(body, "trajectory"),
            _form_value(body, "type"))


def _register_structure_auto(app: FastAPI, state: Dict[str, Any],
                             root: str) -> None:
    """按 h5 的 run/ 记录自动载入结构（3D 页首次打开时前端尝试）。"""

    @app.post("/api/structure/auto", response_model=None)
    async def auto_structure(request: Request) -> Response:
        body = await request.body()
        return await run_in_threadpool(_auto_structure, state, root,
                                       _form_value(body, "type"))


def _register_structure_export(app: FastAPI, state: Dict[str, Any]) -> None:
    """结构级拓扑 mmCIF 与原始轨迹文件（按结构指纹做 immutable 缓存）。"""

    @app.get("/api/structure/topology", response_model=None)
    def api_structure_topology(request: Request, k: str = "", type: str = "",
                               idx: Optional[int] = None) -> Response:
        # type/idx/v 仅为旧 URL 兼容而接受，内容与 pair 无关
        accept_encoding = request.headers.get("accept-encoding", "").lower()
        return _topology_response(state, k, "gzip" in accept_encoding)

    @app.get("/api/structure/trajectory", response_model=None)
    def api_structure_trajectory(k: str = "") -> Response:
        structure = (_structure_by_key(state, k) if k
                     else _structure_or_400(state))
        if k and structure is None:
            raise HTTPException(status_code=409,
                                detail=STRUCTURE_CHANGED_DETAIL)
        return FileResponse(structure["trajectory"],
                            media_type="application/octet-stream",
                            headers=_structure_cache_headers(structure, k))

    @app.get("/api/structure/status", response_model=None)
    def api_structure_status(type: str = "") -> Response:
        return JSONResponse(_structure_status(state, type))


def _register_structure_interactions(app: FastAPI,
                                     state: Dict[str, Any]) -> None:
    """相互作用元信息（pair_label/pt_types/选择表达式）。"""

    @app.get("/api/structure/interactions", response_model=None)
    def api_structure_interactions(type: str = "",
                                   idx: int = 0) -> Response:
        return _interactions_response(state, type, idx)


def _register_run_api(app: FastAPI, state: Dict[str, Any]) -> None:
    """任务轮询、取消与日志下载接口。"""

    @app.get("/api/run/{job_id}", response_model=None)
    def api_run(job_id: str, since: str = "0") -> Dict[str, Any]:
        job = _job_or_404(state["jobs"], job_id)
        return _job_payload(job, _parse_since(since))

    @app.post("/api/run/{job_id}/cancel", response_model=None)
    def api_cancel(job_id: str) -> Response:
        return _cancel_response(state["jobs"], job_id)

    @app.get("/download/run-log/{job_id}", response_model=None)
    def download_run_log(job_id: str) -> Response:
        return _run_log_response(_job_or_404(state["jobs"], job_id))




def _select_structure(state: Dict[str, Any], root: str, topology: str,
                      trajectory: str, type_name: str = "") -> Response:
    """打开并记录结构；给定 type 时安装到其所属批次（否则沿用全局最近结构）。"""
    source = ""
    if type_name:
        try:
            h5_path, _ = _find_interaction(_source(state)[1], type_name)
        except HTTPException as error:
            return JSONResponse({"detail": error.detail},
                                status_code=error.status_code)
        source = _h5_source(state, h5_path)
    try:
        payload = _install_structure(state, _structure_path(root, topology),
                                     _structure_path(root, trajectory), source)
    except ValueError as error:
        return _structure_bad_request(error)
    return JSONResponse(payload)


def _structure_lock(state: Dict[str, Any]) -> "threading.RLock":
    """结构注册表锁（单测直接构造 state 时惰性补锁）。"""
    lock = state.get("structure_lock")
    if lock is None:
        lock = threading.RLock()
        state["structure_lock"] = lock
    return lock


def _batch_lock(state: Dict[str, Any]) -> "threading.RLock":
    """批次状态锁（单测直接构造 state 时惰性补锁）。"""
    lock = state.get("batch_lock")
    if lock is None:
        lock = threading.RLock()
        state["batch_lock"] = lock
    return lock


def _install_structure(state: Dict[str, Any], top_path: Path,
                       traj_path: Path, source: str = "") -> Dict[str, Any]:
    """打开结构并写入会话状态（source 非空时登记到该批次；版本号自增）。"""
    fingerprint = structure_fingerprint(str(top_path), str(traj_path))
    universe = load_universe(str(top_path), str(traj_path), fingerprint)
    with _structure_lock(state):
        sources = state.get("sources") or []
        effective_source = source
        if not effective_source and len(sources) == 1:
            effective_source = sources[0]["path"]
        structure = {
            "topology": str(top_path), "trajectory": str(traj_path),
            "key": fingerprint, "source": effective_source,
            "universe": universe, "n_atoms": int(universe.atoms.n_atoms),
            "n_frames": len(universe.trajectory),
            "has_box": universe.dimensions is not None,
            "lock": threading.Lock(),
        }
        state["structure_version"] = int(state.get("structure_version", 0)) + 1
        structure["version"] = state["structure_version"]
        state["structure"] = structure
        if effective_source:
            registry = state.setdefault("structures", OrderedDict())
            registry.pop(effective_source, None)
            registry[effective_source] = structure
            while len(registry) > STRUCTURE_REGISTRY_LIMIT:
                del registry[next(iter(registry))]
    return {"ok": True, "n_atoms": structure["n_atoms"],
            "n_frames": structure["n_frames"],
            "has_box": structure["has_box"],
            "structure_key": structure["key"],
            "structure_version": structure["version"]}


def _structure_bad_request(error: ValueError) -> JSONResponse:
    """结构路径/打开失败 → 400（select 与 auto 共用）。"""
    return JSONResponse({"detail": str(error)}, status_code=400)


def _auto_structure(state: Dict[str, Any], root: str,
                    name: str) -> Response:
    """按 h5 的 run/ 记录自动载入结构（无记录/文件缺失或变更 → 409）。"""
    h5_path, _ = _find_interaction(_source(state)[1], name)
    record = load_run_meta(h5_path)
    if record is None:
        return _no_run_meta_conflict()
    try:
        top_path, traj_path = _recorded_paths(root, record)
    except ValueError as error:
        return _structure_bad_request(error)
    conflict = _fingerprint_conflict(record, top_path, traj_path)
    if conflict:
        return conflict
    try:
        payload = _install_structure(state, top_path, traj_path,
                                     _h5_source(state, h5_path))
    except ValueError as error:
        return _structure_bad_request(error)
    return _auto_payload(payload, top_path, traj_path)


def _recorded_paths(root: str, record: RunRecord) -> Tuple[Path, Path]:
    """run/ 记录的拓扑/轨迹路径（同样受 root 限制）。"""
    return (_structure_path(root, record.meta.topology),
            _structure_path(root, record.meta.trajectory))


def _fingerprint_conflict(record: RunRecord, top_path: Path,
                          traj_path: Path) -> Optional[JSONResponse]:
    """记录文件缺失/大小不符 → 409 响应（一致为 None）。"""
    if not (top_path.is_file() and traj_path.is_file()):
        return _auto_conflict(AUTO_FILE_MISSING, AUTO_DETAIL_FILE_MISSING,
                              top_path, traj_path)
    if (_size_changed(top_path, record.topology_size)
            or _size_changed(traj_path, record.trajectory_size)):
        return _auto_conflict(AUTO_FILE_CHANGED, AUTO_DETAIL_FILE_CHANGED,
                              top_path, traj_path)
    return None


def _size_changed(path: Path, recorded: int) -> bool:
    """记录了大小时才比较（h5 未记录指纹时记为 -1，视为未记录）。"""
    if recorded <= 0:
        return False
    try:
        return path.stat().st_size != recorded
    except OSError:
        return True


def _auto_conflict(reason: str, detail: str, top_path: Path,
                   traj_path: Path) -> JSONResponse:
    """409：记录的结构不可用（返回路径供前端预填输入框）。"""
    return JSONResponse({"detail": detail, "reason": reason,
                         "topology": str(top_path),
                         "trajectory": str(traj_path)}, status_code=409)


def _no_run_meta_conflict() -> JSONResponse:
    """409：该 h5 没有 run/ 溯源组。"""
    return JSONResponse({"detail": AUTO_DETAIL_NO_RUN_META,
                         "reason": AUTO_NO_RUN_META}, status_code=409)


def _auto_payload(payload: Dict[str, Any], top_path: Path,
                  traj_path: Path) -> JSONResponse:
    """自动载入成功响应（附来源标记与记录路径）。"""
    return JSONResponse({**payload, "source": AUTO_SOURCE_RUN,
                         "topology": str(top_path),
                         "trajectory": str(traj_path)})


def _structure_path(root: str, path: str) -> Path:
    """拓扑/轨迹路径（非空，且在 root 之内）。"""
    if not path.strip():
        raise ValueError("structure path required")
    return confine(root, path)


def _structure_or_400(state: Dict[str, Any]) -> Dict[str, Any]:
    """已选择的结构状态（未选择 → 400）。"""
    structure = state.get("structure")
    if not structure:
        raise HTTPException(status_code=400, detail=STRUCTURE_NOT_SELECTED)
    return structure


def _structure_cache_headers(structure: Dict[str, Any],
                             key: str) -> Dict[str, str]:
    """结构级内容缓存头：请求 key 与当前结构指纹一致才 immutable。"""
    matched = bool(key) and key == structure.get("key", "")
    return {CACHE_CONTROL_HEADER:
            IMMUTABLE_CACHE_CONTROL if matched else SESSION_CACHE_CONTROL}


def _structure_status(state: Dict[str, Any], name: str) -> Dict[str, Any]:
    """服务端权威结构状态（按 type 所属批次）；type 缺失/未知不报错。"""
    h5_path = None
    structure = None
    if name:
        try:
            h5_path, _ = _find_interaction(_source(state)[1], name)
        except HTTPException:
            h5_path = None
        if h5_path:
            structure = _structure_for(state, h5_path)
    else:
        structure = state.get("structure")
    run_meta = _pair_run_meta(h5_path) if h5_path else None
    auto_attempt = False
    if h5_path:
        auto_attempt = _auto_attempt(structure, run_meta)
    return {
        "has_structure": structure is not None,
        "version": structure["version"] if structure else 0,
        "key": structure["key"] if structure else "",
        "topology": structure["topology"] if structure else "",
        "trajectory": structure["trajectory"] if structure else "",
        "n_frames": structure["n_frames"] if structure else 0,
        "auto_attempt": auto_attempt,
        "record_topology": run_meta.get("topology", "") if run_meta else "",
        "record_trajectory": (run_meta.get("trajectory", "")
                              if run_meta else ""),
    }


def _locked_topology(structure: Dict[str, Any], want_gzip: bool) -> bytes:
    """加锁取结构级拓扑字节（gzip 或原文；首次生成后按 Universe 缓存）。"""
    universe = structure["universe"]
    with structure["lock"]:
        return (cached_cif_gzip(universe) if want_gzip
                else cached_cif(universe).encode("utf-8"))


def _alignment_failure(structure: Dict[str, Any], interaction: Interaction,
                       idx: Optional[int] = None) -> Optional[JSONResponse]:
    """h5 与结构不一致时的 400 响应（一致为 None）；idx 给定时只查该 pair。"""
    errors = (alignment_errors(structure["universe"], interaction, idx)
              if idx is not None
              else alignment_errors(structure["universe"], interaction))
    if not errors:
        return None
    return JSONResponse({"detail": errors[0], "errors": errors},
                        status_code=400)


def _topology_response(state: Dict[str, Any], key: str,
                       want_gzip: bool) -> Response:
    """结构级拓扑 mmCIF；按 key 服务任意已注册结构，无 key 用最近结构。"""
    structure = (_structure_by_key(state, key) if key
                 else _structure_or_400(state))
    if key and structure is None:
        raise HTTPException(status_code=409, detail=STRUCTURE_CHANGED_DETAIL)
    headers = _structure_cache_headers(structure, key)
    if want_gzip:
        # Starlette 在 content-encoding 已设置时直接透传、不追加 Vary；
        # 未压缩分支由 GZipMiddleware 自动追加 Vary，故这里只给 gzip 分支加。
        headers["Vary"] = "Accept-Encoding"
        headers["Content-Encoding"] = "gzip"
    return Response(_locked_topology(structure, want_gzip),
                    media_type="chemical/x-cif", headers=headers)


def _interactions_response(state: Dict[str, Any], name: str,
                           idx: int) -> Response:
    """该对 payload（h5 与结构不一致 → 400 含 errors 列表）。"""
    h5_path, interaction = _find_interaction(_source(state)[1], name)
    if not 0 <= idx < interaction.n_pairs:
        raise HTTPException(status_code=404,
                            detail=f"pair index out of range: {idx}")
    structure = _structure_for(state, h5_path)
    if structure is None:
        raise HTTPException(status_code=400, detail=STRUCTURE_NOT_SELECTED)
    failure = _alignment_failure(structure, interaction)
    if failure:
        return failure
    return JSONResponse(_interactions_payload(structure, interaction, idx))


def _interactions_payload(structure: Dict[str, Any], interaction: Interaction,
                          idx: int) -> Dict[str, Any]:
    """该对的标签/帧数/存在性/键型/选择表达式/原子数。"""
    return {
        "pair_label": get_exporter(interaction).get_pair_label(interaction,
                                                               idx),
        "n_frames": structure["n_frames"],
        "existence": [int(value) for value in interaction.existence[idx]],
        "pt_types": pair_types(interaction, idx),
        "residues": interaction_expressions(
            interaction, idx, structure["universe"])["residues"],
        "n_atoms": structure["n_atoms"],
    }


SORT_FIELDS = ("occupancy", "label", "index")


def _parse_sort(sort_by: str, sort_dir: str) -> Tuple[str, str]:
    """排序字段白名单 + 方向归一（非法值回退 occupancy desc）。"""
    field = sort_by if sort_by in SORT_FIELDS else "occupancy"
    return field, ("asc" if sort_dir == "asc" else "desc")


def _clamp_occupancy(value: float) -> float:
    """把占有率下限限制在 [0, 1]；非有限值回落 0。"""
    if not math.isfinite(value):
        return 0.0
    return min(max(value, 0.0), 1.0)


def _parse_occupancy(raw: str) -> float:
    """解析占有率下限：空/非法值回落 0，并限制在 [0, 1]。"""
    try:
        return _clamp_occupancy(float(raw))
    except (TypeError, ValueError):
        return 0.0


def _pair_view(raw: str) -> str:
    """单对页视图白名单：curves / 3d；其它值回落 curves（页面不 422）。"""
    return raw if raw in PAIR_VIEWS else PAIR_VIEW_CURVES


def _structure_redirect(name: str, idx: int,
                        frame: Optional[int]) -> RedirectResponse:
    """旧 3D 独立页跳到单对页 3D 视图；调用方给了帧号则原样保留。"""
    url = f"/pair/{quote(name, safe='')}/{idx}?view={PAIR_VIEW_3D}"
    if frame is not None:
        url += f"&frame={frame}"
    return RedirectResponse(url, status_code=302)


def _clamp_frame(frame: int, n_frames: int) -> int:
    """把请求帧号钳制到 [0, n_frames-1]；无帧时恒为 0。"""
    if n_frames <= 0:
        return 0
    return min(max(frame, 0), n_frames - 1)


def _guard(call: Callable[[], Dict[str, Any]]) -> Dict[str, Any]:
    """把越界/未知类型等 ValueError 转为 404（JSON 接口统一出口）。"""
    try:
        return call()
    except ValueError as e:
        raise HTTPException(status_code=404, detail=str(e))


def _form_value(body: bytes, key: str) -> str:
    """解析 URL-encoded 表单体的单值字段（缺失/解码失败返回空串）。"""
    try:
        values = parse_qs(body.decode("utf-8"))
    except UnicodeDecodeError:
        return ""
    return values.get(key, [""])[0]


def _batch_key(path: str) -> str:
    """批次键：绝对解析路径（同一路径的不同写法视为同一批次）。"""
    return str(Path(path).expanduser().resolve())


def _h5_source(state: Dict[str, Any], h5_path: str) -> str:
    """h5 所属批次：多批次命中优先已有结构的批次，否则按批次顺序取首个。"""
    target = os.path.realpath(os.path.abspath(h5_path))
    with _structure_lock(state):
        registry = state.get("structures") or {}
        with _batch_lock(state):
            matches = []
            for source in state.get("sources") or []:
                key = source["path"]
                if any(os.path.realpath(os.path.abspath(entry[1])) == target
                       for entry in state.get("batch_items", {}).get(key, [])):
                    matches.append(key)
        if not matches:
            return _batch_key(os.path.dirname(os.path.abspath(h5_path)))
        preferred = [key for key in matches if key in registry]
        if preferred:
            order = {key: index for index, key in enumerate(registry)}

            def recency(key: str) -> Any:
                version = registry[key].get("version")
                return (0, version) if version is not None else (-1, order[key])
            return max(preferred, key=recency)
        return matches[0]


def _structure_for(state: Dict[str, Any],
                   h5_path: str) -> Optional[Dict[str, Any]]:
    """该 h5 所属批次的结构；legacy 全局结构仅在其来源属于该批次时可回退。"""
    if not h5_path:
        return None
    with _structure_lock(state):
        source_key = _h5_source(state, h5_path)
        registry = state.get("structures") or {}
        found = registry.get(source_key)
        if found is not None:
            if hasattr(registry, "move_to_end"):
                registry.move_to_end(source_key)
            return found
        legacy = state.get("structure")
        if legacy is None:
            return None
        legacy_source = str(legacy.get("source", ""))
        if legacy_source:
            return legacy if legacy_source == source_key else None
        sources = state.get("sources") or []
        if len(sources) == 1 and sources[0]["path"] == source_key:
            return legacy
        return None


def _structure_by_key(state: Dict[str, Any],
                      key: str) -> Optional[Dict[str, Any]]:
    """跨所有批次按指纹查找结构；命中时更新 LRU 顺序。"""
    if not key:
        return None
    with _structure_lock(state):
        registry = state.get("structures") or {}
        for source, structure in list(registry.items()):
            if structure.get("key") == key:
                if hasattr(registry, "move_to_end"):
                    registry.move_to_end(source)
                return structure
        legacy = state.get("structure")
        if legacy is not None and legacy.get("key") == key:
            return legacy
        return None


def _add_batch(state: Dict[str, Any], path: str,
               items: List[Tuple[str, str, Interaction]]) -> None:
    """按路径追加/原位替换一个批次，并重建合并 items（批次锁内）。"""
    with _batch_lock(state):
        key = _batch_key(path)
        if key not in state["batch_items"]:
            state["sources"].append({"path": key, "name": Path(key).name})
        state["batch_items"][key] = items
        state["items"] = _merge_sources(state)


def _merge_sources(state: Dict[str, Any]) -> List[Tuple[str, str, Interaction]]:
    """按批次顺序合并当前全部批次的 items（跨批次重名自动去重）。"""
    with _batch_lock(state):
        return merge_batches([state["batch_items"][source["path"]]
                              for source in state["sources"]])


def _remove_batch(state: Dict[str, Any], path: str) -> RedirectResponse:
    """移除一个批次并跳回总览；未载入的路径带回提示。"""
    key = _batch_key(path)
    with _batch_lock(state):
        if key not in state["batch_items"]:
            return _select_error(f"batch not loaded: {path}")
        del state["batch_items"][key]
        state["sources"] = [source for source in state["sources"]
                            if source["path"] != key]
        state["items"] = _merge_sources(state)
    with _structure_lock(state):
        _forget_structure(state, key)
    return RedirectResponse("/", status_code=303)


def _clear_batches(state: Dict[str, Any]) -> RedirectResponse:
    """清空全部批次并跳回总览（结构 registry 与 legacy 一并释放）。"""
    with _batch_lock(state):
        state["sources"] = []
        state["batch_items"] = {}
        state["items"] = []
    with _structure_lock(state):
        state["structures"] = OrderedDict()
        state["structure"] = None
    return RedirectResponse("/", status_code=303)


def _select(state: Dict[str, Any], path: str, root: str = "") -> RedirectResponse:
    """追加一个数据源批次并跳回总览；同路径重选替换该批次。"""
    if not path.strip():
        return _select_error("no path provided")
    try:
        target = _select_target(path, root)
    except ValueError as e:
        return _select_error(str(e))
    try:
        items = parse_datasource(str(target))
    except ValueError as e:
        return _select_error(str(e))
    if not items:
        return _select_error(f"no usable .h5 found: {path}")
    batch_key = _batch_key(str(target))
    with _structure_lock(state):
        with _batch_lock(state):
            replacing = batch_key in state["batch_items"]
            if replacing:
                _forget_structure(state, batch_key)
            _add_batch(state, str(target), items)
    add_recent(path)
    loaded = len({h5 for _, h5, _ in items})
    return _loaded_redirect(_source_files(str(target)), loaded)


def _reload_batch(state: Dict[str, Any], path: str,
                  root: str = "") -> RedirectResponse:
    """重新解析已载入批次（替换 items，并丢弃该批次旧结构）。"""
    if not path.strip():
        return _select_error("no path provided")
    try:
        target = _select_target(path, root)
    except ValueError as e:
        return _select_error(str(e))
    batch_key = _batch_key(str(target))
    if batch_key not in state["batch_items"]:
        return _select_error(f"batch not loaded: {path}")
    try:
        items = parse_datasource(str(target))
    except ValueError as e:
        return _select_error(str(e))
    if not items:
        return _select_error(f"no usable .h5 found: {path}")
    with _structure_lock(state):
        with _batch_lock(state):
            _forget_structure(state, batch_key)
            _add_batch(state, str(target), items)
    loaded = len({h5 for _, h5, _ in items})
    return _loaded_redirect(_source_files(str(target)), loaded)


def _forget_structure(state: Dict[str, Any], batch_key: str) -> None:
    """丢弃某批次结构；source 为空或指向该批次的 legacy 一并清理。"""
    with _structure_lock(state):
        registry = state.get("structures") or {}
        registry.pop(batch_key, None)
        legacy = state.get("structure")
        if legacy is None:
            return
        source = legacy.get("source")
        if not source:
            state["structure"] = None
        elif source == batch_key:
            values = list(registry.values())
            state["structure"] = values[-1] if values else None


def _select_target(path: str, root: str) -> Path:
    """校验数据源路径：必须在 root 内，且为目录或 *.h5 文件。"""
    target = confine(root, path)
    if not _selectable(target):
        raise ValueError(UNSUPPORTED_PATH)
    return target


def _selectable(target: Path) -> bool:
    """判断目标是否为可载入的数据源（目录或 *.h5 文件）。"""
    return target.is_dir() or (target.is_file()
                               and target.suffix.lower() == H5_SUFFIX)


def _select_error(message: str) -> RedirectResponse:
    """选择失败时跳回总览并带回错误提示。"""
    return RedirectResponse(f"/?error={quote(message)}", status_code=303)


def _loaded_redirect(expected: int, loaded: int) -> RedirectResponse:
    """载入成功后的跳转；有文件被跳过时带上告警。"""
    skipped = max(0, expected - loaded)
    if skipped:
        message = quote(f"{skipped} file(s) skipped (unreadable or empty)")
        return RedirectResponse(f"/?warn={message}", status_code=303)
    return RedirectResponse("/", status_code=303)


def _source_files(path: str) -> int:
    """数据源中 h5 文件数（单文件 1、目录计数、不存在 0）。"""
    source = Path(path).expanduser()
    if source.is_file():
        return 1
    if source.is_dir():
        return len(list(source.glob("*.h5")))
    return 0


def _source(state: Dict[str, Any]
            ) -> Tuple[str, List[Tuple[str, str, Interaction]]]:
    """当前数据源的组合标签与合并 items；未载入时为 ("", [])。"""
    with _batch_lock(state):
        sources = state.get("sources") or []
        if not sources:
            return "", []
        paths = [source["path"] for source in sources]
        return ((paths[0] if len(paths) == 1 else " + ".join(paths)),
                state["items"])


def _batch_chunks(
        state: Dict[str, Any]
) -> List[Tuple[Dict[str, Any], List[Tuple[str, str, Interaction]]]]:
    """按批次切分合并 items（merge_batches 保持批次顺序与条数）。"""
    with _batch_lock(state):
        merged = state.get("items") or []
        chunks: List[Tuple[Dict[str, Any], List[Tuple[str, str, Interaction]]]] = []
        offset = 0
        for source in state.get("sources") or []:
            size = len(state.get("batch_items", {}).get(source["path"], []))
            chunks.append((source, merged[offset:offset + size]))
            offset += size
        return chunks


def _type_entry(name: str, interaction: Interaction) -> Dict[str, Any]:
    """侧栏类型条目：唯一链接名、基础类型名与对数。"""
    return {"name": name, "base": interaction.interaction_type,
            "n_pairs": interaction.n_pairs}


def _batch_summaries(state: Dict[str, Any]) -> List[Dict[str, Any]]:
    """导航用批次摘要：路径、名称、类型条数与类型明细。"""
    return [{"path": source["path"], "name": source["name"],
             "n_types": len(chunk),
             "types": [_type_entry(name, it) for name, _, it in chunk]}
            for source, chunk in _batch_chunks(state)]


def _batch_groups(state: Dict[str, Any]) -> List[Dict[str, Any]]:
    """总览分组：每个批次一张区块，卡片取该批次的合并 items。"""
    return [{"path": source["path"], "name": source["name"],
             "n_types": len(chunk), "cards": overview(chunk)}
            for source, chunk in _batch_chunks(state)]


def _nav_source(path: str, items: List[Tuple[str, str, Interaction]],
                active_type: str = "",
                batches: Sequence[Dict[str, Any]] = ()) -> Dict[str, Any]:
    """导航上下文（侧栏类型列表、批次与当前激活类型）。"""
    return {"types": type_summary(items), "batches": list(batches),
            "active_type": active_type}


def _nav(state: Dict[str, Any], active_type: str = "") -> Dict[str, Any]:
    """按当前状态生成导航上下文。"""
    path, items = _source(state)
    return _nav_source(path, items, active_type, _batch_summaries(state))


def _page_nav(state: Dict[str, Any], active_type: str = "") -> Dict[str, Any]:
    """页面上下文 = 导航上下文 + 外壳弹窗所需（浏览方式与最近数据源）。"""
    return {**_nav(state, active_type),
            "browse_mode": state.get("browse_mode", "picker"),
            "root": state.get("root", ""),
            "recent": load_recent()}


def _find_interaction(items: Any, name: str) -> Tuple[str, Interaction]:
    """在 items 中按显示名查找 (h5 路径, Interaction)；未知 → 404。"""
    for tname, h5_path, it in items:
        if tname == name:
            return h5_path, it
    raise HTTPException(status_code=404, detail=f"interaction type not loaded: '{name}'")


def _render_index(request: Request, state: Dict[str, Any], error: str,
                  warn: str, browse_mode: str) -> HTMLResponse:
    """总览页：按数据集分组的类型卡片；无数据时只展示两个入口。"""
    path, items = _source(state)
    return TEMPLATES.TemplateResponse(request, "index.html", {
        "title": "overview",
        "groups": _batch_groups(state), "recent": load_recent(),
        "error": error, "warning": warn, "browse_mode": browse_mode,
        **_nav_source(path, items, batches=_batch_summaries(state)),
    })


def _aggregate_cached(h5_path: str, interaction: Interaction, search: str,
                      sort_by: str, sort_dir: str, page: int,
                      min_occupancy: float) -> Dict[str, Any]:
    """聚合表页缓存；键含 h5 mtime 与全部影响输出的参数。"""
    key = (h5_path, _mtime_key(h5_path), search, sort_by, sort_dir, page,
           min_occupancy)
    cached = _cache_get(_AGGREGATE_CACHE, key)
    if cached is not None:
        return cached
    table = aggregate_table(interaction, search, sort_by, sort_dir, page,
                            min_occupancy)
    _cache_put(_AGGREGATE_CACHE, key, table)
    return table


def _render_type(request: Request, state: Dict[str, Any], name: str, search: str,
                 min_occupancy: float, sort_by: str, sort_dir: str,
                 page: int, frame: int,
                 rows_limit: int = MATRIX_ROWS_DEFAULT) -> HTMLResponse:
    """类型页：元数据 + 分布 + pairs × frames 矩阵 + 帧检查器 + 聚合表。"""
    items = _source(state)[1]
    h5_path, it = _find_interaction(items, name)
    clamped = _clamp_occupancy(min_occupancy)
    table = _attach_display_cells(
        _aggregate_cached(h5_path, it, search, sort_by, sort_dir, page,
                          clamped))
    meta = interaction_meta(it, h5_path)
    return TEMPLATES.TemplateResponse(request, "type.html", {
        "title": name, "type": name, "search": search,
        "min_occupancy": clamped,
        "sort_by": sort_by, "sort_dir": sort_dir,
        "n_pairs": it.n_pairs, "n_frames": it.n_frames,
        "frame": _clamp_frame(frame, it.n_frames),
        "meta": meta,
        "stats": metric_stats(it), "string_stats": string_stats(it),
        "activity": frame_activity(it), "table": table,
        "rows_limit": rows_limit,
        "table_rows_limit": ROWS_DEFAULT_LIMIT,
        "rows_offset": (table["page"] - 1) * TABLE_PAGE_SIZE,
        **_type_hotspot_context(state, name, h5_path, it),
        **_page_nav(state, name),
    })


def _type_hotspot_context(state: Dict[str, Any], name: str, h5_path: str,
                          interaction: Interaction) -> Dict[str, Any]:
    """类型页热点面板上下文（该类型的全部残基，按 occupancy 降序）。"""
    rows = residue_hotspots([(name, h5_path, interaction)], type_filter=name)
    return {"hotspots_top": rows,
            "hotspot_segments": hotspot_segments(rows)}


def _render_hotspots(request: Request, state: Dict[str, Any], ds: str,
                     type_name: str, search: str, sort_by: str,
                     sort_dir: str, include_water: bool) -> HTMLResponse:
    """热点页：指定数据集的残基表；未指定且多数据集时渲染选择列表。"""
    source = _hotspot_dataset(state, ds)
    if source is None:
        return TEMPLATES.TemplateResponse(
            request, "hotspots.html", _hotspot_choice_context(state))
    context = _hotspot_context(state, source, type_name, search, sort_by,
                               sort_dir, include_water)
    return TEMPLATES.TemplateResponse(request, "hotspots.html", context)


def _hotspot_choice_context(state: Dict[str, Any]) -> Dict[str, Any]:
    """数据集选择视图上下文（未指定 ds 且无/多数据集）。"""
    return {"title": "hot spots", "dataset": None, "type": "", "rows": [],
            "total": 0, "include_water": False,
            "sort_by": HOTSPOT_DEFAULT_SORT, "sort_dir": SORT_DESC,
            "search": "", **_page_nav(state)}


def _hotspot_context(state: Dict[str, Any], source: Dict[str, Any],
                     type_name: str, search: str, sort_by: str,
                     sort_dir: str, include_water: bool) -> Dict[str, Any]:
    """热点页上下文：聚合 → 类型/搜索过滤 → 排序 → 按上限截断。"""
    field, direction = _parse_hotspot_sort(sort_by, sort_dir)
    rows = _hotspot_rows(state, source, type_name, search, field, direction,
                         include_water)
    return {"title": "hot spots",
            "dataset": {"path": source["path"], "name": source["name"]},
            "type": type_name, "rows": rows, "total": len(rows),
            "segments": hotspot_segments(rows),
            "type_links": _hotspot_type_links(state, source),
            "include_water": include_water, "sort_by": field,
            "sort_dir": direction, "search": search,
            **_page_nav(state, type_name)}


def _hotspot_type_links(state: Dict[str, Any],
                        source: Dict[str, Any]) -> Dict[str, str]:
    """该批次 raw interaction_type → 合并 items 显示名；歧义类型不映射。"""
    chunk = next((chunk for batch, chunk in _batch_chunks(state)
                  if batch["path"] == source["path"]), [])
    names: Dict[str, Optional[str]] = {}
    for name, _, interaction in chunk:
        raw = interaction.interaction_type
        names[raw] = None if raw in names else name
    return {raw: name for raw, name in names.items() if name is not None}


def _hotspot_dataset(state: Dict[str, Any],
                     ds: str) -> Optional[Dict[str, Any]]:
    """热点目标数据集：显式 ds 必须已载入（否则 404），缺省时单数据集自动选中。"""
    sources = state.get("sources") or []
    if not ds:
        return sources[0] if len(sources) == 1 else None
    for source in sources:
        if source["path"] == ds:
            return source
    raise HTTPException(status_code=404, detail=f"dataset not loaded: {ds}")


def _hotspot_rows(state: Dict[str, Any], source: Dict[str, Any],
                  type_name: str, search: str, sort_by: str, sort_dir: str,
                  include_water: bool) -> List[Dict[str, Any]]:
    """某数据集的残基热点行（已按类型/搜索过滤并排序）。"""
    items = state["batch_items"][source["path"]]
    mtimes = tuple(_mtime_key(path) for _, path, _ in items)
    key = (source["path"], mtimes, type_name, search, sort_by, sort_dir,
           include_water)
    cached = _cache_get(_HOTSPOT_CACHE, key)
    if cached is not None:
        return cached
    rows = residue_hotspots(
        items, _hotspot_type_filter(state, source, type_name), include_water)
    rows = _sort_hotspot_rows(_filter_hotspot_rows(rows, search),
                              sort_by, sort_dir)
    _cache_put(_HOTSPOT_CACHE, key, rows)
    return rows


def _hotspot_type_filter(state: Dict[str, Any], source: Dict[str, Any],
                         type_name: str) -> Optional[str]:
    """热点聚合的批内类型名；显示名必须属于该数据集（否则 404）。"""
    if not type_name:
        return None
    items = state["batch_items"][source["path"]]
    for name, h5_path, global_item in state.get("items") or []:
        if name != type_name:
            continue
        for local_name, local_path, local_item in items:
            if (local_path == h5_path and
                    local_item.interaction_type ==
                    global_item.interaction_type):
                return local_name
    raise HTTPException(
        status_code=404,
        detail=f"interaction type not loaded: '{type_name}'")


def _filter_hotspot_rows(rows: List[Dict[str, Any]],
                         search: str) -> List[Dict[str, Any]]:
    """按残基标签子串过滤（大小写不敏感）。"""
    needle = search.strip().lower()
    if not needle:
        return rows
    return [row for row in rows if needle in row["label"].lower()]


def _sort_hotspot_rows(rows: List[Dict[str, Any]], sort_by: str,
                       sort_dir: str) -> List[Dict[str, Any]]:
    """按白名单字段排序（稳定；同键保持纯函数层的默认顺序）。"""
    return sorted(rows, key=_hotspot_sort_key(sort_by),
                  reverse=sort_dir == SORT_DESC)


def _hotspot_sort_key(sort_by: str) -> Callable[[Dict[str, Any]], Any]:
    """热点排序键：residue 按 (名称, 编号)，其余按数值字段。"""
    if sort_by == "residue":
        return lambda row: (row["residue_name"], row["residue_id"])
    if sort_by == "pairs":
        return lambda row: row["n_pairs"]
    if sort_by == "partners":
        return lambda row: row["n_partners"]
    return lambda row: row["occupancy"]


def _parse_hotspot_sort(sort_by: str, sort_dir: str) -> Tuple[str, str]:
    """热点排序字段白名单 + 方向（residue 默认升序，数值字段默认降序）。"""
    field = sort_by if sort_by in HOTSPOT_SORT_FIELDS else HOTSPOT_DEFAULT_SORT
    if sort_dir in (SORT_ASC, SORT_DESC):
        return field, sort_dir
    return field, SORT_ASC if field == "residue" else SORT_DESC


def _flag_enabled(raw: str) -> bool:
    """复选框/标志参数：空串与 '0' 视为关闭。"""
    return raw.strip().lower() in HOTSPOT_FLAG_VALUES


def _hotspots_download(state: Dict[str, Any], ds: str, type_name: str,
                       search: str, sort_by: str, sort_dir: str,
                       include_water: bool) -> Response:
    """热点 CSV：全部匹配行。"""
    source = _hotspot_dataset(state, ds)
    if source is None:
        raise HTTPException(status_code=404, detail=HOTSPOT_DATASET_REQUIRED)
    field, direction = _parse_hotspot_sort(sort_by, sort_dir)
    rows = _hotspot_rows(state, source, type_name, search, field, direction,
                         include_water)
    return _attachment_response(_hotspot_csv(rows),
                                f"hotspots-{source['name']}.csv", "text/csv")


def _hotspot_csv(rows: List[Dict[str, Any]]) -> str:
    """残基热点行 → CSV 文本（表头固定，types 为 name:占比 分号拼接）。"""
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow([csv_safe_cell(value) for value in HOTSPOT_CSV_COLUMNS])
    for row in rows:
        writer.writerow([
            csv_safe_cell(row["label"]), row["occupancy"],
            row["frames_active"], row["n_pairs"], row["n_partners"],
            row["n_types"], csv_safe_cell(_hotspot_types_text(row["types"]))])
    return buffer.getvalue()


def _hotspot_types_text(types: List[Dict[str, Any]]) -> str:
    """类型明细文本：name:占比（分号分隔）。"""
    return ";".join(f"{entry['type']}:{entry['occupancy']:.3f}"
                    for entry in types)


def _pair_pt_types(interaction: Interaction, idx: int) -> List[str]:
    """该对逐帧 π-堆积类型；缺失或长度不等于帧数 → 空列表。"""
    types = pair_types(interaction, idx)
    return types if len(types) == interaction.n_frames else []


def _pair_topology(structure: Optional[Dict[str, Any]],
                   interaction: Interaction) -> Dict[str, Any]:
    """3D 结构状态：是否已选、原子数、帧数（无结构时帧数回落到 h5 帧数）。"""
    return {"has_structure": structure is not None,
            "n_atoms": structure["n_atoms"] if structure else 0,
            "n_frames": structure["n_frames"] if structure
            else interaction.n_frames}


def _pair_payload(state: Dict[str, Any], name: str,
                  idx: int) -> Dict[str, Any]:
    """单对完整数据（页面与 /api/pair 同源）：图/摘要/分组/帧/结构信息。"""
    h5_path, it = _find_interaction(_source(state)[1], name)
    if not 0 <= idx < it.n_pairs:
        raise HTTPException(status_code=404,
                            detail=f"pair index out of range: {idx}")
    data = pair_drilldown(it, idx)
    structure = _structure_for(state, h5_path)
    universe = structure["universe"] if structure else None
    run_meta = _pair_run_meta(h5_path)
    mismatch = bool(universe is not None) and (
        _structure_mismatch(structure, run_meta, it.n_frames)
        or bool(alignment_errors(universe, it, idx)))
    return {
        "pair_label": data["pair_label"], "idx": idx,
        "n_pairs": it.n_pairs, "n_frames": it.n_frames,
        "flags": sorted(it.flags),
        "existence": [int(value) for value in it.existence[idx]],
        "pt_types": _pair_pt_types(it, idx),
        # 结构不匹配时禁用 chain/resi 选择器（indices 仍保留，避免拿错原子）
        "groups": interaction_expressions(
            it, idx, None if mismatch else universe)["residues"],
        "summary": pair_summary(it, idx), "figure": fig_pair(data),
        "topology": _pair_topology(structure, it),
        "meta": data["groups"], "downsampled": data["downsampled"],
        "structure_mismatch": mismatch,
        "structure_context": _structure_context(
            structure, it, idx, run_meta, mismatch),
    }


def _pair_api_body(payload: Dict[str, Any]) -> Dict[str, Any]:
    """/api/pair 输出：页面 payload 的稳定子集（去掉模板专用对象）。"""
    return {key: payload[key] for key in PAIR_API_KEYS}


def _pair_page_context(state: Dict[str, Any], name: str, idx: int,
                       frame: int = 0, browse_mode: str = "picker",
                       view: str = PAIR_VIEW_CURVES) -> Dict[str, Any]:
    """整页与 /panels 共用的渲染上下文（同一 payload → HTML 逐字一致）。"""
    path, items = _source(state)
    payload = _pair_payload(state, name, idx)
    context: Dict[str, Any] = {
        "title": payload["pair_label"], "type": name, "idx": idx,
        "n_pairs": payload["n_pairs"], "n_frames": payload["n_frames"],
        "pair_label": payload["pair_label"], "meta": payload["meta"],
        "groups": payload["groups"],
        "structure_mismatch": payload["structure_mismatch"],
        "summary": payload["summary"],
        "downsampled": payload["downsampled"],
        "flags": payload["flags"], "figure": payload["figure"],
        "view": _pair_view(view),
        "frame": _clamp_frame(frame, payload["n_frames"]),
        "browse_mode": browse_mode, "root": state.get("root", ""),
        "recent": load_recent(),
        **_nav_source(path, items, name, _batch_summaries(state)),
    }
    context.update(payload["structure_context"])
    context["frame"] = _clamp_frame(context["frame"], context["n_frames"])
    return context


PAIR_PANEL_TEMPLATES = (("head", "_pair_head.html"),
                        ("summary", "_pair_summary.html"),
                        ("groups", "_pair_groups.html"))


def _pair_panels(state: Dict[str, Any], name: str, idx: int,
                 frame: int = 0) -> Dict[str, Any]:
    """页内切 pair 所需的三段 HTML（与整页 include 同一上下文渲染）。"""
    context = _pair_page_context(state, name, idx, frame=frame)
    panels = {key: TEMPLATES.get_template(template).render(context)
              for key, template in PAIR_PANEL_TEMPLATES}
    return {
        "idx": context["idx"], "n_pairs": context["n_pairs"], **panels,
        # 与 /api/pair 同一份 payload（context 里已含），前端一次请求即可更新 3D
        "data": {
            "groups": context["groups"],
            "existence": context["existence"],
            "pt_types": context["pt_types"],
            "n_frames": context["n_frames"],
            "pair_label": context["pair_label"],
            "structure_mismatch": context["structure_mismatch"],
            "figure": context["figure"],
        },
    }


def _render_pair(request: Request, state: Dict[str, Any], name: str,
                 idx: int, view: str = PAIR_VIEW_CURVES, frame: int = 0,
                 browse_mode: str = "picker") -> HTMLResponse:
    """下钻单页：3D 结构 + 基团元信息 + 对齐曲线 + 逐帧明细。

    view 仅为旧链接兼容而接受（不再参与渲染选择）；3D 上下文始终提供。
    """
    context = _pair_page_context(state, name, idx, frame, browse_mode, view)
    response = TEMPLATES.TemplateResponse(request, "pair.html", context)
    # 单页始终内嵌 Mol* viewer：CSP 必须放行 new Function 与 WASM 的 data: URL
    response.headers["Content-Security-Policy"] = STRUCTURE_CSP
    return response


def _get_interaction(state: Dict[str, Any], name: str) -> Interaction:
    """按类型名取当前数据源的 Interaction；未知类型 → 404。"""
    return _find_interaction(_source(state)[1], name)[1]


def _structure_mismatch(structure: Optional[Dict[str, Any]],
                        run_meta: Optional[Dict[str, str]],
                        n_frames: Optional[int] = None) -> bool:
    """结构与 h5 记录/帧数是否不一致（无结构 → True，无记录 → False）。"""
    if structure is None:
        return True
    if n_frames is not None and int(structure.get("n_frames", n_frames)) != int(n_frames):
        return True
    if run_meta is None:
        return False
    current = [structure.get(key, "") for key in ("topology", "trajectory")]
    recorded = [run_meta.get(key, "") for key in ("topology", "trajectory")]
    if any(_canonical_path(a) != _canonical_path(b)
           for a, b in zip(current, recorded)):
        return True
    current_key = str(structure.get("key", ""))
    if not current_key:
        return False
    recorded = [_canonical_path(path) for path in recorded]
    recorded_key = structure_fingerprint(recorded[0], recorded[1])
    if not recorded_key:
        return True
    return current_key != recorded_key


def _canonical_path(path: str) -> str:
    """路径归一（abspath + realpath，兼容符号链接与相对写法差异）。"""
    return os.path.realpath(os.path.abspath(path))


def _auto_attempt(structure: Optional[Dict[str, Any]],
                  run_meta: Optional[Dict[str, str]]) -> bool:
    """3D 页是否需要自动载入（有记录且与当前结构不一致）。"""
    return run_meta is not None and _structure_mismatch(structure, run_meta)


def _structure_context(structure: Optional[Dict[str, Any]],
                       interaction: Interaction, idx: int,
                       run_meta: Optional[Dict[str, Any]] = None,
                       mismatch: bool = False) -> Dict[str, Any]:
    """3D 上下文（使用 pair 已解析的同一份结构快照）。"""
    topology = structure["topology"] if structure else ""
    trajectory = structure["trajectory"] if structure else ""
    return {
        "n_frames": (structure["n_frames"]
                     if structure and not mismatch else interaction.n_frames),
        "has_structure": structure is not None,
        "pair_label": get_exporter(interaction).get_pair_label(interaction,
                                                              idx),
        "existence": [int(value) for value in interaction.existence[idx]],
        "pt_types": pair_types(interaction, idx),
        "topology": topology,
        "trajectory": trajectory,
        "topology_name": os.path.basename(topology),
        "trajectory_name": os.path.basename(trajectory),
        "n_atoms": structure["n_atoms"] if structure else 0,
        "structure_version": structure["version"] if structure else 0,
        "structure_key": structure["key"] if structure else "",
        "run_meta": run_meta,
        "auto_attempt": _auto_attempt(structure, run_meta),
    }


def _pair_run_meta(h5_path: str) -> Optional[Dict[str, Any]]:
    """当前 pair 所属 h5 的 run/ 元信息（3D 页只投影既有契约字段）。"""
    meta = run_meta(h5_path)
    if meta is None:
        return None
    return {key: meta[key] for key in PAIR_RUN_KEYS}


def _render_run(request: Request, state: Dict[str, Any], browse_mode: str,
                root: str, error: str, job_id: str = "") -> HTMLResponse:
    """计算发起页：参数表单（可由历史 job 预填）+ 最近任务。"""
    form, note = _run_prefill(state, job_id)
    return TEMPLATES.TemplateResponse(request, "run.html", {
        "title": "new calculation",
        "browse_mode": browse_mode,
        "root": root,
        "ffs": list(FORCE_FIELDS),
        "strategies": list(STRATEGIES),
        "pairings": list(PAIRINGS),
        "interactions": list(INTERACTIONS),
        "form": form,
        "prefill_note": note,
        "error": error,
        "recent_jobs": _recent_jobs(state["jobs"]),
        **_page_nav(state),
    })


def _run_prefill(state: Dict[str, Any],
                 job_id: str) -> Tuple[Dict[str, Any], str]:
    """按历史 job 生成表单初值；未知 job 返回空表单 + note。"""
    if not job_id:
        return _run_form_defaults(), ""
    job = state["jobs"].get(job_id)
    if job is None:
        return _run_form_defaults(), f"job not found: {job_id}"
    return _form_from_params(job.params), f"prefilled from job {job_id}"


def _form_from_params(params: Any) -> Dict[str, Any]:
    """历史 job 参数 → 表单初值。"""
    return {"topology": params.topology, "trajectory": params.trajectory,
            "output": params.output, "ff": params.ff,
            "strategy": params.strategy,
            "interactions": list(params.interactions),
            "select": "\n".join(params.select),
            "pairing": params.pairing,
            "mark_redundant": bool(params.mark_redundant)}


def _run_form_defaults() -> Dict[str, Any]:
    """表单默认值（默认全选 8 类相互作用）。"""
    return {"topology": "", "trajectory": "", "output": "",
            "ff": DEFAULT_FF, "strategy": DEFAULT_STRATEGY,
            "interactions": list(INTERACTIONS), "select": "",
            "pairing": ANY_PAIRING, "mark_redundant": False}


def _render_job(request: Request, state: Dict[str, Any], job_id: str,
                browse_mode: str, root: str) -> HTMLResponse:
    """任务详情页：状态、日志尾部、产出目录与 h5 列表。"""
    job = _job_or_404(state["jobs"], job_id)
    return TEMPLATES.TemplateResponse(request, "job.html", {
        "title": "job", "browse_mode": browse_mode, "root": root,
        "job": _job_view(job), "recent_jobs": _recent_jobs(state["jobs"]),
        "run_again_url": "/run?job=" + quote(job.id),
        **_page_nav(state),
    })


def _job_view(job: Job) -> Dict[str, Any]:
    """任务页所需视图（日志尾部与 total 取自同一把锁的同代快照）。"""
    lines, total = job.tail_snapshot(RUN_LOG_LINES)
    return {"id": job.id, "status": job.status,
            "summary": job.params.summary(),
            "params_preview": job.params.preview(),
            "lines": lines,
            "lines_total": total,
            "returncode": job.returncode,
            "elapsed": _seconds(job.elapsed()),
            "output_dir": job.output_dir,
            "h5_files": job.h5_files(),
            "error": job.error}


def _job_or_404(manager: JobManager, job_id: str) -> Job:
    """按 id 取任务；未知 → 404（页面走 HTML 错误页，API 走 JSON）。"""
    job = manager.get(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail=JOB_NOT_FOUND)
    return job


def _recent_jobs(manager: JobManager) -> List[Dict[str, Any]]:
    """最近任务摘要（新 → 旧）。"""
    return [{"id": job.id, "status": job.status,
             "summary": job.params.summary(),
             "elapsed": _seconds(job.elapsed()),
             "output": job.output_dir}
            for job in manager.recent()]


def _seconds(value: float) -> float:
    """秒数保留 ELAPSED_DECIMALS 位小数（显示用）。"""
    return round(value, ELAPSED_DECIMALS)


def _start_run(manager: JobManager, root: str,
               fields: Dict[str, List[str]]) -> RedirectResponse:
    """校验表单并启动任务；失败跳回表单页带回提示（与 /select 一致）。"""
    try:
        job = manager.start(parse_run_form(fields, root))
    except ValueError as error:
        return RedirectResponse(f"/run?error={quote(str(error))}",
                                status_code=303)
    return RedirectResponse(f"/run/{job.id}", status_code=303)


def _form_fields(body: bytes) -> Dict[str, List[str]]:
    """URL-encoded 表单体 → 字段多值映射（保留空值，支持重复键）。"""
    try:
        return parse_qs(body.decode("utf-8"), keep_blank_values=True)
    except UnicodeDecodeError:
        return {}


def _job_payload(job: Job, since: int) -> Dict[str, Any]:
    """轮询接口响应（lines 为 since 之后的日志增量）。"""
    lines, next_index = job.lines_since(since)
    return {"id": job.id, "status": job.status,
            "returncode": job.returncode,
            "elapsed": _seconds(job.elapsed()),
            "lines": lines, "next": next_index,
            "output_dir": job.output_dir, "h5_files": job.h5_files(),
            "error": job.error}


def _parse_since(raw: str) -> int:
    """日志游标：非整数或负数一律视为 0。"""
    try:
        value = int(raw)
    except (TypeError, ValueError):
        return 0
    return max(value, 0)


def _cancel_response(manager: JobManager, job_id: str) -> Response:
    """取消运行中任务（未知 → 404，已结束 → 400）。"""
    _job_or_404(manager, job_id)
    if not manager.cancel(job_id):
        raise HTTPException(status_code=400, detail=CANNOT_CANCEL)
    return JSONResponse({"status": STATUS_CANCELLED})


def _run_log_response(job: Job) -> Response:
    """任务日志：优先下载 job 输出目录下的 dii-run.log，否则内存日志。"""
    log_path = Path(job.output_dir) / RUN_LOG_FILENAME
    if job.output_dir and log_path.is_file():
        return _attachment_response("", RUN_LOG_FILENAME, "text/plain",
                                    path=log_path, utf8=False)
    body = "\n".join(job.lines())
    if body:
        body += "\n"
    return _attachment_response(body, f"dii-run-{job.id}.log", "text/plain",
                                utf8=False)


def _sanitize_csv_file(path: str) -> None:
    """重写 CSV 文件：字符串危险前缀转义，数字文本保持原样。"""
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        for row in rows:
            writer.writerow([_safe_parsed_csv(cell) for cell in row])


def _safe_parsed_csv(cell: str) -> str:
    """csv.reader 全部返回 str；数值文本不转义，其余走共享防护。"""
    try:
        float(cell)
        return cell
    except ValueError:
        return csv_safe_cell(cell)


def _check_export_size(interaction: Any, cells: Optional[int] = None) -> None:
    """导出规模上限：超过封顶直接 413，避免 OOM/长线程占用。"""
    if cells is None:
        cells = int(interaction.n_pairs) * int(interaction.n_frames)
    if cells > EXPORT_MAX_CELLS:
        raise HTTPException(
            status_code=413,
            detail=EXPORT_LIMIT_DETAIL.format(cells, EXPORT_MAX_CELLS))


def _safe_token(value: Any, fallback: str) -> str:
    """文件名 token：仅保留字母数字/_.-，其余替换下划线；无意义回退。"""
    cleaned = "".join(
        char if (char.isascii() and (char.isalnum() or char in "_.-"))
        else "_" for char in str(value or ""))
    cleaned = cleaned.lstrip(".")
    if not cleaned or not any(char.isalnum() for char in cleaned):
        return fallback
    return cleaned


def _export_archive_file(interaction: Interaction) -> Tuple[Path, str]:
    """单类型 xvg/xpm/csv 写入临时目录并打包为 zip 文件（流式返回）。"""
    exporter = get_exporter(interaction)
    stem = _safe_token(interaction.interaction_type, "interaction")
    directory = tempfile.mkdtemp(prefix="dii-export-")
    used = set()
    count_name = f"{stem}_count.xvg"
    exporter.save_xvg_count(interaction,
                            os.path.join(directory, count_name))
    used.add(count_name)
    reserved = {"count", "existence", "summary", "type"}
    for metric in numeric_metrics(interaction):
        safe_metric = _safe_token(metric, "metric")
        name = f"{stem}_{safe_metric}.xvg"
        if safe_metric in reserved or name in used:
            name = f"{stem}_metric_{safe_metric}.xvg"
        index = 2
        while name in used:
            name = f"{stem}_metric_{safe_metric}_{index}.xvg"
            index += 1
        exporter.save_xvg(interaction, metric,
                          os.path.join(directory, name))
        used.add(name)
    exporter.save_xpm(interaction, os.path.join(
        directory, f"{stem}_existence.xpm"))
    if interaction.interaction_type == "pi_stacking":
        exporter.save_xpm_stacking_type(interaction, os.path.join(
            directory, f"{stem}_type.xpm"))
    summary_name = f"{stem}_summary.csv"
    exporter.to_csv_summary(interaction,
                            os.path.join(directory, summary_name))
    _sanitize_csv_file(os.path.join(directory, summary_name))
    archive_path = Path(directory) / "export.zip"
    with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for entry in sorted(os.listdir(directory)):
            if entry != archive_path.name:
                archive.write(os.path.join(directory, entry), arcname=entry)
    return archive_path, directory


def _attachment_response(body: str, filename: str, media_type: str, *,
                         path: Optional[Path] = None,
                         background: Any = None,
                         utf8: bool = True) -> Response:
    """统一下载响应：quoted Content-Disposition；可选文件/后台清理。"""
    encoded = quote(filename)
    disposition = f'attachment; filename="{encoded}"'
    if utf8:
        disposition += f"; filename*=UTF-8''{encoded}"
    headers = {"Content-Disposition": disposition}
    if path is not None:
        return FileResponse(path, media_type=media_type, headers=headers,
                            background=background)
    return Response(body, media_type=media_type, headers=headers)


def _to_csv(table: Dict[str, Any]) -> str:
    """表格数据 → CSV 字符串（含表头；字符串单元格做公式注入防护）。"""
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow([_safe_parsed_csv(str(value))
                     for value in table["columns"]])
    for row in table["rows"]:
        writer.writerow([_safe_parsed_csv(str(row[column]))
                         for column in table["columns"]])
    return buffer.getvalue()
