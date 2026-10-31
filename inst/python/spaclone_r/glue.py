"""Glue between R and the Python package spaclone: argument types, objects built from R data, tables and figures.

No analysis happens here. Every function either moves data between the two languages without changing a value or
draws a spaclone figure to a file.
"""

from __future__ import annotations

import ast
import inspect
import sys
import warnings
from typing import Any

import numpy as np
import pandas as pd

__all__ = [
    "anndata_from_r",
    "attr",
    "call_path",
    "coerce_call",
    "frame_for_r",
    "frame_from_r",
    "item",
    "last_warnings",
    "matrix_for_r",
    "method",
    "namespace",
    "read_png",
    "render",
    "with_states",
]

_SEQUENCE = ("Sequence", "list", "tuple", "Iterable", "Collection", "set", "frozenset", "Set")
_INT = ("int", "RngLike", "np.integer", "numpy.integer")
_STRING = ("str", "Any", "Path", "os.PathLike", "PathLike")


# ------------------------------------------------------------------------------------------------- argument types


def _split(text: str, sep: str) -> list[str]:
    """Split at ``sep`` outside brackets."""
    out, depth, cur = [], 0, []
    for ch in text:
        if ch in "[(":
            depth += 1
        elif ch in "])":
            depth -= 1
        if ch == sep and depth == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur).strip())
    return [m for m in out if m]


def _members(annotation: Any) -> list[str]:
    """Top-level members of a union annotation (``"int | None"`` -> ``["int", "None"]``; Optional / Union expanded)."""
    if annotation is inspect.Parameter.empty:
        return []
    text = annotation if isinstance(annotation, str) else inspect.formatannotation(annotation)
    out: list[str] = []
    for m in _split(text, "|"):
        if m.startswith(("Optional[", "typing.Optional[")) and m.endswith("]"):
            out += _members(m[m.index("[") + 1 : -1]) + ["None"]
        elif m.startswith(("Union[", "typing.Union[")) and m.endswith("]"):
            for part in _split(m[m.index("[") + 1 : -1], ","):
                out += _members(part)
        else:
            out.append(m)
    return out


def _literals(members: list[str]) -> set[Any]:
    vals: set[Any] = set()
    for m in members:
        if m.startswith(("Literal[", "typing.Literal[")) and m.endswith("]"):
            try:
                v = ast.literal_eval("(" + m[m.index("[") + 1 : -1] + ",)")
            except (ValueError, SyntaxError):
                continue
            vals.update(x for x in v if isinstance(x, str | int | float | bool))
    return vals


def _coerce(param: inspect.Parameter, value: Any) -> Any:
    members = _members(param.annotation)
    if isinstance(value, float) and not isinstance(value, bool) and value.is_integer():
        default = param.default
        takes_int = any(m in _INT for m in members) or (
            not members and isinstance(default, int) and not isinstance(default, bool)
        )
        takes_float = "float" in members or (not members and isinstance(default, float))
        if takes_int and not takes_float:
            return int(value)
    if isinstance(value, str) and members:
        sequence = any(m.split("[")[0] in _SEQUENCE for m in members)
        single = any(m.split("[")[0] in _STRING for m in members) or value in _literals(members)
        if sequence and not single:
            return [value]
    return value


def coerce_call(fn: Any, args: tuple[Any, ...], kwargs: dict[str, Any]) -> tuple[tuple[Any, ...], dict[str, Any]]:
    """Arguments from R in the types ``fn`` takes: whole floats -> int, a lone string -> [string] (see module doc).

    Only parameters whose annotation (or default) asks for an integer or for a sequence of strings are touched; when
    the signature cannot be read or the arguments do not bind, everything is passed on unchanged so that the
    function raises its own error.
    """
    try:
        sig = inspect.signature(fn)
        bound = sig.bind_partial(*args, **kwargs)
    except (TypeError, ValueError):
        return args, kwargs
    for name in list(bound.arguments):
        p = sig.parameters[name]
        if p.kind in (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD):
            continue
        bound.arguments[name] = _coerce(p, bound.arguments[name])
    return tuple(bound.args), dict(bound.kwargs)


# -------------------------------------------------------------------------------------------- object access


_LAST_WARNINGS: list[str] = []


def _spaclone_warning(category: type) -> bool:
    from spaclone._utils import SpacloneWarning

    return issubclass(category, SpacloneWarning)


def call_recording(fn: Any, args: Any, kwargs: Any, *, keep: bool = True) -> Any:
    """``fn(*args, **kwargs)`` with spaclone's warnings kept for R (``keep``) or printed on one line each.

    Warnings of other packages are shown as Python shows them. The warning filters in force apply as usual.
    """
    if keep:
        _LAST_WARNINGS.clear()
    with warnings.catch_warnings(record=True) as caught:
        out = fn(*tuple(args or ()), **dict(kwargs or {}))
    for w in caught:
        if _spaclone_warning(w.category):
            text = f"{w.category.__name__}: {w.message}"
            if keep:
                _LAST_WARNINGS.append(text)
            else:
                print(text, file=sys.stderr)
        else:
            warnings.showwarning(w.message, w.category, w.filename, w.lineno, w.file, w.line)
    return out


def last_warnings() -> list[str]:
    """The spaclone warnings of the last :func:`call_path` / :func:`render` call (R issues them as R warnings)."""
    return list(_LAST_WARNINGS)


def call_path(path: Any, args: Any = None, kwargs: Any = None) -> Any:
    """Call the spaclone function at ``path`` (e.g. ``["bcr", "hotspot_workflow"]``), R values coerced."""
    import spaclone_r

    obj: Any = spaclone_r
    for name in [path] if isinstance(path, str) else list(path):
        obj = getattr(obj, str(name))
    fn = getattr(obj, "__wrapped__", obj)
    args, kwargs = coerce_call(fn, tuple(args or ()), dict(kwargs or {}))
    return call_recording(fn, args, kwargs)


def attr(obj: Any, name: str, default: Any = None) -> Any:
    """``getattr(obj, name, default)`` (R reaches attributes without reticulate converting them)."""
    return getattr(obj, name, default)


def method(obj: Any, name: str, args: Any = None, kwargs: Any = None) -> Any:
    """Call ``obj.<name>(*args, **kwargs)``."""
    return getattr(obj, name)(*tuple(args or ()), **dict(kwargs or {}))


def item(obj: Any, key: Any) -> Any:
    """``obj[key]``."""
    return obj[key]


def namespace(**kwargs: Any) -> Any:
    """A plain object holding several results (R keeps it as the Python object of a combined result)."""
    import types

    return types.SimpleNamespace(**kwargs)


def with_states(units: pd.DataFrame, states: Any, column: str = "state") -> pd.DataFrame:
    """A copy of a units table with a state label per unit: a sequence in row order or a mapping unit id -> state."""
    out = units.copy()
    if isinstance(states, dict):
        lab = pd.Series(states, dtype=object)
        lab.index = lab.index.astype(str)
        out[column] = pd.Series(out.index.astype(str), index=out.index).map(lab).to_numpy(dtype=object)
    else:
        vals = list(np.atleast_1d(np.asarray(states, dtype=object)))
        if len(vals) != len(out):
            raise ValueError(f"states: {len(vals)} labels for {len(out)} units (one per unit, or a named vector)")
        out[column] = vals
    if pd.isna(out[column]).any():
        raise ValueError(f"states: {int(pd.isna(out[column]).sum())} units have no state")
    out[column] = out[column].astype(str)
    return out


# --------------------------------------------------------------------------------------------- objects from R data


def _index(values: Any) -> pd.Index:
    return pd.Index(np.atleast_1d(np.asarray(values, dtype=object)).astype(str), dtype=object)


def frame_from_r(frame: Any, *, index: Any = None, logical: Any = None) -> pd.DataFrame:
    """A pandas table from an R data frame converted by reticulate, with R's missing values restored.

    R integer and logical columns with ``NA`` arrive as doubles (the R side converts them, because reticulate turns
    those ``NA`` into -2147483648 / ``False``); ``logical`` names the columns to turn back into pandas' nullable
    booleans. ``index`` sets the row labels (strings).
    """
    df = frame if isinstance(frame, pd.DataFrame) else pd.DataFrame(frame)
    df = df.copy()
    for c in [] if logical is None else list(np.atleast_1d(np.asarray(logical, dtype=object))):
        v = pd.to_numeric(df[c], errors="coerce").to_numpy(dtype=float)
        df[c] = pd.array([None if np.isnan(x) else bool(x) for x in v], dtype="boolean")
    if index is not None:
        df.index = _index(index)
    return df


def anndata_from_r(
    x: Any,
    i: Any,
    p: Any,
    n_obs: int,
    n_vars: int,
    obs_names: Any,
    var_names: Any,
    obs: pd.DataFrame | None = None,
    xy: Any = None,
    uns: dict[str, Any] | None = None,
) -> Any:
    """AnnData of raw counts from the slots of an R ``dgCMatrix`` (genes x cells), obs metadata and coordinates.

    The compressed columns of the genes x cells matrix are the compressed rows of its cells x genes transpose, so
    ``(x, i, p)`` become a CSR matrix of shape ``(n_obs, n_vars)`` without reordering a value. Whole-number counts
    below 2**24 are stored as float32 (exact; the dtype of scanpy's readers), others as float64.
    """
    import anndata as ad
    from scipy import sparse

    data = np.asarray(x, dtype=np.float64)
    if data.size and np.all(np.mod(data, 1) == 0) and np.abs(data).max() < 2**24:
        data = data.astype(np.float32)
    elif not data.size:
        data = data.astype(np.float32)
    m = sparse.csr_matrix(
        (data, np.asarray(i, dtype=np.int32), np.asarray(p, dtype=np.int32)), shape=(int(n_obs), int(n_vars))
    )
    names = _index(obs_names)
    if obs is None or (isinstance(obs, pd.DataFrame) and obs.shape[1] == 0):
        obs = pd.DataFrame(index=names)
    else:
        obs = obs.copy()
        obs.index = names
    var = pd.DataFrame(index=_index(var_names))
    a = ad.AnnData(X=m, obs=obs, var=var)
    if xy is not None:
        a.obsm["spatial"] = np.asarray(xy, dtype=float).reshape(int(n_obs), -1)[:, :2]
    if uns:
        a.uns.update(dict(uns))
    return a


# ----------------------------------------------------------------------------------------------- tables for R


def _default_index(index: pd.Index) -> bool:
    return isinstance(index, pd.RangeIndex) and index.start == 0 and index.step == 1 and index.name is None


def _text(v: Any) -> Any:
    if v is None or (isinstance(v, float) and np.isnan(v)) or v is pd.NA or v is pd.NaT:
        return None
    if isinstance(v, str):
        return v
    if isinstance(v, list | tuple | set | frozenset | np.ndarray | pd.Series):
        return ";".join(str(x) for x in v)
    return str(v)


def frame_for_r(df: Any, index: bool | None = None) -> tuple[pd.DataFrame | None, list[str]]:
    """A copy of ``df`` in dtypes reticulate converts faithfully, and the columns R should read as logical.

    Strings (any pandas string dtype or object column) become object columns of ``str`` with ``None`` for missing
    values (lists are joined with ``";"``); nullable integers become int64 (float64 with NaN when values are
    missing); nullable booleans become bool (float64 1 / 0 / NaN when values are missing, listed as logical);
    categoricals keep their codes with string categories. The index becomes the first column when it carries labels
    (``index=None``: anything but a default ``RangeIndex``).
    """
    if df is None:
        return None, []
    if isinstance(df, pd.Series):
        df = df.to_frame(name=df.name if df.name is not None else "value")
    if not isinstance(df, pd.DataFrame):
        df = pd.DataFrame(df)
    keep = (not _default_index(df.index)) if index is None else bool(index)
    if keep and isinstance(df.index, pd.MultiIndex):
        df = df.reset_index()
    elif keep:
        name = str(df.index.name) if df.index.name is not None else "index"
        if name in df.columns:
            name = f"{name}_index"
        df = df.reset_index(names=name)
    out: dict[str, Any] = {}
    logical: list[str] = []
    for c in df.columns:
        s = df[c]
        name = str(c)
        dt = s.dtype
        if isinstance(dt, pd.CategoricalDtype):
            cats = [str(x) for x in dt.categories]
            out[name] = pd.Categorical.from_codes(s.cat.codes.to_numpy(), categories=pd.Index(cats, dtype=object))
        elif pd.api.types.is_bool_dtype(dt) and not isinstance(dt, pd.BooleanDtype):
            out[name] = s.to_numpy(dtype=bool)
        elif isinstance(dt, pd.BooleanDtype):
            if s.isna().any():
                out[name] = s.astype("float64").to_numpy(dtype=float, na_value=np.nan)
                logical.append(name)
            else:
                out[name] = s.to_numpy(dtype=bool)
        elif pd.api.types.is_integer_dtype(dt):
            if s.isna().any():
                out[name] = s.to_numpy(dtype=float, na_value=np.nan)
            else:
                out[name] = s.to_numpy(dtype=np.int64)
        elif pd.api.types.is_float_dtype(dt):
            out[name] = s.to_numpy(dtype=float, na_value=np.nan)
        elif pd.api.types.is_datetime64_any_dtype(dt) or pd.api.types.is_timedelta64_dtype(dt):
            out[name] = s.astype(str).where(s.notna(), None).to_numpy(dtype=object)
        elif pd.api.types.is_complex_dtype(dt):
            out[name] = np.asarray([_text(v) for v in s.to_numpy(dtype=object)], dtype=object)
        else:  # strings, objects, mixed
            vals = s.to_numpy(dtype=object, na_value=None)
            if all(isinstance(v, bool | np.bool_) for v in vals if v is not None) and any(v is not None for v in vals):
                if any(v is None for v in vals):
                    out[name] = np.asarray([np.nan if v is None else float(v) for v in vals], dtype=float)
                    logical.append(name)
                else:
                    out[name] = vals.astype(bool)
            else:
                out[name] = np.asarray([_text(v) for v in vals], dtype=object)
    return pd.DataFrame(out, index=pd.RangeIndex(len(df))), logical


def matrix_for_r(m: Any) -> dict[str, Any]:
    """Slots of the genes x cells ``dgCMatrix`` of a cells x genes matrix (CSR arrays = CSC of the transpose)."""
    from scipy import sparse

    csr = sparse.csr_matrix(m)
    csr.sum_duplicates()
    csr.sort_indices()
    return {
        "x": csr.data.astype(np.float64),
        "i": csr.indices.astype(np.int32),
        "p": csr.indptr.astype(np.int32),
        "n_obs": int(csr.shape[0]),
        "n_vars": int(csr.shape[1]),
    }


# ------------------------------------------------------------------------------------------------------- figures


def _figure(out: Any) -> Any:
    import matplotlib.pyplot as plt
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure, SubFigure

    if isinstance(out, Figure):
        return out, True
    if isinstance(out, SubFigure):
        return out.figure, True
    if isinstance(out, Axes):
        return out.figure, False
    if isinstance(out, np.ndarray | list | tuple) and len(out):
        first = np.asarray(out, dtype=object).ravel()[0]
        if isinstance(first, Axes | Figure):
            return _figure(first)
    if out is None and plt.get_fignums():
        return plt.gcf(), True
    raise TypeError(
        f"the plotting function returned {type(out).__name__}, not a matplotlib Figure or Axes; call it directly "
        "(spc$pl$...) when it writes files itself"
    )


def render(
    fn: Any, args: Any, kwargs: Any, path: str, dpi: Any = None, bbox: str = "auto", target: Any = None
) -> dict[str, Any]:
    """Call a spaclone plotting function, save its figure as a PNG at ``path`` and close every figure it opened.

    ``bbox``: ``"figure"`` keeps the figure's own size (the designed layouts of ``hotspot_atlas`` or ``csr_map``),
    ``"tight"`` crops to the drawn artists, ``"auto"`` keeps returned Figures and crops returned Axes. ``dpi=None``
    uses the figure's own resolution, or, with ``target`` = (width, height) in pixels (the R graphics device), the
    resolution at which the figure fills it, so that R draws it without resampling.
    """
    import sys

    if "matplotlib.pyplot" not in sys.modules:
        import matplotlib

        matplotlib.use("Agg")
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt

    before = set(plt.get_fignums())
    fn = getattr(fn, "__wrapped__", fn)
    args, kwargs = coerce_call(fn, tuple(args or ()), dict(kwargs or {}))
    try:
        fig, whole = _figure(call_recording(fn, args, kwargs))
        tight = bbox == "tight" or (bbox == "auto" and not whole)
        if dpi is None and target is not None:
            tw, th = (float(v) for v in target)
            w, h = (float(v) for v in fig.get_size_inches())
            dpi = max(20.0, min(tw / w, th / h))
        fig.savefig(
            path,
            dpi="figure" if dpi is None else float(dpi),
            facecolor=fig.get_facecolor(),
            bbox_inches="tight" if tight else None,
        )
        background = mcolors.to_hex(fig.get_facecolor(), keep_alpha=False)
        width, height = (float(v) for v in fig.get_size_inches())
    finally:
        for n in set(plt.get_fignums()) - before:
            plt.close(n)
    return {"path": path, "background": background, "width_in": width, "height_in": height}


def read_png(path: str) -> np.ndarray:
    """RGBA pixels of a PNG as uint8 (height x width x 4), for R without the png package."""
    import matplotlib.image as mpimg

    img = mpimg.imread(path)
    if img.dtype != np.uint8:
        img = np.clip(np.round(img * 255), 0, 255).astype(np.uint8)
    if img.ndim == 2:
        img = np.stack([img] * 3 + [np.full_like(img, 255)], axis=-1)
    elif img.shape[2] == 3:
        img = np.concatenate([img, np.full(img.shape[:2] + (1,), 255, dtype=np.uint8)], axis=-1)
    return np.ascontiguousarray(img)
