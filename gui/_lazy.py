"""Deferred imports for heavy third-party modules.

SciPy and pandas together take several seconds to import (much longer on a
cold disk with on-access virus scanning). Most of MATSAS only needs them once
a fit is run or a file is read, so they are imported on first use instead of
when the application starts.
"""

from __future__ import annotations

import importlib
from collections.abc import Callable
from types import ModuleType
from typing import Any


class LazyModule:
    """Module proxy that imports the real module on first attribute access."""

    def __init__(self, name: str) -> None:
        self.__dict__["_lazy_name"] = name
        self.__dict__["_lazy_module"] = None

    def _load(self) -> ModuleType:
        module = self.__dict__["_lazy_module"]
        if module is None:
            module = importlib.import_module(self.__dict__["_lazy_name"])
            self.__dict__["_lazy_module"] = module
        return module

    def __getattr__(self, attr: str) -> Any:
        return getattr(self._load(), attr)

    def __repr__(self) -> str:
        return f"<lazy module {self.__dict__['_lazy_name']!r}>"


def lazy_callable(module_name: str, attr: str) -> Callable[..., Any]:
    """Return a function that imports ``module_name.attr`` when first called."""

    target: list[Callable[..., Any]] = []

    def call(*args: Any, **kwargs: Any) -> Any:
        if not target:
            target.append(getattr(importlib.import_module(module_name), attr))
        return target[0](*args, **kwargs)

    call.__name__ = attr
    call.__qualname__ = attr
    call.__doc__ = f"Deferred alias of ``{module_name}.{attr}``."
    return call
