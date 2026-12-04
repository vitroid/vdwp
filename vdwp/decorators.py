"""Deprecation decorators with full typing support."""

from __future__ import annotations

from functools import wraps
import inspect
from typing import Any, Callable, ParamSpec, TypeVar
import warnings

P = ParamSpec("P")
R = TypeVar("R")


def deprecated_alias(new_name: str) -> Callable[[Callable[P, R]], Callable[P, R]]:
    """Redirect a legacy function name to a renamed function in the same module."""

    def decorator(func: Callable[P, R]) -> Callable[P, R]:
        frame = inspect.currentframe()
        try:
            caller_frame = frame.f_back if frame is not None else None
            if caller_frame is None or new_name not in caller_frame.f_locals:
                raise LookupError(f"Target function '{new_name}' not found in caller scope.")
            new_func: Callable[P, R] = caller_frame.f_locals[new_name]
        finally:
            del frame

        @wraps(func)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> R:
            warnings.warn(
                f"Function '{func.__name__}' is deprecated. Please use '{new_name}' instead.",
                DeprecationWarning,
                stacklevel=2,
            )
            return new_func(*args, **kwargs)

        return wrapper

    return decorator


def deprecated(
    new_func: Callable[..., Any] | str,
) -> Callable[[Callable[P, R]], Callable[P, R]]:
    """Mark a function as deprecated while recommending a replacement."""
    replacement = new_func if isinstance(new_func, str) else new_func.__name__

    def decorator(old_func: Callable[P, R]) -> Callable[P, R]:
        @wraps(old_func)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> R:
            warnings.warn(
                f"Function '{old_func.__name__}' is deprecated. "
                f"Please use '{replacement}' instead.",
                DeprecationWarning,
                stacklevel=2,
            )
            return old_func(*args, **kwargs)

        return wrapper

    return decorator
