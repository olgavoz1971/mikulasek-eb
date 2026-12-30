"""Reuse of identical global fits inside one search.

The candidates of a search share the first stages of the staged fit, and each step of a
tiered search fits the previous winner again, so many calls of ``fit_global`` repeat an
earlier one exactly. Inside ``share_fits()`` such a call returns the earlier result.
Nothing is kept after the outermost ``share_fits()`` block ends.
"""

from __future__ import annotations

import hashlib
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field

import numpy as np


@dataclass
class FitStore:
    """Results of the global fits of one search, and their counts.

    Attributes:
        results (dict): Outcome by key: a ``FitResult``, or the exception of a fit that
            did not converge.
        calls (int): Calls of ``fit_global``.
        reused (int): Calls answered with an earlier result.
        stopped (int): Fits that ran into ``FitPolicy.max_evaluations``.
    """

    results: dict = field(default_factory=dict)
    calls: int = 0
    reused: int = 0
    stopped: int = 0

    def counts(self, since: dict | None = None) -> dict:
        """Counts so far, or their increase.

        Args:
            since (dict | None): Earlier output of this method to subtract.

        Returns:
            dict: ``calls``, ``reused`` and ``stopped``.
        """
        now = dict(calls=self.calls, reused=self.reused, stopped=self.stopped)
        return now if since is None else {k: v - since[k] for k, v in now.items()}


_ACTIVE: ContextVar[FitStore | None] = ContextVar("mikulasek_eb_fit_store", default=None)


def active_store() -> FitStore | None:
    """Store of the enclosing ``share_fits()`` block.

    Returns:
        FitStore | None: None outside such a block.
    """
    return _ACTIVE.get()


@contextmanager
def share_fits():
    """Reuse identical global fits inside this block. A nested block uses the outer store.

    Yields:
        FitStore: The store in use.
    """
    store = _ACTIVE.get()
    if store is not None:
        yield store
        return
    store = FitStore()
    token = _ACTIVE.set(store)
    try:
        yield store
    finally:
        _ACTIVE.reset(token)


def fit_key(arrays, model, numbers, settings) -> str:
    """Identity of one global fit: everything that affects its result.

    Args:
        arrays (iterable): Data arrays; None is allowed.
        model (EBModel): Model; all its attributes enter the key.
        numbers (iterable of dict): Dictionaries of numbers or tuples of numbers (starting
            values, bounds); None is allowed. The order of the keys does not matter.
        settings (tuple): Remaining settings, with an exact ``repr``.

    Returns:
        str: Hex digest.
    """
    digest = hashlib.sha256()
    for a in arrays:
        if a is None:
            digest.update(b"none;")
        else:
            a = np.ascontiguousarray(a)
            digest.update(f"{a.dtype.str}{a.shape};".encode())
            digest.update(a.tobytes())
    plain = [
        None
        if d is None
        else sorted((k, np.asarray(v, float).tolist()) for k, v in d.items())
        for d in numbers
    ]
    settings_of_model = sorted((k, v) for k, v in vars(model).items() if not k.startswith("_"))
    digest.update(repr((settings_of_model, plain, settings)).encode())
    return digest.hexdigest()
