"""Backports for the supported Python versions. No audit policy lives here."""
import builtins
import sys
from itertools import zip_longest


def is_relative_to(path, base):
    try:
        path.relative_to(base)
    except ValueError:
        return False
    return True


def _checked_zip(*iterables):
    missing = object()
    for row in zip_longest(*iterables, fillvalue=missing):
        if any(x is missing for x in row):
            raise ValueError("zip() arguments differ in length")
        yield row


if sys.version_info >= (3, 10):
    zip = builtins.zip
else:
    def zip(*iterables, strict=False):
        return _checked_zip(*iterables) if strict else builtins.zip(*iterables)
