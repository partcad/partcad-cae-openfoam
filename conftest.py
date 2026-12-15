#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""Make PartCAD's sandbox helpers importable, as they are when PartCAD runs the script.

The analysis script imports `cae_support` -- and through it the record writer,
`record` -- which live beside PartCAD's meta-wrapper and are on `sys.path`
whenever PartCAD runs an implementation; the tests read a result back with
`cae_result`, from the same directory. Under pytest nothing put them there, so
this does: from `$PARTCAD_WRAPPERS` (a checkout's `src/partcad/wrappers`) when
it is set, else from the `partcad` installed beside the tests. A `partcad` too
old to have them skips the tests that need them rather than failing them, with
the version it needs said in the reason.
"""

import os
import sys


def _wrappers():
    """Where PartCAD's wrappers are: '$PARTCAD_WRAPPERS', or the installed 'partcad''s; None for neither."""
    named = os.environ.get("PARTCAD_WRAPPERS")
    if named:
        return named
    try:
        import partcad
    except ImportError:
        return None
    return os.path.join(os.path.dirname(partcad.__file__), "wrappers")


WRAPPERS = _wrappers()
if WRAPPERS and os.path.isfile(os.path.join(WRAPPERS, "cae_support.py")) and WRAPPERS not in sys.path:
    # In front, so that the wrappers named win over those of an older 'partcad'
    # that something else put on the path already.
    sys.path.insert(0, WRAPPERS)

sys.path.insert(0, os.path.dirname(__file__))
