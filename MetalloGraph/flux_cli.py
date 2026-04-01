"""CLI wrapper for :mod:`MetalloGraph.flux_engine`.

Use ``python -m MetalloGraph.flux_cli`` to avoid the ``runpy`` warning that
can appear when executing ``MetalloGraph.flux_engine`` directly while the
package re-exports that module from ``MetalloGraph.__init__``.
"""

from __future__ import annotations

from .flux_engine import main


if __name__ == "__main__":
    raise SystemExit(main())
