"""CLI wrapper for :mod:`MetalloGraph.interaction_engine`.

Use ``python -m MetalloGraph.interaction_cli`` to avoid the ``runpy`` warning
that can appear when executing ``MetalloGraph.interaction_engine`` directly
while the package re-exports that module from ``MetalloGraph.__init__``.
"""

from __future__ import annotations

from .interaction_engine import main


if __name__ == "__main__":
    raise SystemExit(main())
