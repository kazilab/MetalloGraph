"""CLI wrapper for :mod:`MetalloGraph.exposure_engine`.

Use ``python -m MetalloGraph.exposure_cli`` to avoid the ``runpy`` warning that
can appear when executing ``MetalloGraph.exposure_engine`` directly while the
package re-exports that module from ``MetalloGraph.__init__``.
"""

from __future__ import annotations

from .exposure_engine import main


if __name__ == "__main__":
    raise SystemExit(main())
