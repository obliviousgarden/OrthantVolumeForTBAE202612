# Purpose: Direct IDE entry point for the Qt orthant-volume calculator.
# Paper: Main Sec. 11; Fig. 13.
"""Launch the Orthant Volume Lab GUI directly from an IDE.

Open this file in PyCharm, VS Code or another Python IDE and run it.
The launcher works regardless of the IDE's working directory.

Install GUI dependencies first:
    python -m pip install -r requirements-gui.txt
"""
from __future__ import annotations

import sys
from pathlib import Path
from orthant_volume_tool.gui.main_window import main as launch_gui




_PROJECT_PARENT = Path(__file__).resolve().parent.parent
if str(_PROJECT_PARENT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_PARENT))


# Paper note: Launch Qt GUI directly from IDE; main Fig. 13.
if __name__ == "__main__":
    raise SystemExit(launch_gui())
