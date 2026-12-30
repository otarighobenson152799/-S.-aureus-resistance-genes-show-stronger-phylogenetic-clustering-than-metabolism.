
import re
import time
import os
from pathlib import Path

LOG = Path("logs/panaroo_batches/batch_1000.log")
PID = 22404

while True:
    os.system("clear")
    lines = LOG.read_text(errors="replace").splitlines()

    print("========== PANAROO LIVE MONITOR ==========")

    if not Path(f"/proc/{PID}").exists():
        print("Panaroo process has exited.")
        break

    stage = "Unknown"
    progress = None

    for line in lines:
        if "Processing paralogs..." in line:
            stage = "Paralog processing"
            progress = None

        elif "Processing depth:" in line:
            stage = line.strip()
            progress = None

        elif "generating initial network..." in line:
            stage = "Initial network generation"
            progress = None

        elif re.search(r'\d+(?:\.\d+)?%\|', line):
            match = re.search(
                r'(\d+(?:\.\d+)?)%\|.*?(\d+)/(\d+)', line
            )
            if match:
                progress = match.groups()

    print("\nCurrent stage:", stage)

    if progress:
        pct, done, total = progress
        print(f"\nStage progress: {pct}%")
        print(f"Completed: {done}/{total}")
        print("[" + "#" * int(float(pct)/2.5)
              + "-" * (40-int(float(pct)/2.5)) + "]")
    else:
        print("\nStage progress: Waiting for next progress update")

    print("\nOverall completion: Not yet measurable")
    print("\nRefresh: 2 seconds | CTRL+C exits monitor")

    time.sleep(2)

