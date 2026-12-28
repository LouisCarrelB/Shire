"""status.txt : une ligne de verdict par event, ecrite a l'endroit de l'echec.

Quatre champs separes par des tabulations : etat (OK | FAILED), etape, code,
detail. Le PREMIER echec gagne : c'est lui la cause, la suite n'en est que la
consequence. `shire run` complete en fin de run les events restes sans verdict.
"""
import os
import sys
import traceback

NAME = "status.txt"


def write_failure(event_dir, step, code, detail):
    path = os.path.join(str(event_dir), NAME)
    print(f"[STATUS] FAILED {step} {code}: {detail}", file=sys.stderr)
    if os.path.exists(path):
        return
    os.makedirs(str(event_dir), exist_ok=True)
    detail = " ".join(str(detail).split())
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(f"FAILED\t{step}\t{code}\t{detail}\n")


def reset(event_dir):
    path = os.path.join(str(event_dir), NAME)
    if os.path.exists(path):
        os.remove(path)


def catch_crashes(event_dir, step):
    """Toute exception non rattrapee laisse un verdict CRASH dans l'event."""
    def hook(kind, value, tb):
        last = traceback.extract_tb(tb)[-1] if tb else None
        where = f" ({os.path.basename(last.filename)}:{last.lineno})" if last else ""
        write_failure(event_dir, step, "CRASH", f"{kind.__name__}: {value}{where}")
        sys.__excepthook__(kind, value, tb)
    sys.excepthook = hook
