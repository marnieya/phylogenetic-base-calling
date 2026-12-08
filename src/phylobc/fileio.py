"""Writing output files whole."""

import os
import tempfile
from contextlib import contextmanager


@contextmanager
def atomic_write(path):
    """Open `path` for writing through a temporary file in the same directory.

    The temporary file is renamed to `path` only when the block finishes
    without an error, so readers never see a partial file and an existing
    file is replaced, not appended to. The parent directory is created if
    needed.
    """
    out_dir = os.path.dirname(path) or "."
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=out_dir, prefix=os.path.basename(path) + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, 'w') as f:
            yield f
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)  # mkstemp creates 0600; use the usual permissions
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
