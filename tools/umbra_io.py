"""Read UMBRA snapshots (the layout of OpenMHD 3-D files)."""
import numpy as np

NAMES = ["mx", "my", "mz", "en", "ro", "bx", "by", "bz", "ps", "vx", "vy", "vz", "pr"]


class Snapshot:
    """s = Snapshot("data/field-00001.dat"); s.t, s.x, s.y, s.z, s["ro"][i, j, k] (no ghost cells)."""

    def __init__(self, path):
        with open(path, "rb") as f:
            self.t = float(np.fromfile(f, "f8", 1)[0])
            self.shape = tuple(int(v) for v in np.fromfile(f, "i4", 3))
            axes = np.fromfile(f, "f8", sum(self.shape))
        nx, ny, _ = self.shape
        self.x, self.y, self.z = (a[1:-1] for a in np.split(axes, [nx, nx + ny]))
        self.dx = self.x[1] - self.x[0]
        self._data = np.memmap(path, "f8", "r", offset=20 + 8 * sum(self.shape),
                               shape=(len(NAMES),) + self.shape[::-1])

    def __getitem__(self, name):
        return self._data[NAMES.index(name)][1:-1, 1:-1, 1:-1].transpose(2, 1, 0)

    def solid(self):
        """Cells of the unit sphere (runs with body = .true.)."""
        return (self.x[:, None, None] ** 2 + self.y[None, :, None] ** 2 + self.z[None, None, :] ** 2) < 1 - 1e-9  # as in_body
