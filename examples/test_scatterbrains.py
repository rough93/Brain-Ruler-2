import hashlib
import io
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import savemat

from examples.check_scatterbrains import PINNED, check, layer_faces


class MeshRecipe(unittest.TestCase):
    def test_parallel_interfaces(self):
        # A scalp tetrahedron with its top face 4 mm below a shared CSF/GM face.
        base = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0]])
        nodes = np.vstack([base, [1, 1, -1], base + [0, 0, 4], [1, 1, 3], [1, 1, 5]])
        elem = np.array([[1, 2, 3, 4, 1], [5, 6, 7, 8, 3], [5, 6, 7, 9, 4]])
        with TemporaryDirectory() as directory:
            path = Path(directory) / "synthetic.mat"
            savemat(path, {"node": nodes, "elem": elem})
            with self.assertRaisesRegex(ValueError, "pinned"):
                check(path)
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            with patch.dict(PINNED, {digest: "synthetic"}), redirect_stdout(io.StringIO()) as output:
                check(path)
        report = output.getvalue()
        self.assertEqual(report.count("distance 4.00000000 mm"), 2)
        self.assertIn("scalp boundary faces, open edges, edges shared by >2 faces: 4 0 0", report)
        self.assertIn("CSF/GM faces, open edges, edges shared by >2 faces: 1 3 0", report)
        with self.assertRaisesRegex(ValueError, "Non-manifold"):
            layer_faces(np.vstack([elem, elem[-1]]))
