"""Regression tests for the Netgen .vol boundary-record parser."""
from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from netgen_vol_to_gmsh import convert, parse_vol


class NetgenVolAdapterTests(unittest.TestCase):
    def write_fixture(self, directory: Path) -> Path:
        path = directory / "tetra.vol"
        path.write_text("""mesh3d
dimension
3
geomtype
0
points
4
0 0 0
1 0 0
0 1 0
0 0 1
bcnames
3
1 inlet
2 outlet
3 wall
surfaceelementsuv
4
3 1 1 0 3 1 3 2 2.32711e-11 2.5 0 2.42 0.232711 2.5
2 2 1 0 3 1 2 4
3 3 1 0 3 2 3 4
4 3 1 0 3 3 1 4
volumeelements
1
1 4 1 2 3 4
endmesh
""", encoding="utf-8")
        return path

    def test_surface_number_is_not_hard_coded(self):
        with tempfile.TemporaryDirectory() as temp:
            source = self.write_fixture(Path(temp))
            points, names, surfaces, tetrahedra = parse_vol(source)
            self.assertEqual(len(points), 4)
            self.assertEqual(names, {1: "inlet", 2: "outlet", 3: "wall"})
            self.assertEqual(len(surfaces), 4)
            self.assertEqual(len(tetrahedra), 1)

    def test_mesh_converts_and_preserves_boundary_groups(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = self.write_fixture(root)
            output = root / "mesh.msh"
            manifest = convert(source, output)
            self.assertEqual(manifest["tetrahedron_count"], 1)
            self.assertEqual(manifest["connected_components"], 1)
            self.assertEqual(set(manifest["physical_groups"]), {"inlet", "outlet", "wall"})
            self.assertTrue(output.read_text(encoding="ascii").startswith("$MeshFormat"))

    def test_linear_quad_is_split_into_two_triangles(self):
        with tempfile.TemporaryDirectory() as temp:
            source = self.write_fixture(Path(temp))
            text = source.read_text(encoding="utf-8")
            text = text.replace("3 1 1 0 3 1 3 2 2.32711e-11 2.5 0 2.42 0.232711 2.5", "3 1 1 0 4 1 3 2 4 2.32711e-11 2.5 0 2.42 0.232711 2.5")
            text = text.replace("4\n1 1 1 0 4", "4\n1 1 1 0 4")
            source.write_text(text, encoding="utf-8")
            _, _, surfaces, _ = parse_vol(source)
            self.assertEqual(len(surfaces), 5)
            self.assertEqual(surfaces[0][1], [1, 3, 2])
            self.assertEqual(surfaces[1][1], [1, 2, 4])


if __name__ == "__main__":
    unittest.main()
