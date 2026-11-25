"""Regression tests for IjaiMapDataParser._parse_rooms.

The tests intentionally isolate the method from the parser's heavyweight
dependencies (Pillow, protobuf, pycryptodome) by compiling it directly from
the source file. This keeps the suite runnable without a fully provisioned
Home Assistant environment while still exercising the shipped code.
"""

import ast
import pathlib
import types
import unittest

SOURCE = (
    pathlib.Path(__file__).resolve().parents[1]
    / "src"
    / "vacuum_map_parser_ijai"
    / "map_data_parser.py"
)


def _load_parse_rooms():
    tree = ast.parse(SOURCE.read_text(encoding="utf-8"))
    cls = next(
        node for node in tree.body
        if isinstance(node, ast.ClassDef) and node.name == "IjaiMapDataParser"
    )
    method = next(
        node for node in cls.body
        if isinstance(node, ast.FunctionDef) and node.name == "_parse_rooms"
    )
    method.decorator_list = []
    namespace = {
        "_LOGGER": types.SimpleNamespace(debug=lambda *args, **kwargs: None),
        "Point": lambda x, y, a=None: (x, y, a),
        "Room": object,
    }
    exec(
        compile(ast.Module(body=[method], type_ignores=[]), str(SOURCE), "exec"),
        namespace,
    )

    class FakeParser:
        robot_map = None

        _parse_rooms = staticmethod(namespace["_parse_rooms"])

    namespace["IjaiMapDataParser"] = FakeParser
    return FakeParser


class ParseRoomsTest(unittest.TestCase):
    def setUp(self):
        self.parser = _load_parse_rooms()
        self.room = types.SimpleNamespace(name="", pos_x=0, pos_y=0)
        self.room_info = types.SimpleNamespace(
            roomId=1,
            roomName="Kitchen",
            roomNamePost=types.SimpleNamespace(x=12, y=34),
        )

    def test_missing_current_map_does_not_break_room_naming(self):
        """Stored maps are not guaranteed to appear in mapInfo (issue #3)."""
        self.parser.robot_map = types.SimpleNamespace(
            mapHead=types.SimpleNamespace(mapHeadId=7),
            mapInfo=[],
            roomDataInfo=[self.room_info],
        )

        self.parser._parse_rooms({1: self.room})

        self.assertEqual(self.room.name, "Kitchen")
        self.assertEqual(self.room.pos_x, 12)
        self.assertEqual(self.room.pos_y, 34)

    def test_matching_current_map_keeps_room_naming(self):
        self.parser.robot_map = types.SimpleNamespace(
            mapHead=types.SimpleNamespace(mapHeadId=7),
            mapInfo=[types.SimpleNamespace(mapHeadId=7, mapName="Home")],
            roomDataInfo=[self.room_info],
        )

        self.parser._parse_rooms({1: self.room})

        self.assertEqual(self.room.name, "Kitchen")


if __name__ == "__main__":
    unittest.main()
