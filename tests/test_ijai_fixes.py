"""Regression tests for the library-side fixes derived from Mi Home plugins."""

import base64
import unittest
import zlib

from vacuum_map_parser_base.config.color import ColorsPalette
from vacuum_map_parser_base.config.drawable import Drawable
from vacuum_map_parser_base.config.image_config import ImageConfig, TrimConfig
from vacuum_map_parser_base.config.size import Sizes

from vacuum_map_parser_ijai import RobotMap_pb2 as RobotMap
from vacuum_map_parser_ijai.aes_decryptor import aes_encrypt, decrypt, gen_md5_key
from vacuum_map_parser_ijai.ijai_coordinate_transforms import Transformer
from vacuum_map_parser_ijai.image_parser import IjaiImageParser
from vacuum_map_parser_ijai.map_data_parser import IjaiMapDataParser
from vacuum_map_parser_ijai.status_mapping import (
    get_status_mapping,
    is_EncryptKeyTypeHex_model,
    is_K3_model,
    is_map_encrypted_model,
)

KEY_INPUTS = {
    "wifi_info_sn": "ABCDEFGHIJKLMNOPQ",
    "owner_id": "123456789",
    "device_id": "987654321",
    "model": "ijai.vacuum.v20",
    "device_mac": "AA:BB:CC:DD:EE:FF",
}


def make_parser() -> IjaiMapDataParser:
    return IjaiMapDataParser(ColorsPalette(), Sizes(), [Drawable.PATH], ImageConfig(), [])


class KeyInputTest(unittest.TestCase):
    def test_missing_input_is_reported_explicitly(self):
        inputs = dict(KEY_INPUTS)
        inputs["wifi_info_sn"] = None  # type: ignore[assignment]
        with self.assertRaisesRegex(ValueError, "wifi_sn"):
            gen_md5_key(**inputs)  # type: ignore[arg-type]

    def test_wrapped_base64_is_accepted(self):
        key = gen_md5_key(**KEY_INPUTS)
        plaintext = "08011203abcdef"
        encoded = aes_encrypt(plaintext, key).encode("ascii")
        wrapped = b"\n".join(encoded[i : i + 16] for i in range(0, len(encoded), 16))
        self.assertEqual(decrypt(wrapped, **KEY_INPUTS), bytes.fromhex(plaintext))

    def test_non_base64_payload_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "base64"):
            decrypt(b"not-base64!!", **KEY_INPUTS)

    def test_raw_aes_ciphertext_is_accepted(self):
        key = gen_md5_key(**KEY_INPUTS)
        plaintext = "08011203abcdef"
        ciphertext = base64.b64decode(aes_encrypt(plaintext, key))
        expected = bytes.fromhex(plaintext)
        self.assertEqual(decrypt(ciphertext, **KEY_INPUTS), expected)
        self.assertEqual(decrypt(base64.b64encode(ciphertext), **KEY_INPUTS), expected)


class FormatDetectionTest(unittest.TestCase):
    def test_raw_zlib_map_needs_no_key_inputs(self):
        payload = b"\x08\x01\x12\x03abc"
        raw = zlib.compress(payload)
        self.assertEqual(make_parser().unpack_map(raw), payload)

    def test_decrypted_protobuf_without_zlib_is_returned(self):
        key = gen_md5_key(**KEY_INPUTS)
        plaintext = "0801"
        encoded = aes_encrypt(plaintext, key).encode("ascii")
        result = make_parser().unpack_map(encoded, **KEY_INPUTS)
        self.assertEqual(result, bytes.fromhex(plaintext))

    def test_raw_aes_ciphertext_with_zlib_is_unwrapped(self):
        key = gen_md5_key(**KEY_INPUTS)
        protobuf = b"\x08\x01\x12\x03abc"
        ciphertext = base64.b64decode(aes_encrypt(zlib.compress(protobuf).hex(), key))
        self.assertEqual(make_parser().unpack_map(ciphertext, **KEY_INPUTS), protobuf)

    def test_v10_base64_wrapper_after_aes_is_unwrapped(self):
        key = gen_md5_key(**KEY_INPUTS)
        protobuf = b"\x08\x01\x12\x03abc"
        inner = base64.b64encode(zlib.compress(protobuf)).decode("ascii")
        encoded = aes_encrypt(inner.encode("ascii").hex(), key).encode("ascii")
        self.assertEqual(make_parser().unpack_map(encoded, **KEY_INPUTS), protobuf)

    def test_raw_protobuf_is_passed_through(self):
        protobuf = b"\x08\x01\x12\x03abc"
        self.assertEqual(make_parser().unpack_map(protobuf), protobuf)

    def test_parsers_do_not_share_protobuf_state(self):
        first, second = make_parser(), make_parser()
        self.assertIsNot(first.robot_map, second.robot_map)


class PixelTypeTest(unittest.TestCase):
    def test_negative_pixel_types_are_decoded(self):
        parser = IjaiImageParser(ColorsPalette(), ImageConfig(), [])
        for pixel in (
            IjaiImageParser.MAP_PATCH,
            IjaiImageParser.MAP_CARPET,
            IjaiImageParser.MAP_PATCH_CARPET,
            IjaiImageParser.MAP_OBSTACLE,
            IjaiImageParser.MAP_IGNORED_OBSTACLE,
        ):
            with self.subTest(pixel=pixel):
                image, rooms, cleaned = parser.parse(bytes([pixel]), 1, 1)
                self.assertIsNotNone(image)
                color = tuple(parser.color_map[pixel])
                expected = color if len(color) == 4 else color + (255,)
                self.assertEqual(image.getpixel((0, 0)), expected)
                self.assertEqual(rooms, {})
                self.assertEqual(cleaned, set())


class BeautifyTest(unittest.TestCase):
    def test_non_painted_map_runs_beautify_pipeline(self):
        robot_map = RobotMap.RobotMap()
        head = robot_map.mapHead
        head.mapHeadId = 1
        head.sizeX = head.sizeY = 20
        head.minX = head.minY = -1
        head.maxX = head.maxY = 1
        head.resolution = 0.1

        pixels = bytearray(20 * 20)
        for y in range(4, 16):
            for x in range(4, 16):
                pixels[y * 20 + x] = 128
        for i in range(20):
            pixels[3 * 20 + i] = pixels[16 * 20 + i] = 127
            pixels[i * 20 + 3] = pixels[i * 20 + 16] = 127
        robot_map.mapData.mapData = bytes(pixels)

        chain = robot_map.roomChain.add()
        chain.roomId = 10
        for x, y in ((4, 4), (15, 4), (15, 15), (4, 15)):
            point = chain.points.add()
            point.x, point.y = x, y

        map_data = make_parser().parse(robot_map.SerializeToString())
        self.assertEqual(map_data.image.data.size, (20, 20))
        self.assertEqual(list(map_data.rooms), [10])


class InputValidationTest(unittest.TestCase):
    def test_truncated_map_is_rejected(self):
        parser = IjaiImageParser(ColorsPalette(), ImageConfig(), [])
        with self.assertRaisesRegex(ValueError, "Truncated"):
            parser.parse(b"\x00", 2, 2)

        robot_map = RobotMap.RobotMap()
        head = robot_map.mapHead
        head.sizeX = head.sizeY = 10
        head.minX = head.minY = 0.0
        head.maxX = head.maxY = 1.0
        robot_map.mapData.mapData = bytes(10)
        with self.assertRaisesRegex(ValueError, "Truncated"):
            make_parser().parse(robot_map.SerializeToString())

    def test_frame_without_map_head_is_rejected(self):
        robot_map = RobotMap.RobotMap()
        robot_map.mapData.mapData = bytes(100)
        with self.assertRaisesRegex(ValueError, "no mapHead"):
            make_parser().parse(robot_map.SerializeToString())

    def test_frame_without_raster_is_rejected(self):
        robot_map = RobotMap.RobotMap()
        head = robot_map.mapHead
        head.sizeX = head.sizeY = 10
        head.minX = head.minY = 0.0
        head.maxX = head.maxY = 1.0
        head.resolution = 0.1
        with self.assertRaisesRegex(ValueError, "no raster"):
            make_parser().parse(robot_map.SerializeToString())

    def test_degenerate_bounds_are_rejected(self):
        robot_map = type("RobotMap", (), {})()
        robot_map.mapHead = type(
            "Head",
            (),
            {
                "sizeX": 800,
                "sizeY": 800,
                "minX": 0.0,
                "maxX": 0.0,
                "minY": 0.0,
                "maxY": 1.0,
            },
        )()
        with self.assertRaisesRegex(ValueError, "Invalid IJAI map bounds"):
            Transformer(robot_map)

    def test_out_of_image_vacuum_position_returns_none(self):
        for x, y in ((-1, 0), (-0.5, 0), (0, -0.5), (1, 0)):
            with self.subTest(x=x, y=y):
                point = type("Point", (), {"x": x, "y": y})()
                self.assertIsNone(IjaiImageParser.get_current_vacuum_room(b"\x0a", point, 1))

    def test_trimmed_to_empty_returns_no_image(self):
        parser = IjaiImageParser(ColorsPalette(), ImageConfig(trim=TrimConfig(left=60, right=60)), [])
        self.assertEqual(parser.parse(b"\x00" * 100, 100, 1), (None, {}, set()))

    def test_non_positive_scale_is_rejected(self):
        parser = IjaiImageParser(ColorsPalette(), ImageConfig(scale=0), [])
        with self.assertRaisesRegex(ValueError, "scale"):
            parser.parse(b"\x00", 1, 1)


class RoomIdBandsTest(unittest.TestCase):
    def test_custom_room_id_bands_are_honored(self):
        bands = (200, 220, 250, 270)
        map_data = bytes([205])  # selected room 205 -> normalized room 205
        point = type("Point", (), {"x": 0, "y": 0})()
        self.assertEqual(
            IjaiImageParser.get_current_vacuum_room(map_data, point, 1, bands),
            205,
        )
        self.assertIsNone(IjaiImageParser.get_current_vacuum_room(map_data, point, 1))


class ModelRegistryTest(unittest.TestCase):
    def test_plugin_flags_from_new_models(self):
        self.assertTrue(is_K3_model("xiaomi.vacuum.b106bk"))
        self.assertTrue(is_EncryptKeyTypeHex_model("xiaomi.vacuum.b106bk"))
        self.assertTrue(is_K3_model("xiaomi.vacuum.d106gl"))
        self.assertTrue(is_EncryptKeyTypeHex_model("xiaomi.vacuum.d106gl"))
        self.assertTrue(is_K3_model("xiaomi.vacuum.b106eu"))
        self.assertTrue(is_EncryptKeyTypeHex_model("xiaomi.vacuum.b106eu"))
        self.assertTrue(is_K3_model("ijai.vacuum.v18"))
        self.assertFalse(is_K3_model("xiaomi.vacuum.c101eu"))
        # viomi.vacuum.v45 (plugin 1008219) is not K3 and uses a plain key.
        self.assertFalse(is_K3_model("viomi.vacuum.v45"))
        self.assertFalse(is_EncryptKeyTypeHex_model("viomi.vacuum.v45"))

    def test_encryption_support_registry(self):
        self.assertIs(is_map_encrypted_model("ijai.vacuum.v10"), False)
        self.assertIs(is_map_encrypted_model("ijai.vacuum.v3"), True)
        self.assertIs(is_map_encrypted_model("szkj.vacuum.mjfc01"), False)
        self.assertIs(is_map_encrypted_model("viomi.vacuum.v45"), False)
        self.assertIsNone(is_map_encrypted_model("unknown.vacuum.v1"))

    def test_non_ijai_status_quirks_are_not_in_registry(self):
        for model in ("xiaomi.vacuum.ov43gb", "xiaomi.vacuum.c102gl", "xiaomi.vacuum.d103cn", "xiaomi.vacuum.b108gl"):
            with self.subTest(model=model):
                self.assertEqual(get_status_mapping(model).piid, 1)
        self.assertEqual(get_status_mapping("ijai.vacuum.v3").piid, 1)


if __name__ == "__main__":
    unittest.main()
