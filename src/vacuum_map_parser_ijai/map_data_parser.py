"""Ijai map parser."""

import base64
import binascii
import logging
import math
import zlib
from typing import Any

from google.protobuf.message import DecodeError
from vacuum_map_parser_base.config.color import ColorsPalette
from vacuum_map_parser_base.config.drawable import Drawable
from vacuum_map_parser_base.config.image_config import ImageConfig
from vacuum_map_parser_base.config.size import Sizes
from vacuum_map_parser_base.config.text import Text
from vacuum_map_parser_base.map_data import Area, ImageData, MapData, Path, Point, Room, Wall, Zone
from vacuum_map_parser_base.map_data_parser import MapDataParser

import vacuum_map_parser_ijai.beautify_min as Beautify
import vacuum_map_parser_ijai.RobotMap_pb2 as RobotMap

from .aes_decryptor import decrypt
from .ijai_coordinate_transforms import Transformer
from .image_parser import IjaiImageParser

_LOGGER = logging.getLogger(__name__)


class IjaiMapDataParser(MapDataParser):
    """Ijai map parser."""

    POSITION_UNKNOWN = 1100
    VIRTUALWALL_TYPE_WALL = 2
    VIRTUALWALL_TYPE_NO_MOP = 6
    VIRTUALWALL_TYPE_NO_GO = 3

    # pylint: disable=E1101

    def __init__(
        self,
        palette: ColorsPalette,
        sizes: Sizes,
        drawables: list[Drawable],
        image_config: ImageConfig,
        texts: list[Text],
        room_id_bands: tuple[int, int, int, int] | None = None,
    ):
        super().__init__(palette, sizes, drawables, image_config, texts)
        # Protobuf state must be per-parser: two vacuum instances must not
        # overwrite each other's map while parsing concurrently.
        self.robot_map = RobotMap.RobotMap()
        self._room_id_bands = room_id_bands
        self._image_parser = IjaiImageParser(palette, image_config, drawables, room_id_bands)

    def unpack_map(self, raw_encoded: bytes, *args: Any, **kwargs: Any) -> bytes:
        """Decode an IJAI map payload into protobuf bytes.

        Supported payloads:
        * raw zlib → protobuf (unencrypted uploads, e.g. ijai.v2/v10);
        * base64 or raw AES-ECB → hex → zlib → protobuf (cloud formats);
        * already-decrypted protobuf.
        """
        if raw_encoded[:2] in (b"\x78\x9c", b"\x78\x01", b"\x78\xda"):
            return zlib.decompress(raw_encoded)
        # Callers may pass an already-decoded protobuf from their own cache.
        if raw_encoded[:1] == b"\x08":
            return raw_encoded

        wifi_sn = kwargs.get("wifi_sn") or kwargs.get("wifi_info_sn")
        if not isinstance(wifi_sn, str) or not wifi_sn:
            raise ValueError("Missing or invalid map key input: wifi_sn")
        decrypted = decrypt(
            raw_encoded,
            wifi_sn,
            kwargs["owner_id"],
            kwargs["device_id"],
            kwargs["model"],
            kwargs["device_mac"],
        )
        if decrypted[:2] in (b"\x78\x9c", b"\x78\x01", b"\x78\xda"):
            return zlib.decompress(decrypted)
        # ijai.v10 adds a base64 layer after AES. Trying here leaves the
        # common path untouched.
        if decrypted:
            try:
                inner = base64.b64decode(b"".join(decrypted.split()), validate=True)
            except (binascii.Error, ValueError):  # pragma: no cover - defensive
                inner = b""
            if inner[:2] in (b"\x78\x9c", b"\x78\x01", b"\x78\xda"):
                return zlib.decompress(inner)
            if inner[:1] == b"\x08":
                return inner
        # Some firmware uploads the protobuf directly after unpadding.
        return decrypted

    def parse(self, raw: bytes, *args: Any, **kwargs: Any) -> MapData:
        map_data = MapData(0, 1)

        try:
            self.robot_map.ParseFromString(raw)
        except DecodeError as err:
            raise ValueError("Invalid IJAI protobuf payload") from err
        # pylint: disable=W0201
        self.coord_transformer = Transformer(self.robot_map)

        if hasattr(self.robot_map, "mapData"):
            map_data.image, map_data.rooms, map_data.cleaned_rooms = self._parse_image()

        if hasattr(self.robot_map, "historyPose"):
            map_data.path = self._parse_history()

        if hasattr(self.robot_map, "chargeStation"):
            station = self.robot_map.chargeStation
            map_data.charger = Point(x=station.x, y=station.y, a=station.phi * 180 / math.pi)
            _LOGGER.debug("charger: %s", map_data.charger)

        if hasattr(self.robot_map, "currentPose"):
            pose = self.robot_map.currentPose
            map_data.vacuum_position = Point(x=pose.x, y=pose.y, a=pose.phi * 180 / math.pi)
            _LOGGER.debug("vacuum: %s", map_data.vacuum_position)

        if (
            hasattr(self.robot_map, "mapInfo")
            and hasattr(self.robot_map, "roomDataInfo")
            and map_data.rooms is not None
        ):
            self._parse_rooms(map_data.rooms)

        if hasattr(self.robot_map, "virtualWalls"):
            map_data.walls, map_data.no_go_areas, map_data.no_mopping_areas = self._parse_restricted_areas()

        if hasattr(self.robot_map, "areasInfo"):
            map_data.zones = self._parse_cleaning_zones()

        if hasattr(self.robot_map, "navigationPoints"):
            map_data.goto = self._parse_goto_point()

        if map_data.rooms is not None:
            _LOGGER.debug("rooms: %s", [str(room) for number, room in map_data.rooms.items()])
            if map_data.rooms is not None and len(map_data.rooms) > 0 and map_data.vacuum_position is not None:
                vacuum_position_on_image = self.coord_transformer.map_to_image(map_data.vacuum_position)
                map_data.vacuum_room = IjaiImageParser.get_current_vacuum_room(
                    self.robot_map.mapData.mapData,
                    vacuum_position_on_image,
                    self.robot_map.mapHead.sizeX,
                    self._room_id_bands,
                )
                if map_data.vacuum_room is not None and map_data.vacuum_room in map_data.rooms:
                    map_data.vacuum_room_name = map_data.rooms[map_data.vacuum_room].name
                _LOGGER.debug("current vacuum room: %s", map_data.vacuum_room)

        if map_data.image is not None and not map_data.image.is_empty:
            self._image_generator.draw_map(map_data)

        return map_data

    def _parse_image(self) -> tuple[ImageData, dict[int, Room], set[int]]:
        image_left = 0
        image_top = 0
        image_width = self.robot_map.mapHead.sizeX
        image_height = self.robot_map.mapHead.sizeY
        if image_width <= 0 or image_height <= 0:
            raise ValueError(f"Invalid IJAI map dimensions: {image_width}x{image_height}")
        image_size = image_height * image_width
        map_pixels = self.robot_map.mapData.mapData
        if len(map_pixels) < image_size:
            raise ValueError(
                f"Truncated IJAI map data: {len(map_pixels)} bytes " f"for {image_width}x{image_height} pixels"
            )
        _LOGGER.debug("width: %d, height: %d", image_width, image_height)

        # Apply the plugin's non-painted-map transformation. The set check
        # is equivalent to the old symmetric-difference test but cheaper.
        if set(map_pixels) == {0, 128, 127} and len(self.robot_map.roomChain) > 0 and self.robot_map.mapType == 0:
            buautify_obj = Beautify.BeautifyMap(self.robot_map.mapHead)
            buautify_obj.setMap(self.robot_map.mapData)
            buautify_obj.transform()
            buautify_obj.roomColorByChain(self.robot_map.roomChain)
            buautify_obj.fillInternalObstacles()
            buautify_obj.normalizeMap()
            self.robot_map.mapData.mapData = bytes(buautify_obj.getMap())
            map_pixels = self.robot_map.mapData.mapData

        image, rooms_raw, cleaned_areas = self._image_parser.parse(map_pixels, image_width, image_height)
        if image is None:
            image = self._image_generator.create_empty_map_image()
        _LOGGER.debug("img: number of rooms: %d, numbers: %s", len(rooms_raw), rooms_raw.keys())
        rooms = {}
        for number, room in rooms_raw.items():
            rooms[number] = Room(
                self.coord_transformer.image_to_map_x(room[0] + image_left),
                self.coord_transformer.image_to_map_y(room[1] + image_top),
                self.coord_transformer.image_to_map_x(room[2] + image_left),
                self.coord_transformer.image_to_map_y(room[3] + image_top),
                number,
            )
        return (
            ImageData(
                image_size,
                image_top,
                image_left,
                image_height,
                image_width,
                self._image_config,
                image,
                self.coord_transformer.map_to_image,
            ),
            rooms,
            cleaned_areas,
        )

    def _parse_history(self) -> Path:
        path_points = []
        for pt in self.robot_map.historyPose.points:
            path_points.append(Point(x=pt.x, y=pt.y))
        return Path(len(path_points), 1, 0, [path_points])

    def _parse_restricted_areas(self) -> tuple[list[Wall], list[Area], list[Area]]:
        walls = []
        no_go_areas = []
        no_mop_areas = []

        for virtualWall in self.robot_map.virtualWalls:
            if len(virtualWall.points) < 4:
                _LOGGER.warning("Skipping virtual wall with %d points", len(virtualWall.points))
                continue
            p1, p2, p3, p4 = virtualWall.points[:4]

            if virtualWall.type == IjaiMapDataParser.VIRTUALWALL_TYPE_WALL:
                walls.append(Wall(p1.x, p1.y, p3.x, p3.y))
            elif virtualWall.type == IjaiMapDataParser.VIRTUALWALL_TYPE_NO_GO:
                no_go_areas.append(Area(p1.x, p1.y, p2.x, p2.y, p3.x, p3.y, p4.x, p4.y))
            elif virtualWall.type == IjaiMapDataParser.VIRTUALWALL_TYPE_NO_MOP:
                no_mop_areas.append(Area(p1.x, p1.y, p2.x, p2.y, p3.x, p3.y, p4.x, p4.y))
        return walls, no_go_areas, no_mop_areas

    def _parse_cleaning_zones(self) -> list[Zone]:
        zones = []
        for areaInfo in self.robot_map.areasInfo:
            if len(areaInfo.points) < 3:
                _LOGGER.warning("Skipping zone with %d points", len(areaInfo.points))
                continue
            zones.append(Zone(areaInfo.points[0].x, areaInfo.points[0].y, areaInfo.points[2].x, areaInfo.points[2].y))
        return zones

    def _parse_goto_point(self) -> Point | None:
        for navigationPoint in self.robot_map.navigationPoints:
            if (
                navigationPoint.status == 0
                and navigationPoint.pointType == 1
                and navigationPoint.x != 1100.0  # outside map
                and navigationPoint.y != 1100.0
            ):
                return Point(navigationPoint.x, navigationPoint.y, navigationPoint.phi * 180 / math.pi)
        return None

    def _parse_rooms(self, map_data_rooms: dict[int, Room]) -> None:
        map_id = self.robot_map.mapHead.mapHeadId
        # A stored (non-active) map may be absent from mapInfo. The map name is
        # used for logging only, so a missing entry must not abort parsing.
        current_map = next(
            (map_data for map_data in self.robot_map.mapInfo if map_data.mapHeadId == map_id),
            None,
        )
        if current_map is not None:
            _LOGGER.debug("map#%d: %s", current_map.mapHeadId, current_map.mapName)
        for r in self.robot_map.roomDataInfo:
            if map_data_rooms is not None and r.roomId in map_data_rooms:
                map_data_rooms[r.roomId].name = r.roomName
                map_data_rooms[r.roomId].pos_x = r.roomNamePost.x
                map_data_rooms[r.roomId].pos_y = r.roomNamePost.y

            room_text_pos = Point(r.roomNamePost.x, r.roomNamePost.y)
            _LOGGER.debug("room#%d: %s %s", r.roomId, r.roomName, room_text_pos)
