"""Ijai map image parser."""

import logging

from PIL import Image
from PIL.Image import Image as ImageType
from PIL.Image import Resampling
from vacuum_map_parser_base.config.color import ColorsPalette, SupportedColor
from vacuum_map_parser_base.config.drawable import Drawable
from vacuum_map_parser_base.config.image_config import ImageConfig
from vacuum_map_parser_base.map_data import Point

_LOGGER = logging.getLogger(__name__)


class IjaiImageParser:

    """Ijai map image parser."""

    MAP_OUTSIDE = 0x00
    MAP_WALL = 0xFF  # -1 in the signed map representation
    MAP_SCAN = 0x01
    MAP_NEW_DISCOVERED_AREA = 0x02
    # Negative pixel types from the Mi Home plugin (SCCMapColor) converted to
    # their unsigned byte representation after normalizeMap().
    MAP_PATCH = 0xFE          # -2
    MAP_CARPET = 0xFD         # -3
    MAP_PATCH_CARPET = 0xFC   # -4
    MAP_OBSTACLE = 0xF7       # -9
    MAP_IGNORED_OBSTACLE = 0xE2  # -30
    MAP_ROOM_MIN = 10
    MAP_ROOM_MAX = 59
    MAP_SELECTED_ROOM_MIN = 60
    MAP_SELECTED_ROOM_MAX = 109

    def __init__(
        self,
        palette: ColorsPalette,
        image_config: ImageConfig,
        drawables: list[Drawable],
        room_id_bands: tuple[int, int, int, int] | None = None,
    ):
        self._palette = palette
        self._image_config = image_config
        self._drawables = drawables
        # Some firmware uses room ids outside the historical 10..109 bands.
        # Consumers can override them instead of patching the parser.
        bands = room_id_bands or (
            self.MAP_ROOM_MIN, self.MAP_ROOM_MAX,
            self.MAP_SELECTED_ROOM_MIN, self.MAP_SELECTED_ROOM_MAX,
        )
        self.room_id_min, self.room_id_max, \
            self.selected_room_min, self.selected_room_max = bands
        self.color_map = {
            IjaiImageParser.MAP_OUTSIDE: palette.get_color(SupportedColor.MAP_OUTSIDE),
            IjaiImageParser.MAP_WALL: palette.get_color(SupportedColor.MAP_WALL_V2),
            IjaiImageParser.MAP_SCAN: palette.get_color(SupportedColor.SCAN),
            IjaiImageParser.MAP_NEW_DISCOVERED_AREA: palette.get_color(SupportedColor.NEW_DISCOVERED_AREA),
            IjaiImageParser.MAP_PATCH: palette.get_color(SupportedColor.MAP_INSIDE),
            IjaiImageParser.MAP_CARPET: palette.get_color(SupportedColor.CARPETS),
            IjaiImageParser.MAP_PATCH_CARPET: palette.get_color(SupportedColor.CARPETS),
            IjaiImageParser.MAP_OBSTACLE: palette.get_color(SupportedColor.OBSTACLE),
            IjaiImageParser.MAP_IGNORED_OBSTACLE: palette.get_color(
                SupportedColor.IGNORED_OBSTACLE)}

    def parse(
        self, map_data: bytes, width: int, height: int
    ) -> tuple[ImageType | None, dict[int, tuple[int, int, int, int]], set[int]]:
        if width <= 0 or height <= 0:
            raise ValueError(
                f"Invalid IJAI image dimensions: {width}x{height}")
        if len(map_data) < width * height:
            raise ValueError(
                f"Truncated IJAI map data: {len(map_data)} bytes "
                f"for {width}x{height} pixels")
        rooms: dict[int, tuple[int, int, int, int]] = {}
        cleaned_areas = set()
        room_colors: dict[int, tuple[int, ...]] = {}
        _LOGGER.debug("ijai parser: image_config = %s", self._image_config)
        scale = self._image_config.scale
        for edge in ("left", "right", "top", "bottom"):
            value = getattr(self._image_config.trim, edge)
            if not 0 <= value <= 100:
                raise ValueError(f"Invalid IJAI trim.{edge}: {value}")
        trim_left = int(self._image_config.trim.left * width / 100)
        trim_right = int(self._image_config.trim.right * width / 100)
        trim_top = int(self._image_config.trim.top * height / 100)
        trim_bottom = int(self._image_config.trim.bottom * height / 100)
        trimmed_height = height - trim_top - trim_bottom
        trimmed_width = width - trim_left - trim_right
        if trimmed_width == 0 or trimmed_height == 0:
            return None, {}, set()

        image = Image.new('RGBA', (trimmed_width, trimmed_height))
        pixels = image.load()
        _LOGGER.debug("trim_bottom = %s, trim_top = %s, trim_left = %s, trim_right = %s",
                      trim_bottom, trim_top, trim_left, trim_right)
        unknown_pixels = set()
        for img_y in range(trimmed_height):
            y = trimmed_height - 1 - img_y
            for img_x in range(trimmed_width):
                x = img_x
                pixel_type = map_data[(img_y + trim_bottom)
                                      * width + x + trim_left]
                if pixel_type in self.color_map:
                    pixels[x, y] = self.color_map[pixel_type]
                elif self.room_id_min <= pixel_type <= self.selected_room_max:
                    room_x = img_x + trim_left
                    room_y = img_y + trim_bottom
                    room_number = pixel_type
                    if pixel_type >= self.selected_room_min:
                        room_number = pixel_type - self.selected_room_min + \
                            self.room_id_min
                        cleaned_areas.add(room_number)
                    rooms[room_number] = (room_x, room_y, room_x, room_y) \
                        if room_number not in rooms \
                        else (min(rooms[room_number][0], room_x),
                              min(rooms[room_number][1], room_y),
                              max(rooms[room_number][2], room_x),
                              max(rooms[room_number][3], room_y))
                    color = room_colors.get(room_number)
                    if color is None:
                        color = self._palette.get_room_color(room_number)
                        room_colors[room_number] = color
                    pixels[x, y] = color
                else:
                    pixels[x, y] = self._palette.get_color(
                        SupportedColor.UNKNOWN)
                    unknown_pixels.add(pixel_type)
                    _LOGGER.debug(
                        "unknown pixel [%s,%s] = %s", x, y, pixel_type)
        if self._image_config.scale != 1 and trimmed_width != 0 and trimmed_height != 0:
            image = image.resize(
                (int(trimmed_width * scale), int(trimmed_height * scale)), resample=Resampling.NEAREST)
        if len(unknown_pixels) > 0:
            _LOGGER.warning('unknown pixel_types: %s', unknown_pixels)
        return image, rooms, cleaned_areas

    @staticmethod
    def get_current_vacuum_room(
        map_data: bytes,
        vacuum_position_on_image: Point,
        image_width: int,
        room_id_bands: tuple[int, int, int, int] | None = None,
    ) -> int | None:
        _LOGGER.debug("pos on image: %s", vacuum_position_on_image)
        px = int(vacuum_position_on_image.x)
        py = int(vacuum_position_on_image.y)
        if px < 0 or py < 0 or px >= image_width or \
                (py + 1) * image_width > len(map_data):
            return None
        pixel_type = map_data[py * image_width + px]
        room_min, room_max, selected_min, selected_max = room_id_bands or (
            IjaiImageParser.MAP_ROOM_MIN, IjaiImageParser.MAP_ROOM_MAX,
            IjaiImageParser.MAP_SELECTED_ROOM_MIN,
            IjaiImageParser.MAP_SELECTED_ROOM_MAX,
        )
        if room_min <= pixel_type <= room_max:
            return pixel_type
        if selected_min <= pixel_type <= selected_max:
            return pixel_type - selected_min + room_min
        return None
