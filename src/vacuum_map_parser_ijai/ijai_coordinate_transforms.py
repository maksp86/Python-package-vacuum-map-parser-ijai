"""Module for transforming coordinates."""
from vacuum_map_parser_base.map_data import Point

import vacuum_map_parser_ijai.RobotMap_pb2 as RobotMap


class Transformer: # pylint: disable=E1101
    """Class for transforming coordinates."""

    def __init__(self, robotmap: RobotMap.RobotMap):
        self.map_head = robotmap.mapHead
        span_x = self.map_head.maxX - self.map_head.minX
        span_y = self.map_head.maxY - self.map_head.minY
        if span_x <= 0 or span_y <= 0:
            raise ValueError(
                "Invalid IJAI map bounds: "
                f"min=({self.map_head.minX}, {self.map_head.minY}), "
                f"max=({self.map_head.maxX}, {self.map_head.maxY})")
        if self.map_head.sizeX <= 0 or self.map_head.sizeY <= 0:
            raise ValueError(
                "Invalid IJAI map size: "
                f"{self.map_head.sizeX}x{self.map_head.sizeY}")
        self.to_image_multiplier = Point(
            self.map_head.sizeX / span_x, self.map_head.sizeY / span_y)

    def map_to_image(self, pt: Point) -> Point:
        return Point((pt.x - self.map_head.minX) * self.to_image_multiplier.x,
                     (pt.y - self.map_head.minY) * self.to_image_multiplier.y)

    def image_to_map_x(self, x: int) -> float:
        return x/self.to_image_multiplier.x + self.map_head.minX

    def image_to_map_y(self, y: int) -> float:
        return y/self.to_image_multiplier.y + self.map_head.minY
