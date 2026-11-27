"""Module that provides mapping for status property"""

from dataclasses import dataclass


@dataclass
class IjaiVacuumStatusMapping:
    """Dataclass containing mapping for status property"""

    # vacuum service id
    siid: int = 2

    # status property id in vacuum service
    piid: int = 1

    # idle_at is status property values from https://home.miot-spec.com/spec/model
    # 0,1,2,4,8,10 are common idle states for most ijai/xiaomi miot robot-vacuums
    idle_at: tuple[int, ...] = (0, 1, 2, 4, 8, 10)


# Dreame and Xiaomi-JSON devices use their own parsers, so their status
# quirks do not belong here. All IJAI models use siid=2/piid=1.
_NON_STANDARD_STATUS_PROP: list[tuple[list[str], IjaiVacuumStatusMapping]] = []

# Flags below follow the Mi Home plugins' isK3()/isEncryptKeyTypeHex() lists.
# Suffixes are normalized to the plugins' ProjectType codes.
_IsEncryptKeyTypeHex_Models = {
    "v1",
    "v2",
    "v3",
    "v13",
    "v15",
    "v17",
    "v18",
    "v19",
    "sz02",
    "tr",
    "eu",
    "b106",  # b106 covers b106bk/b106eu/b106tr
    "c101",
    "c101eu",
    "c103",
    "c104",
    "cmv3",
    "d106gl",
    "v14",
    "v48",
    "v49",
    "v60",
    "a2403",
    "a2404",
    "a2509",
}

_K3_Models = {
    "v13",
    "v14",
    "v15",
    "v17",
    "v18",
    "v19",
    "v21",
    "sz02",
    "tr",
    "eu",
    "b106",  # b106 covers b106bk/b106eu/b106tr
    "c101",
    "c103",
    "c104",
    "cmv3",
    "d106gl",
    # c101eu is deliberately absent: its own plugin (xiaomi.vacuum.c101eu)
    # lists only v14/v21/c101/c103 in isK3(), so it uses the legacy endpoint.
}

# Suffix -> plugin ProjectType code for devices whose Mi Home plugin uses a
# different code than the MIoT model suffix.
_MODEL_CODE_ALIASES = {
    "b106bk": "b106",
    "b106eu": "b106",
    "b106tr": "b106",
}

# Models whose spec exposes siid 7 / piid 55 (map-encrypt). Used by the
# format detector in map_data_parser; unknown models keep legacy behavior.
_MAP_ENCRYPT_MODELS = {
    "ijai.vacuum.v1",
    "ijai.vacuum.v2",
    "ijai.vacuum.v3",
    "ijai.vacuum.v13",
    "ijai.vacuum.v14",
    "ijai.vacuum.v15",
    "ijai.vacuum.v17",
    "ijai.vacuum.v18",
    "ijai.vacuum.v19",
    "xiaomi.vacuum.b106bk",
    "xiaomi.vacuum.b106eu",
    "xiaomi.vacuum.c101",
    "xiaomi.vacuum.c101eu",
    "xiaomi.vacuum.c103",
    "xiaomi.vacuum.c104",
    "xiaomi.vacuum.d106gl",
    "deerma.vacuum.a2403",
    "deerma.vacuum.a2404",
    "deerma.vacuum.a2509",
    "viomi.vacuum.v49",
    "viomi.vacuum.v60",
    "roidmi.vacuum.v62",
    "szkj.vacuum.fc01eu",
    "chuangmi.vacuum.719a02",
}

# Models that do not expose map-encrypt and upload raw zlib/protobuf frames.
_NO_MAP_ENCRYPT_MODELS = {
    # These devices have the IJAI spec signature but no map-encrypt property.
    "ijai.vacuum.v10",
    "ijai.vacuum.v16",
    "xiaomi.vacuum.b112",
    "xiaomi.vacuum.b112bk",
    "xiaomi.vacuum.b112gl",
    "szkj.vacuum.mjfc01",
    "viomi.vacuum.v45",
}


def model_code(model: str) -> str:
    """Return MIoT model suffix normalized to plugin ProjectType code."""
    suffix = model.split(".")[-1].lower()
    return _MODEL_CODE_ALIASES.get(suffix, suffix)


def is_K3_model(model: str) -> bool:
    return model_code(model) in _K3_Models


def is_EncryptKeyTypeHex_model(model: str) -> bool:
    return model_code(model) in _IsEncryptKeyTypeHex_Models


def is_map_encrypted_model(model: str) -> bool | None:
    """Return encryption support from the model registry, or None if unknown."""
    if model in _NO_MAP_ENCRYPT_MODELS:
        return False
    if model in _MAP_ENCRYPT_MODELS:
        return True
    return None


def get_status_mapping(model: str) -> IjaiVacuumStatusMapping:
    return next(
        (mapping for models, mapping in _NON_STANDARD_STATUS_PROP if model in models), IjaiVacuumStatusMapping()
    )
