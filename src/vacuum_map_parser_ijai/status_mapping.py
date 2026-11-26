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


_NON_STANDARD_STATUS_PROP = [
    (
        [
            "xiaomi.vacuum.c107",
            "xiaomi.vacuum.d101",
            "xiaomi.vacuum.d102gl",
            "xiaomi.vacuum.d102ev",
            "xiaomi.vacuum.d109gl",
        ],
        IjaiVacuumStatusMapping(idle_at=(1, 2, 5, 9, 11, 12, 13, 14, 15, 18))
    ),

    (
        [
            "xiaomi.vacuum.c108"
        ],
        IjaiVacuumStatusMapping(idle_at=(1, 3, 4, 5, 7))
    ),

    (
        [
            "xiaomi.vacuum.b108gl"
        ],
        IjaiVacuumStatusMapping(idle_at=(1, 2, 5, 8, 10))
    ),

    (
        [
            "xiaomi.vacuum.c102gl",
            "xiaomi.vacuum.c102cn",
            "xiaomi.vacuum.d103cn",
            "xiaomi.vacuum.d110ch",
        ],
        IjaiVacuumStatusMapping(piid=2,
                                idle_at=(2, 3, 4, 6, 8, 9, 13, 19, 21, 22, 30))
    ),

    # H50: piid 1 is the firmware version string, status lives at piid 2.
    # See PiotrMachowski/...-Xiaomi-Cloud-Map-Extractor#764.
    (
        ["xiaomi.vacuum.ov43gb"],
        IjaiVacuumStatusMapping(piid=2, idle_at=(1, 2, 5, 8, 9, 10))
    )
]

# Model lists below are transcribed from the Mi Home plugins
# (`com.ijai.vacuum.spec.v1`, see progress/04-plugin-algorithms.md).
# Suffixes are normalized to the plugin's internal ProjectType codes.
_IsEncryptKeyTypeHex_Models = {
    "v1", "v2", "v3", "v13", "v15", "v17", "v18", "v19",
    "sz02", "tr", "eu", "b106",  # b106 covers b106bk/b106eu/b106tr
    "c101", "c101eu", "c103", "c104", "cmv3",
    "d106gl", "v14", "v48", "v49", "v60",
    "a2403", "a2404", "a2509",
}

_K3_Models = {
    "v13", "v14", "v15", "v17", "v18", "v19", "v21",
    "sz02", "tr", "eu", "b106",  # b106 covers b106bk/b106eu/b106tr
    "c101", "c103", "c104", "cmv3", "d106gl",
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
    "ijai.vacuum.v1", "ijai.vacuum.v2", "ijai.vacuum.v3",
    "ijai.vacuum.v13", "ijai.vacuum.v14", "ijai.vacuum.v15",
    "ijai.vacuum.v17", "ijai.vacuum.v18", "ijai.vacuum.v19",
    "xiaomi.vacuum.b106bk", "xiaomi.vacuum.b106eu",
    "xiaomi.vacuum.c101", "xiaomi.vacuum.c101eu",
    "xiaomi.vacuum.c103", "xiaomi.vacuum.c104",
    "xiaomi.vacuum.d106gl",
    "deerma.vacuum.a2403", "deerma.vacuum.a2404", "deerma.vacuum.a2509",
    "viomi.vacuum.v49", "viomi.vacuum.v60",
    "roidmi.vacuum.v62", "szkj.vacuum.fc01eu", "szkj.vacuum.mjfc01",
    "chuangmi.vacuum.719a02",
}

# Models that do not expose map-encrypt and upload raw zlib/protobuf frames.
_NO_MAP_ENCRYPT_MODELS = {
    "ijai.vacuum.v10", "ijai.vacuum.v16",
    "xiaomi.vacuum.b112", "xiaomi.vacuum.b112bk", "xiaomi.vacuum.b112gl",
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
    return next((mapping for models,
                 mapping in _NON_STANDARD_STATUS_PROP if model in models),
                IjaiVacuumStatusMapping())
