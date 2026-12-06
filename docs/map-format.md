# IJAI map format

Payload pipeline and parser behaviour. Reference implementation:
`com.ijai.vacuum.spec.v1` (Mi Home plugin).

```
URL -> FDS bytes -> AES (optional) -> hex -> zlib -> RobotMap -> raster -> MapData
```

Layer set varies per device. Detection is content-based, not model-based.

## 1. Endpoints

| Endpoint | Condition | Helper |
|---|---|---|
| `/v2/home/get_interim_file_url_pro` | `isK3()` true | `is_K3_model(model)` |
| `getInterimFileUrl()` (SDK, legacy) | otherwise | `is_K3_model(model)` false |

The parser does not call the cloud; the flags exist for the integration that
resolves the URL. Room bands and pixel decoding are independent of the endpoint.

## 2. Key derivation

AES-128-ECB, PKCS7. Key never transmitted.

```python
temp_string = f"{wifi_sn}+{owner_id}+{device_id}"   # gen_md5_key()
pjstr       = device_mac.lower().replace(":", "")   # md5key()
suffix      = model.split(".")[-1].lower()          # "06EU" -> "06eu"
if len(suffix) == 2:   suffix = "00" + suffix       # "eu"   -> "00eu"
elif len(suffix) == 3: suffix = "0" + suffix
elif len(suffix) > 4:  suffix = suffix[-4:]
aeskey      = aes_encrypt(temp_string, pjstr + suffix)   # base64(AES-ECB(temp_string))
digest      = md5(aeskey.encode()).hexdigest()           # 32 hex chars
key         = digest if is_EncryptKeyTypeHex_model(model) else digest[8:-8].upper()
```

| Key form | Length | Decoding |
|---|---|---|
| hex | 32 chars | `bytes.fromhex(key)` -> 16 bytes |
| sliced | 16 chars | `key.encode("utf-8")` -> 16 bytes |

`aes_decrypt()` unpads, then applies `bytes.fromhex()` to the plaintext: the
decrypted frame is a hex string, not binary.

`is_map_encrypted_model(model)` -> `True` / `False` / `None` (unknown model).
`False` means no AES layer.

### Ciphertext forms accepted by `decrypt()`

| Form | Detection | Handling |
|---|---|---|
| base64 text | every byte in the base64 alphabet | strip whitespace, `b64decode(validate=True)` |
| raw ciphertext | otherwise | used as is, length must be a multiple of 16 |

Both occur for the same model, depending on the cloud response.

## 3. Containers accepted by `unpack_map()`

Evaluated in order:

| # | Shape | Detection | Observed on |
|---|---|---|---|
| 1 | zlib -> protobuf | prefix `78 9c` / `78 01` / `78 da` | unencrypted uploads |
| 2 | protobuf | prefix `08` | caller-supplied cache |
| 3 | AES -> hex -> zlib -> protobuf | remaining cases | most cloud payloads |
| 4 | AES -> hex -> base64 -> zlib -> protobuf | inner base64 decodes | `ijai.vacuum.v10` |

Shape 4 is attempted after AES and falls back to the shape 3 result on decode
failure. Required kwargs: `wifi_sn`, `owner_id`, `device_id`, `model`,
`device_mac`. Missing or empty -> `ValueError` naming the field.

## 4. `RobotMap` fields

| # | Field | Type | Parser use |
|---:|---|---|---|
| 1 | `mapType` | uint32 | `0` = real map; beautify precondition |
| 2 | `mapExtInfo` | MapExtInfo | `boudaryInfo` (crop box), `mapValid`, dates |
| 3 | `mapHead` | MapHeadInfo | `sizeX/sizeY`, `minX/minY/maxX/maxY`, `resolution` |
| 4 | `mapData` | MapDataInfo | raster (`bytes mapData`) |
| 5 | `mapInfo` | repeated AllMapInfo | map name, logging only |
| 6 | `historyPose` | DeviceHistoryPoseInfo | path |
| 7 | `chargeStation` | DevicePoseDataInfo | charger |
| 8 | `currentPose` | DeviceCurrentPoseInfo | vacuum position |
| 9 | `virtualWalls` | repeated DeviceAreaDataInfo | walls, no-go, no-mop |
| 10 | `areasInfo` | repeated DeviceAreaDataInfo | cleaning zones |
| 11 | `navigationPoints` | repeated DeviceNavigationPointDataInfo | go-to point |
| 12 | `roomDataInfo` | repeated RoomDataInfo | room names, label positions |
| 13 | `roomMatrix` | DeviceRoomMatrix | not read |
| 14 | `roomChain` | repeated DeviceRoomChainDataInfo | room outlines, beautify input |
| 15–18 | `objects`, `furnitureInfo`, `houseInfos`, `backupAreas` | — | not read |

`mapExtInfo.boudaryInfo` (`vMinX/vMaxX/vMinY/vMaxY`) is the plugin's render crop
box. Not applied by the library: cropping changes the coordinate frame for all
downstream consumers.

## 5. Raster

`mapData.mapData`: row-major, `sizeX * sizeY` bytes. Unsigned in a painted map;
the plugin's working copy is signed, hence two's-complement values.

| Byte | Signed | Meaning | Palette |
|---:|---:|---|---|
| `0x00` | 0 | outside / unexplored | `MAP_OUTSIDE` |
| `0xFF` | -1 | wall | `MAP_WALL_V2` |
| `0x01` | 1 | scanned floor | `SCAN` |
| `0x02` | 2 | newly discovered | `NEW_DISCOVERED_AREA` |
| `0xFE` | -2 | patch / inside floor | `MAP_INSIDE` |
| `0xFD` | -3 | carpet | `CARPETS` |
| `0xFC` | -4 | patch on carpet | `CARPETS` |
| `0xF7` | -9 | obstacle | `OBSTACLE` |
| `0xE2` | -30 | ignored obstacle | `IGNORED_OBSTACLE` |
| `10..59` | — | room id | `get_room_color(id)` |
| `60..109` | — | room id, selected for cleaning | `get_room_color(id - 50)` |

Unlisted values -> `UNKNOWN` colour, one `unknown pixel_types: {...}` warning,
parsing continues. The warning indicates a new firmware pixel type.

Room pixels are labels, not only colours: the value becomes the room number and
extends that room's bounding box. The `60..109` band is the `10..59` band offset
by 50; those ids are added to `cleaned_rooms`.

Override: `IjaiMapDataParser(..., room_id_bands=(min, max, selected_min, selected_max))`,
default `(10, 59, 60, 109)`. Matches every bundle checked, including
`viomi.vacuum.v45` (`roomId >= 10 && roomId <= 59`).

## 6. Coordinates

```
to_image.x = sizeX / (maxX - minX)          # px per metre
to_image.y = sizeY / (maxY - minY)

map_to_image(x, y) = ((x - minX) * to_image.x, (y - minY) * to_image.y)
image_to_map_x(px) = px / to_image.x + minX
image_to_map_y(py) = py / to_image.y + minY
```

| Item | Unit |
|---|---|
| `mapHead.minX..maxY`, points in `chargeStation` / `currentPose` / `historyPose` / `virtualWalls` / `areasInfo` | metres |
| `mapHead.sizeX/sizeY` | pixels |
| `mapHead.resolution` | metres per pixel |
| `phi` in protobuf | radians (`MapData` stores degrees) |

No flip in the transform. The vertical flip is in the image parser: source row
`img_y` is written to output row `height - 1 - img_y` (protobuf grid is
bottom-up, rendered image is top-down).

`mapHead` is used unrounded. The plugin rounds it only for its own beautify
worker; coordinate transforms use raw values.

`POSITION_UNKNOWN = 1100` is a coordinate sentinel in unset navigation points,
filtered explicitly.

## 7. Beautify

Two decode paths, selected by grid content.

### Painted map

Grid contains room ids, walls, carpets, obstacles. Decoded directly.

### Non-painted map

Grid contains only free space, edges and outlines; no room fill, no walls.
Room outlines are in `roomChain`.

Trigger (`_parse_image`):

```python
set(map_pixels) == {0, 128, 127} and len(roomChain) > 0 and mapType == 0
```

All three conditions required.

Steps:

```
setMap()                          signed copy, >127 -> -128
transform()
  findRoiMap()                    locate map inside canvas
  expandBlackRect(4, 4, map[0])   grow outside region
  expandWhiteRect(4, 4, map[0])   grow free region
  refineBoundary(0, 10)           snap wall boundary
  eliminateNonBoundaryNoise(127, -128, 0)
  expandSingleConvexBoundary(50, -128, 4, 4)
  fillNonBoundaryNoise2()
  refineBoundary(0, 10)
  fillBlackComponent(-128)
roomColorByChain(roomChain)       scanline flood fill per outline
fillInternalObstacles()           restore enclosed obstacles
normalizeMap()                    unsigned; 30 -> 0, 40 -> 255
```

After this the grid matches the painted layout and goes through the normal pixel
decoder.

### Bundle coverage

| Bundle | `findRoiMap` |
|---|---|
| `c101`, `c103`, `ijai.v10` | present |
| `c104`, `s12` (`b106eu`), `ijai.v2`, `v3`, `v13`, `v18`, `v19`, `viomi.v45` | absent |

Absent means the device does not emit non-painted maps. `beautify_min.py` is a
line-by-line port of the minified JavaScript: `# pylint: skip-file`, excluded
from `mypy`. `removeIndependentRegion` is a no-op in every bundle and is not
ported.

Symptom of a missing pass: `UNKNOWN`-filled image plus a warning listing
`127`/`128` pixels.

## 8. Image config

| Option | Constraint | Effect |
|---|---|---|
| `trim.left/right/top/bottom` | percent, `0..100` | crop before decode; full crop returns empty image |
| `scale` | `> 0` | resize with `Resampling.NEAREST` |

Out-of-range values raise `ValueError`.

## 9. `MapData` mapping

| `MapData` | Source |
|---|---|
| `image` | raster -> RGBA, `map_to_image` attached |
| `rooms` | room boxes from raster + names from `roomDataInfo` |
| `cleaned_rooms` | ids from the `60..109` band |
| `path` | `historyPose.points` |
| `charger` | `chargeStation` |
| `vacuum_position` | `currentPose` |
| `vacuum_room`, `vacuum_room_name` | grid lookup at vacuum position |
| `walls` | `virtualWalls`, `type == 2` |
| `no_go_areas` | `virtualWalls`, `type == 3` |
| `no_mopping_areas` | `virtualWalls`, `type == 6` |
| `zones` | `areasInfo` |
| `goto` | `navigationPoints`, `status == 0`, `pointType == 1` |

A stored map may be absent from `mapInfo`; only logging depends on it.

## 10. Stored maps and incomplete frames

`isDiff` is not an incremental frame. `getMemoryMapDataBy` computes
`isDiff = !(type == GetMapDataType.real)`; the URL type is
`SCGetFDSUrlType.memory`, the log tag is `非当前图`. It selects the saved map
being viewed, not a delta of the current one.

| Aspect | Current map | Stored map (`isDiff`) |
|---|---|---|
| State | `allData`, `mapIo`, `mapInfo` | `diff_allData`, `diff_mapIo`, `diff_mapInfo` |
| Switch | `handleChangeMapDiff(false)` | `handleChangeMapDiff(true)` |
| Getters | `getAllData()`, `getMapIo()`, `getMapData()` | same calls, `diff_*` branch |
| Cache write | `saveCacheMapData()` | skipped |

`handleData` fills one set or the other; the two never mix.

### No merge

No bundle merges rasters. `handleData` replaces every field from the decoded
message. `saveCacheMapData` stores bounds, rooms, chains, walls, poses and
`mapExtInfo`, but not `mapData`; the cache is the rendered base64 image
(`HOME_MAP_BASE64`), the valid rect (`HOME_MAP_RECT`) and the md5/room-material
key, not the protobuf grid.

A frame is accepted only if it is fresh:

```text
uploadByMapid() / _uploadByType() -> {time, isMapUpdate}
if isMapUpdate == 1 and mapExtInfo.mapUploadDate < time: refetch
```

Retry: 500 ms after a new-upload flag; 10 s budget by default, 20/40 s on
Android by apiLevel; poll interval 2.5–6 s. FDS download: 3 attempts, 4.5 s
budget, 1 s interval, HTTP 206 required on Android. Raw blobs are cached per
`(isMemory, mapId, time)`; a cached blob that fails to parse is deleted and
refetched.

### Parser behaviour

`parse()` does not merge. `RobotMap.ParseFromString()` clears the message before
decoding, so the previous full map is discarded. Two guards run before the
geometry checks, so an incomplete frame is not reported as broken bounds or
truncated pixels:

| Input after a full map | Result |
|---|---|
| no `mapHead` | `Incomplete IJAI map frame: no mapHead` |
| `mapHead`, no `mapData` or empty raster | `Incomplete IJAI map frame: no raster` |
| `mapHead` + full-size raster, no rooms | parses, `rooms == {}`, no walls |
| raster shorter than `sizeX * sizeY` | `Truncated IJAI map data` |

`MergeFromString()` is not a fix: protobuf merge concatenates repeated fields, so
`roomDataInfo`, `virtualWalls` and `areasInfo` would accumulate stale entries
instead of being replaced. A correct merge also needs the diff raster blitted at
its own bounds, not appended.

### Plugin tolerance

| Case | Plugin |
|---|---|
| raster shorter than `sizeX * sizeY` | draws the available bytes; no length check in any bundle |
| empty `mapData` | draw rejected (`数据非法`), toast, previous image kept |
| no `mapExtInfo.boudaryInfo` | render throws, toast, previous image kept |
| no `roomChain`, base series (JS branch) | `beautyMap` returns null, decode fails |
| empty valid rect | placeholder or gif |

A caller that needs a stable map keeps the last complete frame and ignores
frames without a raster; the library stays stateless.

## 11. Errors

| Condition | Exception message |
|---|---|
| no `mapHead` | `Incomplete IJAI map frame: no mapHead` |
| no raster | `Incomplete IJAI map frame: no raster` |
| `sizeX`/`sizeY` <= 0 | `Invalid IJAI map dimensions` |
| `len(mapData) < sizeX * sizeY` | `Truncated IJAI map data` |
| `minX == maxX` or `minY == maxY` | `Invalid IJAI map bounds` |
| protobuf decode failure | `Invalid IJAI protobuf payload` |
| wrong key / bad padding | `IJAI map decryption failed` |
| neither base64 nor a multiple of 16 | `Map payload is not valid base64 or raw AES ciphertext` |
| `scale <= 0` | `Invalid IJAI image scale` |
| trim outside `0..100` | `Invalid IJAI trim.<edge>` |

## 12. c103 reference decode

| Stage | Result |
|---|---|
| cloud response | raw AES ciphertext (not base64) |
| `decrypt()` | accepted as raw, unpadded |
| plaintext | hex string -> `bytes.fromhex()` |
| container | zlib |
| protobuf | 242047 bytes |
| `mapHead` | 480 x 440 px |
| rooms | `[10, 11, 13]` |
| charger | `(0.3156, 0.1642)` m |
| vacuum | `(0.4656, 0.1626)` m |
| beautify | skipped (painted grid) |
