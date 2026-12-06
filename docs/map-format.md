# IJAI map format

How a map travels from a Xiaomi cloud account to a `MapData` object, layer by
layer, and what the parser does at each step. Written against
`vacuum-map-parser-ijai` and the Mi Home plugin `com.ijai.vacuum.spec.v1`.

```
cloud endpoint  ->  FDS file  ->  AES  ->  hex  ->  zlib  ->  protobuf  ->  raster  ->  MapData
   (URL)            (bytes)      (opt.)                    (RobotMap)    (sizeX*sizeY)   (image+rooms)
```

Two devices with the same firmware family can stop at different layers: some
upload plain zlib, some wrap it in AES, some add a base64 layer after AES. The
parser detects the shape from the payload itself instead of trusting the model.

## 1. Transport: where the bytes come from

The plugin asks the cloud for a temporary download URL and then fetches the file
from FDS (`iot-cdn.io.mi.com`). Two endpoints exist and the plugin picks one per
project type:

| Endpoint | Used when | Parser helper |
|---|---|---|
| `/v2/home/get_interim_file_url_pro` | `isK3()` is true | `is_K3_model(model)` is true |
| `getInterimFileUrl()` — the legacy call | everything else | `is_K3_model(model)` is false |

`is_K3_model()` only matters for the integration that fetches the URL; the
parser never calls the cloud. But the flag is part of the registry because a
wrong endpoint returns an error instead of a map.

Room-id bands and pixel decoding do not depend on the endpoint.

## 2. Encryption: the key and the AES layer

Encrypted maps are AES-128-ECB with PKCS7 padding. The key is derived from the
account and the device, never transmitted:

```python
temp_string = f"{wifi_sn}+{owner_id}+{device_id}"     # gen_md5_key()
pjstr       = device_mac.lower().replace(":", "")     # md5key()
suffix      = model.split(".")[-1].lower()            # "b106eu" -> "b106eu"
suffix      = suffix.rjust(4, "0")[-4:]               # "eu" -> "00eu", "06EU" -> "06eu"
temp_key    = pjstr + suffix
aeskey      = aes_encrypt(temp_string, temp_key)      # base64 of AES-ECB(temp_string)
digest      = md5(aeskey.encode()).hexdigest()        # 32 hex chars
key         = digest                if is_EncryptKeyTypeHex_model(model)
              digest[8:-8].upper()  if not             # 16 chars, middle slice
```

Two details that bite:

- The suffix is padded or truncated to exactly four characters, and it is
  lowercased. `06EU` and `06eu` must produce the same key.
- The digest is used in two different forms. Hex-key devices use all 32
  characters as raw bytes (`bytes.fromhex`); the rest use 16 middle characters
  as a UTF-8 string. `is_EncryptKeyTypeHex_model()` selects the form.

`aes_decrypt()` then removes the padding and expects the plaintext to be a
**hex string**, which is decoded to bytes with `bytes.fromhex()`. A failure here
almost always means a wrong key, and it is reported as
`IJAI map decryption failed: wrong key or truncated payload`.

Devices without `map-encrypt` skip this whole section: their payload is zlib or
protobuf from the start. `is_map_encrypted_model(model)` returns `True`, `False`
or `None` (unknown model) from the registry.

### Accepted ciphertext forms

`decrypt()` accepts both shapes the cloud produces:

- **base64 text** — whitespace is allowed and stripped, then `b64decode(validate=True)`;
- **raw AES ciphertext** — accepted as is when the length is a multiple of 16.

The check is content-based: if every byte belongs to the base64 alphabet the
payload is treated as text. This is what fixed the `c103` case, where the cloud
returned raw ciphertext for one device-id and base64 for another.

## 3. Containers: what `unpack_map()` handles

`unpack_map(raw, wifi_sn=..., owner_id=..., device_id=..., model=..., device_mac=...)`
returns protobuf bytes and accepts four shapes, tested in this order:

| # | Shape | Detection | Seen on |
|---|---|---|---|
| 1 | zlib -> protobuf | first bytes `78 9c` / `78 01` / `78 da` | unencrypted uploads |
| 2 | protobuf | first byte `08` | callers passing a cached decode |
| 3 | AES -> hex -> zlib -> protobuf | everything else with credentials | most cloud formats |
| 4 | AES -> hex -> base64 -> zlib -> protobuf | after AES, inner layer decodes as base64 | `ijai.vacuum.v10` |

Shape 4 exists because `ijai.v10` wraps the compressed frame in base64 *after*
encryption. The parser tries the inner base64 decode defensively: if it fails,
the decrypted bytes are returned unchanged, so a plain shape-3 payload is never
broken by the attempt.

Missing or empty key inputs raise `ValueError` naming the field instead of
leaking a `TypeError` from `str.join`.

## 4. Protobuf: `RobotMap`

`RobotMap.proto` (proto3, shipped with the package) is the plugin's own schema.
Top-level fields and what the parser does with them:

| # | Field | Type | Parser use |
|---:|---|---|---|
| 1 | `mapType` | uint32 | `0` = real map; gates the beautify pass |
| 2 | `mapExtInfo` | MapExtInfo | `boudaryInfo` (crop rectangle), dates, `mapValid` |
| 3 | `mapHead` | MapHeadInfo | geometry: `sizeX/sizeY`, `minX/minY/maxX/maxY`, `resolution` |
| 4 | `mapData` | MapDataInfo | the raster itself: `bytes mapData` |
| 5 | `mapInfo` | repeated AllMapInfo | stored map list; name for logging |
| 6 | `historyPose` | DeviceHistoryPoseInfo | cleaning path |
| 7 | `chargeStation` | DevicePoseDataInfo | charger `x`, `y`, `phi` |
| 8 | `currentPose` | DeviceCurrentPoseInfo | vacuum `x`, `y`, `phi` |
| 9 | `virtualWalls` | repeated DeviceAreaDataInfo | walls, no-go and no-mop zones |
| 10 | `areasInfo` | repeated DeviceAreaDataInfo | cleaning zones |
| 11 | `navigationPoints` | repeated DeviceNavigationPointDataInfo | go-to target |
| 12 | `roomDataInfo` | repeated RoomDataInfo | room names and label positions |
| 13 | `roomMatrix` | DeviceRoomMatrix | unused |
| 14 | `roomChain` | repeated DeviceRoomChainDataInfo | room outlines, used by beautify |
| 15–18 | `objects`, `furnitureInfo`, `houseInfos`, `backupAreas` | — | unused |

`mapExtInfo.boudaryInfo` holds `vMinX/vMaxX/vMinY/vMaxY`, the bounding box the
plugin uses to crop the rendered image. The parser returns the full grid and
leaves cropping to the caller (the integration), because trimming inside the
library would change the coordinate system for everything downstream.

## 5. Raster: how pixels encode the map

`mapData.mapData` is a flat, row-major byte grid of `sizeX * sizeY` bytes. Byte
values are unsigned in a painted map; the plugin's own working copy is signed,
which is why negative types appear as their two's-complement byte.

| Byte | Signed | Meaning | Palette colour |
|---:|---:|---|---|
| `0x00` | 0 | outside the map / not explored | `MAP_OUTSIDE` |
| `0xFF` | -1 | wall | `MAP_WALL_V2` |
| `0x01` | 1 | scanned floor | `SCAN` |
| `0x02` | 2 | newly discovered area | `NEW_DISCOVERED_AREA` |
| `0xFE` | -2 | patch / inside floor | `MAP_INSIDE` |
| `0xFD` | -3 | carpet | `CARPETS` |
| `0xFC` | -4 | patch on carpet | `CARPETS` |
| `0xF7` | -9 | obstacle | `OBSTACLE` |
| `0xE2` | -30 | ignored obstacle | `IGNORED_OBSTACLE` |
| `10..59` | — | room id | `get_room_color(room_id)` |
| `60..109` | — | room id, selected for cleaning | same colour as `id - 50` |

Anything else is painted with `UNKNOWN` and logged once as
`unknown pixel_types: {...}`, which is the signal that a new firmware added a
type worth adding to `IjaiImageParser`.

Room ids above the band are not a colour but a *label*: the id becomes the room
number, and every pixel of that room extends the room's bounding box. The
selected band is an offset copy of the normal band: `60..109` maps back to
`10..59` by subtracting 50, and those rooms are also reported in
`map_data.cleaned_rooms`.

Both bands are configurable:

```python
parser = IjaiMapDataParser(
    palette, sizes, drawables, image_config, texts,
    room_id_bands=(10, 59, 60, 109),   # min, max, selected_min, selected_max
)
```

The default matches every bundle checked so far, including `viomi.vacuum.v45`,
whose plugin contains the same literal check `roomId >= 10 && roomId <= 59`.

## 6. Coordinates

`mapHead` gives both the pixel grid and the metric world:

```
to_image = sizeX / (maxX - minX), sizeY / (maxY - minY)      # px per metre
map_to_image(x, y)   = ((x - minX) * to_image.x, (y - minY) * to_image.y)
image_to_map_x(px)   = px / to_image.x + minX
```

`chargeStation`, `currentPose`, `historyPose`, `virtualWalls` and
`areasInfo` are all in metres in this same world frame, and `phi` is radians —
the parser converts it to degrees for `MapData`. No flip happens in the
transform: the vertical flip lives in the image parser, which writes source row
`img_y` into output row `height - 1 - img_y`, so the rendered PNG is
top-down while the protobuf grid is bottom-up.

`mapHead` values are used verbatim, never rounded to `resolution`. The plugin
rounds them in its beautify worker, but its coordinate transforms use the raw
values, and the two must agree or every room box drifts.

`POSITION_UNKNOWN = 1100` is the sentinel the firmware writes into an unset
navigation point. It is a coordinate, not a flag, so it has to be filtered
explicitly.

## 7. Two decoding paths: painted and non-painted

This is the part that confuses people, because the same firmware can emit both.

### Path A — painted map

The device already painted rooms into the grid: pixels contain room ids, walls,
carpets and obstacles. Nothing has to be inferred, so the raster is decoded
straight away. Most maps are like this.

### Path B — non-painted map

The device uploads only the *structure*: free space, edges and room outlines,
with no room fill and no walls. The grid then contains exactly three distinct
values — `{0, 128, 127}` — and the room outlines sit in `roomChain`. The plugin
runs its beautify pass before decoding:

```
setMap()                 signed copy: >127 -> -128, so {0, 127, -128}
transform()
  findRoiMap()                    locate the map inside the canvas
  expandBlackRect(4, 4)           grow the outside region
  expandWhiteRect(4, 4)           grow the free region
  refineBoundary(0, 10)           snap the wall boundary to the edge
  eliminateNonBoundaryNoise(...)  drop stray edge pixels
  expandSingleConvexBoundary(...) fix single-pixel convex corners
  fillNonBoundaryNoise2(...)      second noise pass
  refineBoundary(0, 10)           re-snap
  fillBlackComponent(...)         fill enclosed black areas
roomColorByChain(roomChain)       scanline flood fill per room outline
fillInternalObstacles()           restore obstacles enclosed by walls
normalizeMap()                    back to unsigned; 30 -> 0, 40 -> 255
```

In short: walls are inferred from the boundary between outside and free space,
the jagged edge left by that inference is cleaned, and rooms are painted by
flood filling from the chain points. Only after this does the grid look like a
painted map and go through the normal pixel decoder.

The parser triggers this pass on **content**, not on the model:

```python
if set(map_pixels) == {0, 128, 127} and len(roomChain) > 0 and mapType == 0:
```

Three conditions, all required. A painted map never matches the pixel set, a
map without outlines cannot be filled, and `mapType != 0` means it is not a real
map at all.

### Which plugins even ship the pass

Not every bundle contains the beautify code, and that is fine — those devices
never produce non-painted maps:

| Bundle | `findRoiMap` present |
|---|---|
| `c101`, `c103`, `ijai.v10` | yes |
| `c104`, `s12` (`b106eu`), `ijai.v2`, `v3`, `v13`, `v18`, `v19`, `viomi.v45` | no |

`beautify_min.py` is a direct port of the minified JavaScript, kept as close to
the original as possible: `# pylint: skip-file`, excluded from `mypy`, and not
meant to be refactored for style. One plugin function,
`removeIndependentRegion`, is a no-op in every bundle checked, so it is not
ported.

If a device starts uploading non-painted maps without the pass, the symptom is
an image full of `UNKNOWN` pixels and a warning listing `127`/`128` — that is
the point to re-check the bundle.

## 8. Image configuration

Applied after decoding, before drawing:

- `trim.left/right/top/bottom` — percent of width/height, `0..100`. Values
  outside the range raise; a trim that consumes the whole grid returns an empty
  image instead of a zero-sized one.
- `scale` — must be `> 0`; resampling is `NEAREST` so pixel edges stay sharp.

## 9. Output

`parse()` fills a `MapData`:

| `MapData` | Source |
|---|---|
| `image` | raster -> RGBA, with `map_to_image` attached for drawing |
| `rooms` | room bounding boxes + names from `roomDataInfo` |
| `cleaned_rooms` | room ids from the `60..109` band |
| `path` | `historyPose.points` |
| `charger` | `chargeStation` |
| `vacuum_position` | `currentPose` |
| `vacuum_room`, `vacuum_room_name` | grid lookup at the vacuum position |
| `walls` | `virtualWalls` with `type == 2` |
| `no_go_areas` | `virtualWalls` with `type == 3` |
| `no_mopping_areas` | `virtualWalls` with `type == 6` |
| `zones` | `areasInfo` |
| `goto` | `navigationPoints` with `status == 0`, `pointType == 1` |

A stored map can be missing from `mapInfo`; only the log line depends on it, so
parsing continues.

## 10. Diff maps are not handled

During cleaning the cloud may return a **diff** frame: a `RobotMap` that carries
only the fields that changed. The plugin keeps the previous full map in memory
and merges the diff into it field by field (`mapData`, `mapHead`, `mapExtInfo`,
`chargeStation`, `currentPose`, `roomChain`, `virtualWalls`, `historyPose`,
`roomDataInfo`, `roomMatrix`).

This library is stateless and expects a **full** map. Feeding it a diff frame
produces a partial result: the raster may be short, in which case
`Truncated IJAI map data` is raised, or it may be a valid but empty map.
Callers that receive diff frames have to merge them before calling `parse()`.

## 11. Validation and failure modes

The parser prefers a clear exception over a silent wrong picture:

| Condition | Result |
|---|---|
| `sizeX`/`sizeY` non-positive | `Invalid IJAI map dimensions` |
| `len(mapData) < sizeX * sizeY` | `Truncated IJAI map data` |
| `minX == maxX` or `minY == maxY` | `Invalid IJAI map bounds` |
| payload not protobuf | `Invalid IJAI protobuf payload` |
| wrong key | `IJAI map decryption failed` |
| payload not base64 and not a multiple of 16 | `Map payload is not valid base64 or raw AES ciphertext` |
| `scale <= 0` | `Invalid IJAI image scale` |
| trim outside `0..100` | `Invalid IJAI trim.<edge>` |
| unknown pixel type | painted `UNKNOWN`, warned, parsing continues |

## 12. Worked example

A real `xiaomi.vacuum.c103` map, start to finish:

1. Cloud returned **raw AES ciphertext** (not base64) for this device-id.
2. `decrypt()` accepted it as is, `aes_decrypt()` unpadded it, the plaintext was
   a hex string.
3. `bytes.fromhex()` gave a zlib frame; `zlib.decompress()` gave 242047 bytes of
   protobuf.
4. `mapHead` reported 480x440 pixels, rooms `[10, 11, 13]`, charger at
   `(0.3156, 0.1642)` and vacuum at `(0.4656, 0.1626)` in metres.
5. The grid was painted, so the beautify pass was skipped and the raster was
   decoded directly.

The rendered result matches the Mi Home screenshot of the same map, which is the
check that the coordinate transform and the pixel table agree.
