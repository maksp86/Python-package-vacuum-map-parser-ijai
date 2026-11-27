"""Module that provides functions for decrypting a map."""

import base64
import binascii

from Crypto.Cipher import AES
from Crypto.Hash import MD5
from Crypto.Util.Padding import pad, unpad

from .status_mapping import is_EncryptKeyTypeHex_model


def aes_encrypt(data: str, key: str) -> str:
    cipher = AES.new(key.encode("utf-8"), AES.MODE_ECB)

    encryptedData = cipher.encrypt(
        pad(data.encode("utf-8"), AES.block_size, 'pkcs7'))
    encryptedBase64Str = base64.b64encode(encryptedData).decode("utf-8")

    return encryptedBase64Str


def aes_decrypt(data: bytes, key: str, isEncryptKeyTypeHex: bool) -> bytes:
    parsedKey = key.encode("utf-8")
    if isEncryptKeyTypeHex:
        parsedKey = bytes.fromhex(key)

    if len(parsedKey) not in (16, 24, 32):
        raise ValueError(
            f"Invalid IJAI AES key length: {len(parsedKey)} bytes")
    if not data or len(data) % AES.block_size:
        raise ValueError(
            "IJAI map payload must be a non-empty multiple of the AES block size")

    cipher = AES.new(parsedKey, AES.MODE_ECB)

    decryptedBytes = cipher.decrypt(data)

    try:
        decryptedData = unpad(decryptedBytes, AES.block_size, 'pkcs7')
        return bytes.fromhex(decryptedData.decode("utf-8"))
    except (ValueError, UnicodeDecodeError, binascii.Error) as err:
        raise ValueError(
            "IJAI map decryption failed: wrong key or truncated payload"
        ) from err


def md5key(string: str, model: str, device_mac: str) -> str:
    pjstr = "".join(device_mac.lower().split(":"))

    tempModel = model.split('.')[-1]

    if len(tempModel) == 2:
        tempModel = "00" + tempModel
    elif len(tempModel) == 3:
        tempModel = "0" + tempModel
    elif len(tempModel) > 4:
        tempModel = tempModel[-4:]

    tempKey = pjstr + tempModel
    aeskey = aes_encrypt(string, tempKey)

    temp = MD5.new(aeskey.encode('utf-8')).hexdigest()
    if is_EncryptKeyTypeHex_model(model):
        return temp
    return temp[8:-8].upper()


def gen_md5_key(wifi_info_sn: str, owner_id: str,
                device_id: str, model: str,
                device_mac: str) -> str:
    # The Mi Home plugin refuses to derive a key unless all three inputs are
    # present. Passing None here previously produced a cryptic TypeError from
    # str.join (see PiotrMachowski/...-Xiaomi-Cloud-Map-Extractor#790).
    inputs = {
        "wifi_sn": wifi_info_sn,
        "owner_id": owner_id,
        "device_id": device_id,
        "model": model,
        "device_mac": device_mac,
    }
    for name, value in inputs.items():
        if not isinstance(value, str) or not value:
            raise ValueError(f"Missing or invalid map key input: {name}")
    tempString = '+'.join(
        [wifi_info_sn, owner_id, device_id]
    )
    return md5key(tempString, model, device_mac)


def decrypt(data: bytes, wifi_info_sn: str,
            owner_id: str, device_id: str,
            model: str, device_mac: str) -> bytes:
    # Cloud payloads come in two flavours:
    # * base64 text (sometimes wrapped across lines);
    # * raw AES ciphertext (observed on c103 via get_interim_file_url_pro).
    # Only strip whitespace for the text form: splitting a raw blob would
    # corrupt ciphertext bytes that happen to equal CR/LF/space.
    base64_alphabet = frozenset(
        b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/=\r\n \t")
    if data and all(byte in base64_alphabet for byte in data):
        compact = b"".join(data.split())
        if len(compact) < 10:
            raise ValueError("IJAI map payload is too short")
        try:
            data = base64.b64decode(compact, validate=True)
        except (binascii.Error, ValueError) as err:
            raise ValueError("Map payload is not valid base64") from err
    elif not data:
        raise ValueError("IJAI map payload is empty")
    elif len(data) % AES.block_size:
        raise ValueError(
            "Map payload is not valid base64 or raw AES ciphertext")
    # Otherwise keep the bytes as-is: they are already AES ciphertext.
    key_type_hex = is_EncryptKeyTypeHex_model(model)
    return aes_decrypt(data,
                       gen_md5_key(wifi_info_sn, owner_id,
                                   device_id, model,
                                   device_mac),
                       key_type_hex)
