"""
Compression I/O utilities for numpy arrays.

Supports gzip (.npy.gz) and xz (.npy.xz) formats.
ZoneNorm delegates to these functions; they carry no class state.
"""
import gzip
import lzma

import numpy as np

_COMPRESS_EXTENSIONS = {"gzip": ".gz", "xz": ".xz"}


def _canonical_path(file_name: str, compression: str) -> str:
    ext = _COMPRESS_EXTENSIONS[compression]
    if file_name.endswith(".npy"):
        return file_name + ext
    if not file_name.endswith(f".npy{ext}"):
        return file_name + f".npy{ext}"
    return file_name


def save_compressed(file_name: str, array, compression: str, level: int = 9) -> None:
    compression = str(compression).lower()
    file_name = _canonical_path(file_name, compression)
    level = int(level)
    if compression == "gzip":
        with gzip.GzipFile(file_name, "wb", compresslevel=level) as f:
            np.save(file=f, arr=array)
    elif compression == "xz":
        with lzma.open(file_name, "wb", preset=level) as f:
            np.save(file=f, arr=array)


def load_compressed(file_name: str, compression: str):
    compression = str(compression).lower()
    file_name = _canonical_path(file_name, compression)
    if compression == "gzip":
        with gzip.GzipFile(file_name, "rb") as f:
            return np.load(file=f, allow_pickle=True)
    elif compression == "xz":
        with lzma.open(file_name, "rb") as f:
            return np.load(file=f, allow_pickle=True)


def save_gzip(file_name: str, array, level: int = 9) -> None:
    save_compressed(file_name, array, "gzip", level)


def save_xz(file_name: str, array, level: int = 0) -> None:
    save_compressed(file_name, array, "xz", level)


def load_gzip(file_name: str):
    return load_compressed(file_name, "gzip")


def load_xz(file_name: str):
    return load_compressed(file_name, "xz")
