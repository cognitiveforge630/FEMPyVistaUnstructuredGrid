"""Shared mesh input and export locations."""
import os
from pathlib import Path

ROOT_ENV = "FEM_MICROMESH_ROOT"


def resolve_mesh(mesh):
    """Use the configured root for relative paths, falling back to the cwd."""
    path = Path(mesh).expanduser()
    root = os.environ.get(ROOT_ENV)
    if path.is_absolute() or not root:
        return path
    directory = Path(root).expanduser()
    if not directory.is_absolute():
        raise ValueError(f"{ROOT_ENV} must be an absolute directory")
    return directory / path


def export_path(mesh):
    path = resolve_mesh(mesh)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path
