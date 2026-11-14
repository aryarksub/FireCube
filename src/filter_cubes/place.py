import os
import shutil

FIRE_TIMES_CSV = 'fire_times.csv'
STAGING_SUFFIX = '.partial'


def list_out_cubes(out_dir):
    """
    Get the names of the cube folders (directories or links to them) in an output directory.

    Args:
        out_dir (str): Output directory.

    Returns:
        list: Sorted folder names (empty when the directory does not exist).
    """
    if not os.path.isdir(out_dir):
        return []
    return sorted(
        name for name in os.listdir(out_dir)
        if os.path.islink(os.path.join(out_dir, name)) or os.path.isdir(os.path.join(out_dir, name))
    )


def remove_cube(path):
    """
    Remove a cube folder from an output directory (only the link when it is a symbolic link).

    Args:
        path (str): Path to the cube folder.
    """
    if os.path.islink(path):
        os.unlink(path)
    else:
        shutil.rmtree(path)


def place_cube(src_dir, dst_dir, link_mode):
    """
    Place a cube in the output directory as a copy, hard links to its files, or a symbolic link to its folder. Copies
    and hard links are made in a staging folder (<output dir>.partial) and moved into place once complete, so an
    interrupted run never leaves half-written cubes.

    Args:
        src_dir (str): Path to the cube.
        dst_dir (str): Path of the cube in the output directory (must not exist).
        link_mode (str): 'copy', 'hardlink' or 'symlink'.
    """
    if link_mode == 'symlink':
        os.symlink(os.path.abspath(src_dir), dst_dir, target_is_directory=True)
        return
    out_dir, name = os.path.split(dst_dir)
    staging_dir = os.path.join(out_dir + STAGING_SUFFIX, name)
    if os.path.exists(staging_dir):
        shutil.rmtree(staging_dir)
    os.makedirs(os.path.dirname(staging_dir), exist_ok=True)
    try:
        shutil.copytree(src_dir, staging_dir, copy_function=os.link if link_mode == 'hardlink' else shutil.copy2)
        os.replace(staging_dir, dst_dir)
    except Exception:
        shutil.rmtree(staging_dir, ignore_errors=True)
        raise


def is_complete(cube_dir):
    # A cube in the output directory is complete once it is in place with its fire_times.csv
    return os.path.isfile(os.path.join(cube_dir, FIRE_TIMES_CSV))


def remove_staging_root(out_dir):
    # Remove the staging folder once every cube has been moved out of it
    staging_root = out_dir + STAGING_SUFFIX
    if os.path.isdir(staging_root) and not os.listdir(staging_root):
        os.rmdir(staging_root)
