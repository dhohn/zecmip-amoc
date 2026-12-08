import iris.cube


def fix_long_name(attributes: dict, cube: iris.cube.Cube):
    """For provenance
    """
    long_name = attributes["long_name"]
    if "[" in long_name:
        long_name = long_name[:long_name.index(" [")]
    long_name += f" [{cube.units.origin}]"
    attributes["long_name"] = long_name
