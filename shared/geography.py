import geopandas as gpd
from cartopy.io.shapereader import natural_earth


def boundaries(layer="admin_0_countries"):
    """Load a Natural Earth cultural layer at 1:10 million scale through Cartopy."""
    return gpd.read_file(natural_earth("10m", "cultural", layer))
