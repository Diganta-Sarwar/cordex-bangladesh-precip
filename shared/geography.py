import geopandas as gpd
from cartopy.io.shapereader import natural_earth


def boundaries(layer="admin_0_countries"):
    return gpd.read_file(natural_earth("10m", "cultural", layer))
