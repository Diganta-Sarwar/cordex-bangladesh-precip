import numpy as np
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from scipy.interpolate import griddata
from shapely.geometry import box
from shapely.ops import unary_union

from shared.geography import boundaries as load_borders

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
world = load_borders()
boundaries = world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar"])]  # outlines only
land_all = unary_union(
    list(world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar", "Bhutan", "Nepal"])].geometry)
)
clip_geom = land_all.intersection(
    box(lon_box[0] - 0.5, lat_box[0] - 0.5, lon_box[1] + 0.5, lat_box[1] + 0.5)
)
polys = [g for g in getattr(clip_geom, "geoms", [clip_geom]) if g.geom_type == "Polygon"]


def polys_to_path(polys):
    verts, codes = [], []
    for p in polys:
        for ring in [p.exterior] + list(p.interiors):
            xy = np.asarray(ring.coords)
            verts.extend(xy)
            codes.extend([Path.MOVETO] + [Path.LINETO] * (len(xy) - 2) + [Path.CLOSEPOLY])
    return Path(np.array(verts), codes)


land_path = polys_to_path(polys)
print(f"Land polygons used for clipping: {len(polys)}")


def clip_to_land(cs, ax):
    patch = PathPatch(land_path, transform=ax.transData, facecolor="none", edgecolor="none")
    try:
        cs.set_clip_path(patch)
    except AttributeError:  # older matplotlib: ContourSet is not an artist
        for coll in cs.collections:
            coll.set_clip_path(patch)


def regrid_full(src_lat2d, src_lon2d, vals, tgt_lat2d, tgt_lon2d):
    """Linear interpolation inside the observations' coverage, nearest land value outside it,
    so every model cell (including coastal ones whose centre is offshore) gets an observed value."""
    v = vals.ravel()
    ok = np.isfinite(v)
    pts = np.column_stack([src_lon2d.ravel()[ok], src_lat2d.ravel()[ok]])
    tgt = np.column_stack([tgt_lon2d.ravel(), tgt_lat2d.ravel()])
    out = griddata(pts, v[ok], tgt, method="linear")
    miss = ~np.isfinite(out)
    if miss.any():
        out[miss] = griddata(pts, v[ok], tgt[miss], method="nearest")
    return out.reshape(tgt_lat2d.shape)
