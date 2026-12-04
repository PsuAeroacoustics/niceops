"""NICEOPS's own map projection, so places given by latitude and longitude land where niceops
puts them: the American polyconic about the run's origin (src/geodetic.cpp, ported line for line),
optionally turned by --frame_bearing.
"""

from __future__ import annotations

import math

A = 6378137.0
F = 1.0 / 298.257223563
E = 2.0 * F - F * F
C02, C04, C06, C08 = 0.25, 0.046875, 0.01953125, 0.01068115234375
C22, C44, C46, C48 = 0.75, 0.46875, 0.01302083333333333333, 0.00712076822916666666
C66, C68, C88 = 0.36458333333333333333, 0.00569661458333333333, 0.3076171875
R0 = 1.0 - E * (C02 + E * (C04 + E * (C06 + E * C08)))
R1 = E * (C22 - E * (C04 + E * (C06 + E * C08)))
R2 = E * E * (C44 - E * (C46 + E * C48))
R3 = E ** 3 * (C66 - E * C68)
R4 = E ** 4 * C88
FT = 0.3048


def _meridian_arc(lat: float) -> float:
    s = math.sin(lat)
    c = math.cos(lat) * s
    s2 = s * s
    return R0 * lat - c * (R1 + s2 * (R2 + s2 * (R3 + s2 * R4)))


def to_local(lat: float, lon: float, origin: tuple[float, float], bearing: float | None = None,
             units: str = "ft") -> tuple[float, float]:
    """(x, y) of a WGS84 position in the run's frame, in the run's units."""
    phi = math.radians(lat)
    dlon = math.remainder(math.radians(lon) - math.radians(origin[1]), 2 * math.pi)
    m0 = _meridian_arc(math.radians(origin[0]))
    if abs(phi) < 1e-10:
        east, north = dlon, -m0
    else:
        s, c = math.sin(phi), math.cos(phi)
        ms = (c / math.sqrt(1.0 - E * s * s)) / s
        sl = dlon * s
        east, north = ms * math.sin(sl), (_meridian_arc(phi) - m0) + ms * (1.0 - math.cos(sl))
    east, north = A * east, A * north
    if bearing is not None:
        r = math.radians(90.0 - bearing)
        east, north = east * math.cos(r) + north * math.sin(r), -east * math.sin(r) + north * math.cos(r)
    k = FT if units == "ft" else 1.0
    return east / k, north / k
