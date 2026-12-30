"""Independent sum of a format 2 database's pure tones, for the tones_sum_* CTests: writes the runs' inputs
(tones_turn.csv, tones_line.csv, tones_slow.csv, tones_wind.csv, tones_rotors.csv, tones_microphones.csv) and the A-weighted
histories expected of them (tones_expected_<case>_i<microphone>.csv) beside itself.

    python3 tests/data/tones_expected.py        (needs NumPy and SciPy)

The source is make_synthetic_database's --rotors 1: `ROTORS` and `directivity` restate its closed forms, so no
interpolation enters.  At each state, for each rotor and shaft order, the emission time is the root of the moving
hub's light cone in the moving air (a bracketed root, not NICEOPS's quadratic); the pressure spreads from the
30.48 m sphere, takes ISO 9613-1's absorption at the frequency heard, and adds to the ray off the ground with
Chien and Soroka's Q at that frequency.  The two rotors of a sync group add as complex pressures, the incoherent
parts and the lone rotor in energy.  The near-field term is left out (--tone_near_field off).

The runs' air is still or a uniform wind; the closed forms are exact there.
"""
import os

import numpy as np
from scipy.optimize import brentq
from scipy.special import wofz

HERE = os.path.dirname(os.path.abspath(__file__))
pi = np.pi
G = 9.80665
SPHERE = 30.48
TEMPERATURE, HUMIDITY, DENSITY = 280.37, 55.0, 1.07  # databases/B407.json's temperature and density
PRESSURE = DENSITY * 287.05 * TEMPERATURE / 1000
C = 343.2 * np.sqrt(TEMPERATURE / 293.15)
TIP, MASS, RADIUS, CT = 230.7, 2250.0, 5.334, 0.004335
MICROPHONE = 1.2  # height, m
POINTS = [(0.0, 60.0), (-120.0, 40.0), (0.0, -200.0)]
WIND = np.array([9.0, -5.0, 0.0])

ROTORS = [dict(center=(1.5, -2.0, 0.6), sense=1, hertz=52.0, orders=(2, 4, 7)),
          dict(center=(-1.0, 2.2, 0.3), sense=-1, hertz=52.0, orders=(2, 4, 7)),
          dict(center=(-6.0, 0.4, 1.0), sense=1, hertz=61.0, orders=(2, 3))]


def directivity(j, m, f, s, u, mu, gamma):
    turn = f + 1j * ROTORS[j]['sense'] * s
    strength = 3e4 / m * (1 + 0.8 * (mu - 0.2) + 0.01 * gamma)
    return strength * (1 + (0.5 + 0.1 * j) * f + 0.3j * s - 0.4 * u + 0.25 * turn ** 2 + 0.2j * u * turn)


def absorption(f):
    """ISO 9613-1, dB/m."""
    T0, pr, T = 293.15, 101.325, TEMPERATURE
    h = HUMIDITY * 10 ** (-6.8346 * (273.16 / T) ** 1.261 + 4.6151) * pr / PRESSURE
    fo = PRESSURE / pr * (24 + 4.04e4 * h * (0.02 + h) / (0.391 + h))
    fn = PRESSURE / pr * (T / T0) ** -0.5 * (9 + 280 * h * np.exp(-4.17 * ((T / T0) ** (-1 / 3) - 1)))
    return 8.686 * f ** 2 * (1.84e-11 * pr / PRESSURE * (T / T0) ** 0.5 + (T / T0) ** -2.5
                             * (0.01275 * np.exp(-2239.1 / T) / (fo + f * f / fo)
                                + 0.1068 * np.exp(-3352 / T) / (fn + f * f / fn)))


def a_weighting(f):
    def r(x):
        return 12194.217 ** 2 * x ** 4 / ((x * x + 20.598997 ** 2) * (x * x + 12194.217 ** 2)
                                          * np.sqrt((x * x + 107.65265 ** 2) * (x * x + 737.86223 ** 2)))
    return 20 * np.log10(r(f) / r(1000.0))


def admittance(f, ground):
    if ground is None:
        return None
    model, resistivity = ground
    if model == 'variable_porosity':
        return 1 / ((1 + 1j) * np.sqrt(resistivity * 1e3 / (pi * 1.4 * 1.2 * f)))
    X = f / resistivity
    return 1 / (1 + 9.08 * X ** -0.75 + 11.9j * X ** -0.73)


def spherical_reflection(cosine, kR, beta):
    w = np.sqrt(1j * kR / 2 / (1 + beta * cosine)) * (cosine + beta)
    plane = (cosine - beta) / (cosine + beta)
    return plane + (1 - plane) * (1 + 1j * np.sqrt(pi) * w * wofz(w))


def arrival(hub, velocity, wind, point):
    """The time (<= 0, from the state's) the sound left the hub that reaches `point` when the state's own does, the
    distance the wave traveled, its direction and the frequency's factor."""
    reach = arrival.time

    def late(d):
        return C * (reach - d) - np.linalg.norm(point - wind * reach - (hub + (velocity - wind) * d))
    d = brentq(late, -3.0, reach - 1e-9, xtol=1e-15)
    length = C * (reach - d)
    k = (point - wind * reach - (hub + (velocity - wind) * d)) / length
    return d, length, k, (1 + wind @ k / C) / (1 - (velocity - wind) @ k / C)


def level(X, V, acceleration, microphone, wind, ground, turbulence, groups, log, t):
    air = V - wind
    thrust = acceleration + np.array([0, 0, G])
    normal = thrust / np.linalg.norm(thrust)
    load = np.linalg.norm(thrust) / G
    ct = load * MASS * G / (DENSITY * TIP ** 2 * pi * RADIUS ** 2)
    gain = np.clip(ct / CT, 1, 2)
    speed = np.linalg.norm(air)
    mu, gamma = speed / TIP, np.degrees(np.arcsin(air @ normal / speed))
    nose = air - (air @ normal) * normal
    nose /= np.linalg.norm(nose)
    starboard = np.cross(nose, normal)
    arrival.time = np.linalg.norm(microphone - X) / C
    foot = np.array([microphone[0], microphone[1], -microphone[2]])
    span = np.hypot(np.hypot(*(microphone - X)[:2]), X[2] - microphone[2])
    energy = 0.0

    def heard(rotor, order, point, hertz, azimuth, coherent):
        hub = X + rotor['center'][0] * nose + rotor['center'][1] * starboard + rotor['center'][2] * normal
        d, length, k, doppler = arrival(hub, V, wind, point)
        f = order * hertz
        if coherent:
            source = directivity(ROTORS.index(rotor), order, k @ nose, k @ starboard, k @ normal, mu, gamma) \
                * np.exp(1j * order * azimuth)
        else:
            source = 10 ** ((78 + 3 * rotor['orders'].index(order)) / 20)
        r = max(length, SPHERE)
        p = gain * source * np.exp(2j * pi * f * d) * 10 ** (-absorption(f * doppler) * (r - SPHERE) / 20) * SPHERE / r
        return p, f * doppler, length, (hub + V * d)[2]

    def add(direct, reflected, f):
        gam = np.exp(-(0.5 * turbulence * f * np.sqrt(span)) ** 2)
        total = abs(direct) ** 2 + abs(reflected) ** 2 + 2 * gam * (direct * np.conj(reflected)).real
        return total * 10 ** (a_weighting(f) / 10)

    for group in groups:
        coherent = {}
        for j in group:
            rotor = ROTORS[j]
            hertz, azimuth = rotor['hertz'] * (1 + 0.1 * (mu - 0.2)), 0.0
            if log is not None:
                hertz, azimuth = np.interp(t, log[0], log[1][j]) / 2 / pi, np.interp(t, log[0], log[2][j])
            for order in rotor['orders']:
                for phased in (True, False):
                    direct, f, _, _ = heard(rotor, order, microphone, hertz, azimuth, phased)
                    reflected, fr, length, z = heard(rotor, order, foot, hertz, azimuth, phased)
                    # e^(-i omega t) for Q, e^(+i omega t) for the tones.
                    reflected *= np.conj(spherical_reflection((z + microphone[2]) / length, 2 * pi * fr * length / C,
                                                              admittance(fr, ground)))
                    if phased:
                        sums = coherent.setdefault(order, [0, 0, f])
                        sums[0] += direct
                        sums[1] += reflected
                    else:
                        energy += add(direct, reflected, f)
        for direct, reflected, f in coherent.values():
            energy += add(direct, reflected, f)
    return 10 * np.log10(energy)


def write_track(name, t, X, V, acceleration):
    columns = ('utcsec time lat lon alt x y z heading pitch roll vx vxk vy vyk vz vzk V VG Vk VGk ax ay az Uatt Upos '
               'Uvel').split()
    knot = 1 / 0.514444
    with open(os.path.join(HERE, name), 'w') as out:
        out.write(','.join(columns) + '\n')
        for i in range(len(t)):
            v, speed, ground_speed = V[i], np.linalg.norm(V[i]), np.hypot(*V[i][:2])
            row = [50000 + t[i], t[i], 39.8, -74.4, X[i][2], *X[i], 0, 0, 0, v[0], v[0] * knot, v[1], v[1] * knot, v[2],
                   v[2] * knot, speed, ground_speed, speed * knot, ground_speed * knot, *acceleration[i], 0.1, 1, 0.1]
            out.write(','.join('%.8f' % x for x in row) + '\n')


def main():
    t = np.arange(0, 8.001, 0.25)
    U, s = 40.0, np.arange(0, 8.001, 0.25) - 4.0
    line = np.c_[U * s, 0 * s, 60 - 1.5 * s], np.c_[U + 0 * s, 0 * s, -1.5 + 0 * s], np.zeros((len(s), 3))
    r, w = 160.0, U / 160.0
    turn = (np.c_[r * np.sin(w * s), r * (1 - np.cos(w * s)), 60 + 0 * s],
            np.c_[U * np.cos(w * s), U * np.sin(w * s), 0 * s],
            np.c_[-U * w * np.sin(w * s), U * w * np.cos(w * s), 0 * s])
    write_track('tones_line.csv', t, *line)
    write_track('tones_turn.csv', t, *turn)
    # A multirotor's speed, for synthetic_multirotor_run: inside the synthetic conditions' x and z.
    write_track('tones_slow.csv', t, np.c_[10 * s, 0 * s, 30 - 1.0 * s], np.c_[10 + 0 * s, 0 * s, -1.0 + 0 * s],
                np.zeros((len(s), 3)))
    with open(os.path.join(HERE, 'tones_microphones.csv'), 'w') as out:
        out.write('id,x_m,y_m,z_m,height_m\n')
        for i, (x, y) in enumerate(POINTS):
            out.write('%d,%g,%g,0,%g\n' % (i, x, y, MICROPHONE))
    with open(os.path.join(HERE, 'tones_wind.csv'), 'w') as out:
        out.write('z,T_K,RH,p_kPa,u_mps,v_mps\n')
        for z in (0, 10, 50, 100, 200, 500):
            out.write('%g,%r,%g,%r,%g,%g\n' % (z, TEMPERATURE, HUMIDITY, PRESSURE, WIND[0], WIND[1]))
    # Free-running rotors: each its own rate, wandering, its azimuth the rate's integral.
    tl = np.arange(-1, 9.01, 0.05)
    rates, azimuths, columns = [], [], [tl]
    for hertz, swing, start in ((52.6, 1.0, 0.3), (51.7, 0.8, 1.1), (61.5, 1.5, 2.0)):
        rate = 2 * pi * (hertz + swing * np.sin(0.7 * tl + start))
        azimuth = 2 * pi * (hertz * tl - swing / 0.7 * np.cos(0.7 * tl + start))
        rates.append(rate)
        azimuths.append(azimuth)
        columns += [np.degrees(azimuth) % 360, rate]
    np.savetxt(os.path.join(HERE, 'tones_rotors.csv'), np.c_[tuple(columns)], delimiter=',', fmt='%.8f', comments='',
               header='time,left_azimuth,left_rate,right_azimuth,right_rate,tail_azimuth,tail_rate')

    grass, soft = ('delany_bazley', 225.0), ('variable_porosity', 200.0)
    still, pair, all_three = np.zeros(3), ((0, 1), (2,)), ((0, 1, 2),)
    for case, track, wind, ground, turbulence, groups, log in (
            ('turn_wind', turn, WIND, grass, 0.0, pair, None),
            ('line', line, still, soft, 1e-3, pair, None),
            ('replay', line, still, grass, 0.0, all_three, (tl, rates, azimuths))):
        for i, point in enumerate(POINTS):
            microphone = np.array([*point, MICROPHONE])
            levels = [level(track[0][k], track[1][k], track[2][k], microphone, wind, ground, turbulence, groups, log, t[k])
                      for k in range(len(t))]
            with open(os.path.join(HERE, 'tones_expected_%s_i%d.csv' % (case, i)), 'w') as out:
                out.write('Expected level history. Next row [dt (s), x (m), y (m)], remaining rows, dB.\n')
                out.write('0.25,%g,%g\n' % point)
                out.write(''.join('%.6f\n' % x for x in levels))


if __name__ == '__main__':
    main()
