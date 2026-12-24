"""Whole Astropy operations, original C against assembly.  Needs a pyerfa built on this library (see README)."""
import os, subprocess, sys, time, warnings
if len(sys.argv) < 2:                                                         # parent: alternate the two codes, keep the best time of each
    import ctypes, erfa
    try: kernels = ctypes.CDLL(erfa.ufunc.__file__).erfasmKernels
    except AttributeError: sys.exit('this pyerfa was not built on erfasm: ' + erfa.__file__)
    kernels.restype = ctypes.c_char_p; print('pyerfa', erfa.__version__, 'on erfasm, kernels:', kernels().decode())
    best = [{}, {}]
    for _ in range(4):
        for i, mode in enumerate(('0', '')):
            out = subprocess.run([sys.executable, __file__, 'run'], env={**os.environ, 'ERFASM': mode}, capture_output=True, text=True, check=True).stdout
            for line in out.splitlines(): name, s = line.rsplit('\t', 1); best[i][name] = min(float(s), best[i].get(name, 1e9))
    print('%-58s %10s %10s %8s' % ('10,000 times', 'original', 'assembly', 'faster'))
    for name, c in best[0].items(): print('%-58s %7.1f ms %7.1f ms %7.1fx' % (name, c * 1e3, best[1][name] * 1e3, c / best[1][name]))
    sys.exit()
warnings.simplefilter('ignore')
import numpy as np, astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body_barycentric, get_sun
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.iers_degraded_accuracy = 'ignore'
place = EarthLocation(lat=19.8 * u.deg, lon=-155.5 * u.deg, height=4200 * u.m); star = SkyCoord(83.6 * u.deg, 22.0 * u.deg)
def times(): return Time(57000 + np.linspace(0, 700, 10000), format='mjd', scale='utc', location=place)
def altaz(): return star.transform_to(AltAz(obstime=times(), location=place))
def back(): t = times(); return SkyCoord(np.full(10000, 120.0) * u.deg, np.full(10000, 45.0) * u.deg, frame=AltAz(obstime=t, location=place)).icrs
def earth(): return get_body_barycentric('earth', times(), ephemeris='builtin')
def light(): return times().light_travel_time(star)
def tdb(): return times().tdb
def sidereal(): return times().sidereal_time('apparent')
for name, f in (('track a star across the sky (ICRS to alt-az)', altaz), ('sky position from telescope pointing (alt-az to ICRS)', back), ('position of the Sun', lambda: get_sun(times())), ('position of the Earth', earth),
                ('barycentric light travel time (pulsars, exoplanets)', light), ('UTC to TDB', tdb), ('apparent sidereal time', sidereal)):
    f(); best = 1e9
    for _ in range(3): t0 = time.perf_counter(); f(); best = min(best, time.perf_counter() - t0)
    print('%s\t%.6f' % (name, best))
