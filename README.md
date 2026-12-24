# erfasm

[ERFA](https://github.com/liberfa/erfa) is the C library that does the astronomy inside Astropy: where the Earth is, which way its axis points, how a star's catalogue position becomes the angle a telescope has to point at. The processing pipelines for the James Webb and Roman space telescopes both install it through Astropy.

erfasm is ERFA with eight of its slowest functions rewritten in ARM64 and x86-64 assembly. It has the same functions, the same header files and the same arguments. On an Apple M5 Pro those eight run 8 to 41 times faster, and their answers are closer to exact than the original's.

## Speed

Apple M5 Pro, one core, best of many runs. "Original" is the same ERFA source built with `clang -O2`.

| Function | What it gives | Original | erfasm | Faster |
|---|---|---:|---:|---:|
| `eraNut00a` | nutation, full IAU 2000A model | 18,373 ns | 446 ns | 41x |
| `eraXy06` | celestial pole from its series | 20,310 ns | 510 ns | 40x |
| `eraNut00b` | nutation, short model | 1,262 ns | 59 ns | 21x |
| `eraNut80` | nutation, 1980 model | 1,101 ns | 56 ns | 20x |
| `eraEpv00` | position and velocity of the Earth | 10,440 ns | 679 ns | 15x |
| `eraDtdb` | TDB minus TT, for clocks | 3,913 ns | 279 ns | 14x |
| `eraS06`, `eraS00` | the CIO locator | 546 ns | 69 ns | 8x |

Another 46 of ERFA's functions call these eight, so they speed up without being touched. Some of them:

| Function | What it gives | Original | erfasm | Faster |
|---|---|---:|---:|---:|
| `eraPnm06a` | precession and nutation matrix | 18,273 ns | 469 ns | 39x |
| `eraGst06a` | apparent sidereal time | 18,218 ns | 550 ns | 33x |
| `eraApco13` | star setup for an observer on the ground | 28,600 ns | 1,578 ns | 18x |
| `eraAtco13` | catalogue star to telescope angles | 28,643 ns | 1,746 ns | 16x |
| `eraAtoc13` | telescope angles to catalogue star | 28,900 ns | 1,905 ns | 15x |

These are repeated calls, with everything already in the CPU's caches. A single call with cold caches gains less: 12x for `eraNut00a`, 6x for `eraEpv00` and `eraAtco13`, 2x for `eraS06`.

### In Astropy

| 10,000 different times | Original | erfasm | Faster |
|---|---:|---:|---:|
| follow a star across the sky (ICRS to alt-az) | 235 ms | 25 ms | 9x |
| telescope pointing to sky position (alt-az to ICRS) | 228 ms | 27 ms | 8x |
| position of the Sun | 98 ms | 14 ms | 7x |
| position of the Earth | 100 ms | 13 ms | 7x |
| light travel time to the solar system barycentre | 311 ms | 104 ms | 3x |
| UTC to TDB | 23 ms | 5.2 ms | 4x |
| apparent sidereal time | 128 ms | 9.6 ms | 13x |

Astropy 8.0.3, with pyerfa built from its main branch (commit d80f623, 23 December 2026). "Original" is this same build with the assembly switched off. The pyerfa 2.0.1.5 wheel from PyPI was 6 to 19% slower than that.

### Where the speed comes from

Mostly from the method, not from the assembly. `make method` times the original, the new method written in plain C, and the assembly:

| Function | Original C | New method in C | Assembly |
|---|---:|---:|---:|
| `eraNut00a` | 18,890 ns | 610 ns | 448 ns |
| `eraXy06` | 20,060 ns | 678 ns | 510 ns |
| `eraEpv00` | 10,460 ns | 845 ns | 679 ns |
| `eraDtdb` | 3,800 ns | 324 ns | 251 ns |

The method is worth 12 to 31 times. Writing it by hand in assembly is worth another 1.2 to 1.4 times over what clang makes of the C.

Compiler settings alone get much less: `-O3 -ffast-math` with a vector maths library made the original 1.1 to 3.3 times faster.

## Accuracy

Largest error over 40 random dates within 100 years of 2000, against 50-digit arithmetic (`make truth`):

| Function | Original C | erfasm |
|---|---:|---:|
| `eraNut00a` | 1.3e-17 rad | 9.8e-20 rad |
| `eraNut00b` | 8.4e-18 rad | 4.5e-20 rad |
| `eraNut80` | 7.1e-18 rad | 5.4e-20 rad |
| `eraXy06` | 7.6e-18 rad | 1.3e-18 rad |
| `eraS06` | 5.0e-22 rad | 3.1e-23 rad |
| `eraS00` | 5.3e-22 rad | 8.5e-23 rad |
| `eraEpv00`, position | 5.0e-14 au | 4.9e-16 au |
| `eraEpv00`, velocity | 8.4e-16 au/day | 1.1e-17 au/day |
| `eraDtdb` | 4.7e-17 s | 1.7e-18 s |

This shows that nothing was lost on the way. It does not make the astronomy better: the models themselves are only good to about 1e-9 rad for nutation and a few kilometres for the Earth's position.

- ERFA's own test programs pass on all three sets of kernels.
- pyerfa's 424 tests pass, with the assembly and with the original C.
- Astropy's time and coordinates tests pass, 962 and 1,975 of them, the same as with the PyPI wheel. One of them, `test_angle_with_cds_units_enabled`, depends on the order the tests run in and can fail with either.
- ARM64 with FCMA, plain ARM64 and x86-64 return the same bits, checked on 100,000 dates per function. The original's last digits differ from one kind of CPU to another.

## Build

```sh
make          # build/<cpu>/liberfa.a, and a shared library in build/<cpu>/shared/
make test     # under 15 seconds
make bench    # about 5 seconds
```

Compile against `vendor/erfa/src/erfa.h` and link the library as you would link ERFA.

### With Astropy

Build [pyerfa](https://github.com/liberfa/pyerfa), Astropy's link to ERFA, on top of this library:

```sh
export ERFASM_DIR=/path/to/erfasm
git clone --recurse-submodules https://github.com/liberfa/pyerfa
cd pyerfa
PYERFA_USE_SYSTEM_LIBERFA=1 CFLAGS="-I$ERFASM_DIR/vendor/erfa/src" LDFLAGS="-L$ERFASM_DIR/build/$(uname -m)" pip install .
python $ERFASM_DIR/bench/astropy_bench.py
```

### Switching it off

Set `ERFASM=0` in the environment and the same library runs the original C. `ERFASM=neon` picks the plain ARM64 kernels. From C, `src/erfasm.h` has `erfasmUse()` to switch and `erfasmKernels()` to ask which kernels are running.

## How it works

These functions add up dozens to thousands of sine and cosine waves. `eraNut00a` has 1,365 of them, and the original works out a sine and a cosine for every one. That is where nearly all its time goes.

The angles are not independent, though. Each one is a whole-number mix of the same 18 basic angles, and if you have the sine and cosine of *a* and of *b*, one complex multiplication gives you both for *a + b* or *a - b*. So erfasm works out the sines and cosines of the basic angles, then makes every other one from two it already has.

- `tools/gen_tables.py` reads the numbers from ERFA's C source and plans the order: which two to multiply for each new wave, four at a time, in an order that avoids waiting for a result that is not ready yet. The plan is a small program stored as a table in `src/tables`.
- The assembly in `src/arm64` and `src/x86_64` runs those programs. It keeps one wave in half or all of a vector register, multiplies it, and adds it to the sums in the same step.
- The basic angles are reduced with extra digits, which is why the sums come out closer to exact.
- `eraEpv00` and `eraDtdb` have measured frequencies rather than whole-number mixes. There a product is used only where it lands so close to the right frequency that the difference is far below rounding. The rest get their own sine and cosine.

## Limits

- The rest of ERFA is the original C, including the slow Moon and planet functions `eraMoon98` and `eraPlan94`.
- The original C also runs when a date is too far out (10,000 years from 2000, or 1,000 for `eraEpv00` and `eraDtdb`) and when an x86-64 CPU has no AVX2 and FMA.
- The last digits differ from stock ERFA. For dates within 100 years the differences are up to 3e-17 rad for angles, 9 mm for the Earth's position and 1.2e-16 s for clocks. Tests that compare every digit will notice.
- A call needs up to 25 KB of stack.

## Untested

- **Linux.** clang and GNU `as` both accept the code and turn it into the same instructions, and it links for 64-bit Linux, but it has not been run there yet.
- **Real Intel and AMD machines.** Their version gives the right answers under Rosetta on a Mac. Its speed there means nothing, so there are no numbers for it yet.
- **Windows.** Not supported.
- **Whole telescope pipelines.** How much time they would save depends on how much of it they spend in ERFA, and that has not been measured.

## Files

- `src/api.c`: the C side of the eight functions, which picks the kernels.
- `src/arm64`, `src/x86_64`: the assembly.
- `src/tables`: generated by `make tables`.
- `tools`: the table generator, an emulator to check its output, and the 50-digit check.
- `test`, `bench`: everything `make test` and `make bench` run.
- `vendor/erfa`: ERFA 2.0.1, unchanged.

## Licence

ERFA's own terms, in [LICENSE](LICENSE). ERFA is derived, with permission, from the International Astronomical Union's SOFA library. This project is not connected with or endorsed by the IAU, SOFA, ERFA, Astropy or NASA.
