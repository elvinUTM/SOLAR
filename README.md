# Cerapan Matahari — Solar Azimuth Toolkit

Tools for solar-observation azimuth work on Malaysian Cassini-Soldner state grids.
Two things it does:

1. **Predict** — given a station, a backsight (bearing or coordinates), a date and
   time, output the horizontal and vertical circle readings you should see when you
   point at the sun's limbs. Gets you on the sun fast in the field.
2. **Reduce** — given the readings you booked, compute the grid bearing to the
   reference mark the way a JUPEM Cerapan Matahari sheet does. This is the
   clock-immune path: azimuth comes from the observed vertical angle, so watch
   error does not reach the bearing.

## Files

| File | What it is |
|------|-----------|
| `cerapan-matahari.html` | The app. Open in any browser, phone or desktop. No install, no network. Has both PREDICT and REDUCE tabs. |
| `reduce_sheet.py` | Standalone Python reducer. Run it to reproduce a booking sheet or call `reduce_set()` from your own code. |
| `solar_survey.py` | The full Cassini + solar-position engine (predict side), pure Python. |
| `noaa_sun.py` | NOAA solar-position algorithm. No dependencies. Used by both Python files. |

## Running the Python

```bash
python3 reduce_sheet.py      # reproduces the L11929 09-07-2026 sheet
python3 solar_survey.py      # prints a predicted observation set
```

No pip install needed. `astropy` is NOT required — `noaa_sun.py` replaces it and
agrees with astropy to about 10 arcseconds.

## Verification

The reduction was checked against two real signed sheets:

| Sheet | Computed mean grid bearing | Sheet value | Error |
|-------|---------------------------|-------------|-------|
| LOT514 09-06-2025 | 350deg 09' 17" | 350deg 09' 17" | 0" |
| L11929 09-07-2026 | 38deg 08' 50" | 38deg 08' 48" | 2" |

The 2" residual on the second sheet is rounding of the adjusted altitude, not a
model difference. Station latitude, declination, and convergence all reproduce
the sheets to within 2".

## How the numbers are booked (important)

- **Horizontal** and **vertical** are entered in `d.mmss` format:
  `66.4406` means 66deg 44' 06".
- **Vertical circle books zenith distance.** Face-left altitude = 90 - reading;
  face-right altitude = 90 - (360 - reading). The tool handles this for you.
- **Limb:** `O+` is the right tangent, `+O` is the left tangent. Pairing them
  removes the sun's semidiameter.
- **Face:** FL (P.Kiri) then FR (P.Kanan). Pairing them removes collimation.
- **Circle set on backsight** is whatever you dialled into the horizontal circle
  while sighting the reference mark (e.g. 38.0000).

## Conventions baked in

- Datum: selectable; default GDM2000 / GRS 1980 (a = 6378137, 1/f = 298.257222101), Cassini. Each state grid has its own EPSG code (Selangor 3380, Johor 3377, …); the tool labels it per selected state. Kertau 1948 legacy optional.
- Grid bearing = true bearing minus grid convergence (tirusan), matching JUPEM
  sheet arithmetic.
- Solar position: NOAA algorithm, with solar parallax (8.79" x cos alt) and
  refraction scaled by pressure and temperature. Pressure defaults from station
  elevation via the standard atmosphere if left blank.

## Known limitations — read before trusting blindly

1. **Datum / ellipsoid.** Default is **GDM2000 / GRS 1980, Cassini** — the
   current official Malaysian state grids per the EPSG registry (each state
   has its own code: Selangor 3380, Johor 3377, and so on). Kertau 1948 / Everest Modified is
   retained as a selectable **legacy** option for older plans. GRS 1980 shares
   WGS84's semi-major axis, so GDM2000 and WGS84 latitudes are identical in
   practice. The datum choice moves the solar azimuth by <0.06"; it matters for
   correctness of record and CRS labelling, not accuracy. The active datum is
   shown in every result.

2. **Timekeeping dominates the predict side.** At this geometry the sun moves
   ~14"/second in azimuth and ~14"/second in altitude. Predictions booked to the
   whole minute float 1-3'. The two real sheets showed 10-30 second booking
   offsets. Sync to GPS time if you want predictions to land on your raw readings.

3. **Ephemeris ceiling ~35".** The NOAA model is good to about 35" worst case. A
   Meeus/VSOP87 series would reach ~2" with no new inputs, worth doing only after
   you are booking to the second.

4. **Low-sun requirement.** The altitude method is only clock-immune while the sun
   is low. Below ~20deg the refraction model degrades; above ~50deg a vertical
   error passes almost 1:1 into azimuth. Observe within roughly 20deg-45deg
   altitude, which is what the manual intends.

## Sudut Istiwa source (Almanak Falak)

Declination now comes from the official Almanak Falak Syarie Malaysia table
(JUPEM Efemeris Matahari section) when available, in this priority:

1. Manual entry on the sheet/app (exact replication of an existing booking)
2. `almanak_YYYY.py` / embedded table for the observation year — epochs are
   00/06/12/18 **Malaysian local time**, linearly interpolated
3. Computed (NOAA) fallback, within ~10" of the almanac

2026 is included: 1460 six-hourly values OCR-extracted from the almanac PDF,
every value validated against an independent ephemeris (within 30", typical
7"), 9 values interpolated, smoothness-audited across the year.

Adjacent years 2024, 2025, 2027, 2028 are included as **computed** tables
(labelled "computed YYYY" in output), generated by the same engine that
reproduces the official 2026 almanac to a mean of 4.8" (max 13.3"). They let
the tool work for any recent job now; replace any one with the real JUPEM
table when you have it, for exact sheet replication.

**Yearly update:** when the new almanac PDF arrives, extract the Efemeris
Matahari pages the same way and add `almanak_YYYY.py` (Python) plus the year
key in the app's `ALMANAK` object. The format is `"MM-DD": [dec@00, dec@06,
dec@12, dec@18]` in decimal degrees, local-time epochs.

## State origins

Only Selangor (3.680104938, 101.506801614) is preloaded. For other states, enter
the published Cassini origin latitude and longitude directly, or send me the
gazetted list and it can be added as presets.
