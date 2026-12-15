""" Reference catalog from the Gaia DR3 Synthetic Photometry Catalogue (GSPC, Gaia Collaboration, Montegriffo et al.
2023, A&A 674, A33).

The GSPC integrates the Gaia BP/RP (XP) low resolution mean spectra over the passbands of several photometric
systems and standardises the result against external standard stars (Landolt / Stetson for Johnson-Kron-Cousins,
SDSS Stripe 82 for SDSS ugriz, PS1 for y). It is all-sky and has one homogeneous calibration, but it is limited to
sources with XP spectra, G < 17.65 mag.
"""

import logging
import os
import functools
import hashlib
import time

import numpy as np
import requests
from astropy.table import Table

from longtermphotzp.atlasrefcat2 import atlas_refcat2

_logger = logging.getLogger(__name__)

GAIA_TAP_URL = 'https://gea.esac.esa.int/tap-server/tap'

# GSPC band -> column name used by the atlas_refcat2 photometric table.
GSPC_TO_REFCAT2_COLUMNS = {
    'u_sdss': 'umag', 'g_sdss': 'gmag', 'r_sdss': 'rmag', 'i_sdss': 'imag', 'z_sdss': 'zmag', 'y_ps1': 'ymag',
    'u_jkc': 'U', 'b_jkc': 'B', 'v_jkc': 'V', 'r_jkc': 'R', 'i_jkc': 'I',
}
SDSS_BANDS = ['u_sdss', 'g_sdss', 'r_sdss', 'i_sdss', 'z_sdss', 'y_ps1']
# SDSS g and i are needed for the (g-i) color term of Johnson-Cousins images as well.
JOHNSON_BANDS = ['g_sdss', 'i_sdss', 'u_jkc', 'b_jkc', 'v_jkc', 'r_jkc', 'i_jkc']

# Anonymous Gaia archive jobs are aborted after 60 s of execution, which happens for cone searches when the archive
# is busy. Aborted jobs are retried.
MAX_QUERY_ATTEMPTS = 4
# Timeout [s] of single HTTP requests to the archive; even job submission can take minutes when it is busy.
HTTP_TIMEOUT = 180

# Astrometric / photometric quality cuts on the gaia_source entry.
MAX_RUWE = 1.4
MAX_CSTAR_SIGMA = 3


def cstar_sigma(gmag):
    """ 1 sigma scatter of the corrected BP/RP flux excess C* of isolated point sources as a function of G
    (Riello et al. 2021, A&A 649, A3, eq. 18). Sources well above it are blended or extended, so their BP/RP
    spectra, and therefore their synthetic photometry, are contaminated.
    """
    return 0.0059898 + 8.817481e-12 * gmag ** 7.618399


def _build_query(ra, dec, radius, bands):
    # Query time scales with the number of returned columns, so magnitude errors are computed in the archive.
    bands = ', '.join(f's.{band}_mag, 1.0857 * s.{band}_flux_error / s.{band}_flux AS {band}_magerr, s.{band}_flag'
                      for band in bands)
    # The cone is selected from gaia_source before the join; only sources with XP spectra are in the GSPC.
    return (f"SELECT g.ra, g.dec, g.phot_g_mean_mag, g.ruwe, g.phot_variable_flag, s.c_star, {bands} "
            f"FROM (SELECT source_id, ra, dec, phot_g_mean_mag, ruwe, phot_variable_flag FROM gaiadr3.gaia_source "
            f"WHERE has_xp_continuous = 'True' "
            f"AND 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius:.6f}))) AS g "
            f"JOIN gaiadr3.synthetic_photometry_gspc AS s ON s.source_id = g.source_id")


def _run_async_job(adql, timeout):
    """ Run an ADQL query as an asynchronous TAP (UWS) job and return the csv result. The synchronous endpoint
    times out (HTTP 408) on cone searches joined with gaia_source when the archive is busy. """
    response = requests.post(f'{GAIA_TAP_URL}/async', timeout=HTTP_TIMEOUT, data={
        'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'PHASE': 'RUN', 'QUERY': adql})
    response.raise_for_status()
    joburl = response.url  # the service redirects to the job resource
    deadline = time.monotonic() + timeout
    while True:
        phase = requests.get(f'{joburl}/phase', timeout=HTTP_TIMEOUT).text.strip()
        if phase == 'COMPLETED':
            break
        if phase in ('ERROR', 'ABORTED'):
            raise RuntimeError(f"Gaia archive job {joburl} ended in phase {phase}")
        if time.monotonic() > deadline:
            raise TimeoutError(f"Gaia archive job {joburl} did not complete within {timeout} s")
        time.sleep(2)
    response = requests.get(f'{joburl}/results/result', timeout=HTTP_TIMEOUT)
    response.raise_for_status()
    return response.text


@functools.lru_cache(maxsize=8)
def _query_gaia(adql, timeout=600, cachedir=None):
    """ Run an ADQL query against the Gaia archive TAP service. Results are kept in memory for repeated queries, e.g.
    the second pass with unvalidated magnitudes, and if cachedir is given, also cached there by query. """
    cachefile = None
    if cachedir is not None:
        cachefile = os.path.join(cachedir, f"gspc-{hashlib.md5(adql.encode()).hexdigest()}.ecsv")
        if os.path.exists(cachefile):
            return Table.read(cachefile)

    for attempt in range(1, MAX_QUERY_ATTEMPTS + 1):
        try:
            result = Table.read(_run_async_job(adql, timeout), format='ascii.csv')
            break
        except (RuntimeError, requests.exceptions.RequestException) as e:
            if attempt == MAX_QUERY_ATTEMPTS:
                raise
            _logger.info(f"Gaia archive query attempt {attempt} failed, retrying: {e}")
            time.sleep(10 * attempt)

    if cachefile is not None:
        os.makedirs(cachedir, exist_ok=True)
        result.write(cachefile, overwrite=True)
    return result


def _column(result, name):
    """ Column as float array with masked / missing entries as NaN. """
    column = result[name]
    if hasattr(column, 'filled'):
        column = column.astype(float).filled(np.nan)
    return np.asarray(column, dtype=float)


def get_reference_catalog(ra, dec, radius, bands=SDSS_BANDS, cachedir=None, accept_unvalidated=False):
    """
    Query the Gaia DR3 synthetic photometry catalogue for stars in a circle centered on (ra, dec).

    :param radius: Search radius in degrees.
    :param bands: GSPC bands to retrieve, keys of GSPC_TO_REFCAT2_COLUMNS.
    :param accept_unvalidated: keep magnitudes outside the GSPC validated G / BP-RP range of a band.
    :return: astropy.table.Table with columns ra, dec, and per band mag / magerr named as in
             atlasrefcat2.atlas_refcat2.get_reference_catalog (umag ... ymag, U, B, V, R, I). Magnitudes outside of
             the GSPC validated G / BP-RP range of a band are NaN unless accept_unvalidated is set. Returns None on
             failure or no matches.
    """
    try:
        result = _query_gaia(_build_query(ra, dec, radius, bands), cachedir=cachedir)
    except Exception as e:
        _logger.exception(f"While querying Gaia synthetic photometry catalog: {e}")
        return None

    gmag = _column(result, 'phot_g_mean_mag')
    good = (np.abs(_column(result, 'c_star')) < MAX_CSTAR_SIGMA * cstar_sigma(gmag)) \
        & (_column(result, 'ruwe') < MAX_RUWE) \
        & (np.asarray(result['phot_variable_flag'], dtype=str) != 'VARIABLE')
    _logger.debug(f"Gaia GSPC: {good.sum()} of {len(result)} sources pass the quality cuts")
    result = result[good]

    if len(result) == 0:
        _logger.warning(f"Gaia GSPC query returned no usable sources for ra={ra}, dec={dec}, radius={radius} deg")
        return None

    table = Table()
    table['ra'] = np.array(result['ra'], dtype=np.float32)
    table['dec'] = np.array(result['dec'], dtype=np.float32)
    for band in bands:
        name = GSPC_TO_REFCAT2_COLUMNS[band]
        mag = _column(result, f'{band}_mag')
        magerr = _column(result, f'{band}_magerr')
        # The validated range of the SDSS bands starts at G = 14.2 (u: 14.5), so bright stars are rejected here;
        # the JKC bands are validated to G ~ 11.
        invalid = _column(result, f'{band}_flag') != 1
        if accept_unvalidated:
            invalid = ~np.isfinite(mag)
        mag[invalid] = np.nan
        magerr[invalid] = np.nan
        table[name] = np.array(mag, dtype=np.float32)
        table[f'{name}err'] = np.array(magerr, dtype=np.float32)

    return table


class gaia_gspc(atlas_refcat2):
    """ Drop-in replacement for atlas_refcat2 that sources its photometry from the Gaia DR3 synthetic photometry
    catalogue. Johnson-Cousins magnitudes are the native GSPC JKC bands, not transformed from SDSS.

    With accept_unvalidated set, magnitudes outside the GSPC validated range are kept. PhotCalib sets it for a second
    pass when an image has too few stars with validated magnitudes, typically small telescopes whose stars are all
    brighter than G = 14.2. """

    UNVALIDATED_WARNING = "Gaia GSPC magnitudes outside the validated range (bright stars) used"

    def __init__(self, cachedir=None):
        self.cachedir = cachedir
        self.accept_unvalidated = False

    def get_reference_catalog(self, ra, dec, radius, generateJohnson=False):
        bands = JOHNSON_BANDS if generateJohnson else SDSS_BANDS
        return get_reference_catalog(ra, dec, radius, bands=bands, cachedir=self.cachedir,
                                     accept_unvalidated=self.accept_unvalidated)
