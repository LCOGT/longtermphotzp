import math
import os.path

import numpy as np
import pytest
from astropy.table import Table

import longtermphotzp.gaiasynphot as gaiasynphot
import longtermphotzp.photcalibration as photcal


def test_cstar_sigma():
    # Riello et al. 2021: ~0.006 for bright stars, rising steeply towards the faint end
    assert math.fabs(gaiasynphot.cstar_sigma(10) - 0.0060) < 1e-3
    assert gaiasynphot.cstar_sigma(17.5) > 2 * gaiasynphot.cstar_sigma(14)


def test_build_query():
    adql = gaiasynphot._build_query(ra=10, dec=-5, radius=0.33, bands=gaiasynphot.JOHNSON_BANDS)
    assert "CIRCLE('ICRS', 10.000000, -5.000000, 0.330000)" in adql
    assert 's.b_jkc_mag' in adql and 's.g_sdss_flag' in adql and 's.z_sdss_mag' not in adql
    assert 'JOIN gaiadr3.synthetic_photometry_gspc' in adql


def test_quality_cuts_and_flags(monkeypatch):
    # source 0: good; 1: blended (large C*); 2: high RUWE; 3: variable; 4: good, but r outside validated range
    n = 5
    result = Table({'ra': np.arange(n, dtype=float), 'dec': np.zeros(n), 'phot_g_mean_mag': np.full(n, 15.),
                    'ruwe': [1.0, 1.0, 2.0, 1.0, 1.0], 'phot_variable_flag': ['NOT_AVAILABLE'] * 3 + ['VARIABLE', ''],
                    'c_star': [0.0, 0.2, 0.0, 0.0, 0.0]})
    for band in gaiasynphot.SDSS_BANDS:
        result[f'{band}_mag'] = np.full(n, 15.)
        result[f'{band}_magerr'] = np.full(n, 0.01)
        result[f'{band}_flag'] = np.ones(n, dtype=int)
    result['r_sdss_flag'][4] = 0
    monkeypatch.setattr(gaiasynphot, '_query_gaia', lambda adql, cachedir=None: result)

    table = gaiasynphot.get_reference_catalog(0, 0, 0.1)
    assert list(table['ra']) == [0, 4]
    assert np.isnan(table['rmag'][1]) and table['gmag'][1] == 15.
    assert set(table.colnames) >= {'umag', 'gmagerr', 'imag', 'ymag'}

    table = gaiasynphot.get_reference_catalog(0, 0, 0.1, accept_unvalidated=True)
    assert table['rmag'][1] == 15.


def _catalog(n):
    return {'instmag': np.zeros(n), 'refcol': np.full(n, 0.5), 'ra': np.zeros(n)}


@pytest.mark.parametrize('nvalidated, nunvalidated, expected_n, expected_warning', [
    (20, 30, 20, False),  # enough validated stars: no second pass
    (3, 30, 30, True),  # too few: use unvalidated magnitudes, with warning
    (None, 30, 30, True),  # first pass finds no catalog at all
    (3, 5, 3, False),  # second pass does not help: keep the first pass
])
def test_unvalidated_fallback(monkeypatch, nvalidated, nunvalidated, expected_n, expected_warning):
    p = photcal.PhotCalib(None, use_gaia=True)
    passes = []

    def crossmatch(imageobject, mintexp=60, args=None):
        passes.append(p.referencecatalog.accept_unvalidated)
        n = nunvalidated if p.referencecatalog.accept_unvalidated else nvalidated
        return None if n is None else _catalog(n)
    monkeypatch.setattr(p, 'generateCrossmatchedCatalog', crossmatch)

    catalog = p.crossmatchedCatalogWithFallback(None)
    assert len(catalog['ra']) == expected_n
    assert (catalog['refwarning'] is not None) == expected_warning
    assert passes == ([False] if nvalidated == 20 else [False, True])
    assert p.referencecatalog.accept_unvalidated is False


def test_no_fallback_for_refcat2(monkeypatch):
    p = photcal.PhotCalib(None)
    monkeypatch.setattr(p, 'generateCrossmatchedCatalog', lambda imageobject, mintexp=60, args=None: _catalog(3))
    catalog = p.crossmatchedCatalogWithFallback(None)
    assert len(catalog['ra']) == 3 and catalog['refwarning'] is None


@pytest.mark.network
def test_gaia_photcalibration():
    """ Gaia calibrated zeropoints agree with the refcat2 calibration (test_photcalibration) to a few hundredths. """
    startdir = os.path.dirname(os.path.abspath(__file__))
    p = photcal.PhotCalib(None, use_gaia=True)
    for filename, reference_photzp in (('cpt1m012-fa06-20200113-0102-e91.fits.fz', 23.08),
                                       ('elp1m008-fa05-20200130-0084-e91.fits.fz', 23.27)):
        t = Table([[f"{startdir}/data/{filename}"], [-1]], names=['filename', 'frameid'])
        photzp, photzpsig, colorterm = p.analyzeImage(t, useaws=False, mintexp=0)
        assert math.fabs(photzp - reference_photzp) < 0.05, f"Gaia zeropoint of {filename}"
