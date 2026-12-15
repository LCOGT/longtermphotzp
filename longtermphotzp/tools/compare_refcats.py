""" Compare the photometric calibration of images against the Atlas refcat2 and the Gaia DR3 synthetic photometry
catalogue (GSPC).

Both reference catalogs go through the same pipeline as photcalibration.analyzeImage: BANZAI catalog, fixed aperture
with aperture correction, cross-match, and robust fit of zeropoint and (g-i) color term. On top of the full fits,
stars present in both catalogs are compared directly; their instrumental magnitudes are identical, so any difference
in the zeropoint residual scatter of this common sample is due to the reference catalog.
"""

import argparse
import concurrent.futures
import logging
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from longtermphotzp.photcalibration import PhotCalib, airmassCorrectedZeropoint

_logger = logging.getLogger(__name__)

CATALOGS = ('refcat2', 'gaia')


def robust_sigma(x):
    """ Gaussian equivalent standard deviation from the median absolute deviation. """
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 0 else np.nan


def calibrate(photcalib, filename):
    """ Zeropoint fit of one image as in PhotCalib.analyzeImage. Returns None if the image cannot be calibrated. """
    with fits.open(filename) as imageobject:
        catalog = photcalib.crossmatchedCatalogWithFallback(imageobject, mintexp=0)
    if catalog is None or catalog['instmag'] is None or len(catalog['ra']) < 10:
        return None
    magzp = catalog['refmag'] - catalog['instmag']
    colorparams, cond = photcalib.robustfit(magzp, catalog['refcol'])
    catalog['magzp'] = magzp
    catalog['residual'] = magzp - np.poly1d(colorparams)(catalog['refcol'])
    catalog['zp'] = colorparams[1]
    catalog['colorterm'] = colorparams[0]
    catalog['zpsig'] = np.std(photcalib.reject_outliers(magzp, 3))
    catalog['fitcond'] = cond
    return catalog


def compare_image(filename, refcat2_url, gaiacache=None, plotdir=None):
    photcalibs = {'refcat2': PhotCalib(refcat2_url), 'gaia': PhotCalib(refcat2_url, use_gaia=True)}
    photcalibs['gaia'].referencecatalog.cachedir = gaiacache

    header = fits.getheader(filename, 'SCI')
    _, extinction = airmassCorrectedZeropoint(None, header['SITEID'], header['FILTER'], header['AIRMASS'])
    result = {'image': os.path.basename(filename).replace('.fits.fz', ''), 'filter': header['FILTER'],
              'site': header['SITEID'], 'airmass': header['AIRMASS'],
              'extinction': np.nan if extinction is None else extinction, 'gaia_unvalidated': False}
    catalogs = {}
    for name in CATALOGS:
        try:
            catalogs[name] = calibrate(photcalibs[name], filename)
        except Exception:
            _logger.exception(f"Calibration of {filename} against {name} failed")
            catalogs[name] = None
        catalog = catalogs[name]
        if catalog is None:
            result.update({f'{name}_{key}': np.nan for key in ('nmatch', 'nfit', 'zp', 'zp_airmass1', 'colorterm',
                                                                'zpsig', 'fitrms', 'madsig')})
            continue
        if catalog['refwarning'] is not None:
            result[f'{name}_unvalidated'] = True
        incolor = (catalog['refcol'] > -0.5) & (catalog['refcol'] < 3)
        result[f'{name}_nmatch'] = len(catalog['ra'])
        result[f'{name}_nfit'] = int(catalog['fitcond'].sum())
        result[f'{name}_zp'] = catalog['zp']
        # zeropoint corrected to airmass 1 with the site specific extinction of the throughput trend model
        result[f'{name}_zp_airmass1'] = catalog['zp'] + result['extinction'] * (result['airmass'] - 1)
        result[f'{name}_colorterm'] = catalog['colorterm']
        result[f'{name}_zpsig'] = catalog['zpsig']
        # rms of the stars that survived the fit's sigma clipping, as reported by photcalibration
        result[f'{name}_fitrms'] = np.std(catalog['residual'][catalog['fitcond']])
        # clipping independent scatter of all matched stars in the fit's color range
        result[f'{name}_madsig'] = robust_sigma(catalog['residual'][incolor])

    for key in ('ncommon', 'common_refcat2_madsig', 'common_gaia_madsig', 'common_dref', 'common_dref_sig'):
        result[key] = np.nan
    if catalogs['refcat2'] is not None and catalogs['gaia'] is not None:
        ref, gaia = catalogs['refcat2'], catalogs['gaia']
        cref = SkyCoord(ra=ref['ra'] * u.degree, dec=ref['dec'] * u.degree)
        cgaia = SkyCoord(ra=gaia['ra'] * u.degree, dec=gaia['dec'] * u.degree)
        idx, d2d, _ = cgaia.match_to_catalog_sky(cref)
        common = (d2d.arcsecond < 1) & (gaia['refcol'] > -0.5) & (gaia['refcol'] < 3)
        gi, ri = np.where(common)[0], idx[common]
        result['ncommon'] = len(gi)
        if len(gi) >= 5:
            result['common_refcat2_madsig'] = robust_sigma(ref['residual'][ri])
            result['common_gaia_madsig'] = robust_sigma(gaia['residual'][gi])
            dref = gaia['refmag'][gi] - ref['refmag'][ri]
            result['common_dref'] = np.median(dref)
            result['common_dref_sig'] = robust_sigma(dref)
            if plotdir is not None:
                plot_comparison(result, ref, gaia, ri, gi, plotdir)
    return result


def plot_comparison(result, ref, gaia, ri, gi, plotdir):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for ax, name, catalog in ((axes[0, 0], 'refcat2', ref), (axes[0, 1], 'gaia', gaia)):
        cond = catalog['fitcond']
        ax.plot(catalog['refcol'][~cond], catalog['magzp'][~cond], 'x', color='grey', ms=3)
        ax.plot(catalog['refcol'][cond], catalog['magzp'][cond], '.', color='red', ms=3)
        xp = np.linspace(-0.5, 3.5, 10)
        ax.plot(xp, catalog['zp'] + catalog['colorterm'] * xp, '--', color='blue')
        ax.set_xlim(-0.5, 3.5)
        ax.set_ylim(catalog['zp'] - 0.5, catalog['zp'] + 0.5)
        ax.set_xlabel('(g-i) reference')
        ax.set_ylabel(f"ref - inst mag ({result['filter']})")
        ax.set_title(f"{name}: zp {catalog['zp']:.3f} ct {catalog['colorterm']:+.3f} "
                     f"N={cond.sum()}/{len(cond)} $\\sigma_{{MAD}}$={result[f'{name}_madsig']:.3f}", fontsize=9)

    ax = axes[1, 0]
    ax.plot(ref['refmag'][ri], ref['residual'][ri], '.', label=f"refcat2 $\\sigma$={result['common_refcat2_madsig']:.3f}", ms=4)
    ax.plot(gaia['refmag'][gi], gaia['residual'][gi], '.', label=f"gaia $\\sigma$={result['common_gaia_madsig']:.3f}", ms=4)
    ax.set_ylim(-0.25, 0.25)
    ax.set_xlabel(f"reference mag {gaia['reffilter']}")
    ax.set_ylabel('residual to fit [mag]')
    ax.set_title(f"stars in both catalogs, N={result['ncommon']}", fontsize=9)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    dref = gaia['refmag'][gi] - ref['refmag'][ri]
    ax.plot(gaia['refcol'][gi], dref, '.', ms=4)
    ax.axhline(result['common_dref'], color='red')
    ax.set_ylim(result['common_dref'] - 0.25, result['common_dref'] + 0.25)
    ax.set_xlabel('(g-i) Gaia GSPC')
    ax.set_ylabel(f"GSPC - refcat2 {gaia['reffilter']} [mag]")
    ax.set_title(f"median {result['common_dref']:+.3f}, $\\sigma_{{MAD}}$={result['common_dref_sig']:.3f}", fontsize=9)

    airmasslabel = f"observed at airmass {result['airmass']:.2f}"
    if np.isfinite(result['extinction']):
        airmasslabel += (f"; zp(airmass 1) refcat2 {result['refcat2_zp_airmass1']:.3f}, gaia {result['gaia_zp_airmass1']:.3f} "
                         f"({result['site']} extinction {result['extinction']:.3f} mag/airmass)")
    fig.suptitle(f"{result['image']} {result['filter']}\n{airmasslabel}", fontsize=11)
    fig.tight_layout()
    if gaia['refwarning'] is not None:
        fig.subplots_adjust(bottom=0.1)
        fig.text(0.5, 0.01, f"WARNING: {gaia['refwarning']}", color='red', ha='center', va='bottom')
    fig.savefig(f"{plotdir}/{result['image']}_refcat_comparison.png", dpi=100)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Compare photometric calibration against refcat2 and Gaia GSPC.')
    parser.add_argument('images', nargs='+', help='BANZAI processed images (e91) with CAT extension')
    parser.add_argument('--refcat2-url', dest='refcat2_url', default='http://phot-catalog.lco.gtn/')
    parser.add_argument('--gaiacache', default=None, help='Directory to cache Gaia archive query results')
    parser.add_argument('--plotdir', default=None, help='Directory for per image comparison plots')
    parser.add_argument('--output', default=None, help='Write the comparison table to this file (ecsv)')
    parser.add_argument('--ncpu', type=int, default=os.cpu_count())
    args = parser.parse_args()
    logging.basicConfig(level=logging.WARNING)

    with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.ncpu, len(args.images))) as executor:
        results = list(executor.map(compare_image, args.images, [args.refcat2_url] * len(args.images),
                                    [args.gaiacache] * len(args.images), [args.plotdir] * len(args.images)))

    table = Table(rows=results)
    for column in table.colnames:
        if table[column].dtype.kind == 'f':
            table[column].format = '.3f'
    table.pprint_all()
    if args.output is not None:
        table.write(args.output, overwrite=True)


if __name__ == '__main__':
    main()
