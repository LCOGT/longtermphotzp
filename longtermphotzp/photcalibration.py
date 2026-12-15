import astropy
from astropy import logger
import matplotlib
from scipy import optimize
import numpy as np
import longtermphotzp.es_aws_imagefinder as es_aws_imagefinder
from longtermphotzp.aperturephot import redoAperturePhotometry
from longtermphotzp.aperturephot import getnewtargetlist
from longtermphotzp.atlasrefcat2 import atlas_refcat2
from longtermphotzp.sdss_astroquery import sdss_refcat2
from longtermphotzp.gaiasynphot import gaia_gspc
from longtermphotzp.logging_config import setup_logging
from longtermphotzp.photdbinterface import photdbinterface, PhotZPMeasurement
from longtermphotzp.photzptrends import getairmasscorrection
from longtermphotzp.gaiaastrometryservicetools import astrometryServiceRefineWCSFromCatalog
matplotlib.use('Agg')
import matplotlib.pyplot as plt
#Nasty workaround to a bug in sqlalchemy / psycopg

np.set_printoptions(legacy="1.25")
plt.style.use('ggplot')

import numpy as np
import argparse
import re
import glob
import os
import sys
import logging
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astropy import units as u
import datetime

_logger = logging.getLogger(__name__)

# BANZAI catalog column used for the stellar photometry: fixed circular aperture of 6" diameter
APERTURE_FLUX = 'fluxaper6'

import warnings
warnings.simplefilter("ignore")


def airmassCorrectedZeropoint(photzp, site, filter, airmass):
    """ Zeropoint corrected to airmass 1 with the site specific extinction of the throughput trend model.
    :return: (zeropoint at airmass 1, extinction [mag / airmass]), or (None, None) if there is no extinction value for
             the filter or no zeropoint.
    """
    try:
        extinction = getairmasscorrection(site, filter)
    except KeyError:
        return None, None
    if photzp is None or airmass is None:
        return None, extinction
    return photzp + extinction * (airmass - 1), extinction


class PhotCalib():
    # To be replaced with map:
    # LCO filter -> sdss filter name, sdsss g-i color term, airmass term, default zero point.
    # possibly need this for all site:telescope:camera:filter settings. Maybe start with one
    # default and see where it goes.
    referencecatalog = None

    def __init__(self, refcat2_url, use_sdss=False, use_gaia=False):
        if use_gaia:
            self.referencecatalog = gaia_gspc()
        elif use_sdss:
            self.referencecatalog = sdss_refcat2()
        else:
            self.referencecatalog = atlas_refcat2(refcat2_url)

    def do_stage(self, images):
        """ future hook for BANZAI pipeline integration

        """

        for i, image in enumerate(images):
            pass
            # logging_tags = logs.image_config_to_tags(image, self.group_by_keywords)

    def loadInstrumentalCatalog(self, imageobject, args=None):
        """Load the image catalog and optionally redo its aperture photometry."""
        try:
            if args is not None and args.fromraw:
                instCatalog = getnewtargetlist(imageobject['SCI'].data)
            else:
                instCatalog = imageobject['CAT'].data

            if args is not None and args.aperturephot:
                redoAperturePhotometry(
                    instCatalog,
                    imageobject['SCI'].data,
                    args.aperturephot[0],
                    args.aperturephot[1],
                    args.aperturephot[2],
                )
        except Exception:
            _logger.exception("No extension \'CAT\' available, skipping.")
            return None

        header = imageobject['SCI'].header
        return header, instCatalog

    def generateCrossmatchedCatalog(self, imageobject, mintexp=60, args = None):
        """ Load the banzai-generated photometry catalog from  'CAT' extension, queries PS1 catalog for image FoV, and
        returns a cross-matched catalog.

        Errors conditions:
         if photometric filter is not supported, none is returned
         if exposure time is < 60 seconds, None is returned.

        :param image: an opened fits image
        :return:
        """

        # Build up a baseline refernce catlog with meta data.
        # TODO: this is a bit retarded since we are copying FITS headers around.
        retCatalog = {
            'instmag': None
        }

        # Boilerplate grab of status information
        ra = imageobject['SCI'].header['CRVAL1']
        dec = imageobject['SCI'].header['CRVAL2']

        if not self.referencecatalog.isInCatalogFootprint(ra, dec):
            _logger.debug("Image not in reference catalog footprint. Ignoring")
            return None

        retCatalog['exptime'] = imageobject['SCI'].header['EXPTIME']
        retCatalog['instfilter'] = imageobject['SCI'].header['FILTER']
        retCatalog['saturate'] = imageobject['SCI'].header['SATURATE']
        retCatalog['airmass'] = imageobject['SCI'].header['AIRMASS']
        retCatalog['dateobs'] = imageobject['SCI'].header['DATE-OBS']
        retCatalog['instrument'] = imageobject['SCI'].header['INSTRUME']
        retCatalog['siteid'] = imageobject['SCI'].header['SITEID']
        retCatalog['domid'] = imageobject['SCI'].header['ENCID']
        retCatalog['telescope'] = imageobject['SCI'].header['TELID']
        retCatalog['FOCOBOFF'] = imageobject['SCI'].header['FOCOBOFF']
        retCatalog['WCSERR'] =  imageobject['SCI'].header['WCSERR'] if 'WCSERR' in imageobject['SCI'].header else 0

        # Check if WCS is OK, otherwise we could not cross-match with catalog
        if retCatalog['WCSERR'] != 0:
            _logger.info(
                f"WCS solve not valid in FITS header. Skipping. Error code is: {retCatalog['WCSERR']}")
            return None

        # Check if filter is supported
        if retCatalog['instfilter'] not in self.referencecatalog.FILTERMAPPING:
            _logger.info(
                f"Filter {retCatalog['instfilter']} not viable for photometric calibration. Sorry")
            return None

        # Check if exposure time is long enough
        if (retCatalog['exptime'] < mintexp):
            _logger.info(f"Exposure {retCatalog['exptime']} time is deemed too short, ignoring")
            return None

        # verify there is no deliberate defocus
        if (retCatalog['FOCOBOFF'] is not None) and (retCatalog['FOCOBOFF'] != 0):
            _logger.info(f"Exposure is deliberately defocussed by {retCatalog['FOCOBOFF']}, ignoring")
            return None

        # Get the instrumental filter and the matching reference catalog filter names.
        referenceInformation = self.referencecatalog.FILTERMAPPING[retCatalog['instfilter']]
        referenceFilterName = referenceInformation['refMag']

        # Load photometry catalog from image, and optionally redo aperture photometry.
        loaded = self.loadInstrumentalCatalog(imageobject, args)
        if loaded is None:
            return None
        header, instCatalog = loaded

        # Transform the image catalog to RA / Dec based on the WCS solution in the header.
        # TODO: rerun astrometry.net with a higher order distortion model

        image_wcs = WCS(imageobject['SCI'].header)
        if args is not None and args.fromraw:
            _logger.info ("redoing WCS")
            image_wcs = astrometryServiceRefineWCSFromCatalog(instCatalog, image_wcs)
        try:
            ras, decs = image_wcs.all_pix2world(instCatalog['x'], instCatalog['y'], 1)
        except Exception:
            _logger.exception("Failed to convert images coordinates to world coordinates. Giving up on file.")
            return None

        # if not 'magerr' in instCatalog.dtype.names:
        #     _logger.exception("magerr field is not defined. how strange. ")
        #     return None

        # Query reference catalog TODO: paramterize FoV of query!
        refcatalog = self.referencecatalog.get_reference_catalog(ra, dec, 0.33, generateJohnson= ( retCatalog['instfilter'] in atlas_refcat2.JohnsonCousin_filters))
        if (refcatalog is None):
            _logger.warning("no reference catalog received.")
            return None

        # Start the catalog matching, using astropy skycoords built-in functions.
        cInstrument = SkyCoord(ra=ras * u.degree, dec=decs * u.degree)
        cReference = SkyCoord(ra=refcatalog['ra'] * u.degree, dec=refcatalog['dec'] * u.degree)
        idx, d2d, d3d = cReference.match_to_catalog_sky(cInstrument)

        # Reshuffle the source catalog to index-match the reference catalog.
        # There is probably as smarter way of doing this!
        instCatalogT = np.transpose(instCatalog)[idx]
        instCatalog = np.transpose(instCatalogT)

        # Measure the distance between matched pairs. Important to down-select viable pairs.
        distance = cReference.separation(cInstrument[idx]).arcsecond

        # With a re-measured catalog (--fromraw, --aperturephot) the FLUX column already holds the photometry to use.
        useBanzaiAperture = not (args is not None and (args.fromraw or args.aperturephot))

        # Define a reasonable condition on what is a good match on good photometry; S/N > 20
        condition = (distance < 5) & (instCatalog['FLUX'] > 0) & (refcatalog[referenceFilterName] > 0) & (
                refcatalog[referenceFilterName] < 26)   &  (instCatalog['flux'] / instCatalog['fluxerr'] > 20)

        if useBanzaiAperture:
            # Instrumental magnitude from a fixed aperture: the adaptive (Kron) aperture of 'flux' shrinks for faint
            # stars and measures them too faint. The fixed aperture misses a seeing dependent fraction of the light,
            # which is corrected per image with the Kron / aperture flux ratio of bright, unsaturated stars.
            condition = condition & (instCatalog[APERTURE_FLUX] > 0)
            apcor = self.apertureCorrection(instCatalog, condition, retCatalog['saturate'])
            if apcor is None:
                _logger.info("Not enough bright stars to determine an aperture correction. Skipping.")
                return None
            aperflux = instCatalog[APERTURE_FLUX][condition] * 10 ** (0.4 * apcor)
        else:
            apcor = 0.
            aperflux = instCatalog['FLUX'][condition]
        instmag = -2.5 * np.log10(aperflux / retCatalog['exptime'])

        # Calculate the magnitude difference between reference and inst catalog
        retCatalog['apcor'] = apcor
        retCatalog['fluxcolumn'] = APERTURE_FLUX if useBanzaiAperture else 'FLUX'
        retCatalog['instmag'] = instmag
        retCatalog['instflux'] = aperflux
        retCatalog['refcol'] = (refcatalog['gmag'] - refcatalog['imag'])[condition]
        retCatalog['refcolerr'] = np.sqrt(refcatalog['gmagerr']**2 + refcatalog['imagerr']**2)[condition]
        retCatalog['refmag'] = refcatalog[referenceFilterName][condition]
        retCatalog['refmagerr'] =  refcatalog[f'{referenceFilterName}err'][condition]
        retCatalog['reffilter'] = referenceFilterName
        retCatalog['ra'] = refcatalog['ra'][condition]
        retCatalog['dec'] = refcatalog['dec'][condition]
        retCatalog['matchDistance'] = distance[condition]
        retCatalog['x'] = instCatalog['x'][condition]
        retCatalog['y'] = instCatalog['y'][condition]
        retCatalog['peak'] = instCatalog['peak'][condition]

        return retCatalog

    def crossmatchedCatalogWithFallback(self, imageobject, mintexp=60, args=None, minstars=10):
        """ generateCrossmatchedCatalog, with a second pass for reference catalogs that can relax their quality
        selection (Gaia GSPC: magnitudes outside the validated range) if the first pass yields fewer than minstars stars
        with a reference color. The catalog of the second pass carries a warning in 'refwarning'.
        """
        retCatalog = self.generateCrossmatchedCatalog(imageobject, mintexp=mintexp, args=args)
        if retCatalog is not None:
            retCatalog['refwarning'] = None
        if getattr(self.referencecatalog, 'accept_unvalidated', True) or self._enoughStars(retCatalog, minstars):
            return retCatalog

        _logger.info("Too few stars with validated reference magnitudes, retrying with unvalidated magnitudes.")
        self.referencecatalog.accept_unvalidated = True
        try:
            fallbackCatalog = self.generateCrossmatchedCatalog(imageobject, mintexp=mintexp, args=args)
        finally:
            self.referencecatalog.accept_unvalidated = False
        if not self._enoughStars(fallbackCatalog, minstars):
            return retCatalog

        warning = self.referencecatalog.UNVALIDATED_WARNING
        _logger.warning(f"{warning}: {len(fallbackCatalog['ra'])} stars matched, "
                        f"{0 if retCatalog is None else len(retCatalog['ra'])} with validated magnitudes only")
        fallbackCatalog['refwarning'] = warning
        return fallbackCatalog

    @staticmethod
    def _enoughStars(retCatalog, minstars):
        return (retCatalog is not None) and (retCatalog['instmag'] is not None) and \
            (np.isfinite(retCatalog['refcol']).sum() >= minstars)

    def apertureCorrection(self, instCatalog, condition, saturate, minstars=5):
        """ Aperture correction [mag] from the fixed aperture to the Kron flux, measured on the brightest quarter of the
        unsaturated, unflagged stars, where the Kron aperture captures (nearly) all of the light.
        :return: correction to add to the aperture flux in magnitudes, or None if there are too few bright stars.
        """
        good = condition & (instCatalog['peak'] + instCatalog['background'] < 0.8 * saturate) & (instCatalog['flag'] == 0)
        if good.sum() < 4 * minstars:
            good = condition & (instCatalog['peak'] + instCatalog['background'] < 0.8 * saturate)
        flux = instCatalog['flux'][good]
        if len(flux) < minstars:
            return None
        bright = flux >= np.percentile(flux, 75) if len(flux) >= 4 * minstars else np.argsort(-flux)[:minstars]
        ratio = instCatalog['flux'][good][bright] / instCatalog[APERTURE_FLUX][good][bright]
        apcor = 2.5 * np.log10(np.median(ratio))
        _logger.info(f"Aperture correction {APERTURE_FLUX} -> Kron: {apcor:+.3f} mag from {np.size(ratio)} stars")
        return apcor

    def reject_outliers(self, data, m=2):
        """
        Reject data from vector that are > m std deviations from median
        :param m:
        :return:
        """
        std = np.std(data)
        return data[abs(data - np.median(data)) < m * std]


    def robustfit (self, deltamag, refcol):
        #Initial preselection based on absolute values
        cond = (refcol > -0.5) & (refcol < 2.0) & (np.abs( (deltamag - np.median (deltamag))) < 5 * np.std (deltamag))
        colorparams = np.polyfit(refcol[cond], deltamag[cond], 1)
        color_p = np.poly1d(colorparams)

        delta = deltamag - color_p(refcol)
        cond = (refcol > -0.5) & (refcol < 3) & (np.abs (delta) < 0.5) & (np.abs (delta) < 3 * np.std (delta[cond]))
        colorparams = np.polyfit(refcol[cond], deltamag[cond], 1)
        color_p = np.poly1d(colorparams)

        delta = deltamag - color_p(refcol)
        cond = (refcol > -0.5) & (refcol < 3) & (np.abs (delta) < 0.5) & (np.abs (delta) < 1 * np.std (delta[cond]))
        colorparams = np.polyfit(refcol[cond], deltamag[cond], 1)
        color_p = np.poly1d(colorparams)

        new_colorterm = colorparams[0]
        new_zeropoint = colorparams[1]
        
        new_std = np.std (  (deltamag - color_p(refcol))[cond] )
        _logger.debug (f'Fit: zp = {new_zeropoint} color = {new_colorterm} rms = {new_std}')
        return colorparams, cond


    def analyzeImage(self, imageentry, outputdb=None,
                     outputimageRootDir=None, mintexp=60, useaws=False, args = None):
        """
            Do full photometric zeropoint analysis on an image. This is the main entry point

            param image entry: Table row to contain 'filename' and 'frameid'
        """

        # The filename may or may not be the full path to the image
        if len(imageentry['filename']) > 0:
            try:  
                row = imageentry[0]
                filename = str(row['filename'])
                frameid =  int(row['frameid'])
            except Exception as e:
                _logger.warning(f'Error occurred while processing image entry\n {imageentry} {filename} {frameid} \n error was {e}')
                return
        else:
            return
        imageName = os.path.basename(filename)
        _logger.info(f'\n\nImage {filename} {frameid} imageName for DB is {imageName}\n\n')

        # Read banzai star catalog
        try:
            if useaws:
                _logger.debug("Use AWS")
                imageobject = es_aws_imagefinder.download_from_archive(frameid)
            else:
                _logger.info(f"Loading from file system: {filename}")
                imageobject = fits.open(filename)
        except:
            _logger.warning(f"File {filename} could not be accessed: {sys.exc_info()[0]}")
            return 0, 0, 0

        retCatalog = self.crossmatchedCatalogWithFallback(imageobject, mintexp=mintexp, args=args)
        imageobject.close()
        if (retCatalog is None) or (retCatalog['instmag'] is None) or (len(retCatalog['ra']) < 10):
            if retCatalog is None:
                _logger.info(f"No matched catalog was returned for image {imageName}")
                return 0,0,0

            if len(retCatalog['ra']) < 10:
                _logger.info(f"{imageentry}: Catalog returned, but is has less than 10 stars. Ignoring. ")
            return 0,0,0

        # calculate the per star zeropoint

        magZP = retCatalog['refmag'] - retCatalog['instmag']
        refmag = retCatalog['refmag']
        refcol = retCatalog['refcol']

        # First guess
        cleandata = self.reject_outliers(magZP, 3)
        #firstguess_photzp = np.median(cleandata)
        photzpsig = np.std(cleandata)

        # calculate color term
        try:

            newcolorparam, new_cond = self.robustfit(magZP,refcol)
            colorterm = newcolorparam[0]
            photzp = newcolorparam[1]
            color_p = np.poly1d(newcolorparam)
            _logger.debug (f"New zeropoint, color term: {photzp}, {colorterm}")

        except:
            _logger.warning("could not fit a color term. ")
            color_p = None
            colorterm = 0
            photzp = None

        photzp1, extinction = airmassCorrectedZeropoint(photzp, retCatalog['siteid'], retCatalog['instfilter'],
                                                        retCatalog['airmass'])
        if photzp1 is not None:
            _logger.info(f"Zeropoint {photzp:.3f} at airmass {retCatalog['airmass']:.3f}, {photzp1:.3f} at airmass 1 "
                         f"(extinction {extinction:.3f} mag/airmass at {retCatalog['siteid']} in {retCatalog['instfilter']})")


        # if requested, generate all sorts of diagnostic plots
        if (outputimageRootDir is not None) and (os.path.exists(outputimageRootDir)):
            outbasename = os.path.basename(imageName)
            outbasename = re.sub('.fits.fz', '', outbasename)

            airmasslabel = f"observed at airmass {retCatalog['airmass']:.2f}"
            if photzp1 is not None:
                airmasslabel += f", zp(airmass 1) {photzp1:5.2f} ({retCatalog['siteid']} extinction {extinction:.3f} mag/airmass)"

            def markwarning():
                # flag diagnostic plots of calibrations against a relaxed reference catalog selection
                if retCatalog['refwarning'] is not None:
                    plt.figtext(0.5, -0.02, f"WARNING: {retCatalog['refwarning']}", color='red', ha='center', va='top')

            ### Zeropoint plot
            plt.figure()
            plt.plot(refmag[~new_cond], (magZP - color_p(refcol) + photzp)[~new_cond], 'x', color='grey')
            plt.plot(refmag[new_cond], (magZP - color_p(refcol)+photzp)[new_cond], '.', color='red')
            plt.xlim([8, 25])
            plt.ylim([photzp - 0.5, photzp + 0.5])
            plt.axhline(y=photzp, color='r', linestyle='-')
            plt.xlabel("Reference catalog mag")
            plt.ylabel("Reference Mag - Instrumental Mag (%s)" % (retCatalog['instfilter']))
            plt.title("Photometric zeropoint %s %5.2f\n%s, aperture correction %+.3f mag\n%s" % (
                outbasename, photzp, retCatalog['fluxcolumn'], retCatalog['apcor'], airmasslabel), fontsize=10)
            markwarning()
            plt.savefig("%s/%s_%s_zp.png" % (outputimageRootDir, outbasename, retCatalog['instfilter']),
                        bbox_inches='tight')
            plt.close()

            ### Plot Peak value vs absolute mag.
            plt.figure()
            plt.plot(refmag[new_cond], retCatalog['peak'][new_cond], '.', color='black')

            plt.xlim([10, 20])
            plt.ylim([0, retCatalog['saturate']])
            plt.xlabel(f"Reference magnitude {retCatalog['reffilter']}")
            plt.ylabel("Peak above background level [e-] (%s)" % (retCatalog['instfilter']))
            plt.title(f"Peak {outbasename}, texp = {retCatalog['exptime']:6.2f} ")
            #plt.savefig("%s/%s_%s_refmag_peak.png" % (outputimageRootDir, outbasename, retCatalog['instfilter']),
            #            bbox_inches='tight')
            plt.close()

            ### Plot Counts value vs absolute mag.
            plt.figure()
            plt.plot(refmag[new_cond], retCatalog['instflux'][new_cond], '.', color='black')
            plt.gca().ticklabel_format(useOffset=False, style='plain')
            plt.xlim([5, 20])
            #plt.ylim([0, retCatalog['saturate']])
            plt.xlabel(f"Reference magnitude {retCatalog['reffilter']}")
            plt.ylabel("Total counts from object  [e-] (%s)" % (retCatalog['instfilter']))
            plt.title(f"Total Counts {outbasename}, texp = {retCatalog['exptime']:6.2f} ")
            #plt.savefig("%s/%s_%s_refmag_counts.png" % (outputimageRootDir, outbasename, retCatalog['instfilter']),
            #            bbox_inches='tight')
            plt.close()




            ### Color term plot
            plt.figure()
            plt.plot(refcol[~new_cond], magZP[~new_cond] , 'x',  color='grey')
            plt.plot(refcol[new_cond], magZP[new_cond] , '.',  color='red')
            plt.axhline(y=photzp, color='grey', linestyle='-', label=f"zeropoint {photzp:5.2f}")

            if color_p is not None:
                xp = np.linspace(-0.5, 3.5, 10)
                plt.plot(xp, color_p(xp), '--', color='blue', label=f"color term {colorterm:5.3f}" )
                plt.legend()

            plt.xlim([-0.5, 3.5])
            plt.ylim([photzp - 1.75, photzp + 1.75])
            plt.xlabel("(g-i)$_{\\rm{SDSS}}$ Reference")
            plt.ylabel("Reference Mag - Instrumental Mag  %s" % ( retCatalog['instfilter']))
            plt.title(f"Color correction {outbasename}\n{airmasslabel}", fontsize=10)
            markwarning()
            plt.savefig(f"{outputimageRootDir}/{outbasename}_{retCatalog['instfilter']}_color.png", bbox_inches='tight')
            plt.close()

            ### x/y/r variations in photometric zeropoint

            plt.figure ()

            residual = magZP[new_cond] - color_p (refcol[new_cond])
            plt.subplot (3,1,1)
            plt.plot (retCatalog['x'][new_cond], residual,'.')
            plt.ylim([-0.2,0.2])
            plt.ylabel ("\nCCD X")

            plt.title("Residuals of zero point %s " % (outbasename))

            plt.subplot (3,1,2)
            plt.plot (retCatalog['y'][new_cond], residual,'.')
            plt.ylim([-0.2,0.2])
            plt.xlabel ("y coordinate [pixel]")
            plt.ylabel (f'residual in {retCatalog["instfilter"]}[mag]\nCCD-Y')

            plt.subplot (3,1,3)
            plt.plot (np.sqrt (  (retCatalog['x'][new_cond]-1024) **2 + (retCatalog['x'][new_cond]-1024) **2), residual,'.')
            plt.ylim([-0.2,0.2])
            plt.xlabel ("coordinate [pixel]")
            plt.ylabel (f'\nradial')
            markwarning()


            plt.savefig("%s/%s_%s_residuals.png" % (outputimageRootDir, outbasename, retCatalog['instfilter']), bbox_inches='tight')
            plt.close()


        if (outputdb is not None):
            try:
                m = PhotZPMeasurement(name=imageName, dateobs=retCatalog['dateobs'].replace('T', ' '),
                                  site=retCatalog['siteid'], dome=retCatalog['domid'],
                                  telescope=retCatalog['telescope'], camera=retCatalog['instrument'],
                                  filter=retCatalog['instfilter'], airmass=retCatalog['airmass'],
                                  zp=photzp, colorterm=colorterm, zpsig=photzpsig)
                outputdb.addphotzp(m)
            except:
                _logger.exception("Could not save output to database")

        else:
            _logger.warning("Not saving output for image %s " % imageName)

        return photzp, photzpsig, colorterm


def process_imagelist(inputlist: astropy.table.Table, db, args, rewritetoarchivename=True, inputlistIsArchiveID=False):
    """ Invoke the per image processing for a list of files, but check for duplication. """
    # get list of files of interest from OpenSearch
    initialsize = len(inputlist)
    rejects = []
    #_logger.info(f"Input table info: {inputlist.info() } with {len(inputlist)} entries")
    if not args.redo:
        for image in inputlist['filename']:
            if (db is not None) and db.exists(image):
                rejects.append(image)

        for r in rejects:
            pass
            # TODO: find out how to delete table entries that are duplicate
            row = np.where(inputlist['filename'] == r)
            if len(row) > 0:
                row = row[0][0]
                _logger.debug(f"remove duplicate from table: {r} at row {row}")
                inputlist.remove_row(row)

            # inputlist.remove(r)
    _logger.info("Found %d files initially, but cleaned %d already measured images. Starting analysis of %d files" % (
        initialsize, len(rejects), len(inputlist)))

    
    photzpStage = PhotCalib(args.refcat2_url, use_sdss=args.sdss, use_gaia=args.gaia)
    for image in inputlist:
        if rewritetoarchivename:
            fn = lcofilename_to_archivepath(image['filename'], args.rootdir)
        else:
            fn = image['filename']
        image = Table(np.asarray([fn, image['frameid']]), names=['filename', 'frameid'])
        _logger.info(f"processimagelist(): send of to analyze image: {image['filename'][0]} {image['frameid'][0]}")
        try:
            photzpStage.analyzeImage(image, outputdb=db, outputimageRootDir=args.outputimageRootDir,
                                     mintexp=args.mintexp, useaws=args.useaws, args=args)
        except Exception:
            _logger.exception(f"Failed to analyze image {image['filename'][0]}, skipping.")
            plt.close('all')


def lcofilename_to_archivepath(filename, rootpath):
    # _logger.debug ("Finding full apth name for image {} at root {}".format(filename, rootpath))
    m = re.search('^(...).....-(....)-(........)', filename)
    site = m.group(1)
    camera = m.group(2)
    dateobs = m.group(3)

    return "{}/{}/{}/{}/processed/{}".format(rootpath, site, camera, dateobs, filename)


def parseCommandLine():
    """ Read command line parameters
    """

    parser = argparse.ArgumentParser(
        description='Determine photometric zeropoint of banzai-reduced LCO imaging data.')

    parser.add_argument('--log-level', dest='log_level', default='INFO', choices=['DEBUG', 'INFO'],
                        help='Set the log level')
    parser.add_argument('--refcat2-url', dest='refcat2_url', default='http://phot-catalog.lco.gtn/',
                        help='URL of Atlas refcat2 catalog database')
    parser.add_argument("--diagnosticplotsdir", dest='outputimageRootDir', default=None,
                        help='Output directory for diagnostic photometry plots. No plots generated if option is omitted. This is a time consuming task. ')
    parser.add_argument('--photodb', dest='imagedbPrefix', default=f'sqlite:///{os.path.expanduser("~/lcophotzp.db")}',
                        help='Result output directory. .db file is written here')
    parser.add_argument('--imagerootdir', dest='rootdir', default='/archive/engineering',
                        help="LCO archive root directory")
    parser.add_argument('--aperturephot' , nargs=3, type=float, help = "Force aperture phtoemtry with paramters obj aperture radius, inner and outer sky aperture radii")
    parser.add_argument('--fromraw', action='store_true', help="process e00 data from scratch")
    parser.add_argument('--site', dest='site', default=None, help='sites code for camera')
    parser.add_argument('--mintexp', dest='mintexp', default=10, type=float, help='Minimum exposure time to accept')
    parser.add_argument('--redo', action='store_true')
    parser.add_argument('--preview', dest='processstatus', default='processed', action='store_const', const='preview')
    parser.add_argument('--useaws', action='store_true',
                        help="Use LCO archive API to retrieve frame vs direct /archive file mount access")
    parser.add_argument('--filters', default=['up', 'gp','rp','ip','zp', 'zs', 'Y', 'U', 'B', 'V', 'R', 'Rc', 'I'], nargs='+')
    mutex = parser.add_mutually_exclusive_group()
    mutex.add_argument('--date', dest='date', default=[], nargs='+', help='Specific date to process.')
    mutex.add_argument('--lastNdays', type=int)

    cameragroup = parser.add_mutually_exclusive_group()
    cameragroup.add_argument('--camera', dest='camera', default=None, help='specific camera to process. ')
    cameragroup.add_argument('--cameratype', dest='cameratype', default=None, choices=['fs', 'fl', 'fa', 'kb', 'ep', 'sq'],
                             help='camera type to process at selected sites to process. ')
    cameragroup.add_argument('--crawldirectory', default=None, type=str,
                             help="process all reduced image in specific directoy")


    refcatgroup = parser.add_mutually_exclusive_group()
    refcatgroup.add_argument("--sdss", action='store_true', help="Use SDSS photometric catalog for reference")
    refcatgroup.add_argument("--gaia", action='store_true',
                             help="Use Gaia DR3 synthetic photometry catalog (GSPC) for reference")
    args = parser.parse_args()
    setup_logging(level=args.log_level)


    if args.outputimageRootDir is not None:
        args.outputimageRootDir = os.path.expanduser(args.outputimageRootDir)
        _logger.debug("Writing db to directory: %s" % args.outputimageRootDir)

    if args.crawldirectory is not None:
        args.crawldirectory = os.path.expanduser(args.crawldirectory)

    if (args.lastNdays is not None):
        args.date = []
        today = datetime.datetime.utcnow()
        for ii in range(args.lastNdays):
            day = today - datetime.timedelta(days=ii)
            args.date.append(day.strftime("%Y%m%d"))
        args.date = args.date[::-1]
    return args


def photzpmain():
    args = parseCommandLine()

    if args.site is not None:
        sites = [site for site in args.site.split(',')]
    else:
        sites = ('lsc', 'cpt', 'ogg', 'coj', 'tfn', 'elp')

    _logger.debug(f'DATES: {args.date}')
    for date in args.date:
        _logger.info(f"Processing DAY-OBS {date}")
        if args.cameratype is not None:
            # crawl by camera type
            cameratypes = [x for x in args.cameratype.split(',')]
            for site in sites:
                for cameratype in cameratypes:
                    inputlist = es_aws_imagefinder.get_frames_for_photometry(date, site, cameratype=cameratype,
                                                                             mintexp=args.mintexp, filterlist=args.filters)
                    if inputlist is None:
                        _logger.info(f"None list returned for date {date}. Nothing to do here.")
                        continue
                    imagedb = photdbinterface(args.imagedbPrefix)
                    _logger.info(f"Processing image list N={len(inputlist)} for type {cameratype} at site  {site} for date {date}")
                    process_imagelist(inputlist, imagedb, args)
                    if imagedb is not None:
                        imagedb.close()

        elif args.camera is not None:
            # crawl for a specific camera
            inputlist = es_aws_imagefinder.get_frames_for_photometry(date, site=None, camera=args.camera,
                                                                     mintexp=args.mintexp,filterlist=args.filters)
            if inputlist is None:
                _logger.info(f"None list returned for date {date}. Nothing to do here.")
                continue
            _logger.info(
                f"Processing image list N={len(inputlist)} for camera {args.camera} at for date {date}")
            imagedb = photdbinterface(args.imagedbPrefix)
            process_imagelist(inputlist, imagedb, args)
            if imagedb is not None:
                imagedb.close()



        else:
            print("Need to specify either a camera, or a camera type.")
    if args.crawldirectory is not None:
        # Crawl files in a local directory
        print(f"Not tested {args.crawldirectory}")

        redlevel = "91" if not args.fromraw else "00"
        inputlist = glob.glob(f"{args.crawldirectory}/*[es]{redlevel}.fits.fz")
        namelist = np.asarray( [x for x in inputlist], dtype=str)
        idlist = np.asarray( [-1 for x in inputlist], dtype=int)
        inputlist = Table([namelist, idlist], names=['filename', 'frameid'])
        imagedb = photdbinterface("sqlite:///%s/%s" % (args.crawldirectory, 'imagezp.db'))
        process_imagelist(inputlist, imagedb, args, rewritetoarchivename=False)
        if imagedb is not None:
            imagedb.close()

    sys.exit(0)


if __name__ == '__main__':
    assert sys.version_info >= (3, 5)
    photzpmain()
