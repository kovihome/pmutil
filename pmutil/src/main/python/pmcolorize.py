#!/usr/bin/env python3
#
# PmUtils/pmcolorize
#
"""
Created on Feb 22, 2020

@author: kovi
"""
from getopt import getopt, GetoptError
from os import remove
from os.path import abspath, basename, exists, isdir, join
from sys import argv

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw
from astropy.io import fits
from astropy.stats import SigmaClip
from astropy.visualization import make_lupton_rgb
from matplotlib.image import imsave
from photutils.background import Background2D, MedianBackground
from skimage import exposure

import img_scale
import pmconventions as pmc
import pmbase as pm


class Colorize:
    opt = {}  # command line options

    scaleMethods = ['auto', 'linear', 'sqrt', 'log', 'asinh', 'hist']

    wcs = None

    SKY_SIGMA = 3.0
    SKY_CONVERGENCE = 0.01
    SCALE_RANGE = 256.0
    SCALE_METHOD = 'linear'
    WHITE_BALANCE_DEFAULTS = {'Ri': 1.8, 'Gi': 1.0, 'Bi': 1.5}

    role2color = {
        'V': 'crimson',
        'C': 'gold',
        'F': 'grey',
        'D': 'lightskyblue',
        'P': 'grey',
        'T': 'forestgreen',
        'M': 'sandybrown'
    }

    def __init__(self, opt:dict[str, str | float | int | None]):
        self.opt = opt
        if 'scaleMethod' in self.opt:
            self.SCALE_METHOD = self.opt['scaleMethod']

    @staticmethod
    def doSubtractBackground(rgb:list[np.ndarray]) -> None:
        sigma_clip = SigmaClip(sigma=3.0)
        bkg_estimator = MedianBackground()
        for j in range(3):
            bkg = Background2D(rgb[j], (50, 50), filter_size=(3, 3), sigma_clip=sigma_clip, bkg_estimator=bkg_estimator)
            # bkg = Background2D(rgb[j], (100, 100), filter_size = (5, 5), sigma_clip = sigma_clip, bkg_estimator = bkg_estimator)
            # print("Bkg median: %7.4f, RMS median: %7.4f" % (bkg.background_median, bkg.background_rms_median))
            rgb[j] -= bkg.background

    #            plt.imshow(bkg.background, origin='lower', cmap='Greys_r')
    #            plt.show()

    @staticmethod
    def doHistScaling(img:np.ndarray) -> np.ndarray:
        # Contrast stretching
        p2, p98 = np.percentile(img, (2, 98))
        img_rescale = exposure.rescale_intensity(img, in_range=(p2, p98))
        return img_rescale

        # Equalization
        # return exposure.equalize_hist(img)

        # Adaptive Equalization
        # return exposure.equalize_adapthist(img, clip_limit=0.03)

    @staticmethod
    def doAutoScaling(rgb):
        channels = []
        for channel in rgb:
            finite = np.isfinite(channel)
            if not np.any(finite):
                raise ValueError("Cannot automatically scale an image channel with no finite pixels")

            sky = np.ma.median(SigmaClip(sigma=3.0, maxiters=5)(channel[finite]))
            channels.append(np.where(finite, np.maximum(channel - float(sky), 0.0), 0.0))

        intensity = (channels[0] + channels[1] + channels[2]) / 3.0
        positive_intensity = intensity[intensity > 0]
        if positive_intensity.size == 0:
            return np.zeros((*intensity.shape, 3), dtype=float)

        stretch = np.percentile(positive_intensity, 99.5)
        if not np.isfinite(stretch) or stretch <= 0:
            return np.zeros((*intensity.shape, 3), dtype=float)

        # A shared Lupton stretch preserves channel balance while suppressing sky residuals.
        return make_lupton_rgb(*channels, stretch=stretch, Q=8.0).astype(float) / 255.0

    def doScaling(self, img, rgb:list[np.ndarray]):
        if self.SCALE_METHOD == 'auto':
            img[:, :, :] = self.doAutoScaling(rgb)
            return

        for j in range(3):
            smin, it = img_scale.sky_mean_sig_clip(rgb[j], self.SKY_SIGMA, self.SKY_CONVERGENCE)
            #            pxmax = max(rgb[j].flatten())

            smax = int(self.SCALE_RANGE / self.opt['scaling'] + smin)
            smin = max(smin, 0)

            p2, p98 = np.percentile(rgb[j], (2, 98))

            print(f"Scaling sky mean min={smin}, max={smax}, percentile min={p2}, max={p98}")

            #            hist, bin_edges = np.histogram(rgb[j], bins=256, range=(p2, p98))

            # configure and draw the histogram figure
            #            plt.figure()
            #            plt.title("Grayscale Histogram")
            #            plt.xlabel("grayscale value")
            #            plt.ylabel("pixel count")
            #            plt.xlim([0.0, 1.0])  # <- named arguments do not work here

            #            plt.plot(hist)  # <- or here
            #            plt.show()

            if self.SCALE_METHOD == 'linear':
                img[:, :, j] = img_scale.linear(rgb[j], scale_min=smin, scale_max=smax)
            elif self.SCALE_METHOD == 'sqrt':
                img[:, :, j] = img_scale.sqrt(rgb[j], scale_min=smin, scale_max=smax)
            elif self.SCALE_METHOD == 'log':
                img[:, :, j] = img_scale.log(rgb[j], scale_min=smin, scale_max=smax)
            elif self.SCALE_METHOD == 'asinh':
                img[:, :, j] = img_scale.asinh(rgb[j], scale_min=smin, scale_max=smax)
            elif self.SCALE_METHOD == 'hist':
                img[:, :, j] = self.doHistScaling(rgb[j])

    def calcXY(self, rc, raName:str, decName:str):
        bf = self.opt['baseFolder'].rstrip('/')

        # 1. convert refCat to fits format
        refFitsFile = bf + '/ref.cat.fits'
        rc.write(refFitsFile, overwrite=True)

        # 2. calculate ref objects' frame xy points
        pmCatFileBase = bf + '/' + pm.setup['PHOT_FOLDER_NAME'] + '/Combined-Gi'
        wcsFile = pmCatFileBase + '.wcs'
        axyFile = pmCatFileBase + '.ref.axy'
        if not exists(wcsFile):
            return None

        pm.invoke(
                f"wcs-rd2xy -w {wcsFile} -i {refFitsFile} -o {axyFile} -R {raName} -D {decName}")  # -f option need argument

        remove(refFitsFile)

        # 3. merge frame xy point to refCat
        tlen = len(rc)
        rc['X'] = [0.0] * tlen
        rc['Y'] = [0.0] * tlen

        f = fits.open(axyFile)
        d = f[1].data

        for j in range(tlen):
            x, y = d[j]
            rc[j]['X'] = x
            rc[j]['Y'] = y

        return rc

    def plotStars(self, imgFileName:str):
        # TODO: plot photometry result stars (p option)
        # TODO: plot transient result stars and moving objects (t and m options)

        annImgFileName = imgFileName.replace('.jpg', '-ann.jpg')
        print(f"Create annotated image {annImgFileName}")

        # load refcat file
        rc = pmc.loadRefcat(self.opt['baseFolder'])
        if rc is None:
            pm.printError(f"No ref.cat in the folder {self.opt['baseFolder']} ; use ppl-refcat first.")
            return

        # convert world coords to pixel coords
        rcxy = self.calcXY(rc, 'RA_DEG', 'DEC_DEG')
        if rcxy is None:
            pm.printError(f'No .wcs file in the photometry folder ; use ppl-photometry first.')
            return

        # open original image
        image = Image.open(imgFileName)
        draw = ImageDraw.Draw(image)

        # for all objects:
        for j in range(len(rcxy)):
            c = rcxy[j]
            if c['ROLE'] in self.opt['plot']:
                x = c['X']
                y = c['Y']
                r = 15
                color = self.role2color[c['ROLE']]
                draw.ellipse((x - r, y - r, x + r, y + r), outline=color, width=1)

        # save annotated image
        image.convert(mode='RGB').save(annImgFileName)

    def saveImage(self, img, imgFileName:str) -> None:
        imsave(imgFileName, img)
        if self.opt['color'] == 'all':
            pm.printInfo(f"Color image {imgFileName} created.")
        else:
            pm.printInfo(f"Monochrome {self.opt['color']} image {imgFileName} created.")

    def createImage(self, baseFolder:str, subFolder:str, ext:str, colors:list[str]) -> None:
        # TODO: before addition, images should be reregistered with Gi as reference, for more exact alignment

        rgb = []

        folderName = basename(abspath(baseFolder))
        imgFileName = join(baseFolder, f"{folderName}.jpg")

        for c in colors:
            fitsFileName = f"{baseFolder}/{subFolder}/Combined-{c}.{ext}"
            print(f"{c} color source image: {fitsFileName}")
            if not exists(fitsFileName):
                pm.printError(f"image file {fitsFileName} not exists.")
                return
            with fits.open(fitsFileName) as hdu:
                weight = float(hdu[0].header.get('WB', self.WHITE_BALANCE_DEFAULTS[c]))
                rgb.append(np.asarray(hdu[0].data, dtype=float) * weight)

        img = np.zeros((rgb[1].shape[0], rgb[1].shape[1], 3), dtype=float)

        # TODO: with log method, save is failed: Floating point image RGB values must be in the 0..1 range.
        # need some normalization

        try:
            self.doSubtractBackground(rgb)
            self.doScaling(img, rgb)
            # plt.imshow(img)
            self.saveImage(img, imgFileName)
        except ValueError as e:
            pm.printError("creating color image with %s scaling method is failed: %s" % (self.SCALE_METHOD, str(e)))
            if self.SCALE_METHOD != 'linear':
                self.SCALE_METHOD = 'linear'
                try:
                    self.doScaling(img, rgb)
                    self.saveImage(img, imgFileName)
                except ValueError as ex:
                    pm.printError("creating color image with alternative %s scaling mathod is failed: %s" % (
                        self.SCALE_METHOD, str(ex)))
                    return

        if self.opt['plot'] is not None:
            self.plotStars(imgFileName)

    @staticmethod
    def areCombinedImagesExists(folder:str, ext:str, colors: list[str]) -> bool:
        for color in colors:
            if not exists(f"{folder}/Combined-{color}.{ext}"):
                return False
        return True

    def execute(self):
        pmFolder = pm.setup['PHOT_FOLDER_NAME']
        seqFolder = pm.setup['SEQ_FOLDER_NAME']

        baseFolderPattern = self.opt['baseFolder']
        print(f'baseFolderPattern: {baseFolderPattern}')

        baseFolders = pmc.findBaseFolders(baseFolderPattern)
        print(f'baseFolders: {baseFolders}')

        colors = ['Ri', 'Gi', 'Bi']
        if self.opt['color'] != 'all':
            colors = [self.opt['color']] * 3
        print(f'colors: {colors}')

        for folder in baseFolders:
            if isdir(folder + '/' + pmFolder) and self.areCombinedImagesExists(folder + '/' + pmFolder, 'ast.fits', colors):
                self.createImage(folder, pmFolder, 'ast.fits', colors)
            elif isdir(folder + '/' + seqFolder) and self.areCombinedImagesExists(folder + '/' + seqFolder, 'fits', colors):
                self.createImage(folder, seqFolder, 'fits', colors)
            else:
                pm.printError(f"No combined FITS images exist in folders {pmFolder} or {seqFolder}")


class MainApp:
    # TODO: wb should be command line option somehow
    opt = {
        'scaleMethod': 'linear',
        'scaling': 1.0,
        'color': 'all',
        'baseFolder': None,
        'plot': None,
    }

    def __init__(self, argv):
        self.argv = argv

    @staticmethod
    def printTitle():
        print()
        print(pm.BGreen + f"ppl-colorize, version {pmc.PMUTIL_VERSION}" + pm.Color_Off)
        print(pm.Blue + "Make color jpeg image from calibrated FITS images." + pm.Color_Off)
        print()

    @staticmethod
    def usage():
        print("Usage: ppl-colorize [OPTIONS]... [BASE_FOLDER]")
        print()
        print("Mandatory arguments to long options are mandatory for short options too.")
        print("  -m,  --method arg   scaling method, available values are: auto, linear, sqrt, log, asinh, hist")
        print("  -c,  --color arg    use selected color for all channel ; it results monochrome image")
        print("       --scale value  scaling constant")
        print("       --plot arg     plot objects on image ; v - variables, c - comp stars, t - tranzients, f - field stars")
        print("  -h,  --help         print this page")
        print()

    def processCommands(self):
        try:
            optlist, args = getopt(self.argv[1:], "c:m:h", ['color=', 'method=', 'scale=', 'plot=', 'help'])
        except GetoptError:
            pm.printError('Invalid command line options')
            return

        for o, a in optlist:
            if a[:1] == ':':
                a = a[1:]
            if o == '-m' or o == '--method':
                if a not in Colorize.scaleMethods:
                    pm.printError(f"Invalid scaling method value: {a}")
                self.opt['scaleMethod'] = a
            elif o == '--scale':
                self.opt['scaling'] = float(a)
            elif o == '-c' or o == '--color':
                if a in ['Gi', 'Bi', 'Ri', 'all']:
                    self.opt['color'] = a
                else:
                    print(f"Invalid color code {a}. Available color codes are: Gi, Bi, Ri")
            elif o == '--plot':
                self.opt['plot'] = a.upper()
            elif o == '-h' or o == '--help':
                self.usage()
                exit(0)

        if len(args) > 0:
            if args[0].endswith('/'):
                self.opt['baseFolder'] = args[0][:-1]
            else:
                self.opt['baseFolder'] = args[0] 
        else:    
            self.opt['baseFolder'] = "./"

        print("scaling method: %s" % (self.opt['scaleMethod']))

    def run(self):
        self.printTitle()
        self.processCommands()

        col = Colorize(self.opt)
        col.execute()


# main program


if __name__ == '__main__':
    app = MainApp(argv)
    app.run()

# end main.
