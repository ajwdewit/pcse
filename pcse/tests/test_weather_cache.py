# -*- coding: utf-8 -*-
# Copyright (c) 2004-2024 Wageningen Environmental Research, Wageningen-UR
"""Tests for the cache-key logic of the weather providers.

The tests for the online providers exercise ``_get_cache_filename`` in
isolation, without performing any network request, by building bare provider
instances with ``object.__new__``. They guard against coordinate binning bugs
where two distinct locations on opposite sides of the equator or prime meridian
would collide onto the same cache key.

The tests for the CSV and Excel providers read two files that have the same name
but are located in different folders.
"""
import datetime as dt
import os
import tempfile
import unittest
from unittest import mock

import openpyxl

makeSuite = unittest.defaultTestLoader.loadTestsFromTestCase

from ..input.nasapower import NASAPowerWeatherDataProvider
from ..input.openmeteo import OpenMeteoWeatherDataProvider
from ..input.csvweatherdataprovider import CSVWeatherDataProvider
from ..input.excelweatherdataprovider import ExcelWeatherDataProvider
from ..settings import settings


class _CacheKeyTestMixin:
    """Shared assertions for provider cache-key binning.

    Subclasses must set ``provider_cls`` and implement ``make_filename``.
    """
    provider_cls = None

    def make_filename(self, lat, lon):
        """Return the cache filename for (lat, lon) without any network access."""
        # Build a bare instance so __init__ (which triggers a network request)
        # is never called; _get_cache_filename only reads a few attributes.
        obj = object.__new__(self.provider_cls)
        obj.model = "best_match"  # only used by the OpenMeteo provider
        return os.path.basename(obj._get_cache_filename(lat, lon))

    def test_no_cross_equator_collision(self):
        """Points just north and south of the equator must not share a cache key."""
        north = self.make_filename(0.05, 10.0)
        south = self.make_filename(-0.05, 10.0)
        self.assertNotEqual(north, south)

    def test_no_cross_meridian_collision(self):
        """Points just east and west of the prime meridian must not collide."""
        east = self.make_filename(52.0, 0.07)
        west = self.make_filename(52.0, -0.07)
        self.assertNotEqual(east, west)

    def test_uniform_binning_width(self):
        """The grid cell straddling zero must be 0.1 deg wide, like every other cell.

        With truncation toward zero the interval (-0.1, 0.1) collapses onto a
        single bin (double width). With flooring, -0.05 and 0.05 fall in
        adjacent, distinct bins.
        """
        below = self.make_filename(-0.05, 10.0)
        above = self.make_filename(0.05, 10.0)
        self.assertNotEqual(below, above)

    def test_same_cell_shares_key(self):
        """Two points inside the same 0.1 deg cell must share a cache key."""
        a = self.make_filename(52.51, 5.61)
        b = self.make_filename(52.59, 5.69)
        self.assertEqual(a, b)

    def test_northern_hemisphere_key_unchanged(self):
        """Positive coordinates keep their historical (int == floor) cache key."""
        fname = self.make_filename(52.56, 5.65)
        self.assertIn("LAT00525", fname)
        self.assertIn("LON00056", fname)


class Test_NASAPowerCacheKey(_CacheKeyTestMixin, unittest.TestCase):
    provider_cls = NASAPowerWeatherDataProvider


class Test_OpenMeteoCacheKey(_CacheKeyTestMixin, unittest.TestCase):
    provider_cls = OpenMeteoWeatherDataProvider


class _FileCacheTestMixin:
    """Shared tests for the providers that read a file and cache its contents.

    Subclasses must set ``provider_cls`` and ``fname`` and implement ``write_file``.
    """
    provider_cls = None
    fname = None

    def setUp(self):
        tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(tmpdir.cleanup)
        cache_dir = os.path.join(tmpdir.name, "cache")
        os.mkdir(cache_dir)
        patcher = mock.patch.object(settings, "METEO_CACHE_DIR", cache_dir)
        patcher.start()
        self.addCleanup(patcher.stop)

        self.files = {}
        for latitude in (52.0, 37.0):
            folder = os.path.join(tmpdir.name, "site_%i" % latitude)
            os.mkdir(folder)
            fname = os.path.join(folder, self.fname)
            self.write_file(fname, latitude)
            # Make the file older than any cache file written during the test
            os.utime(fname, (1.0e9, 1.0e9))
            self.files[latitude] = fname

    def test_same_name_in_different_folders(self):
        """Each file must return its own data, also when it is read from the cache."""
        for _ in range(2):
            for latitude, fname in self.files.items():
                self.assertEqual(self.provider_cls(fname).latitude, latitude)

    def test_cache_is_used_for_same_file(self):
        """Reading a file again must find the cache file that was written before."""
        fname = self.files[52.0]
        provider = self.provider_cls(fname)
        self.assertIsNotNone(provider._find_cache_file(fname))


class Test_CSVCacheKey(_FileCacheTestMixin, unittest.TestCase):
    provider_cls = CSVWeatherDataProvider
    fname = "weather.csv"

    def write_file(self, fname, latitude):
        with open(fname, "w") as fp:
            fp.write(
                "## Site Characteristics\n"
                "Country = 'x'; Station = 'x'; Description = 'x'; Source = 'x'; Contact = 'x'\n"
                "Longitude = 5.0; Latitude = %f; Elevation = 7; AngstromA = 0.18; "
                "AngstromB = 0.55; HasSunshine = False\n"
                "## Daily weather observations (missing values are NaN)\n"
                "DAY,IRRAD,TMIN,TMAX,VAP,WIND,RAIN,SNOWDEPTH\n"
                "20040601,20000,10,20,1.2,2.0,0,NaN\n" % latitude)


class Test_ExcelCacheKey(_FileCacheTestMixin, unittest.TestCase):
    provider_cls = ExcelWeatherDataProvider
    fname = "weather.xlsx"

    def write_file(self, fname, latitude):
        book = openpyxl.Workbook()
        sheet = book.active
        sheet["B7"] = -999
        rows = {9: [5.0, latitude, 7, 0.18, 0.55, False],
                11: ["DAY", "IRRAD", "TMIN", "TMAX", "VAP", "WIND", "RAIN", "SNOWDEPTH"],
                13: [dt.datetime(2004, 6, 1), 20000, 10, 20, 1.2, 2.0, 0, -999],
                14: [dt.datetime(2004, 6, 2), 20000, 10, 20, 1.2, 2.0, 0, -999]}
        for row, values in rows.items():
            for column, value in enumerate(values, start=1):
                sheet.cell(row=row, column=column, value=value)
        book.save(fname)


def suite():
    """This defines all the tests of a module"""
    suite = unittest.TestSuite()
    suite.addTest(makeSuite(Test_NASAPowerCacheKey))
    suite.addTest(makeSuite(Test_OpenMeteoCacheKey))
    suite.addTest(makeSuite(Test_CSVCacheKey))
    suite.addTest(makeSuite(Test_ExcelCacheKey))
    return suite


if __name__ == '__main__':
    unittest.TextTestRunner(verbosity=2).run(suite())
