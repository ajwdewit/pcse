# -*- coding: utf-8 -*-
import unittest
from datetime import date, timedelta
from unittest import mock

from ..base.weather import WeatherDataProvider
from ..input.openmeteo import OpenMeteoWeatherDataProvider
from ..util import wind10to2


class EnsembleWeatherDataProvider(WeatherDataProvider):
    supports_ensembles = True


class TestWeatherDataProvider(unittest.TestCase):
    def setUp(self):
        self.provider = EnsembleWeatherDataProvider()
        self.start = date(2000, 1, 1)

    def add_ensemble_day(self, day):
        for member_id in range(3):
            self.provider.store[(day, member_id)] = object()

    def test_ensemble_members_do_not_count_as_separate_days(self):
        for offset in range(3):
            self.add_ensemble_day(self.start + timedelta(days=offset))

        self.assertEqual(self.provider.missing, 0)

    def test_missing_count_uses_unique_days_when_ensemble_day_is_absent(self):
        self.add_ensemble_day(self.start)
        self.add_ensemble_day(self.start + timedelta(days=2))

        self.assertEqual(self.provider.missing, 1)


def fake_openmeteo_get(url, params, timeout):
    """Mimics the OpenMeteo API for one day with a constant wind of 3 m/s at 10 m.

    Like the real API, wind speed is in km/h unless another unit is requested.
    """
    wind = 3.0 if params.get("wind_speed_unit") == "ms" else 3.0 * 3.6
    response = mock.Mock(status_code=200)
    response.json.return_value = {
        "elevation": 9.0,
        "daily": {"time": ["2024-05-15"],
                  "temperature_2m_max": [22.0],
                  "temperature_2m_min": [12.0],
                  "precipitation_sum": [0.0],
                  "shortwave_radiation_sum": [20.0]},
        "hourly": {"time": ["2024-05-15T%02i:00" % hour for hour in range(24)],
                   "wind_speed_10m": [wind] * 24,
                   "temperature_2m": [17.0] * 24,
                   "dewpoint_2m": [10.0] * 24}
    }
    return response


class TestOpenMeteoWeatherDataProvider(unittest.TestCase):

    @mock.patch.object(OpenMeteoWeatherDataProvider, "_dump")
    @mock.patch("pcse.input.openmeteo.requests.get", side_effect=fake_openmeteo_get)
    def test_wind_speed_is_in_meters_per_second(self, mock_get, mock_dump):
        provider = OpenMeteoWeatherDataProvider(51.98, 5.65, force_update=True)
        wdc = provider(date(2024, 5, 15))

        self.assertAlmostEqual(wdc.WIND, wind10to2(3.0))


def suite():
    suite = unittest.TestSuite()
    for case in (TestWeatherDataProvider, TestOpenMeteoWeatherDataProvider):
        suite.addTest(unittest.defaultTestLoader.loadTestsFromTestCase(case))
    return suite


if __name__ == '__main__':
    unittest.TextTestRunner(verbosity=2).run(suite())
