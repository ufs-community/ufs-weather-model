from unittest.mock import Mock, patch
import pytest
from scripts.LogManager import LogManager
from scripts.get_data import get_data


@pytest.mark.parametrize(
   ("test_stats_path", "method"),
   [
      ("cache-dir", "update_log_manager_w_cached_data"),
      (None, "collect_historical_log_data"),
      ("", "collect_historical_log_data"),
   ],
)
def test_get_data_selects_historical_data_path(monkeypatch,test_stats_path, method):
   """Verify that with TEST_STATS="cache-dir", get_data() calls update_log_manager_w_cached_data(), and
      With TEST_STATS unset, get_data() calls collect_historical_log_data().

   Args:
      monkeypatch: Pytest fixture used to set and remove environment variables.
      test_stats_path (str | None): Value to set for TEST_STATS, or None or '' to unset it.
      method (str): Expected LogManager method name to be called.
   """

   if test_stats_path is None:
      monkeypatch.delenv("TEST_STATS", raising=False) # don't raise an error if TEST_STATS doesn't already exist
   else:
      monkeypatch.setenv("TEST_STATS", test_stats_path)

   manager = Mock(spec_set=LogManager)
   # Replace LogManager creation in get_data with mock manager
   with patch("scripts.get_data.LogManager", return_value=manager) as make_manager:
      result = get_data()

   assert result == 0

   make_manager.assert_called_once_with()
   getattr(manager, method).assert_called_once_with()

   uncalled_method = (
      "collect_historical_log_data"
      if method == "update_log_manager_w_cached_data"
      else "update_log_manager_w_cached_data"
   )
   getattr(manager, uncalled_method).assert_not_called()
   manager.manage_data.assert_called_once_with()
   manager.save_pr_data.assert_called_once_with()
