from unittest.mock import Mock, call, patch

import pytest

from scripts.HistoricalLogManager import HistoricalLogManager
from scripts.set_historical_log_stats import main

def test_main_collects_and_saves_historical_data():
   """Verify historical data is collected before it is saved.

   Returns:
      None.
   """
   manager = Mock(spec_set=HistoricalLogManager)
   with patch("scripts.set_historical_log_stats.HistoricalLogManager", return_value=manager):
      result = main()

   assert result == 0
   assert manager.mock_calls == [call.manage_data(), call.save_data()]

@pytest.mark.parametrize("failing_method", ["manage_data", "save_data"])
def test_main_propagates_manager_errors(failing_method):
   """Verify collection and save errors propagate without reporting success.

   Args:
      failing_method (str): Manager method that raises an error.

   Returns:
      None.
   """
   manager = Mock(spec_set=HistoricalLogManager)
   error = RuntimeError(f"{failing_method} failed")
   getattr(manager, failing_method).side_effect = error

   with patch("scripts.set_historical_log_stats.HistoricalLogManager", return_value=manager):
      with pytest.raises(RuntimeError) as raised:
         main()

   assert raised.value is error
   if failing_method == "manage_data":
      manager.save_data.assert_not_called()
   else:
      manager.manage_data.assert_called_once_with()
