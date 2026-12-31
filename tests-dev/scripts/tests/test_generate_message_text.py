import pytest
import re
from datetime import datetime, timedelta
from mdutils.mdutils import MdUtils
from scripts.generate_message_text import *

############
# FIXTURES
############

@pytest.fixture
def message_content():
   """Return sample PR-message bodies for the four warning-status scenarios.

   Returns:
      dict[str, str]: Message text keyed by scenario name (neither, both, runtime,
      or memory warning).
   """

   messages = {
      "no_hi_rt_mem": "",
      "hi_rt_mem": "For the past three PRs, RUNTIME has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         "  * control_c384gdas_intel: gaeac6\n  * cpld_debug_sfs_intel: hercules, orion\n\n  * regional_debug_intel: ursa" + \
         "\n\nFor the past three PRs, MEMORY has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         "  * cpld_control_p8_lnd_intel: wcoss2\n  * datm_cdeps_lnd_gswp3_intel: ursa, hercules",
      "hi_rt": "For the past three PRs, RUNTIME has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         "  * control_c384gdas_intel: gaeac6\n  * cpld_debug_sfs_intel: hercules, orion\n\n  * regional_debug_intel: ursa",
      "hi_mem": "For the past three PRs, MEMORY has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         "  * cpld_control_p8_lnd_intel: wcoss2\n  * datm_cdeps_lnd_gswp3_intel: ursa, hercules",
   }

   return messages

@pytest.fixture
def expected_messages():
   """Return expected markdown strings for each sample warning scenario.

   Returns:
      dict[str, str]: Full expected markdown strings keyed by scenario name, including
      a timestamp placeholder/value for comparison.
   """

   messages = {
      "no_hi_rt_mem": f"\n\n\n### ✅ Test Suite Performance\n\nNo tests with repeatedly high runtime or memory.\n\nUpdated for commit 369cead9 on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC.",
      "hi_rt_mem": "\n\n\n### ⚠️ Test Suite Performance Threshold Exceeded\n\n" + \
         "For the past three PRs, RUNTIME has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         "  * control_c384gdas_intel: gaeac6\n  * cpld_debug_sfs_intel: hercules, orion\n\n  * regional_debug_intel: ursa" + \
         "\n\nFor the past three PRs, MEMORY has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         f"  * cpld_control_p8_lnd_intel: wcoss2\n  * datm_cdeps_lnd_gswp3_intel: ursa, hercules\n\n@gspetro-NOAA\n\nUpdated for commit 369cead9 on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC.",
      "hi_rt": "\n\n\n### ⚠️ Test Suite Performance Threshold Exceeded\n\n" + \
         "For the past three PRs, RUNTIME has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         f"  * control_c384gdas_intel: gaeac6\n  * cpld_debug_sfs_intel: hercules, orion\n\n  * regional_debug_intel: ursa\n\n@gspetro-NOAA\n\nUpdated for commit 369cead9 on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC.",
      "hi_mem": "\n\n\n### ⚠️ Test Suite Performance Threshold Exceeded\n\n" + \
         "For the past three PRs, MEMORY has been greater than two standard deviations above the mean for the following tests: \n\n" + \
         f"  * cpld_control_p8_lnd_intel: wcoss2\n  * datm_cdeps_lnd_gswp3_intel: ursa, hercules\n\n@gspetro-NOAA\n\nUpdated for commit 369cead9 on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC.",
   }

   return messages

@pytest.fixture
def message_results():
   """Return expected machine-specific results data organized by category and test.

   Returns:
      dict[str, dict[str, dict[str, str]]]: ``{category: {test_name:
      {machine: status, "Passing": percentage}}}``; ``"Passing"`` is included
      where the sample result data has a pass-rate column.
   """

   message_results = {"runtime": 
            {
                     "cpld_control_p8_mixedmode_intel": {"hercules": "\u2705", "orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "66.7%",},
                     "cpld_control_gefs_intel": {"hercules": "\u2705", "orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_restart_gefs_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_dcp_gefs_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_control_gfsv17_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_control_gfsv17_iau_intel": {"hercules": "\u26a0\ufe0f","orion": "\u2705","ursa": "\u2705","Passing": "66.7%",},
                     "cpld_restart_gfsv17_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_restart_gfsv17_iau_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "66.7%",},
                     "cpld_mpi_gfsv17_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_control_sfs_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "66.7%",},
                     "cpld_debug_gfsv17_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_control_p8_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u274c","Passing": "66.7%",},
                     "cpld_control_p8.v2.sfc_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "66.7%",},
                     "cpld_restart_p8_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_control_qr_p8_intel": {"hercules": "\u26a0\ufe0f","orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "33.3%",},
                     "cpld_restart_qr_p8_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_2threads_p8_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "66.7%",},
                     "cpld_decomp_p8_intel": {"hercules": "\u26a0\ufe0f","orion": "\u2705","ursa": "\u26a0\ufe0f","Passing": "33.3%",},
                     "cpld_mpi_p8_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705","Passing": "100.0%",},
                     "cpld_control_gfsv17_intelllvm": {"ursa": "\u2705","Passing": "100.0%",}
            },
            "memory": {
                     "cpld_control_p8_mixedmode_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_control_gefs_intel": {"hercules": "\u2705","orion": "\u2705","ursa": "\u2705",},
                     "cpld_restart_gefs_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_dcp_gefs_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_control_gfsv17_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_control_gfsv17_iau_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_restart_gfsv17_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_restart_gfsv17_iau_intel": {"orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_control_noaero_p8_agrid_intel": {"hercules": "\u2705",},
                     "cpld_mpi_gfsv17_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_control_sfs_intel": {"orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_debug_gfsv17_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_control_p8_intel": {"orion": "\u2705","ursa": "\u274c",},
                     "cpld_control_p8.v2.sfc_intel": {"orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_restart_p8_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_control_qr_p8_intel": {"orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_restart_qr_p8_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_2threads_p8_intel": {"orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_decomp_p8_intel": {"orion": "\u2705","ursa": "\u26a0\ufe0f",},
                     "cpld_mpi_p8_intel": {"orion": "\u2705","ursa": "\u2705",},
                     "cpld_control_gfsv17_intelllvm": {"ursa": "\u2705",},
                     "control_c48_intel": {"hercules": "\u2705",},
                     "control_p8_intel": {"hercules": "\u2705",},
                     "control_restart_p8_intel": {"hercules": "\u2705",},
                     "hrrr_control_intel": {"hercules": "\u2705",},
                     "atmaero_control_p8_intel": {"hercules": "\u2705",},
                     "regional_atmaq_intel": {"hercules": "\u2705",},
                     "hafs_regional_docn_intel": {"hercules": "\u2705",},
                     "datm_cdeps_control_cfsr_intel": {"hercules": "\u2705",},
                     "control_c48_gnu": {"hercules": "\u2705",},
                     "control_p8_gnu": {"hercules": "\u2705",},
                     "control_debug_p8_gnu": {"hercules": "\u2705",},
                     "hrrr_control_gnu": {"hercules": "\u26a0\ufe0f",},
                     "datm_cdeps_control_cfsr_gnu": {"hercules": "\u2705",},
                  },
         }
   return message_results


#########
# TESTS
#########

def test_init_MessageManager(set_env_vars):
   """Verify message and status containers are initialized for both categories.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
   """

   set_env_vars
   message_manager = MessageManager()

   assert list(message_manager.contents.keys()) == ["runtime", "memory"]
   assert list(message_manager.results.keys()) == ["runtime", "memory"]
   assert message_manager.message_content == ""

def test_get_test_names(set_env_vars,sample_runtime_results_complete,sample_memory_results,message_results):
   """Verify each category's test names are gathered from machine result mappings.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      sample_runtime_results_complete (dict): Runtime result statuses by machine.
      sample_memory_results (dict): Memory result statuses by machine.
      message_results (dict): Expected per-category results keyed by test name.
   """

   set_env_vars
   manager = MessageManager()
   manager.contents["runtime"].update(sample_runtime_results_complete)
   manager.contents["memory"].update(sample_memory_results)

   for category in manager.categories:

      actual_test_names = manager.get_test_names(manager.contents[category])
      expected_test_names = message_results[category].keys()
      assert actual_test_names == expected_test_names

def test_organize_data_by_test(set_env_vars,sample_runtime_results_complete,sample_memory_results,message_results):
   """Verify that machine-keyed status results are transposed to test-keyed status results.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      sample_runtime_results_complete (dict): Runtime statuses by machine and test.
      sample_memory_results (dict): Memory statuses by machine and test.
      message_results (dict): Expected per-category status mappings keyed by test.
   """

   set_env_vars
   manager = MessageManager()
   manager.contents["runtime"].update(sample_runtime_results_complete)
   manager.contents["memory"].update(sample_memory_results)

   for category in manager.categories:
      actual_results = manager.organize_data_by_test(manager.contents[category])
      assert actual_results == message_results[category]

@pytest.mark.parametrize('category', ['runtime', 'memory'])
def test_create_message_content(set_env_vars, category, sample_runtime_results_complete, sample_memory_results):
   """Verify that information on tests whose runtime/memory results are 2 standard deviations above the mean for 
   3+ tests is appended to self.message_content.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      category (str): Parameterized category, either ``"runtime"`` or ``"memory"``.
      sample_runtime_results_complete (dict): Runtime statuses keyed by machine.
      sample_memory_results (dict): Memory statuses keyed by machine.
   """

   set_env_vars
   manager=MessageManager()
   manager.contents["runtime"].update(sample_runtime_results_complete)
   manager.contents["memory"].update(sample_memory_results)

   manager.create_message_content(manager.contents[category], category)

   hi = f"\nFor the past three PRs, {category.upper()} has been greater than two standard deviations above the mean for the following tests: \n\n" + \
            "  * cpld_control_p8_intel: ursa\n"
   
   assert manager.message_content == hi
   
# For runtime, mem, both, and neither
def test_create_md_file(set_env_vars,message_content,expected_messages):
   """Verify generated markdown content for runtime/memory warning combinations.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      message_content (dict[str, str]): Sample message body for each status scenario.
      expected_messages (dict[str, str]): Expected markdown text keyed by scenario.
   """

   set_env_vars
   manager=MessageManager()

   for key in message_content:
      manager.message_content = message_content[key] 
      manager.create_md_file()

      with open("pr_post.md") as fh:
         actual_contents = fh.read()
         expected_contents = expected_messages[key]

         # Extract timestamps for comparison
         timestamp_pattern = r"\d{4}-\d{2}-\d{2} \d{2}:\d{2} UTC\.$"
         actual_time = re.search(timestamp_pattern, actual_contents)
         expected_time = re.search(timestamp_pattern, expected_contents)

         assert actual_time and expected_time
         assert actual_contents[:actual_time.start()] == expected_contents[:expected_time.start()]

         # Check that actual and expected time are within a minute of each other 
         # (when code runs over a minute boundary, they might be different, producing a seemingly random failure)
         fmt = "%Y-%m-%d %H:%M UTC."
         actual_date = datetime.strptime(actual_time.group(), fmt)
         expected_date = datetime.strptime(expected_time.group(), fmt)
         assert abs(actual_date - expected_date) <= timedelta(minutes=1)

def test_main(set_env_vars,monkeypatch):
   """Verify the entry point loads both result files and returns a Markdown document.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to set runtime and memory result paths.
   """

   set_env_vars
   monkeypatch.setenv("RUNTIME_RESULTS", "data/sample_runtime_results.json")
   monkeypatch.setenv("MEMORY_RESULTS", "data/sample_memory_results.json")
   mdFile = main()

   assert mdFile
   assert isinstance(mdFile, MdUtils)
