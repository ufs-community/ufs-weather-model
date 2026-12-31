import os
import pytest
from mdutils.mdutils import MdUtils
import pandas as pd
from scripts.write_test_summary import *

############
# FIXTURES
############

@pytest.fixture
def actual_passes_per_test():
   """Return expected passing percentages for a set of runtime tests.

   Returns:
      dict[str, str]: ``{test_name: percentage_string}``, such as ``"100.0%"``.
   """
   actual_values = {
      "cpld_control_p8_mixedmode_intel": "66.7%",
      "cpld_control_gefs_intel": "100.0%",
      "cpld_restart_gefs_intel": "100.0%",
      "cpld_dcp_gefs_intel": "100.0%",
      "cpld_control_gfsv17_intel": "100.0%",
      "cpld_control_gfsv17_iau_intel": "66.7%",
      "cpld_restart_gfsv17_intel": "100.0%",
      "cpld_restart_gfsv17_iau_intel": "66.7%",
      "cpld_mpi_gfsv17_intel": "100.0%",
      "cpld_control_sfs_intel": "66.7%",
      "cpld_debug_gfsv17_intel": "100.0%",
      "cpld_control_p8_intel": "66.7%",
      "cpld_control_p8.v2.sfc_intel": "66.7%",
      "cpld_restart_p8_intel": "100.0%",
      "cpld_control_qr_p8_intel": "33.3%",
      "cpld_restart_qr_p8_intel": "100.0%",
      "cpld_2threads_p8_intel": "66.7%",
      "cpld_decomp_p8_intel": "33.3%",
      "cpld_mpi_p8_intel": "100.0%",
      "cpld_control_gfsv17_intelllvm": "100.0%"
   }
   return actual_values

@pytest.fixture
def actual_passes_per_machine():
   """Return the expected contents for the formatted platform-total passing row.

   Returns:
      dict[str, list[str]]: Mapping from ``"Platform Total (Passing):"`` to
      formatted percentages in Hercules, Orion, Ursa, and final empty-cell order.
   """

   actual_values = {
      "Platform Total (Passing):":
         [
            "**HERCULES:** 84.2% passing",
            "**ORION:** 100.0% passing",
            "**URSA:** 60.0% passing", 
            ""
         ]
   }

   return actual_values

@pytest.fixture
def failing_results_table(): 
   """Build the expected markdown table rows for a set of runtime warning and failure cases.

   Returns:
      str: Pipe-delimited table rows, excluding the table header and platform-total
      row.
   """

   failing_results = {
      "cpld_2threads_p8_intel": ["\u2705","\u2705","\u26a0\ufe0f","66.7%"],
      "cpld_control_gfsv17_iau_intel": ["\u26a0\ufe0f","\u2705","\u2705","66.7%"],
      "cpld_control_p8.v2.sfc_intel": ["\u2705","\u2705","\u26a0\ufe0f","66.7%"],
      "cpld_control_p8_intel": ["\u2705","\u2705","\u274c","66.7%"],
      "cpld_control_p8_mixedmode_intel": ["\u2705", "\u2705", "\u26a0\ufe0f","66.7%"],
      "cpld_control_qr_p8_intel": ["\u26a0\ufe0f","\u2705","\u26a0\ufe0f","33.3%"],
      "cpld_control_sfs_intel": ["\u2705","\u2705","\u26a0\ufe0f","66.7%"],
      "cpld_decomp_p8_intel": ["\u26a0\ufe0f","\u2705","\u26a0\ufe0f","33.3%"],
      "cpld_restart_gfsv17_iau_intel": ["\u2705","\u2705","\u26a0\ufe0f","66.7%"],
   }

   table_contents = []
   for test in failing_results:
      table_contents.append(f"[{test}](https://raw.githubusercontent.com/wiki/NOAA-EPIC/ufs-weather-model/plots/{test}_runtime.png)")
      table_contents.append(failing_results[test][0])
      table_contents.append(failing_results[test][1])
      table_contents.append(failing_results[test][2])
      table_contents.append(failing_results[test][3] + "|\n")

   table_contents = "|".join(table_contents) + "|Platform Total (Passing):|**HERCULES:** 84.2% passing|**ORION:** 100.0% passing|**URSA:** 60.0% passing||\n"

   print(f"EXPECTED RESULTS: {table_contents}")

   return table_contents


#########
# TESTS
#########

def test_init_HTMLBuilder(set_env_vars):
   """Verify the builder correctly initializes its summary document and manager metadata.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
   """

   set_env_vars
   html_builder = HTMLBuilder()
   assert html_builder.mdFile.get_md_text() == "\nTest Summary for PR #2882\n=========================\n"
   assert html_builder.mdFile.file_name == 'summary.md'
   assert len(html_builder.repo_hashes) == 30
   assert html_builder.machines == os.environ.get("MACHINES").split()
   assert html_builder.categories == ["runtime", "memory"]

def test_set_mdFile(set_env_vars, monkeypatch):
   """Verify that calling set_mdFile() resets the markdown document (self.mdFile) 
   and uses the current PR number.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to replace ``PR_NUM``.
   """

   set_env_vars
   html_builder = HTMLBuilder()
   assert html_builder.mdFile.get_md_text() == "\nTest Summary for PR #2882\n=========================\n"
   monkeypatch.setenv("PR_NUM", "3207")
   html_builder.set_mdFile()
   assert html_builder.mdFile.get_md_text() == "\nTest Summary for PR #3207\n=========================\n"
   assert html_builder.mdFile.file_name == 'summary.md'
   
def test_get_mdFile(set_env_vars, monkeypatch):
   """Verify that get_mdFile() returns the mdFile initialized for the configured PR.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to configure ``PR_NUM``.
   """

   set_env_vars
   monkeypatch.setenv("PR_NUM", "3190")
   html_builder = HTMLBuilder()
   assert html_builder.get_mdFile().get_md_text() == "\nTest Summary for PR #3190\n=========================\n"
   assert html_builder.get_mdFile().file_name == 'summary.md'

def test_add_legend():
   """Verify the memory status legend is appended with the expected descriptions.
   """

   html_builder = HTMLBuilder()
   html_builder.add_legend("memory")
   predicted_text = "\nTest Summary for PR #2882\n=========================\n\n\n" + "<h4>Key:</h4>\n\n" + \
   f"&nbsp;&nbsp;&nbsp;&nbsp;✅ = NORMAL memory: Memory falls within two standard deviations of the mean.\n\n" + \
   f"&nbsp;&nbsp;&nbsp;&nbsp;⚠️ = Memory WARNING: Memory is greater than two standard deviations above the mean.\n\n" + \
   f"&nbsp;&nbsp;&nbsp;&nbsp;❌ = Memory FAIL: For the past 3+ PRs, memory has been greater than two standard deviations above the mean.\n\n" + \
   f"&nbsp;&nbsp;&nbsp;&nbsp;N/A = Test does not run on this machine.\n\n\n"
   assert html_builder.get_mdFile().get_md_text() == predicted_text

def test_build_content(set_env_vars,monkeypatch,sample_runtime_results, actual_passes_per_test, actual_passes_per_machine):
   """Verify loaded runtime statuses become a DataFrame with pass-rate summaries.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to set the runtime-results path.
      sample_runtime_results (dict): Runtime statuses keyed by machine and test.
      actual_passes_per_test (dict): Expected pass percentages keyed by test.
      actual_passes_per_machine (dict): Expected platform-total row values.
   """

   set_env_vars
   monkeypatch.setenv("RUNTIME_RESULTS", "data/sample_runtime_results.json")
   html_builder = HTMLBuilder()
   content = html_builder.build_content("runtime").sort_index()

   # Create comparison DataFrame from fixtures
   sample_runtime_results["Passing"] = actual_passes_per_test
   actual_results = pd.DataFrame.from_dict(sample_runtime_results).fillna("N/A")
   actual_passes_per_machine = pd.DataFrame.from_dict(actual_passes_per_machine, orient='index', columns=["hercules","orion","ursa","Passing"])
   actual_results = pd.concat([actual_results,actual_passes_per_machine]).sort_index()

   assert content.equals(actual_results)

def test_write_content(monkeypatch, set_env_vars, sample_runtime_results_complete, failing_results_table, actual_passes_per_machine):
   """Compare the results of write_content() with a markdown table containing the expected results.

   Args:
      monkeypatch: Pytest fixture used to set the runtime-results path and machines.
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      sample_runtime_results_complete (dict): Runtime statuses keyed by machine and test.
      failing_results_table (str): Expected rendered rows for warning/failure tests.
      actual_passes_per_machine (dict): Expected platform-total row values.
   """
   
   # Set up and test write_content() method
   set_env_vars
   monkeypatch.setenv("RUNTIME_RESULTS", "data/sample_runtime_results.json")
   monkeypatch.setenv("MACHINES", "hercules orion ursa")
   html_builder = HTMLBuilder()
   results = pd.DataFrame.from_dict(sample_runtime_results_complete).fillna("N/A").sort_index()
   results = pd.concat([results, pd.DataFrame.from_dict(actual_passes_per_machine, orient='index', columns=["hercules","orion","ursa","Passing"])])
   html_builder.write_content(results, "runtime")

   # Create comparison markdown table with only failing results
   table_header = "\nTest Summary for PR #2882\n=========================\n\n" + \
                  "|Test|hercules|orion|ursa|Passing|\n" + "| :---: | :---: | :---: | :---: | :---: |\n|"
   table_contents =  table_header + failing_results_table + "\n\n\n</details>"

   assert html_builder.get_mdFile().get_md_text() == table_contents

def test_create_summary(set_env_vars, monkeypatch, failing_results_table):
   """Compare the results of create_summary() with a markdown string containing the expected results.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to set the runtime-results path and machines.
      failing_results_table (str): Expected rendered rows for warning/failure tests.
   """
   
   set_env_vars
   monkeypatch.setenv("RUNTIME_RESULTS", "data/sample_runtime_results.json")
   monkeypatch.setenv("MACHINES", "hercules orion ursa")

   html_builder = HTMLBuilder()
   html_builder.categories = ["runtime"] # Only create summary for runtime to simplify testing
   html_builder.create_summary()
   
   # Create comparison markdown table with only failing results
   table_header = "\nTest Summary for PR #2882\n=========================\n" + \
                  "<details><summary><h3>RUNTIME Results Summary</h3></summary>\n" + \
                  "\n\n\n\n<h4>Key:</h4>\n\n" + "&nbsp;&nbsp;&nbsp;&nbsp;✅ = NORMAL runtime: Runtime falls within two standard deviations of the mean.\n\n" + \
                  "&nbsp;&nbsp;&nbsp;&nbsp;⚠️ = Runtime WARNING: Runtime is greater than two standard deviations above the mean.\n\n" + \
                  "&nbsp;&nbsp;&nbsp;&nbsp;❌ = Runtime FAIL: For the past 3+ PRs, runtime has been greater than two standard deviations above the mean.\n\n" + \
                  "&nbsp;&nbsp;&nbsp;&nbsp;N/A = Test does not run on this machine.\n\n\n\n" + \
                  "|Test|hercules|orion|ursa|Passing|\n" + "| :---: | :---: | :---: | :---: | :---: |\n|"
   
   table_contents = table_header + failing_results_table + "\n\n\n</details>"

   assert html_builder.get_mdFile().get_md_text() == table_contents

def test_count_passes_per_machine(sample_runtime_results, actual_passes_per_machine):
   """Verify calculated per-machine pass rates match the expected summary row.

   Args:
      sample_runtime_results (dict): Runtime statuses keyed by machine and test.
      actual_passes_per_machine (dict): Expected formatted platform-total row.
   """
   
   html_builder = HTMLBuilder()

   # Set up dataframe with test results
   results = pd.DataFrame()

   for machine in sample_runtime_results.keys():
      machine_results = pd.DataFrame.from_dict(sample_runtime_results[machine], orient='index',columns=[machine])
      results = pd.merge(results, machine_results, left_index=True, right_index=True, how='outer').fillna("N/A")

   # Calculate passing tests per machine
   results = html_builder._count_passes_per_machine(results)
   actual_values = pd.DataFrame.from_dict(actual_passes_per_machine, orient='index', columns=["hercules","orion","ursa","Passing"])
   
   assert results.equals(actual_values)

def test_count_passes_per_test(sample_runtime_results, actual_passes_per_test):
   """Verify calculated per-test pass rates match the expected percentages.

   Args:
      sample_runtime_results (dict): Runtime statuses keyed by machine and test.
      actual_passes_per_test (dict): Expected pass percentages keyed by test.
   """
   
   html_builder = HTMLBuilder()

   # Set up dataframe with test results
   results = pd.DataFrame()

   for machine in sample_runtime_results.keys():
      machine_results = pd.DataFrame.from_dict(sample_runtime_results[machine], orient='index',columns=[machine])
      results = pd.merge(results, machine_results, left_index=True, right_index=True, how='outer').fillna("N/A")

   # Calculate passing tests
   results = html_builder._count_passes_per_test(results)['Passing']

   # Sort by index before comparing calculated and actual values for equality
   assert results.sort_index().equals(pd.Series(actual_passes_per_test, name='Passing').sort_index())
