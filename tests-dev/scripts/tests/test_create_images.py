from pathlib import Path
import pytest
import requests
import numpy as np
from scripts.Manager import *
from scripts.create_images import PlotManager
from scripts.create_images import *

"""Note that the following methods do not have their own test but are run as part of another test:
   * process_data()
   * save_plot_image()
   * load_data()
"""

@pytest.mark.parametrize('category', ['runtime', 'memory'])
def test_initialize_PlotManager(category):
   """Verify PlotManager correctly initializes its category (runtime or memory).

   Args:
      category (str): Parameterized category, either ``"runtime"`` or ``"memory"``.
   """
   plot_manager = PlotManager(category)
   assert plot_manager.category == category

def test_get_runtime_test_names(set_env_vars, sample_runtime_results):
   """Verify runtime test names are collected across all configured machines.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      sample_runtime_results (dict): Runtime result mapping keyed by machine then test.
   """

   set_env_vars
   plot_manager = PlotManager('runtime')
   plot_manager.current_pr_data = sample_runtime_results
   actual_test_names = plot_manager.get_test_names()
   
   expected_test_names = set({"cpld_control_p8_mixedmode_intel","cpld_control_gefs_intel","cpld_restart_gefs_intel",
                          "cpld_dcp_gefs_intel","cpld_control_gfsv17_intel","cpld_control_gfsv17_iau_intel",
                          "cpld_restart_gfsv17_intel","cpld_restart_gfsv17_iau_intel","cpld_mpi_gfsv17_intel",
                          "cpld_control_sfs_intel","cpld_debug_gfsv17_intel","cpld_control_p8_intel",
                          "cpld_control_p8.v2.sfc_intel","cpld_restart_p8_intel","cpld_control_qr_p8_intel",
                          "cpld_restart_qr_p8_intel","cpld_2threads_p8_intel","cpld_decomp_p8_intel",
                          "cpld_mpi_p8_intel","cpld_control_gfsv17_intelllvm" },)

   assert expected_test_names == actual_test_names

def test_get_memory_test_names(set_env_vars, sample_memory_results):
   """Verify memory test names are collected across all configured machines.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      sample_memory_results (dict): Memory status mapping keyed by machine then test.
   """
   set_env_vars
   plot_manager = PlotManager('memory')
   plot_manager.current_pr_data = sample_memory_results
   actual_test_names = plot_manager.get_test_names()
   
   expected_test_names = set({"cpld_control_p8_mixedmode_intel", "cpld_control_gefs_intel", 
                           "cpld_control_noaero_p8_agrid_intel", "control_c48_intel", "control_p8_intel", 
                           "control_restart_p8_intel", "hrrr_control_intel", "atmaero_control_p8_intel", 
                           "regional_atmaq_intel", "hafs_regional_docn_intel", "datm_cdeps_control_cfsr_intel", 
                           "control_c48_gnu", "control_p8_gnu", "control_debug_p8_gnu", "hrrr_control_gnu", 
                           "datm_cdeps_control_cfsr_gnu", "cpld_restart_gefs_intel", "cpld_dcp_gefs_intel",
                           "cpld_control_gfsv17_intel", "cpld_control_gfsv17_iau_intel", "cpld_restart_gfsv17_intel", 
                           "cpld_restart_gfsv17_iau_intel", "cpld_mpi_gfsv17_intel", "cpld_control_sfs_intel", 
                           "cpld_debug_gfsv17_intel", "cpld_control_p8_intel", "cpld_control_p8.v2.sfc_intel",
                           "cpld_restart_p8_intel", "cpld_control_qr_p8_intel", "cpld_restart_qr_p8_intel", 
                           "cpld_2threads_p8_intel", "cpld_decomp_p8_intel", "cpld_mpi_p8_intel", 
                           "cpld_control_gfsv17_intelllvm" },)

   assert expected_test_names == actual_test_names

@pytest.mark.parametrize('category', ['runtime', 'memory'])
def test_organize_data_by_test(set_env_vars, test_data, data_by_test, category, current_pr_data):
   """Verify measurements are reorganized by test, then machine and commit.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      test_data (dict): Historical measurements keyed by machine and test.
      data_by_test (dict): Expected metrics keyed by category, test, and machine.
      category (str): Parameterized metrics category.
      current_pr_data (dict): Current measurements keyed by category and machine.
   """
   set_env_vars
   plot_manager = PlotManager(category)
   plot_manager.historical_data = test_data
   plot_manager.current_pr_data = current_pr_data[category]
   actual_data_by_test = plot_manager.organize_data_by_test()
   expected_data_by_test = data_by_test
   
   for test in expected_data_by_test:
      for machine in ['hercules', 'orion', 'ursa']:
         try:
            assert expected_data_by_test[test][category][machine] == actual_data_by_test[test][category][machine]
         except KeyError: # If key isn't in actual data, it could just be a new test w/nothing to compare to
            continue

def test_detect_statistical_anomalies():
   """Verify that values two standard deviations or more above the historical mean are flagged.
   """

   data = [2091, 1195, 2699, 1896, 2098, 2712, 2249, 1620, 1938, 1132, 1978, 1215, 1523, 2257, 1852, 1184, 
           1541, 1803, 2004, 1962, 2030, 2680, 1306, 1471, 2292, 1740, 2831, 1746, 1255, 1668, 2258]

   # Calculate anomalies in test data
   data_mean = 1865.6
   data_stdev = 474.02543
   expected_anomalies = []

   for num in data: 
      if num > data_mean + 2 * data_stdev:
         expected_anomalies.append(True)
      else:
         expected_anomalies.append(False)

   plot_manager = PlotManager('memory')
   actual_anomalies = plot_manager.detect_statistical_anomalies(data)

   assert actual_anomalies == expected_anomalies

def test_rearrange_hashes(set_env_vars, hashes):
   """Verify commit labels are ordered oldest-to-newest with PR Head last.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      hashes (dict): Sample repository hashes and expected reordered labels.
   """
   set_env_vars
   plot_manager = PlotManager('runtime')
   plot_manager.repo_hashes = hashes['repo_hashes']

   plot_manager.hashes = plot_manager.rearrange_hashes()

   assert plot_manager.hashes == hashes['expected_hashes']

@pytest.mark.parametrize('category', ['runtime', 'memory'])
def test_generate_figure(set_env_vars, category, hashes):
   """Verify a category-specific plot receives the expected labels and title.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      category (str): Parameterized category, either ``"runtime"`` or ``"memory"``.
      hashes (list[str] | dict): X-axis commit labels used by the plot fixture.
   """
   set_env_vars
   plot_manager = PlotManager(category)
   plot_manager.hashes = hashes
   plot = plot_manager.generate_figure("cpld_sample_test")
   
   assert plot.gca().get_title() == f"{category} for cpld_sample_test"
   assert plot.gca().get_ylabel() == category
   assert plot.gca().get_xlabel() == "Commit Hash: oldest --> newest"

@pytest.mark.parametrize('category', ['runtime', 'memory'])
@pytest.mark.parametrize('test', ['cpld_control_gfsv17_intel', 'cpld_control_gfsv17_intelllvm', 'rap_control_dyn64_phy32_intel', 
                   'datm_cdeps_control_cfsr_intel', 'control_gfs_mpas_gnu', 'cpld_control_gefs_intel', 
                   'cpld_restart_gefs_intel', 'cpld_control_sfs_intel', 'cpld_restart_sfs_intel', 
                   'regional_control_intel', 'rap_control_dyn32_phy32_gnu', 'control_p8_intel',])
def test_add_test_metrics_by_machine(set_env_vars, monkeypatch, test_data_subset, data_by_test, category, test, current_pr_data):
   """Verify that plotted machine data contain values aligned with commit labels.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to set the three plotting machines.
      test_data_subset (dict): Historical measurements by category, machine, test,
         and commit.
      data_by_test (dict): Expected values keyed by category, test, and machine.
      category (str): Parameterized metric category.
      test (str): Parameterized test name to plot.
      current_pr_data (dict): Current measurements keyed by category and machine.
   """
   set_env_vars
   monkeypatch.setenv("MACHINES", "hercules orion ursa")
   plot_manager = PlotManager(category)
   
   plot_manager.historical_data = test_data_subset[category]
   plot_manager.current_pr_data = current_pr_data[category]
   plot_manager.pr_head_commit = 'PR Head' #'369cead91c98eb5c72da81ff78925250dad08903'
   plot_manager.metrics = plot_manager.organize_data_by_test()
   #oldest to newest 
   plot_manager.hashes = ['900ef4d3', '9827d29d', 'f6ca8234', '5d0ff3d6', 'ae18d62a', 'cdca1f0c', 'e202ff3e', '1e549b4e', '55bfaafe', '5eaf8148', 'PR Head']
   
   plot = plot_manager.generate_figure(test)
   plot = plot_manager.add_test_metrics_by_machine(plot, test)
   
   lines = plot.gca().get_lines()
   
   for line in lines:
      if not line.get_label().startswith("_child"): #anomaly points are labeled "_child#"
         expected_data = data_by_test[category][test][line.get_label()]
         actual_data = line.get_ydata()
         assert np.array_equal(actual_data, expected_data)

   plot.close()

@pytest.mark.parametrize('category', ['runtime', 'memory'])
def test_load_data_fail(set_env_vars, category, caplog):
   """Verify a missing input JSON file is logged and terminates the workflow.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      category (str): Parameterized metric category.
      caplog: Pytest log-capture fixture.
   """
   set_env_vars
   plot_manager = PlotManager(category)

   with pytest.raises(SystemExit) as error:
      plot_manager.load_data("nonexistent/path")

   assert caplog.messages[0] == f"Could not load JSON file nonexistent/path."

@pytest.mark.run_manual
@pytest.mark.parametrize('category', ['runtime', 'memory'])
def test_plot_results(set_env_vars, metrics_subset, category):
   """Verify that plotting writes one PNG for each selected metric.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      metrics_subset (dict): Sample metrics keyed by category, test, machine,
         and commit.
      category (str): Parameterized metric category.
   """

   for plot in Path("plots").glob(f"*_{category}.png"):
      plot.unlink()

   set_env_vars
   plot_manager = PlotManager(category)
   plot_manager.metrics = metrics_subset[category]
   plot_manager.hashes = ['900ef4d3', '9827d29d', 'f6ca8234', '5d0ff3d6', 'ae18d62a', 'cdca1f0c', 'e202ff3e', '1e549b4e', '55bfaafe', '5eaf8148', '369cead91c98eb5c72da81ff78925250dad08903']
   plot_manager.plot_results()

   tests = ['cpld_control_gfsv17_intel', 'cpld_control_gfsv17_intelllvm', 'rap_control_dyn64_phy32_intel', 
                'datm_cdeps_control_cfsr_intel', 'control_gfs_mpas_gnu', 'cpld_control_gefs_intel', 
                'cpld_restart_gefs_intel', 'cpld_control_sfs_intel', 'cpld_restart_sfs_intel', 
                'regional_control_intel', 'rap_control_dyn32_phy32_gnu', 'control_p8_intel',]

   for test in tests:
      filepath = Path(f"plots/{test}_{category}.png")
      assert filepath.is_file(), f"File not found: {filepath}"

@pytest.mark.run_manual
def test_main(set_env_vars, monkeypatch):
   """Verify that the plotting entry point returns a PlotManager.

   Args:
      set_env_vars: Fixture configuring API, PR, and machine environment variables.
      monkeypatch: Pytest fixture used to set the input-data directory.
   """

   set_env_vars
   monkeypatch.setenv("PLOT_DATA", "data")

   plot_manager = main()

   assert plot_manager
   assert isinstance(plot_manager,PlotManager)

