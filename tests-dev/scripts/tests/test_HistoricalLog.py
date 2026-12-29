import pytest
import numpy as np
from scripts.APICall import APICall
from scripts.Log import Log
from scripts.get_data import *

def test_init_historical_Log(historical_herc_log):
   """Verify machine name normalization and initial state for a historical log.

   Args:
      historical_herc_log (HistoricalLog): Fixture with a Hercules log and three commits.
   """
   log = HistoricalLog("HeRcuLes", ["e30900f9", "730df864", "ca94c232"])
   assert historical_herc_log.machine == log.machine
   assert historical_herc_log.text_per_log == log.text_per_log
   assert historical_herc_log.repo_commits == log.repo_commits

def test_get_repo_commits(historical_herc_log):
   """Verify the historical log returns its configured commit list.

   Args:
      historical_herc_log (HistoricalLog): Fixture with three configured commits.
   """
   assert historical_herc_log.get_repo_commits() == ["e30900f9", "730df864", "ca94c232"]

def test_fetch_log_text_w_no_commits(historical_log, caplog): 
   """Verify fetching with invalid commits exits and logs an explanatory error.

   Args:
      historical_log (HistoricalLog): Fixture used to exercise log fetching.
      caplog: Pytest log-capture fixture.
   """

   with pytest.raises(SystemExit) as e:
      historical_log.pr_head_commit = None
      historical_log._fetch_log_text(historical_log.pr_head_commit)
   assert e.value.code == None
   assert caplog.records[0].message == "An appropriate commit(s) was not provided."

def test_fetch_log_text_for_develop(historical_log, most_recent_commits, hercules_log_texts_2882): 
   """Verify fetched development-commit logs match the expected raw log texts.

   Args:
      historical_log (HistoricalLog): Fixture whose fetched-text cache is checked.
      most_recent_commits (list[str]): Ordered commit identifiers for the sample PR.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   historical_log.repo_commits = most_recent_commits[1:6]
   historical_log._fetch_log_text(historical_log.repo_commits)

   for hash in most_recent_commits[1:6]:
      assert historical_log.text_per_log[hash] == hercules_log_texts_2882[hash]

def test_get_log_text_for_3_commits(most_recent_commits, hercules_log_texts_2882):
   """Verify log text is fetched for three commits and matches known fixture logs.

   Args:
      most_recent_commits (list[str]): Ordered sample commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw logs keyed by commit.
   """
   log = HistoricalLog("Hercules", most_recent_commits[1:4]) # Info for PR #2882
   log.get_log_text(log.repo_commits)
   for text in log.text_per_log.values():
      assert text in hercules_log_texts_2882.values()

def test_get_instance_test_data(historical_log_PR_2882, hercules_log_texts_2882, log_instance_results_2882_1):
   """Verify a historical log instance parses runtime and memory measurements correctly.

   Args:
      historical_log_PR_2882 (HistoricalLog): Historical log fixture for PR 2882.
      hercules_log_texts_2882 (dict[str, str]): Raw sample logs keyed by commit.
      log_instance_results_2882_1 (dict[str, list[int]]): Expected mapping for
         ``{test: [runtime_minutes, memory_megabytes]}``.
   """
   tests_for_log_instance = historical_log_PR_2882._get_instance_test_data(hercules_log_texts_2882[historical_log_PR_2882.repo_commits[0]])
   assert tests_for_log_instance == log_instance_results_2882_1

def test_compile_historical_log_data(historical_log_PR_2882, hercules_log_texts_2882, hercules_sample_historical_log_data): 
   """Verify parsed logs are aggregated into test/commit runtime and memory data.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object being populated.
      hercules_log_texts_2882 (dict[str, str]): Raw sample logs keyed by commit.
      hercules_sample_historical_log_data (dict): Expected per-test runtime and
         memory lists, each containing one measurement per sample commit.
   """
   historical_log_PR_2882.text_per_log = {commit: text for commit, text in hercules_log_texts_2882.items() if commit != '4760a41a2ba012b236361d99a0248b718a06921b'}
   historical_log_PR_2882.compile_historical_log_data()
   
   for test in hercules_sample_historical_log_data:
      assert list(historical_log_PR_2882.historical_runtime_data[test].values()) == hercules_sample_historical_log_data[test]["runtime"]
      assert list(historical_log_PR_2882.historical_mem_data[test].values()) == hercules_sample_historical_log_data[test]["memory"]

def test_fetch_historical_data(historical_log_PR_2882, hercules_sample_historical_log_data):
   """
   Verify that runtime/memory data for the authoritative repository's last several commits
   before PR #2882 is as expected.
   
   Args:
      historical_log_PR_2882 (HistoricalLog): Log object to populate from its commits.
      hercules_sample_historical_log_data (dict): Expected per-test runtime and
         memory lists, each containing one measurement per sample commit.
   """
   historical_log_PR_2882.fetch_historical_data()

   for test in hercules_sample_historical_log_data:
      assert list(historical_log_PR_2882.historical_runtime_data[test].values()) == hercules_sample_historical_log_data[test]["runtime"]
      assert list(historical_log_PR_2882.historical_mem_data[test].values()) == hercules_sample_historical_log_data[test]["memory"]

def test_get_historical_runtime_data(historical_log_PR_2882, hercules_sample_historical_log_data):
   """Verify the historical runtime getter returns the parsed test measurements.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object used to retrieve runtimes.
      hercules_sample_historical_log_data (dict): Expected per-test runtime lists.
   """
   historical_log_PR_2882.historical_runtime_data = historical_log_PR_2882.get_historical_runtime_data()
   for test in hercules_sample_historical_log_data:
      assert list(historical_log_PR_2882.historical_runtime_data[test].values()) == hercules_sample_historical_log_data[test]["runtime"]
   
def test_get_historical_mem_data(historical_log_PR_2882, hercules_sample_historical_log_data):
   """Verify the historical memory getter returns the parsed test measurements.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object used to retrieve memory.
      hercules_sample_historical_log_data (dict): Expected per-test memory lists.
   """
   historical_log_PR_2882.historical_mem_data = historical_log_PR_2882.get_historical_mem_data()
   for test in hercules_sample_historical_log_data:
      assert list(historical_log_PR_2882.historical_mem_data[test].values()) == hercules_sample_historical_log_data[test]["memory"]

def test_calculate_runtime_stats(historical_log_PR_2882, hercules_sample_historical_log_data):
   """Verify calculated per-test runtime means and standard deviations match 
   expected mean & standard deviation values from sample historical log data.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object whose statistics are checked.
      hercules_sample_historical_log_data (dict): Historical runtime values by test.
   """
      
   historical_log_PR_2882.runtime_stats = historical_log_PR_2882.get_runtime_stats()
   historical_log_PR_2882.calculate_runtime_stats()

   assert historical_log_PR_2882.runtime_stats != None
   for test in hercules_sample_historical_log_data:
      assert historical_log_PR_2882.runtime_stats[test][0] == round(np.mean(hercules_sample_historical_log_data[test]["runtime"]), 5)
      assert historical_log_PR_2882.runtime_stats[test][1] == round(np.std(hercules_sample_historical_log_data[test]["runtime"]), 5)

def test_get_runtime_stats(historical_log_PR_2882):
   """Verify runtime statistics are computed and stored when requested.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object whose stats are requested.
   """
   historical_log_PR_2882.get_runtime_stats()
   assert historical_log_PR_2882.runtime_stats != None

def test_calculate_mem_stats(historical_log_PR_2882, hercules_sample_historical_log_data):
   """Verify per-test memory means and standard deviations match NumPy.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object whose statistics are checked.
      hercules_sample_historical_log_data (dict): Historical memory values by test.
   """
   historical_log_PR_2882.mem_stats = historical_log_PR_2882.get_mem_stats()
   historical_log_PR_2882.calculate_mem_stats()

   assert historical_log_PR_2882.mem_stats != None
   for test in hercules_sample_historical_log_data:
      assert historical_log_PR_2882.mem_stats[test][0] == round(np.mean(hercules_sample_historical_log_data[test]["memory"]), 5)
      assert historical_log_PR_2882.mem_stats[test][1] == round(np.std(hercules_sample_historical_log_data[test]["memory"]), 5)

def test_get_mem_stats(historical_log_PR_2882):
   """Verify memory statistics are computed and stored when requested.

   Args:
      historical_log_PR_2882 (HistoricalLog): Log object whose stats are requested.
   """
   historical_log_PR_2882.get_mem_stats()
   assert historical_log_PR_2882.mem_stats != None
