import pytest
import numpy as np
from scripts.APICall import APICall
from scripts.Log import Log
from scripts.get_data import *

def test_init_hercules_Log(herc_log):
   """Verify machine normalization and initial state on a Log instance.

   Args:
      herc_log (Log): Fixture configured for Hercules and three commits.
   """
   log = Log("HeRcuLes", ["e30900f9", "730df864", "ca94c232"], "36361d99")
   assert herc_log.machine == log.machine
   assert herc_log.text_per_log == log.text_per_log
   assert herc_log.pr_head_commit == log.pr_head_commit
   assert herc_log.repo_commits == log.repo_commits

def test_get_pr_head(ursa_log):
   """Verify that get_pr_head() returns the configured PR-head commit.

   Args:
      ursa_log (Log): Fixture configured with a sample PR-head identifier.
   """
   assert ursa_log.get_pr_head() == "24j3m23m"

def test_get_repo_commits(ursa_log):
   """Verify that get_repo_commits() returns the configured repository commit list.

   Args:
      ursa_log (Log): Fixture configured with three sample commits.
   """
   assert ursa_log.get_repo_commits() == ["8ffeb8e3", "34khj5bh", "j34bnj3m"]

def test_fetch_log_text_w_no_commits(herc_log, caplog): 
   """Verify invalid commit input exits and records the fetch error.

   Args:
      herc_log (Log): Fixture used to exercise log fetching.
      caplog: Pytest log-capture fixture.
   """

   with pytest.raises(SystemExit) as e:
      herc_log.pr_head_commit = None
      herc_log._fetch_log_text(herc_log.pr_head_commit)
   assert e.value.code == None
   assert caplog.records[0].message == "An appropriate commit(s) was not provided."

def test_fetch_log_text_for_pr_head(log, most_recent_commits, hercules_log_texts_2882): 
   """Verify the fetched PR-head log matches its expected raw text.

   Args:
      log (Log): Log fixture whose PR head is set for this scenario.
      most_recent_commits (list[str]): Sample PR and repository commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   log.pr_head_commit = most_recent_commits[0]
   log._fetch_log_text([log.pr_head_commit])
   
   assert log.text_per_log[log.pr_head_commit] == hercules_log_texts_2882['4760a41a2ba012b236361d99a0248b718a06921b']

def test_fetch_log_text_for_develop(log, most_recent_commits, hercules_log_texts_2882): 
   """Verify fetched develop branch commit logs match their expected raw text.

   Args:
      log (Log): Log fixture whose repository commits are set for this scenario.
      most_recent_commits (list[str]): Sample PR and repository commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   log.repo_commits = most_recent_commits[1:6]
   log._fetch_log_text(log.repo_commits)

   for hash in most_recent_commits[1:6]:
      assert log.text_per_log[hash] == hercules_log_texts_2882[hash]

def test_get_log_text_for_pr_head(log, hercules_log_texts_2882):
   """Verify that requesting the PR head log returns and populates the correct information in log.text_per_log.

   Args:
      log (Log): Log fixture used to fetch the PR-head log.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   log.pr_head_commit = ['369cead91c98eb5c72da81ff78925250dad08903'] # Commit from HEAD of PR #2882
   log.get_log_text(log.pr_head_commit)
   assert log.text_per_log[log.pr_head_commit[0]] == hercules_log_texts_2882['4760a41a2ba012b236361d99a0248b718a06921b']

def test_get_log_text_for_3_commits(most_recent_commits, hercules_log_texts_2882):
   """Verify log text is fetched for three commits and matches known fixture logs.

   Args:
      most_recent_commits (list[str]): Ordered sample commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw logs keyed by commit.
   """
   log = Log("Hercules", most_recent_commits[:3], "369cead9") # Info for PR #2882
   log.get_log_text(log.repo_commits)
   for text in log.text_per_log.values():
      assert text in hercules_log_texts_2882.values()

def test_get_instance_test_data(log_PR_2882, hercules_log_texts_2882, log_instance_results_2882_0):
   """Verify a PR log is parsed into expected runtime and memory measurements.

   Args:
      log_PR_2882 (Log): PR 2882 log fixture.
      hercules_log_texts_2882 (dict[str, str]): Raw logs keyed by commit identifier.
      log_instance_results_2882_0 (dict[str, list[int]]): Expected
         ``{test: [runtime_minutes, memory_megabytes]}`` mapping.
   """
   tests_for_log_instance = log_PR_2882._get_instance_test_data(hercules_log_texts_2882[log_PR_2882.pr_head_commit])
   assert tests_for_log_instance == log_instance_results_2882_0

def test_get_current_pr_data(log_PR_2882, hercules_log_texts_2882, log_instance_results_2882_0):
   """Verify that get_current_pr_data() returns correctly parsed data for the PR head commit.

   Args:
      log_PR_2882 (Log): PR 2882 log fixture.
      hercules_log_texts_2882 (dict[str, str]): Raw logs keyed by commit identifier.
      log_instance_results_2882_0 (dict[str, list[int]]): Expected
         ``{test: [runtime_minutes, memory_megabytes]}`` mapping.
   """
   log_PR_2882.text_per_log = hercules_log_texts_2882
   pr_log_data = log_PR_2882.get_current_pr_data()
   assert pr_log_data == log_instance_results_2882_0

def test_no_current_pr_data(herc_log, caplog):
   """Verify missing PR log data exits and emits the final error message.

   Args:
      herc_log (Log): Fixture with an unavailable PR log.
      caplog: Pytest log-capture fixture.
   """
   
   with pytest.raises(SystemExit) as e:
      herc_log.get_current_pr_data()
   assert e.value.code == None
   assert caplog.records[4].message == "Cannot fetch current PR data."

def test_get_current_pr_runtime_data(log_PR_2882, hercules_current_pr_data):
   """Verify that get_current_pr_data() returns the correct runtime value for every test.

   Args:
      log_PR_2882 (Log): PR log fixture.
      hercules_current_pr_data (dict[str, list[int]]): Expected per-test
         ``[runtime_minutes, memory_megabytes]`` pairs.
   """
   log_PR_2882.current_pr_runtime_data = log_PR_2882.get_current_pr_data()
   for test in hercules_current_pr_data:
      assert log_PR_2882.current_pr_runtime_data[test][0] == hercules_current_pr_data[test][0]

   # Could change current_pr_log_data to pandas DataFrame to access by column
def test_get_current_pr_mem_data(log_PR_2882, hercules_current_pr_data):
   """Verify that get_current_pr_data() returns the correct memory value for every test.

   Args:
      log_PR_2882 (Log): PR log fixture.
      hercules_current_pr_data (dict[str, list[int]]): Expected per-test
         ``[runtime_minutes, memory_megabytes]`` pairs.
   """
   log_PR_2882.current_pr_mem_data = log_PR_2882.get_current_pr_data()
   for test in hercules_current_pr_data:
      assert log_PR_2882.current_pr_mem_data[test][1] == hercules_current_pr_data[test][1]

def test_compare_runtimes(log_PR_2882, log_instance_results_2882_0, hercules_runtime_results, 
                          hercules_mean_std, hercules_sample_historical_log_data):
   """Verify runtime results against known three-commit history.

   Args:
      log_PR_2882 (Log): Log object being evaluated.
      log_instance_results_2882_0 (dict[str, list[int]]): Current PR measurements.
      hercules_runtime_results (dict): Expected statuses keyed by machine then test.
      hercules_mean_std (dict[str, list[float]]): Expected per-test means and
         standard deviations, runtime values in the first two positions followed 
         by memory values in the next two positions.
      hercules_sample_historical_log_data (dict): Per-test historical runtime
         lists, one value per configured commit.
   """

   # Gather & format prerequisite data for log_PR_2882
   log_PR_2882.current_pr_log_data = log_instance_results_2882_0
   log_PR_2882.runtime_stats = {test: values[0:2] for test, values in hercules_mean_std.items()}
   # Zip together hercules_sample_historical_log_data with each value's corresponding hash (pairing required for compare_results())
   log_PR_2882.historical_runtime_data = {
      test: dict(zip(log_PR_2882.repo_commits, data["runtime"]))
      for test, data in hercules_sample_historical_log_data.items()
   }

   # Determine runtime results for log_PR_2882
   log_PR_2882.compare_runtimes()

   # Compare actual log_PR_2882 runtime results with expected results by test
   expected = hercules_runtime_results["hercules"]
   for test, value in expected.items(): 
      assert log_PR_2882.runtime_results[test] == value

def test_compare_mem(log_PR_2882, log_instance_results_2882_0, sample_memory_results, hercules_mean_std, hercules_sample_historical_log_data):
   """Verify memory results against known three-commit history.

   Args:
      log_PR_2882 (Log): Log object being evaluated.
      log_instance_results_2882_0 (dict[str, list[int]]): Current PR measurements.
      sample_memory_results (dict): Expected statuses keyed by machine then test.
      hercules_mean_std (dict[str, list[float]]): Per-test statistics, with memory
         mean and standard deviation in the final two positions.
      hercules_sample_historical_log_data (dict): Per-test historical memory
         lists, one value per configured commit.
   """

   # Gather & format prerequisite data for log_PR_2882
   log_PR_2882.current_pr_log_data = log_instance_results_2882_0
   log_PR_2882.mem_stats = {test: values[2:] for test, values in hercules_mean_std.items()}
   # Zip together hercules_sample_historical_log_data with each value's corresponding hash (pairing required for compare_results())
   log_PR_2882.historical_mem_data = {
         test: dict(zip(log_PR_2882.repo_commits, data["memory"]))
         for test, data in hercules_sample_historical_log_data.items()
      }
   # Determine memory results for log_PR_2882
   log_PR_2882.compare_mem()

   # Compare actual log_PR_2882 memory results with expected results by test
   expected = sample_memory_results["hercules"]
   for test, value in expected.items(): 
      assert log_PR_2882.mem_results[test] == value
