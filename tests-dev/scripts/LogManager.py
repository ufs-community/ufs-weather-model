import os
from .Manager import *
from .Log import *
from .HistoricalLogManager import *

class LogManager(Manager):
   """Manages log objects and information common to all logs."""

   def __init__(self):
      """Initialize PR and historical result mappings for configured machines.

      Returns:
         None.
      """
      super().__init__() # set hashes, machine list, categories
      self.pr_head_commit = self.set_pr_head()
      
      # Contains runtime/memory data by machine for the last X number of commits (set in get_hashes() )
      self.historical_runtime = {}
      self.historical_mem = {}
      # Contains mean and standard deviation of runtime/memory for each test on each machine over the past X commmits
      self.runtime_stats_by_machine = {}
      self.mem_stats_by_machine = {}
      # Contains information on whether test runtime/memory was more than 2 standard deviations above the mean. 
      self.runtime_results_by_machine = {}
      self.mem_results_by_machine = {}
      self.current_pr_runtime_data = {}
      self.current_pr_mem_data = {}

   def update_log_manager_w_cached_data(self):
      """Load historical measurements and statistics from ``TEST_STATS`` JSON files.

      Returns:
         None. Populates historical and statistics mappings shaped by machine,
         then test, then test data (e.g., ``{commit: value}`` or ``[mean, standard_deviation]``.
      """
      self.historical_runtime = self.load_json_from_file(f"{os.environ.get('TEST_STATS')}/historical_runtime.json")
      self.historical_mem = self.load_json_from_file(f"{os.environ.get('TEST_STATS')}/historical_memory.json")
      # Contains mean and standard deviation of runtime/memory for each test on each machine
      self.runtime_stats_by_machine = self.load_json_from_file(f"{os.environ.get('TEST_STATS')}/runtime_stats.json")
      self.mem_stats_by_machine = self.load_json_from_file(f"{os.environ.get('TEST_STATS')}/memory_stats.json")

   def collect_historical_log_data(self):
      """If cached historical data is unavailable, download and process log data for a given machine and 
      update log with that information; calculate runtime/memory statistics.
      Returns:
         None. Copies per-machine historical measurements and statistics from a
         ``HistoricalLogManager``.
      """
      hist_log_manager = HistoricalLogManager()
      hist_log_manager.manage_data()
      self.historical_runtime = hist_log_manager.historical_runtime
      self.historical_mem = hist_log_manager.historical_mem
      self.runtime_stats_by_machine = hist_log_manager.runtime_stats_by_machine
      self.mem_stats_by_machine = hist_log_manager.mem_stats_by_machine

   def add_current_pr_data(self, machine, data, pr_data): 
      """For one machine, add data from the current PR into the supplied data
      for that machine.

      Args:
         machine (str): Machine key under which to store the values.
         data (dict[str, dict[str, int]]): Mutable mapping shaped as
            ``{machine: {test_name: measurement}}``.
         pr_data (dict[str, int]): Current PR values shaped as
            ``{test_name: measurement}``.

      Returns:
         None. Updates ``data`` in place without replacing other machines' data.
      """
      for test in list(pr_data.keys()):
         data.setdefault(machine, {}).update({test: pr_data[test]})
         
   def manage_data(self):
      """For each machine, create a log, populate it with historical data, add current PR data, 
      and generate runtime & memory results.

      Returns:
         None. Populates current PR values and runtime/memory results mappings by
         machine; each results mapping is ``{machine: {test_name: result}}``.
      """

      for machine in self.machines:
         print(f"Processing data for {machine.upper()}.")
         log = Log(machine, self.repo_hashes, self.pr_head_commit)
         self.manage_historical_data(log)
         
         # Add current PR data
         self.add_current_pr_data(machine, self.current_pr_runtime_data, log.get_current_pr_runtime_data())
         self.add_current_pr_data(machine, self.current_pr_mem_data, log.get_current_pr_mem_data())
         
         # Compare current results to historical values and save results (pass/warn/fail)
         self.runtime_results_by_machine[machine] = log.get_runtime_results()
         self.mem_results_by_machine[machine] = log.get_mem_results()

   def manage_historical_data(self,log):
      """Populate the Log data with cached data and statistics on runtime/memory.
      Args:
         log (Log): Log instance to receive the historical values for its machine.

      Returns:
         None. Assigns that machine's test/commit measurements and test statistics
         to the corresponding ``Log`` attributes.
      """
      # Historical runtime/memory data for each repo commit in self.repo_commits
      log.historical_runtime_data = self.historical_runtime[log.machine]
      log.historical_mem_data = self.historical_mem[log.machine]
      # Runtime or memory mean & STDev for each test 
      log.runtime_stats = self.runtime_stats_by_machine[log.machine]
      log.mem_stats = self.mem_stats_by_machine[log.machine]
   
   def save_pr_data(self):
      """Write current PR measurements and comparison statuses to JSON files.

      Returns:
         None. Writes four result mappings under ``data/``.
      """
      # If the statistics on mean/standard deviation have NOT already been cached, create file to cache.

      # Save current_pr_data for plotting task; do not mix with cached data that is reused w/newer PR commits
      self.create_json(self.current_pr_runtime_data, "current_pr_runtime_data")
      self.create_json(self.current_pr_mem_data, "current_pr_memory_data")

      # Create runtime/memory resource summaries to use in write_test_summary.py 
      self.create_json(self.runtime_results_by_machine, "runtime_results")
      self.create_json(self.mem_results_by_machine, "memory_results")
