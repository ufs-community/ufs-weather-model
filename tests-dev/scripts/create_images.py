import os, sys
import logging
import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict
from .Manager import *

class PlotManager(Manager):
   """Manages information common to all plots.
   Attributes: 
      category:
      data: {'machine': 
               {'test': 
                  {'hash1': runtime1, 'hash2': runtime2}
                  }
               }
            }  
   """

   def __init__(self, category):
      """Create a Plot Manager object that holds data related to all plots. 
      Args:
         category (str): 'runtime' or 'memory'

      Returns:
         None.
      """
      super().__init__() # set hashes, machine list, categories
      self.pr_head_commit = self.set_pr_head()
      self.category = category

   def get_test_names(self):
      """Create a set containing all test names in current PR by extracting the tests (keys) 
      from data_by_machine
      Returns:
         all_tests (set[str]): All test names present in ``current_pr_data``; each machine
         maps test names to its current measurement.
      """
      all_tests = set()
      for data_by_machine in self.current_pr_data.values():
         all_tests.update(data_by_machine.keys())
      
      return all_tests

   def organize_data_by_test(self):
      """Creates new runtime/memory dictionaries that use test name as key and have data for each machine 
      under each test. 
      Returns:
         metrics (dict[str, dict[str, dict[str, int | None]]]): Runtime or memory values by
         test, machine, then commit. FOr example:
            {'datm_cdeps_ciceC_cfsr_intel': 
               {'nimbus': {'cb16f329': 188, 'ead2c35f': 188, ...}
               'gaeac6': {'cb16f329': 119, 'ead2c35f': 120, ...}}
            }
      """

      tests = self.get_test_names()

      metrics = {}

      for test in tests:
         for machine, test_data in self.historical_data.items():
            if test not in test_data:
               continue # No data to add
            else:
               metrics.setdefault(test, {}).update({machine: test_data[test]}) # Add historical test data
               metrics[test].setdefault(machine, {}).update({self.pr_head_commit: self.current_pr_data[machine].setdefault(test, None)}) # Add data for current PR
      
      return metrics
   
   def detect_statistical_anomalies(self, test_data):
      """Detect statistical anomalies, aka tests w/runtime or memory usage greater than 
      2 standard deviations above the mean.
      Args:
         test_data (list[int | float | None]): Historical measurements followed
            by the current PR measurement; historical entries may be ``None``.
      Returns:
         anomalies (list[bool]): One flag per input value; ``True`` means the value exceeds
         the historical mean plus two population standard deviations. ``None``
         measurements and the current PR value are excluded from threshold calculation.
      """

      # Filter out None values to compute stats on valid historical values 
      # (exclude PR head commit value from calculation using test_data[:-1])
      valid_data = [value for value in test_data[:-1] if value is not None]

      if not valid_data: # pragma: no cover
         return [False] * len(test_data)
      
      # Calculate threshold value (mean + 2*stdev) using only valid numbers (not Nones)
      mean = np.mean(valid_data, dtype=float)
      stdev = np.std(valid_data, dtype=float)
      threshold = mean + (2 * stdev)

      # Determine anomalies
      anomalies = [True if value is not None and value > threshold else False for value in test_data]

      return anomalies

   def rearrange_hashes(self):
      """Rearrange hashes for use in plotting function
      Returns:
         hashes (list[str]): Commit labels ordered oldest to newest, with ``"PR Head"``
         as the final label.
      """
      hashes = self.get_hashes().copy() # Default 30 hashes; change quantity in Manager utility function for consistency
      hashes.insert(0, "PR Head")
      hashes.reverse()
      return hashes

   def generate_figure(self, test):
      """Create and configure a matplotlib figure for one test.

      Args:
         test (str): Test name used in the title.

      Returns:
         plt (matplotlib.pyplot): The pyplot module after creating and formatting the
         current figure.
      """
      plt.figure(figsize=(14, 6), dpi=200)
      plt.title(f"{self.category} for {test}", fontsize=16)
      plt.xlabel("Commit Hash: oldest --> newest", fontsize=14)
      plt.ylabel(self.category, fontsize=14)
      plt.xticks(np.arange(len(self.hashes)), labels=self.hashes, rotation=45, fontsize=10)
      plt.yticks(fontsize=12)
      plt.grid(True, linestyle='--', alpha=0.5)

      return plt

   def add_test_metrics_by_machine(self, plt, test):
      """Add each machine's time series and anomaly markers to a test plot.

      Args:
         plt (module): Matplotlib pyplot interface with the test figure active.
         test (str): Test name whose metrics are stored in ``self.metrics``.
            Each machine maps commit labels to numeric measurements.

      Returns:
         matplotlib.pyplot: The pyplot module after plotting available machine
         series and adding a legend.
      """
      
      styles = ['o-', 's--', '^-', 'd:', 'x-.', 'v--', '*-', 'p:']
      # Add one line to the plot with data for each machine
      for i, machine in enumerate(self.metrics[test]):
         test_data = self.metrics[test][machine]

         # Map test data to commits, which are arranged in self.hashes from oldest to newest
         y = [test_data.get(self.pr_head_commit if hash == "PR Head" else hash, None) for hash in self.hashes]
         # Skip plotting if the machine has no valid data points
         if all(value is None for value in y):
            continue
         anomalies = self.detect_statistical_anomalies(y)
         
         x = self.hashes 
         
         plt.plot(x, y, styles[i % len(styles)], label=f"{machine}", linewidth=2, markersize=6)
         [plt.plot(x[idx], y[idx], 'ro', markersize=8) for idx, is_anomaly in enumerate(anomalies) if is_anomaly]
         
      plt.legend(fontsize=12)
      plt.tight_layout()

      return plt

   def save_plot_image(self, plt, test):
      """Save and close the current test plot as a category-specific PNG.

      Args:
         plt (module): Matplotlib pyplot interface containing the active figure.
         test (str): Test name used in the output filename.

      Returns:
         None. Saves ``plots/{test}_{category}.png`` and closes the figure.
      """
      png_path = f"plots/{test}_{self.category}.png"
      os.makedirs("plots", exist_ok=True)
      plt.savefig(png_path)
      plt.close()

   def load_data(self, file_path):
      """Load historical or current PR data from a JSON file.
      Args:
         file_path (str): Path to a JSON file.

      Returns:
         object: Decoded JSON value, typically a nested mapping of machines,
         tests, commits, and numeric values.
      """
      try:
         return self.load_json_from_file(file_path)
      except FileNotFoundError:
         logging.error(f"Could not load JSON file {file_path}.")
         sys.exit()

   def process_data(self):
      """
      Combines and manipulates the data to prepare it for plotting.

      Returns:
         None. Sets ``historical_data``, ``current_pr_data``, ``metrics`` (test
         to machine to commit-value mappings), and ordered ``hashes``.
      """
      self.historical_data = self.load_data(f"{os.environ.get('PLOT_DATA')}/historical_{self.category}.json")
      self.current_pr_data = self.load_data(f"{os.environ.get('PLOT_DATA')}/current_pr_{self.category}_data.json")
      self.metrics = self.organize_data_by_test()
      self.hashes = self.rearrange_hashes()

   def plot_results(self):
      """
      Generates anomaly-highlighted plots.

      Returns:
         None. Saves one PNG for each test in ``self.metrics``.
      """
      
      # Create one plot per test
      for test in self.metrics:
         plt = self.generate_figure(test)
         plt = self.add_test_metrics_by_machine(plt, test)
         self.save_plot_image(plt, test)


def main():
   """Generate runtime and memory plots from the configured JSON input files.

   Returns:
      PlotManager: The manager used for the final (memory) category.
   """

   for category in ["runtime", "memory"]:
      plot_manager = PlotManager(category)
      plot_manager.process_data()
      plot_manager.plot_results()

   return plot_manager

if __name__ == "__main__":

   main()