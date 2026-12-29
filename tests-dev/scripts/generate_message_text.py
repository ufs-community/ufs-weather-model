import os
from .Manager import *
from mdutils.mdutils import MdUtils
import logging
from datetime import datetime, timezone

class MessageManager(Manager):
   """The manager loads runtime and memory result data, identifies tests that
   repeatedly exceed the configured performance threshold, and writes the
   accumulated status to ``pr_post.md``.
   """

   def __init__(self):
      """Initialize message content and result mappings for both categories.

      Returns:
         None.
      """
      super().__init__()
      self.contents = {"runtime": {}, "memory": {}}
      self.results = {"runtime": {}, "memory": {}}
      self.message_content = ""

   def get_test_names(self, data):
         """Create a set containing all test names by extracting the tests (keys) from the data
         Args:
            data (dict[str, dict[str, object]]): Results keyed by machine, where
               each machine maps test names to result values.

         Returns:
            set[str]: Test names appearing on any machine.
         """
         all_tests = set()
         for data_by_machine in data.values():
            all_tests.update(data_by_machine.keys())
         
         return all_tests

   def organize_data_by_test(self, data):
         """Creates new runtime/memory dictionaries that use test name as key and have data for each machine 
         under each test. 
         Args:
            data (dict[str, dict[str, object]]): Machine-keyed results, shaped as
               ``{machine: {test_name: result}}``.

         Returns:
            results (dict[str, dict[str, object]]): Results transposed to
            ``{test_name: {machine: result}}``:
               {'datm_cdeps_ciceC_cfsr_intel': 
                  {'nimbus': {'cb16f329': 188, 'ead2c35f': 188, ...}
                  'gaeac6': {'cb16f329': 119, 'ead2c35f': 120, ...}}
               }
         """

         tests = self.get_test_names(data)

         results = {}

         for test in tests:
            for machine, test_data in data.items():
               if test not in test_data:
                  continue # No data to add
               else:
                  results.setdefault(test, {}).update({machine: test_data[test]})
                  
         return results

   def create_message_content(self, data, category):
      """If there are tests whose runtime/memory results are 2 standard deviations above the mean 
      for 3+ tests, append this information to self.message_content.

      Args:
         data (dict[str, dict[str, str]]): Statuses keyed by machine, then test;
            each status is normally a pass, warning, or failure symbol.
         category (str): Result category, normally ``"runtime"`` or ``"memory"``.

      Returns:
         None. Updates ``self.results[category]`` and appends any repeated
         failures to ``self.message_content``.
      """
      fail = '❌'
      self.results[category].update(self.organize_data_by_test(data))
      
      matching = {}
      for test, result in self.results[category].items(): 
         for machine, is_fail in result.items():
            if is_fail == fail:
               matching.setdefault(test, []).append(machine)
               
      if matching:
         self.message_content += f"\nFor the past three PRs, {category.upper()} has been greater than two standard deviations above the mean for the following tests: \n\n"
         for test, machines in matching.items():
            self.message_content+=f"  * {test}: {(", ").join(machines)}\n"

   def create_md_file(self):
      """Write the accumulated performance status as ``pr_post.md``.

      Returns:
         mdFile (MdUtils): Markdown document object containing the generated message.
      """
      mdFile = MdUtils(file_name='pr_post.md')
      if self.message_content:
         mdFile.write("### ⚠️ Test Suite Performance Threshold Exceeded")
         mdFile.new_paragraph(self.message_content)
         mdFile.new_paragraph("@gspetro-NOAA")
         mdFile.new_paragraph(f"Updated for commit {self.pr_head_commit[:8]} on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC.")
      else:
         mdFile.write("### ✅ Test Suite Performance")
         mdFile.new_paragraph(f"No tests with repeatedly high runtime or memory.")
         mdFile.new_paragraph(f"Updated for commit {self.pr_head_commit[:8]} on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC.")

      mdFile.create_md_file()

      return mdFile


def main():
   """Load runtime and memory result files and create the PR message.

   Returns:
      MdUtils: Markdown document object for the generated PR post.
   """
   
   message_manager = MessageManager()

   for category in message_manager.categories: 
      message_manager.contents[category].update(message_manager.load_json_from_file(os.environ.get(f"{category.upper()}_RESULTS")))
      message_manager.create_message_content(message_manager.contents[category], category)
      
   return message_manager.create_md_file()


if __name__ == "__main__":

   main()
