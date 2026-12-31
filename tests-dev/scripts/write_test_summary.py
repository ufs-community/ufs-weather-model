import os
from mdutils.mdutils import MdUtils
import pandas as pd
from .Manager import *

class HTMLBuilder(Manager):

   def __init__(self):
      """Initialize the manager and create its markdown summary document.
      """
      super().__init__() # set hashes, machine list, categories
      self.set_mdFile()

   def set_mdFile(self):
      """Create a ``summary.md`` document with the configured PR number.
      """
      pr_num = os.environ.get('PR_NUM')
      self.mdFile = MdUtils(file_name='summary.md', title=f'Test Summary for PR #{pr_num}')

   def get_mdFile(self):
      """Get the markdown document being assembled.

      Returns:
         MdUtils: The current summary document.
      """
      return self.mdFile

   def add_legend(self, category):
      """Append a legend with explanations for each result category to the document.

      Args:
         category (str): Category label, usually ``"runtime"`` or ``"memory"``.

      Returns:
         None. Appends the legend to ``self.mdFile``.
      """
      self.mdFile.new_paragraph("<h4>Key:</h4>")
      self.mdFile.new_paragraph(f"&nbsp;&nbsp;&nbsp;&nbsp;✅ = NORMAL {category}: {category.title()} falls within two standard deviations of the mean.")
      self.mdFile.new_paragraph(f"&nbsp;&nbsp;&nbsp;&nbsp;⚠️ = {category.title()} WARNING: {category.title()} is greater than two standard deviations above the mean.")
      self.mdFile.new_paragraph(f"&nbsp;&nbsp;&nbsp;&nbsp;❌ = {category.title()} FAIL: For the past 3+ PRs, {category} has been greater than two standard deviations above the mean.")
      self.mdFile.new_paragraph(f"&nbsp;&nbsp;&nbsp;&nbsp;N/A = Test does not run on this machine.")
      self.mdFile.new_paragraph('\n')

   def build_content(self, category):
      """Load the runtime or memory results dictionary, convert to dataframe, and return the results.
      Args:
         category (str): ``"runtime"`` or ``"memory"``; selects the results path
            from the corresponding ``*_RESULTS`` environment variable.

      Returns:
         pandas.DataFrame: Rows are test names plus a platform-total row;
         columns are configured machines plus ``"Passing"`` (percentage). Missing machine/test
         combinations are marked ``"N/A"``.
      """

      contents = self.load_json_from_file(os.environ.get(f"{category.upper()}_RESULTS"))
      results = pd.DataFrame()

      for machine in contents:
         
         machine_results = pd.DataFrame.from_dict(contents[machine], orient='index', columns=[machine])
         results = pd.merge(results, machine_results, left_index=True, right_index=True, how='outer').fillna("N/A")

      results = self._count_passes_per_test(results)
      results = pd.concat([results, self._count_passes_per_machine(results)])

      return results

   def write_content(self,data,category):
      """Append warning/failure rows and the platform summary row as a table.

      Args:
         data (pandas.DataFrame): Results indexed by test, with machine columns
            and a ``"Passing"`` column; includes ``"Platform Total (Passing):"``.
         category (str): ``"runtime"`` or ``"memory"``, used to build plot links.

      Returns:
         None. Writes the selected rows to ``self.mdFile``.
      """
      # Create contents list starting with header row
      contents = ["Test"] + self.machines + ["Passing"]

      # Create table starting with one row (header)
      rows = 1
      for index, row in data.iterrows():
         warn = '⚠️'
         fail = '❌'
         # If there is a warn or fail in the row, add the row to contents to be printed; also add summary row
         if (data.loc[index] == warn).any() or (data.loc[index] == fail).any() or (index == 'Platform Total (Passing):'):
            rows += 1
            if (index != 'Platform Total (Passing):'):
               img_link = f"[{str(index)}](https://raw.githubusercontent.com/wiki/NOAA-EPIC/ufs-weather-model/plots/{str(index)}_{category}.png)"
               contents.append(img_link)
            else: 
               contents.append(index)
            for item in row:
               contents.append(item)

      self.mdFile.new_table(columns=(len(self.machines) + 2), rows=rows, text_align='center', text=contents)
      self.mdFile.new_paragraph('\n')
      self.mdFile.write('</details>')

   def _count_passes_per_machine(self,data):
      """Determines percentage of passing tests on each machine and produces a row with the totals.
      Args:
         data (pandas.DataFrame): Test-indexed table whose machine columns contain
            pass/warning/fail symbols or ``"N/A"``.

      Returns:
         pandas.DataFrame: One row indexed by ``"Platform Total (Passing):"``,
         with formatted pass percentages for each machine and an empty
         ``"Passing"`` cell.
      """

      # Counts for passing tests
      passing_tests_by_machine = round((data.eq('✅').sum(axis=0)/data.ne('N/A').sum(axis=0) * 100),1).astype(str)
      for machine in passing_tests_by_machine.index:
         passing_tests_by_machine[machine] = f"**{machine.upper()}:** " + passing_tests_by_machine[machine] + "% passing"
      passing_tests_by_machine.name = 'Platform Total (Passing):'
      # Set bottom right corner to empty string
      passing_tests_by_machine.loc['Passing'] = ''
      machine_total = pd.DataFrame(passing_tests_by_machine).T
      
      return machine_total

   def _count_passes_per_test(self,data):
      """Determines percentage of platforms on which a given test passes and adds a column to the table.
      Args:
         data (pandas.DataFrame): Test-indexed table whose machine columns contain
            pass/warning/fail symbols or ``"N/A"``.

      Returns:
         pandas.DataFrame: Input table with a ``"Passing"`` column containing
         each test's percentage of configured platforms with a passing status.
      """

      passing_tests = (round((data.eq('✅').sum(axis=1) / data.ne('N/A').sum(axis=1) * 100),1))
      passing_tests = passing_tests.astype(str).add('%')
      passing_tests.name = 'Passing'
      data = pd.merge(data, pd.DataFrame(passing_tests.astype(str)), left_index=True, right_index=True, how='inner')

      return data

   def create_summary(self):
      """Construct a complete summary.md file by appending a header and legend 
      and calling write_contents() to add the runtime/memory data table to the file.
      
      Returns:
         None. Appends one results section for each entry in ``self.categories``
         to ``self.mdFile``.
      """

      for category in self.categories: 
         # Create <details> section with legend
         self.mdFile.write(f"<details><summary><h3>{category.upper()} Results Summary</h3></summary>")
         self.mdFile.new_paragraph('\n')
         self.add_legend(category)

         # Create a DataFrame w/the runtime/memory results content
         data = self.build_content(category)

         # Write the content to a file
         self.write_content(data,category)

def main(): # pragma: no cover
   """Build the runtime and memory summary and print its markdown contents.

   Returns:
      None.
   """

   html_builder = HTMLBuilder()
   html_builder.create_summary()
   print(html_builder.get_mdFile().get_md_text())

if __name__ == "__main__": # pragma: no cover
   
   main()
