"""Generate a Markdown-formatted test summary used by test-resource-warning.yaml

This module processes test output files and converts them into a formatted Markdown document. 
It parses test output, creates structured Markdown files, and displays the results.
"""

from mdutils.mdutils import MdUtils
import argparse

def get_test_output(file_path):
   """Read test output and split it into chunks at each ``>`` separator.

   Args:
      file_path (str | pathlib.Path): Path to the captured test-output file.

   Returns:
      data (list[str]): Text chunks from the file, including any trailing empty chunk.
   """
   with open(file_path, 'r', encoding='utf-8') as file:
      data = file.read().split('>')

   return data

def create_mdFile(text):
   """Create a Markdown document with one paragraph per supplied text chunk.

   Args:
      text (iterable[str]): Text lines or chunks to append to the document.

   Returns:
      mdFile (MdUtils): Markdown document named ``test_summary.md``.
   """
   mdFile = MdUtils(file_name='test_summary.md', title=f'Test Summary')
   for line in text:
      mdFile.new_paragraph(f"{line}")
      mdFile.new_paragraph(f" ")

   return mdFile

def main():
   """Parse command-line options and print the generated test summary.
   """
   parser = argparse.ArgumentParser(description="Generate test summary markdown.")
   parser.add_argument("--file", type=str, default="output.txt", help="Path to the test output file.")
   args = parser.parse_args()

   data = get_test_output(args.file)
   mdFile = create_mdFile(data)
   print(mdFile.get_md_text())

if __name__ == "__main__":

   main()
