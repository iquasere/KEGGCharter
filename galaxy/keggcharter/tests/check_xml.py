"""
Run Galaxy's own schema/lint engine and render its Cheetah command template.
"""
from pathlib import Path
import json
import sys
from Cheetah.Template import Template
from galaxy.tool_util.lint import lint_tool_source
from galaxy.tool_util.parser import get_tool_source

root = Path(__file__).resolve().parents[1]
source = get_tool_source(str(root/'keggcharter.xml'))
if not lint_tool_source(source):
    sys.exit(1)

class Dataset(str):
    extra_files_path = '/job/report_extra'

rendered = str(Template(source.parse_command(), searchList=[{
    '__tool_directory__': '/tool', 'input': '/job/input.dat', 'settings': '/job/settings.json',
    'gallery': Dataset('/job/report.html'), 'manifest': '/job/manifest.json', 'run_log': '/job/log.txt',
}]))
assert '--threads "${GALAXY_SLOTS:-1}"' in rendered, rendered
assert "--gallery-assets '/job/report_extra'" in rendered, rendered
assert "--input '/job/input.dat'" in rendered, rendered
tests = source.parse_tests_to_dict()
assert len(tests['tests']) == 3
print('Galaxy XML lint/schema, command-template rendering and test parsing passed.')
