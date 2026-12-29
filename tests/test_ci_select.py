"""What CI runs for a change (.github/ci_changed.py, .github/ci_select.py). Standard library only; reads the
repository's own CMakeLists.txt, from the source root, but needs no build."""
import contextlib
import io
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / '.github'))
import ci_changed
import ci_select


def github(good=(), compare=None):
    """An `ask` for ci_changed: the branch's successful runs, and {base: comparison} or a comparison for any."""
    def ask(path):
        if '/actions/' in path:
            return {'workflow_runs': [{'head_sha': sha} for sha in good]}
        base = path.split('/compare/')[1].split('...')[0]
        return (compare or {}).get(base)
    return ask


def files(*names, status='ahead'):
    return {'status': status, 'files': [{'filename': n} for n in names]}


class ChangedTests(unittest.TestCase):
    def changed(self, ask, event='push', branch='topic', pr_base=''):
        with contextlib.redirect_stderr(io.StringIO()):
            return ci_changed.changed(event, 'o/r', 'head', branch, pr_base, ask)

    def test_a_canceled_or_failed_push_stays_in_the_comparison(self):
        # src/tones.cpp was pushed, its run canceled by the push of tools/route.cpp: neither succeeded.
        ask = github(good=['old'], compare={'old': files('src/tones.cpp', 'tools/route.cpp'),
                                            'master': files('a', 'src/tones.cpp', 'tools/route.cpp')})
        self.assertEqual(self.changed(ask), ['src/tones.cpp', 'tools/route.cpp'])

    def test_a_new_or_rebased_branch_is_compared_with_master(self):
        since_master = files('src/tones.cpp')
        self.assertEqual(self.changed(github(compare={'master': since_master})), ['src/tones.cpp'])
        rebased = github(good=['old'], compare={'old': files('docs/THEORY.md', status='diverged'), 'master': since_master})
        self.assertEqual(self.changed(rebased), ['src/tones.cpp'])

    def test_no_sure_answer_runs_everything(self):
        self.assertEqual(self.changed(github()), ['ALL'])                                     # the request failed
        self.assertEqual(self.changed(lambda path: None), ['ALL'])
        self.assertEqual(self.changed(github(compare={'master': files()})), ['ALL'])
        many = files(*(f'docs/{i}.md' for i in range(300)))
        self.assertEqual(self.changed(github(good=['old'], compare={'old': many})), ['ALL'])  # the list is cut there
        self.assertEqual(self.changed(github(compare={'master': files('x')}), branch='master'), ['ALL'])
        self.assertEqual(self.changed(None, event='workflow_dispatch'), ['ALL'])

    def test_a_commit_that_passed_needs_nothing_again(self):
        self.assertEqual(self.changed(github(good=['head'], compare={'head': files(status='identical')})), [])

    def test_a_forks_pull_request_is_compared_with_its_base(self):
        # A branch of the fork may be named as one here: its runs are not asked for.
        ask = github(good=['old'], compare={'old': files('x'), 'base': files('src/tones.cpp')})
        self.assertEqual(self.changed(ask, event='pull_request', pr_base='base'), ['src/tones.cpp'])

    def test_a_renamed_file_counts_under_both_names(self):
        moved = {'status': 'ahead', 'files': [{'filename': 'docs/old.cpp', 'previous_filename': 'src/tones.cpp'}]}
        self.assertEqual(self.changed(github(good=['old'], compare={'old': moved})), ['docs/old.cpp', 'src/tones.cpp'])


class JobTests(unittest.TestCase):
    def jobs(self, *changed):
        return {job for job, needed in ci_select.jobs(list(changed)).items() if needed}

    def test_jobs(self):
        self.assertEqual(self.jobs('docs/THEORY.md', 'README.md', 'mcp/README.md'), set())
        self.assertEqual(self.jobs('src/tones.cpp'), {'build'})
        self.assertEqual(self.jobs('mcp/niceops_mcp/runs.py'), {'python'})
        self.assertEqual(self.jobs('tests/test_fidelity_tools.py', 'docs/MANUAL.md'), {'python'})
        for path in ('src/gpu/kernels/wedge.h', 'src/point_paths.cpp', 'src/fdtd.hpp', 'tests/test_gpu.cpp'):
            self.assertEqual(self.jobs(path), {'build', 'gpu'}, path)
        self.assertEqual(self.jobs('.github/workflows/ci.yml'), {'build', 'python', 'gpu'})
        self.assertEqual(self.jobs('ALL'), {'build', 'python', 'gpu'})

    def test_the_gpu_patterns_name_files_that_exist(self):
        for pattern in ci_select.GPU:
            for name in re.findall(r'\(([a-z_|]+)\)', pattern):
                for stem in name.split('|'):
                    self.assertTrue(list((ROOT / 'src').glob(f'{stem}.[ch]pp')), stem)


class SelectTests(unittest.TestCase):
    """main() over a build of three tests: a run of niceops, the comparison that reads it, and a tool's."""
    TESTS = [
        {'name': 'run', 'command': ['/b/niceops', '-o', 'integrated/run.csv'],
         'properties': [{'name': 'FIXTURES_SETUP', 'value': ['made']}]},
        {'name': 'run_golden', 'command': ['/b/golden_compare', 'integrated/run.csv', 'golden/run.csv'],
         'properties': [{'name': 'FIXTURES_REQUIRED', 'value': ['made']}]},
        {'name': 'fdtd_refuses', 'command': ['/b/niceops_fdtd_field']},
    ]

    def select(self, *changed):
        with tempfile.TemporaryDirectory() as folder, contextlib.chdir(ROOT), \
                mock.patch.object(ci_select, 'load_tests', return_value=[dict(t) for t in self.TESTS]):
            paths, out = Path(folder, 'changed'), Path(folder, 'tests')
            paths.write_text('\n'.join(changed))
            printed = io.StringIO()
            with mock.patch.object(sys, 'argv', ['ci_select.py', str(paths), 'build', str(out)]), \
                    contextlib.redirect_stdout(printed), contextlib.redirect_stderr(io.StringIO()):
                ci_select.main()
            answer = dict(line.split('=', 1) for line in printed.getvalue().splitlines())
            return answer['mode'], answer['targets'].split(), out.read_text().split()

    def test_a_library_change_runs_everything(self):
        for path in ('src/tones.cpp', 'CMakeLists.txt', 'tests/data/tones_line.csv', 'ALL'):
            mode, _, tests = self.select('tools/fdtd_field.cpp', path) if path != 'ALL' else self.select('ALL')
            self.assertEqual((mode, len(tests)), ('all', 3), path)

    def test_a_binary_no_test_runs_is_built(self):
        # In truth niceops_ray_geometry has a test; none of the three here calls either.
        for name in ('benchmark', 'ray_geometry'):
            self.assertEqual(self.select(f'tools/{name}.cpp'), ('subset', [f'niceops_{name}'], []))

    def test_a_binary_runs_its_tests_and_what_reads_them(self):
        self.assertEqual(self.select('tools/fdtd_field.cpp'), ('subset', ['niceops_fdtd_field'], ['fdtd_refuses']))
        self.assertEqual(self.select('src/niceops_main.cpp'),
                         ('subset', ['golden_compare', 'niceops'], ['run', 'run_golden']))

    def test_a_golden_runs_what_names_it(self):
        self.assertEqual(self.select('golden/run.csv'), ('subset', ['golden_compare', 'niceops'], ['run_golden']))

    def test_documentation_and_python_run_nothing(self):
        self.assertEqual(self.select('docs/MANUAL.md', 'mcp/niceops_mcp/runs.py', 'tools/regrid_emission_samples.py'),
                         ('none', [], []))


if __name__ == '__main__':
    unittest.main()
