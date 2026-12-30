#!/usr/bin/env python3
"""What a push or pull request changed since a commit CI has passed, one path per line.

    ci_changed.py > changed.txt        (EVENT, REPOSITORY, SHA, BRANCH, PR_BASE in the environment; needs gh)

A branch is compared with the commit of its last successful run, where that commit is an ancestor; else,
as for a new branch, one rebased, or one whose runs all failed or were canceled, with its merge base with
master. Not with the push before it: that push's run may have failed, or been canceled by this one, and
its changes would then never be tested while this run shows green. A successful run with nothing to do
counts, since it held everything since the one before it. Prints ALL, which runs everything, wherever the
question has no sure answer: a run by hand, a failed request, or GitHub's limit of 300 files.
"""
import json
import os
import subprocess
import sys
from urllib.parse import quote

ALL = ['ALL']
FILE_LIMIT = 300


def gh(path):
    """GitHub's answer to GET `path`, or None."""
    done = subprocess.run(['gh', 'api', path], capture_output=True, text=True)
    if done.returncode != 0:
        sys.stderr.write(f'ci_changed: {path}: {done.stderr.strip()}\n')
        return None
    return json.loads(done.stdout)


def paths(comparison):
    """The files of a comparison, a renamed one under both its names, or ALL."""
    files = comparison.get('files') or []
    if len(files) >= FILE_LIMIT:
        return ALL
    return sorted({f[key] for f in files for key in ('filename', 'previous_filename') if f.get(key)})


def changed(event, repository, sha, branch, pr_base, ask=gh):
    if event == 'workflow_dispatch':
        return ALL
    compare = f'repos/{repository}/compare/'
    if event == 'push':
        runs = ask(f'repos/{repository}/actions/workflows/ci.yml/runs?event=push&status=success&per_page=5'
                   f'&branch={quote(branch, safe="")}')
        for run in (runs or {}).get('workflow_runs', []):
            comparison = ask(f'{compare}{run["head_sha"]}...{sha}')
            if comparison and comparison.get('status') in ('ahead', 'identical'):
                sys.stderr.write(f'ci_changed: since {run["head_sha"]}, the last commit passed\n')
                return paths(comparison)
        if branch == 'master':
            return ALL
    base = pr_base if event == 'pull_request' else 'master'
    comparison = ask(f'{compare}{base}...{sha}')
    sys.stderr.write(f'ci_changed: since the merge base with {base}\n')
    return (paths(comparison) or ALL) if comparison else ALL


if __name__ == '__main__':
    env = os.environ
    print('\n'.join(changed(env['EVENT'], env['REPOSITORY'], env['SHA'], env['BRANCH'], env.get('PR_BASE', ''))))
