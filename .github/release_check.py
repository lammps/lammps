#!/usr/bin/env python3
"""List the steps of a LAMMPS feature release that are done and those that are still missing.

    release_check.py [options] [<version>]      e.g. release_check.py 30Dec2026
    release_check.py --set <version>            change the version and the date in the source tree

Without a version the one in src/version.h is used.  The script follows the order of the steps in
.github/release_steps.md: the pull request with the version, the branch and the tag, the draft of the release on
GitHub with its files, and what has to be done after the publication.  It checks the LAMMPS source tree of the
current folder, or the tag when there is one, and otherwise only looks at public web pages.  Outside of a LAMMPS
source tree it uses the one that has the script.  It changes nothing, except with --set.

A draft is visible only to accounts with write access to the repository.  So either the GitHub CLI (gh) has to
be logged in with such an account, or the notes of the draft are given as a file with --notes.

Each step is reported as one of

    done   nothing to do
    TODO   missing or wrong
    look   needs a decision, e.g. because it cannot be decided by a program
    skip   cannot be checked here

The exit status is 0 when everything is done, 3 when something is missing, and 1 or 2 for errors.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request
from datetime import date

REPO = 'lammps/lammps'
GUI_REPO = 'lammps/lammps-gui'
API = 'https://api.github.com/repos/'
DOWNLOAD = 'https://download.lammps.org/'
MONTHS = ('January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October',
          'November', 'December')
VERSION = re.compile('([0-9]{1,2})(' + '|'.join(month[:3] for month in MONTHS) + ')([0-9]{4})')
# folders and types of the files with version markers, as in tools/coding_standard/versiontags.py
MARKER_FILES = [f'{folder}/**/*.{suffix}' for folder in ('doc/src', 'python', 'src')
                for suffix in ('c', 'cpp', 'h', 'md', 'py', 'rst', 'f90')]
MARKER = r'^( *\.\. +(version(changed|added|removed)|deprecated):: +)'
# the macros that register a style, and the name of its command in the index entries of the manual
STYLES = {'Angle': 'angle_style', 'Atom': 'atom_style', 'Body': 'body', 'Bond': 'bond_style', 'Command': '',
          'Compute': 'compute', 'Dihedral': 'dihedral_style', 'Dump': 'dump', 'Fix': 'fix',
          'Improper': 'improper_style', 'Integrate': 'run_style', 'KSpace': 'kspace_style',
          'Minimize': 'min_style', 'Pair': 'pair_style', 'Region': 'region'}
SUFFIXES = re.compile(r'/(gpu|intel|kk|kk/device|kk/host|omp|opt)$')


class Version:
    """the date of a release in all its spellings"""

    def __init__(self, text):
        match = VERSION.fullmatch(text.replace(' ', ''))
        if not match:
            sys.exit(f'"{text}" is not a version like 30Dec2026')
        self.day, self.year = int(match.group(1)), int(match.group(3))
        self.month = [month[:3] for month in MONTHS].index(match.group(2)) + 1
        try:
            self.iso = date(self.year, self.month, self.day).isoformat()
        except ValueError as error:
            sys.exit(f'"{text}" is not a date: {error}')
        self.name = f'{self.day}{match.group(2)}{self.year}'
        self.spaced = f'{self.day} {match.group(2)} {self.year}'
        self.long = f'{self.day} {MONTHS[self.month - 1]} {self.year}'
        self.tag = f'patch_{self.name}'


class Report:
    """the steps with their state; the hint says what to do"""

    def __init__(self):
        self.steps = []

    def section(self, title):
        print(f'\n{title}')

    def add(self, state, step, hint=''):
        self.steps.append((state, step))
        print(f'  [{state}] {step}')
        if hint and state != 'done':
            for line in hint.splitlines():
                print(f'         {line}')

    def check(self, good, step, hint=''):
        self.add('done' if good else 'TODO', step, hint)
        return good

    def count(self, state):
        return sum(1 for step in self.steps if step[0] == state)

    def finish(self):
        todo = [step for state, step in self.steps if state == 'TODO']
        print(f"\nsummary: {self.count('done')} done, {len(todo)} to do, {self.count('look')} to look at, "
              f"{self.count('skip')} not checked" + (f'; next: {todo[0]}' if todo else ''))
        return 3 if todo else 0


def git(*args, check=True):
    run = subprocess.run(['git', *args], capture_output=True, text=True, errors='replace', check=False)
    if check and run.returncode != 0:
        sys.exit(f"git {' '.join(args)} failed:\n{run.stderr.strip()}")
    return run.stdout if run.returncode == 0 else ''


def git_ok(*args):
    return subprocess.run(['git', *args], capture_output=True, check=False).returncode == 0


def source_tree():
    """the LAMMPS source tree of the current folder, or else the one that has this script"""
    folder = git('rev-parse', '--show-toplevel', check=False).rstrip('\n')
    if folder and all(os.path.isfile(os.path.join(folder, name)) for name in ('src/version.h', 'doc/lammps.1')):
        return folder
    return os.path.dirname(os.path.dirname(os.path.realpath(__file__)))


def fetch(url):
    """the content of a public page, or None when it does not exist"""
    request = urllib.request.Request(url, headers={'User-Agent': 'lammps-release-check'})
    try:
        with urllib.request.urlopen(request, timeout=60) as answer:
            return answer.read().decode('utf-8', errors='replace')
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise


def github(path):
    """an answer of the public GitHub API, or None when there is no such thing"""
    text = fetch(API + path)
    return None if text is None else json.loads(text)


def read(name, commit=''):
    """the content of a file in the source tree or in a commit"""
    if commit:
        return git('show', f'{commit}:{name}')
    with open(name, encoding='utf-8') as f:
        return f.read()


def tree_version():
    match = re.search(r'#define LAMMPS_VERSION "([^"]+)"', read('src/version.h'))
    return match.group(1) if match else ''


def previous_tag(version):
    """the tag of the feature release before this version, by date"""
    tags = []
    for tag in git('tag', '--list', 'patch_*').split():
        match = VERSION.fullmatch(tag[len('patch_'):])
        if match and Version(match.group(0)).iso < version.iso:
            tags.append((Version(match.group(0)).iso, tag))
    if not tags:
        sys.exit('No tags of earlier feature releases in this repository, "git fetch --tags" gets them')
    return max(tags)[1]


def version_places(version):
    """file, pattern of the line with the version, and the line for this version"""
    return [
        ('src/version.h', r'^#define LAMMPS_VERSION ".*"$', f'#define LAMMPS_VERSION "{version.spaced}"'),
        ('doc/lammps.1', r'^\.TH LAMMPS "1" ".*" ".*"$', f'.TH LAMMPS "1" "{version.long}" "{version.iso}"'),
        ('doc/lammps.1', r'^\\- Molecular Dynamics Simulator\.  Version .*$',
         f'\\- Molecular Dynamics Simulator.  Version {version.long}'),
        ('CITATION.cff', r'^version: ".*"$', f'version: "{version.name}"'),
        ('CITATION.cff', r'^date-released: ".*"$', f'date-released: "{version.iso}"'),
        ('codemeta.json', r'^  "datePublished": ".*",$', f'  "datePublished": "{version.iso}",'),
        ('codemeta.json', r'^  "version": ".*"$', f'  "version": "{version.name}"'),
    ]


def pending_markers(what='TBD', commit=''):
    """<file>:<line> of the version markers of the manual with this argument"""
    found = git('grep', '-n', '-E', f'{MARKER}{what}[[:space:]]*$', *([commit] if commit else []), '--',
                *(f':(glob){pattern}' for pattern in MARKER_FILES), check=False)
    return [':'.join(line.removeprefix(f'{commit}:').split(':', 2)[:2]) for line in found.splitlines()]


def set_version(version):
    """write the version and the date into all files that have them"""
    planned = tree_version().replace(' ', '')
    replace = ['TBD']
    # a date that was set before for a release that was not made on that day
    if planned != version.name and not git_ok('rev-parse', '-q', '--verify', f'refs/tags/patch_{planned}'):
        replace.append(planned)
    markers = {place.rsplit(':', 1)[0] for what in replace for place in pending_markers(what)}
    for name in sorted(markers):
        text = read(name)
        for what in replace:
            text = re.sub(f'{MARKER}{what}[ \t]*$', lambda match: match.group(1) + version.name, text,
                          flags=re.MULTILINE)
        with open(name, 'w', encoding='utf-8') as f:
            f.write(text)
        print(f'version markers: {name}')
    for name, pattern, line in version_places(version):
        text, count = re.subn(pattern, lambda _, line=line: line, read(name), flags=re.MULTILINE)
        if count != 1:
            sys.exit(f'{name} has {count} lines like {pattern}')
        if name == 'src/version.h':
            text = re.sub(r'^#define LAMMPS_UPDATE .*\n', '', text, flags=re.MULTILINE)
        with open(name, 'w', encoding='utf-8') as f:
            f.write(text)
        print(f'{name}: {line}')


def style_names(commit):
    """(command, name) of all styles without a suffix that the headers of this commit register"""
    found = git('grep', '-h', '-E', r'^ *[A-Z][A-Za-z]+Style\([^,]+,[^)]*\);?', commit, '--', 'src/*.h', check=False)
    styles = set()
    for kind, name in re.findall(r'^ *([A-Z][A-Za-z]+)Style\(([^,]+),', found, re.MULTILINE):
        name = name.strip()
        # names in upper case are internal
        if kind in STYLES and name == name.lower() and not SUFFIXES.search(name):
            styles.add((STYLES[kind], name))
    return styles


def undocumented_styles(last, version, commit):
    """new styles whose page in the manual has no version marker for this release"""
    pages = {}
    for line in git('grep', '-E', r'^ *\.\. index:: ', commit or 'HEAD', '--', 'doc/src/*.rst').splitlines():
        _, name, entry = line.split(':', 2)
        pages.setdefault(entry.split('index::', 1)[1].strip(), name)
    missing = []
    for command, name in sorted(style_names(commit or 'HEAD') - style_names(last)):
        entry = f'{command} {name}'.strip()
        page = pages.get(entry)
        if not page:
            missing.append(f'{entry}: no index entry in the manual')
        elif not re.search(f'{MARKER}(TBD|{version.name})', read(page, commit), re.MULTILINE):
            missing.append(f'{entry}: {page}')
    return missing


def merged_pulls(last, commit):
    """{number: title} of the pull requests merged since the last release"""
    pulls = {}
    log = git('-c', 'log.showSignature=false', 'log', '--first-parent', '--format=%s%x09%b%x00', f'{last}..{commit}')
    for entry in log.split('\0'):
        subject, _, body = entry.strip().partition('\t')
        match = re.match(r'Merge pull request #([0-9]+) from (\S+)', subject)
        if match and match.group(2).endswith('/next_release'):
            # the pull request with the version
            continue
        if match:
            title = body.strip().splitlines()
            pulls[int(match.group(1))] = title[0] if title else match.group(2)
        else:
            match = re.search(r'^(.*) \(#([0-9]+)\)$', subject)
            if match:
                pulls[int(match.group(2))] = match.group(1)
    return pulls


def check_tree(report, version, last):
    """the version and other settings in the source tree, or in the release when it has a tag already"""
    commit = version.tag if git_ok('rev-parse', '-q', '--verify', f'refs/tags/{version.tag}') else ''
    report.section('Pull request for the release (branch next_release)' + (f', from {commit}' if commit else ''))
    for name, pattern, line in version_places(version):
        found = re.findall(pattern, read(name, commit), re.MULTILINE)
        report.check(found == [line], f'{name}: {line.strip().strip(",")}',
                     f"has: {found[0].strip() if found else 'no such line'}; "
                     f'"release_check.py --set {version.name}" changes all files')
    report.check('LAMMPS_UPDATE' not in read('src/version.h', commit), 'src/version.h: no line with LAMMPS_UPDATE')
    markers = pending_markers(commit=commit)
    report.check(not markers, 'no version markers with TBD', f'{len(markers)} left, --set changes them')
    missing = undocumented_styles(last, version, commit)
    report.add('look' if missing else 'done', 'new styles have a version marker in the manual', '\n'.join(missing))

    match = re.search(r'lammps-gui\.git\s+GIT_TAG (\S+)', read('cmake/Modules/Packaging.cmake', commit))
    tag = match.group(1) if match else ''
    step = f'cmake/Modules/Packaging.cmake: LAMMPS-GUI {tag or "(no GIT_TAG found)"}'
    release = github(f'{GUI_REPO}/releases/tags/{tag}') if re.fullmatch(r'v[0-9.]+', tag) else None
    if report.check(release and release.get('immutable'), f'{step} is a published, immutable release',
                    'use the tag of a release of LAMMPS-GUI'):
        latest = github(f'{GUI_REPO}/releases/latest')['tag_name']
        if not commit:
            report.check(tag == latest, f'{step} is the latest release', f'the latest one is {latest}')
    return tag


def remote_refs():
    """{name: commit} of the branches and tags on GitHub, a tag with ^{} has the commit"""
    refs = {}
    for line in git('ls-remote', f'https://github.com/{REPO}.git').splitlines():
        commit, name = line.split('\t')
        refs[name] = commit
    return refs


def check_builds(report, commit):
    """the results of all tests of a commit that are reported to GitHub"""
    results = {}
    for page in range(1, 6):
        answer = github(f'{REPO}/commits/{commit}/status?per_page=100&page={page}')
        for status in answer['statuses']:
            results.setdefault(status['context'], status['state'])
        if len(answer['statuses']) < 100:
            break
    for run in github(f'{REPO}/commits/{commit}/check-runs?per_page=100')['check_runs']:
        good = run['conclusion'] in ('success', 'neutral', 'skipped')
        results[run['name']] = 'pending' if run['status'] != 'completed' else 'success' if good else 'failure'
    bad = sorted(f'{name}: {state}' for name, state in results.items() if state != 'success')
    step = f'all tests of {commit[:10]} passed ({len(results)} results on GitHub)'
    if not results:
        report.add('TODO', step, 'none yet')
    else:
        report.check(not bad, step, '\n'.join(bad))


def check_branch(report, version, refs):
    """the branch release and the tag; returns the commit of the release"""
    report.section('Branch and tag')
    develop, branch = refs['refs/heads/develop'], refs['refs/heads/release']
    tagged = refs.get(f'refs/tags/{version.tag}^{{}}')
    commit = tagged or develop
    if not git_ok('cat-file', '-e', f'{develop}^{{commit}}') or not git_ok('cat-file', '-e', f'{branch}^{{commit}}'):
        report.add('skip', 'the branch release', 'this repository is not up to date with GitHub, use "git fetch"')
        return commit
    merged = f'"{version.spaced}"' in git('show', f'{commit}:src/version.h')
    report.check(merged, f'the pull request with version {version.spaced} is merged into develop')
    check_builds(report, commit)
    report.check(git_ok('merge-base', '--is-ancestor', branch, develop), 'release can move forward to develop',
                 'release has commits that are not in develop')
    report.check(tagged, f'the tag {version.tag} is on GitHub', f'git tag -s -m "LAMMPS feature release '
                 f'{version.long}" {version.tag}')
    if not tagged:
        if f'refs/tags/{version.tag}' in refs:
            report.add('TODO', f'the tag {version.tag} is signed', 'it is a tag without message and signature')
        return commit
    report.check(branch == tagged, 'release is at the tag',
                 f'release: {branch[:10]}, tag: {tagged[:10]}; push both together')
    signature = github(f"{REPO}/git/tags/{refs[f'refs/tags/{version.tag}']}")['verification']
    report.check(signature['verified'], f'the tag {version.tag} has a valid signature', signature['reason'])
    page = fetch('https://docs.lammps.org/Manual.html') or ''
    report.check(version.name in page, f'https://docs.lammps.org/ has the version {version.name}',
                 'if the tag was pushed after the branch, force a build of manual-release')
    return commit


def draft_with_gh(version):
    """the release with this tag or name as an account with write access sees it, or None"""
    run = subprocess.run(['gh', 'api', '--paginate', '--jq', '.[] | @json', f'repos/{REPO}/releases'],
                         capture_output=True, text=True, check=False)
    if run.returncode != 0:
        return None
    for line in run.stdout.splitlines():
        release = json.loads(line)
        if release['tag_name'] == version.tag or version.long in (release['name'] or ''):
            return release
    return None


def check_notes(report, version, notes, gui, last, commit):
    report.check(re.search('^## Changelog', notes, re.MULTILINE), 'the notes have a headline "## Changelog"')
    report.check(f'{last}...{version.tag}' in notes, f'the notes link to the changes {last}...{version.tag}')
    listed = {int(number) for number in re.findall(r'#([0-9]+)', notes)}
    listed.update(int(number) for number in re.findall(rf'{REPO}/pull/([0-9]+)', notes))
    missing = {number: title for number, title in merged_pulls(last, commit).items() if number not in listed}
    report.check(not missing, 'the notes have all merged pull requests',
                 '\n'.join(f'#{number} {title}' for number, title in sorted(missing.items())))
    versions = set(re.findall(r'lammps-gui-(v[0-9.]+[0-9])|LAMMPS-GUI (v[0-9.]+[0-9])', notes))
    versions = {first or second for first, second in versions}
    report.check(versions == {gui}, f'the notes name LAMMPS-GUI {gui}', f"they have {', '.join(sorted(versions))}")
    names = set(re.findall(r'(?:lammps-src|lammps-linux-x86_64|Manual|GUI)-(\w+)\.', notes))
    report.check(names == {version.name}, f'the names of the files in the notes have {version.name}',
                 f"they have {', '.join(sorted(names))}")
    empty = re.findall(r'^(## [^\n]*)\n\s*(?:TBA|TBD)?\s*(?=^## |\Z)', notes, re.MULTILINE)
    report.check(not empty, 'no part of the notes is empty', '\n'.join(empty))


def release_files(version, gui):
    return [f'lammps-src-{version.name}.tar.gz', f'lammps-linux-x86_64-{version.name}.tar.gz',
            f'LAMMPS-Linux-x86_64-GUI-{version.name}.flatpak', f'LAMMPS-Linux-x86_64-GUI-{version.name}.tar.gz',
            f'LAMMPS-macOS-multiarch-GUI-{version.name}.dmg', f'LAMMPS-Win10-x64-GUI-{version.name}.exe',
            f'Manual-{version.name}.pdf', f'lammps-gui-{gui}.pdf']


def check_files(report, version, release, gui):
    assets = {asset['name']: asset for asset in release['assets'] if asset['state'] == 'uploaded'}
    wanted = release_files(version, gui)
    missing = [name for name in wanted if name not in assets]
    report.check(not missing, f'the {len(wanted)} files are attached', '\n'.join(missing))
    sums = ('SHA256SUMS', 'SHA256SUMS.asc')
    extra = sorted(name for name in assets if name not in wanted and name not in sums)
    if extra:
        report.add('look', 'other files are attached', '\n'.join(extra))
    step = 'the signed checksums belong to the attached files'
    if any(name not in assets for name in sums):
        report.add('TODO', step, f'bash .github/release_checksums.sh {version.tag}, as the last step')
        return
    with tempfile.TemporaryDirectory() as folder:
        for name in sums:
            with open(os.path.join(folder, name), 'wb') as f:
                subprocess.run(['gh', 'api', '-H', 'Accept: application/octet-stream',
                                f"repos/{REPO}/releases/assets/{assets[name]['id']}"], stdout=f, check=True)
        listed = dict(reversed(line.split(maxsplit=1)) for line in read(os.path.join(folder, sums[0])).splitlines())
        digests = {name: asset['digest'].replace('sha256:', '') for name, asset in assets.items() if name not in sums}
        report.check(listed == digests, step, 'make and upload them again with .github/release_checksums.sh')
        if not shutil.which('gpg'):
            report.add('skip', 'the signature of the checksums', 'no gpg here')
            return
        good = subprocess.run(['gpg', '--verify', os.path.join(folder, sums[1]), os.path.join(folder, sums[0])],
                              capture_output=True, check=False).returncode == 0
        report.check(good, 'the signature of the checksums is good')


def check_draft(report, version, args, gui, last, commit):
    """the notes and the files; returns whether the release is published"""
    report.section('Release on GitHub')
    release = None if args.notes else draft_with_gh(version) if shutil.which('gh') else None
    published = github(f'{REPO}/releases/tags/{version.tag}')
    if release:
        report.check(release['tag_name'] == version.tag, f'the release has the tag {version.tag}',
                     f"it has: {release['tag_name'] or 'none'}")
        report.check(release['prerelease'], 'the release is a pre-release')
        check_notes(report, version, release['body'] or '', gui, last, commit)
        check_files(report, version, release, gui)
    elif args.notes:
        check_notes(report, version, read(args.notes), gui, last, commit)
        report.add('skip', 'the settings and the files of the draft', 'needs gh with write access')
    else:
        report.add('skip', 'the draft of the release', 'not visible here: use gh with write access, or --notes')
    report.check(published, 'the release is published', 'the last step, nothing can be changed afterwards')
    if published:
        report.check(published.get('immutable'), 'the release is immutable')
    return bool(published)


def check_afterwards(report, version, refs, published):
    report.section('After the publication')
    if not published:
        report.add('skip', 'development version, download server and homepage', 'after the publication')
        return
    develop = fetch(f"https://raw.githubusercontent.com/{REPO}/{refs['refs/heads/develop']}/src/version.h") or ''
    report.check('#define LAMMPS_UPDATE "Development"' in develop,
                 'src/version.h on develop has LAMMPS_UPDATE "Development" again')
    # a page has the name twice: of the file and of the link for the latest one
    for folder, name in (('tars', f'lammps-{version.name}.tar.gz'), ('tars', f'Manual-{version.name}.pdf'),
                         ('packages/static', f'lammps-linux-x86_64-{version.name}.tar.gz'),
                         ('packages/linux', f'LAMMPS-Linux-x86_64-GUI-{version.name}.tar.gz'),
                         ('packages/flatpak', f'LAMMPS-Linux-x86_64-GUI-{version.name}.flatpak'),
                         ('packages/macos', f'LAMMPS-macOS-multiarch-GUI-{version.name}.dmg'),
                         ('packages/windows', f'{version.iso}/LAMMPS-Win10-x64-GUI-{version.name}.exe')):
        page = fetch(f'{DOWNLOAD}{folder}/') or ''
        report.check(name in page, f'{DOWNLOAD}{folder}/ has {name}')
    page = fetch('https://www.lammps.org/download/') or ''
    report.check(version.spaced in page, f'https://www.lammps.org/download/ has {version.spaced}')
    page = fetch(f'https://www.lammps.org/news/{version.iso}-feature-release/')
    report.check(page, f'https://www.lammps.org/news/ has {version.iso}-feature-release')
    report.add('look', 'Steve Plimpton knows about the release, for the list of contributors')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('version', nargs='?', help='the version, e.g. 30Dec2026')
    parser.add_argument('--set', action='store_true', help='write the version into the source tree')
    parser.add_argument('--notes', metavar='FILE', help='file with the notes of the draft release')
    args = parser.parse_args()
    if args.notes:
        args.notes = os.path.abspath(args.notes)
    tree = source_tree()
    os.chdir(tree)
    if args.set and not args.version:
        parser.error('--set needs a version')
    version = Version(args.version or tree_version())
    branch = git('branch', '--show-current', check=False).strip()
    print(f'source tree: {tree}' + (f', branch {branch}' if branch else ''))
    if args.set:
        set_version(version)
        return 0

    last = previous_tag(version)
    print(f'LAMMPS feature release {version.long}, after {last}')
    report = Report()
    try:
        gui = check_tree(report, version, last)
        refs = remote_refs()
        commit = check_branch(report, version, refs)
        published = check_draft(report, version, args, gui, last, commit)
        check_afterwards(report, version, refs, published)
    except (urllib.error.URLError, TimeoutError) as error:
        print(f'\nCannot continue, since a web page could not be read: {error}')
        return 1
    return report.finish()


if __name__ == '__main__':
    sys.exit(main())
