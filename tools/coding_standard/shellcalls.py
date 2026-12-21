#!/usr/bin/env python3
# Utility for detecting calls to popen() and system()
#
# Both run a command line with a shell.  New code should use the functions in
# the platform namespace instead, and file names in a command line for
# platform::popen() must be processed with platform::quote_filename().
# Calls that have been reviewed are listed under "allowed" below.
# Please note that whitespace changes to these calls require an update here.

import sys

if sys.version_info < (3, 9):
    sys.exit('This script must be run with Python 3.9 or later')

import os
import glob
import re
import yaml
import argparse

# allowed lines are listed by file name without folder, since the traditional
# make build copies files from package folders to the src folder
DEFAULT_CONFIG = """
recursive: true
include:
    - src/**
exclude:
    - "src/fmt/"
    - "src/platform."
patterns:
    - "*.h"
    - "*.cpp"
allowed:
    dump_movie.cpp:
        - fp = platform::popen(moviecmd, "w");
    input.cpp:
        - if (system(cmd.c_str()) != 0)
    lammps.cpp:
        - fp = platform::popen(pager,"w");
"""

COMMENT_OR_STRING = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\'',
                               re.DOTALL)
SHELL_CALL = re.compile(r'(?<![\w.>])_?w?(?:popen|system)\s*\(')

def check_file(path, allowed):
    with open(path, 'r', encoding='UTF-8', errors='replace') as f:
        text = f.read()

    # replace comments and strings with blanks, but keep the line numbers
    code = COMMENT_OR_STRING.sub(lambda m: re.sub(r'[^\n]', ' ', m.group(0)), text)

    errors = []
    permitted = allowed.get(os.path.basename(path), [])
    for lineno, (line, stripped) in enumerate(zip(text.split('\n'), code.split('\n')), 1):
        if SHELL_CALL.search(stripped) and line.strip() not in permitted:
            errors.append(lineno)
    return errors

def check_files(files, config, verbose=False):
    success = True
    for f in files:
        path = os.path.normpath(f)
        if verbose:
            print("Checking file:", path)

        for lineno in check_file(path, config['allowed']):
            print("[Error] Found call to popen() or system() @ {}:{}".format(path, lineno))
            success = False
    return success

def list_files(directory, config):
    files = []
    for base_path in config['include']:
        for pattern in config['patterns']:
            path = os.path.join(directory, base_path, pattern)
            files += glob.glob(path, recursive=config['recursive'])

    excluded = [os.path.join(directory, pattern) for pattern in config['exclude']]
    return sorted(f for f in files if not any(f.startswith(path) for path in excluded))

def main():
    parser = argparse.ArgumentParser(description='Utility for detecting calls to popen() and system() in LAMMPS')
    parser.add_argument('-c', '--config', metavar='CONFIG_FILE', help='location of a optional configuration file')
    parser.add_argument('-v', '--verbose', action='store_true', help='verbose output')
    parser.add_argument('DIRECTORY', help='directory (or file) that should be checked')
    args = parser.parse_args()
    lammpsdir = os.path.abspath(os.path.expanduser(args.DIRECTORY))

    if args.config:
        with open(args.config, 'r') as cfile:
            config = yaml.load(cfile, Loader=yaml.FullLoader)
    else:
        config = yaml.load(DEFAULT_CONFIG, Loader=yaml.FullLoader)

    files = list_files(lammpsdir, config) if os.path.isdir(lammpsdir) else [lammpsdir]
    if not check_files(files, config, args.verbose):
        print("File names in a command line must be processed with platform::quote_filename().")
        print("After a review, add the line to the list of allowed calls in", os.path.basename(__file__))
        sys.exit(1)

if __name__ == "__main__":
    main()
