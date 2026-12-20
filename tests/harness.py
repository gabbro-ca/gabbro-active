# the tests' common ground: rsf in and out through the core's reader, the tools run, and the checks counted.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: original work.
'''
the tests' common ground: each tests/test_<tool>.py writes its inputs
through the core's rsf writer (the core checkout named by --core, at
the pin), runs the tool from the build named by --build in a scratch
folder of its own, reads the output back, and counts its checks here.

    h = Harness.from_argv('picktable')
'''
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


class Harness:
    def __init__(self, tool, build, core):
        self.tool   = tool
        self.build  = Path(build).resolve()
        self.core   = Path(core).resolve()
        self.work   = Path(tempfile.mkdtemp(prefix=f'gb-{tool}-'))
        self.env    = dict(os.environ, GB_DATAPATH=str(self.work / 'datapath'),
                           PATH=f'{self.build}{os.pathsep}{os.environ.get("PATH", "")}')
        (self.work / 'datapath').mkdir()
        sys.path.insert(0, str(self.core / 'python'))
        from gabbro.io import rsf
        self.rsf    = rsf
        self.fails  = []
        self.checks = 0
        self.n      = 0

    @classmethod
    def from_argv(cls, tool):
        ap = argparse.ArgumentParser()
        ap.add_argument('--build', default='build')
        ap.add_argument('--core', default='build-core')
        args = ap.parse_args()
        return cls(tool, args.build, args.core)

    def check(self, name, ok, detail=''):
        self.checks += 1
        if not ok:
            self.fails.append(name)
            print(f'  FAIL {name}: {detail}')

    def write(self, name, arr, axes=None, keys=None):
        '''arr in numpy order (..., n1), axes reversed into rsf; axes,
        when given, are (n, d, o) from axis 1 up.'''
        path = self.work / name
        if axes is None:
            axes = [(n, 1.0, 0.0) for n in arr.shape[::-1]]
        with self.rsf.create(path, axes, dtype=str(arr.dtype), pack=True,
                             keys=keys) as g:
            g[:] = arr
        return str(path)

    def out(self):
        self.n += 1
        return f'out{self.n}.rsf'

    def run(self, args, tool=None):
        '''the tool run in the scratch folder: the completed process.'''
        return subprocess.run([str(self.build / f'gb{tool or self.tool}')] + list(args),
                              capture_output=True, env=self.env, cwd=self.work)

    def read(self, name):
        return self.rsf.open(self.work / name)

    def exists(self, name):
        return (self.work / name).exists()

    def header(self, name):
        '''the header's text, up to the binary.'''
        return (self.work / name).read_bytes().split(b'\x0c\x0c\x04')[0].decode()

    def finish(self):
        print(f'{self.tool}: {self.checks} checks, {len(self.fails)} failed')
        if self.fails:
            print(f'{self.tool}: left in {self.work}')
        else:
            shutil.rmtree(self.work, ignore_errors=True)
        return 1 if self.fails else 0
