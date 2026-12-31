"""Regression checks for the generated massless K1 direct map."""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from distutils.spawn import find_executable


class TestK1Direct(unittest.TestCase):

    @unittest.skipUnless(find_executable('gfortran'), 'gfortran required')
    def test_pair_threshold(self):
        repo = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..'))
        source = os.path.join(repo, 'Template', 'Fortran_tmp', 'src_to_common')
        driver = os.path.join(repo, 'tests', 'input_files', 'k1_direct_threshold.f90')
        work = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, work)
        for name in ('CSmapping.f', 'kinematics.f'):
            shutil.copy(os.path.join(source, name), work)
        # Stand in for the generated six-leg massless process includes.
        includes = {'nexternal.inc': 'integer, parameter :: nexternal=6',
                    'pmass.inc': 'data pmass /6*0d0/',
                    'math.inc': 'double precision, parameter :: pi=acos(-1d0)',
                    'coupl.inc': '', 'run.inc': ''}
        for name, declaration in includes.items():
            with open(os.path.join(work, name), 'w') as out:
                out.write('      ' + declaration + '\n')
        # Drop unrelated mapping routines that call the full generator.
        strip_unused = '-Wl,-dead_strip' if sys.platform == 'darwin' else '-Wl,--gc-sections'
        subprocess.check_call(['gfortran', '-O2', '-ffixed-line-length-none',
                               '-ffunction-sections', strip_unused, 'CSmapping.f',
                               'kinematics.f', driver, '-o', 'check'], cwd=work)
        subprocess.check_call(['./check'], cwd=work)
