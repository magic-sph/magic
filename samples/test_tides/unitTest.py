import unittest
import numpy as np
import glob
import os
import time
import shutil
import subprocess as sp

def cleanDir(dir):
    if os.path.exists('{}/pscond.dat'.format(dir)):
        os.remove('{}/pscond.dat'.format(dir))
    if os.path.exists('{}/scond.dat'.format(dir)):
        os.remove('{}/scond.dat'.format(dir))
    if os.path.exists('{}/run_magic.sh'.format(dir)):
        os.remove('{}/run_magic.sh'.format(dir))
    if os.path.exists('{}/run_magic_mpi.sh'.format(dir)):
        os.remove('{}/run_magic_mpi.sh'.format(dir))
    for f in glob.glob('{}/*_BIS'.format(dir)):
        os.remove(f)
    for f in glob.glob('{}/*.potential_flow'.format(dir)):
        os.remove(f)
    for f in glob.glob('{}/*.tide223'.format(dir)):
        os.remove(f)
    if os.path.exists('{}/stdout.out'.format(dir)):
        os.remove('{}/stdout.out'.format(dir))
    for f in glob.glob('{}/*.pyc'.format(dir)):
        os.remove(f)
    if os.path.exists('{}/__pycache__'.format(dir)):
        shutil.rmtree('{}/__pycache__'.format(dir))

def readStack(file):
    f = open(file, 'r')
    out = np.array([])
    for line in f.readlines():
        cut = line.split()
        dat = np.asarray(cut, dtype=np.float64)
        out = np.append(out, dat)
    return out

def get_velocities():
    """
    Get u/r at all radii and at the outer boundary, normalised by max|u|.

    With l2_h2_ratio=1/l=0.5 the tidal motion of the outer boundary is the
    one of the potential flow u=grad(chi), chi ~ r^2 Y_2^m, in a full sphere.
    This is an exact solution, such that u is a linear function, i.e. u/r
    does not depend on r.
    """
    from magic import MagicGraph
    G = MagicGraph(tag='potential_flow')

    r = G.radius
    mask = r > 1e-2*r[0] # Avoid the division by small radii
    datTmp = []
    datRef = []
    # Copy the arrays: the graph reader returns views on a shared buffer
    for vel in (G.vr, G.vtheta, G.vphi):
        vel = np.array(vel, copy=True)
        datTmp.append(vel[..., mask]/r[mask])
        datRef.append(np.repeat(vel[..., :1]/r[0], mask.sum(), axis=-1))
    datTmp = np.array(datTmp)
    datRef = np.array(datRef)
    umax = np.abs(datRef).max()

    return datRef/umax, datTmp/umax

class TestTides(unittest.TestCase):
    """
    potentialFlow: (2,0,1), (2,2,1) and (2,2,3) tides in a full sphere with
    l2_h2_ratio=0.5, compared to the exact potential flow solution.

    outputFileDiff: synchronous (2,2,3) tide in a shell (E=1e-3, radratio=0.8,
    peak displacement 0.025, l2_h2_ratio=0.25), compared to the stored
    kinetic energy (reference.out). This is a case compared against a
    true ellipsoid computed with NekRS: the kinetic energy agrees within 0.3%
    at t=0.01 and t=0.02.
    """

    inputs = {'potentialFlow': 'input_potential_flow.nml',
              'outputFileDiff': 'input_tide223.nml'}

    def __init__(self, testName, dir, execCmd='mpirun -n 8 ../tmp/magic.exe',
                 precision=1e-8):
        super(TestTides, self).__init__(testName)
        self.dir = dir
        self.precision = precision
        self.execCmd = execCmd
        self.startDir = os.getcwd()
        if testName == 'potentialFlow':
            self.description = "Tides: potential flow (lateral tidal motion)"
        else:
            self.description = "Tides: synchronous (2,2,3) tide in a shell"

    def list2reason(self, exc_list):
        if exc_list and exc_list[-1][0] is self:
            return exc_list[-1][1]

    def setUp(self):
        # Cleaning when entering
        print('\nDirectory   :           {}'.format(self.dir))
        print('Description :           {}'.format(self.description))
        self.startTime = time.time()
        cleanDir(self.dir)
        os.chdir(self.dir)
        cmd = '{} {}/{}'.format(self.execCmd, self.dir,
                                self.inputs[self._testMethodName])
        sp.call(cmd, shell=True, stdout=open(os.devnull, 'wb'),
                stderr=open(os.devnull, 'wb'))

    def tearDown(self):
        # Cleaning when leaving
        os.chdir(self.startDir)
        cleanDir(self.dir)

        t = time.time()-self.startTime
        st = time.strftime("%M:%S", time.gmtime(t))
        print('Time used   :                            {}'.format(st))

        if hasattr(self, '_outcome'): # python 3.4+
            if hasattr(self._outcome, 'errors'):  # python 3.4-3.10
                result = self.defaultTestResult()
                self._feedErrorsToResult(result, self._outcome.errors)
            else:  # python 3.11+
                result = self._outcome.result
        else:  # python 2.7-3.3
            result = getattr(self, '_outcomeForDoCleanups',
                             self._resultForDoCleanups)

        error = self.list2reason(result.errors)
        failure = self.list2reason(result.failures)
        ok = not error and not failure

        if ok:
            print('Validating results..                     OK')
        else:
            if error:
                print('Validating results..                     ERROR!')
                print('\n')
                print(result.errors[-1][-1])
            if failure:
                print('Validating results..                     FAIL!')
                print('\n')
                print(result.failures[-1][-1])

    def potentialFlow(self):
        datRef, datTmp = get_velocities()
        # Graphic files are single precision: compare in absolute terms
        np.testing.assert_allclose(datRef, datTmp, rtol=0,
                                   atol=self.precision)

    def outputFileDiff(self):
        datRef = readStack('{}/reference.out'.format(self.dir))
        datTmp = readStack('{}/e_kin.tide223'.format(self.dir))
        np.testing.assert_allclose(datRef, datTmp, rtol=self.precision,
                                   atol=1e-20)
