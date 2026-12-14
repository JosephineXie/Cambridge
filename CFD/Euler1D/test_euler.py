import unittest
import numpy as np
from euler import CASES, star, solve, exact, primitive, conserved

class Tests(unittest.TestCase):
    def test_sod_star(self):
        np.testing.assert_allclose(star(*CASES[0][1:3]),[.303130178,.92745262],rtol=1e-7)

    def test_uniform(self):
        w = (1.,.3,2.)
        case = ('uniform',w,w,.1)
        for method in ('FORCE','SLIC'):
            x,u,*_ = solve(case,50,method)
            np.testing.assert_allclose(u,exact(case,x))
            np.testing.assert_allclose(primitive(conserved(u)),u)

    def test_shock_tubes(self):
        for case in CASES:
            for method in ('FORCE','SLIC'):
                x,u,b,*_ = solve(case,100,method,.45)
                self.assertTrue(np.all(u[:,[0,2]]>0))
                self.assertLess(max(abs(b)),1e-9)

    def test_sod_refinement(self):
        for m in ('FORCE','SLIC'):
            def error(n):
                x,w,*_ = solve(CASES[0],n,m,.45)
                return abs(w-exact(CASES[0],x)).mean(axis=0)[0]
            self.assertLess(error(200),error(100))

if __name__=='__main__':
    unittest.main()
