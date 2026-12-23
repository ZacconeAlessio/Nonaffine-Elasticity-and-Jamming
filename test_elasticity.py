import unittest
import numpy as np
from elasticity import geometry, network, pressure, response, theory, ratios


class Checks(unittest.TestCase):
    def test_isotropic(self):
        val = theory(7)
        np.testing.assert_allclose([val['G'],val['K'],val['K_over_G'],val['nu']],
                                   [1/30,1/18,5/3,.25])
        self.assertAlmostEqual(ratios(1.,0.)[1],.5)
        self.assertTrue(np.isnan(theory(6)['nu']))
        self.assertTrue(np.isinf(theory(6,model='packing')['K_over_G']))
        self.assertAlmostEqual(theory(6,model='full')['G'],.0218)
        self.assertAlmostEqual(pressure(1,1),(1.5+2/3)/10.6**2)
        with self.assertRaises(ValueError):
            theory(5.)

    def test_emulsion_sources(self):
        for name,count,expected in [('emulsion',54,2.571),('emulsion_line',99,2.539)]:
            x,y = np.loadtxt('data/'+name+'.csv',delimiter=',',skiprows=1).T
            self.assertEqual(len(x),count)
            f = pressure(x,1)
            self.assertAlmostEqual(f@y/(f@f),expected,places=3)
        self.assertAlmostEqual(np.interp(4,x,y),1.507,places=3)

    def test_least_squares(self):
        x,e,L = network(36,7.5)
        k = np.linspace(.7,1.3,len(e))
        r = response(x,e,L,k)
        B,n,d,V = geometry(x,e,L)
        self.assertEqual(r['nullity'],3)
        # Direct extension minimization, without diagonalizing the Hessian.
        D = B*np.sqrt(k[:,None])
        for j, strain in enumerate([np.eye(3)/3, np.array([[0,1,0],[0,0,0],[0,0,0]])]):
            a = d*np.sum((n@strain)*n,axis=1)*np.sqrt(k)
            u = np.linalg.lstsq(D,-a,rcond=None)[0]
            self.assertAlmostEqual(np.linalg.norm(a+D@u)**2/V,r['relaxed'][j])
        np.testing.assert_allclose(r['affine']-r['modal'].sum(0),r['relaxed'],atol=1e-10)
        np.testing.assert_allclose(r['Xi'].reshape(-1,3,6).sum(0),0,atol=1e-12)

    def test_symmetry(self):
        # Periodic simple cubic lattice with inversion partners and floppy shears.
        x = np.indices((3,3,3)).reshape(3,-1).T
        grid = np.arange(27).reshape((3,)*3)
        e = np.vstack([np.c_[grid.ravel(),np.roll(grid,1,i).ravel()] for i in range(3)])
        r = response(x,e,3.)
        self.assertAlmostEqual(r['K'],1/3)
        self.assertAlmostEqual(r['FIS_all'],1)
        self.assertTrue(np.isnan(r['FIS_xy']).all())
        self.assertGreater(r['nullity'],3)
        self.assertAlmostEqual(r['GNA'],0)

    def test_rescaling(self):
        x,e,L = network()
        r = response(x,e,L)
        s = response(2*x[:,::-1],e[:,::-1],2*L,4)
        for tag in ['G','K','GNA','KNA']:
            self.assertAlmostEqual(s[tag],2*r[tag])
        with self.assertRaises(ValueError):
            response(x,np.vstack([e,e[0]]),L)


if __name__ == '__main__':
    unittest.main()
