"""Fast metric sanity tests"""
import unittest
from accuracy_metrics import evaluate

class MetricsTests(unittest.TestCase):
    def setUp(self):
        self.task=dict(reference='((A:1,B:1):1,(C:1,D:1):1);',tree1='((A:1,B:1):1,C:2);',tree2='(A:2,(C:1,D:1):1);')
    def test_perfect(self):
        r={'completed1':self.task['reference'],'completed2':self.task['reference']}
        p,d=evaluate(self.task,r)
        self.assertEqual(p['placement'],1);self.assertEqual(p['nrf'],0);self.assertEqual(p['mutual_bsd'],0);self.assertEqual(p['missing_nrmse'],0)
    def test_wrong_placement(self):
        r={'completed1':'(((A:0.5,D:0.5):0.5,B:1):1,C:2);','completed2':self.task['reference']}
        p,d=evaluate(self.task,r)
        self.assertEqual(d[0]['placement'],0);self.assertEqual(d[1]['placement'],1);self.assertGreater(p['nrf'],0);self.assertGreater(p['missing_nrmse'],0)
    def test_topology_only(self):
        p,_=evaluate(self.task,{'completed1':'((A,B),(C,D));','completed2':'((A,B),(C,D));'},False)
        self.assertEqual(p['placement'],1);self.assertNotIn('missing_nrmse',p)
    def test_validation(self):
        with self.assertRaises(ValueError):evaluate(self.task,{'completed1':'((A,B),C);','completed2':self.task['reference']},False)

if __name__=='__main__':unittest.main()
