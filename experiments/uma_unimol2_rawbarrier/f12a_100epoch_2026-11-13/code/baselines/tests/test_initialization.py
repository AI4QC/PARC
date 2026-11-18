import copy
import json
from pathlib import Path
import sys
import unittest

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))

class InitializationTests(unittest.TestCase):
    def validate(self):
        import core
        self.assertTrue(hasattr(core,'validate_unimol_initialization'),'explicit initialization role validation missing')
        return core.validate_unimol_initialization

    def policy(self):
        return json.loads((BASE/'records/model_initialization.json').read_text())

    def test_official_pretraining_with_archived_code_versions(self):
        fn=self.validate();p=self.policy()
        vendor=json.loads((BASE/'records/vendor.json').read_text())
        result=fn(p['initialization']['sha256'],p,vendor)
        self.assertEqual(result['role'],'pretrained_before_rdb7_finetuning')

    def test_historical_finetuned_checkpoint_is_rejected(self):
        fn=self.validate();p=self.policy()
        digest=p['disallowed_finetuned_sha256'][0]
        with self.assertRaises(ValueError):fn(digest,p,p['upstream'])
        bad=copy.deepcopy(p);bad['initialization']['role']='rdb7_finetuned'
        with self.assertRaises(ValueError):fn(p['initialization']['sha256'],bad,p['upstream'])

    def test_code_version_drift_is_rejected(self):
        fn=self.validate();p=self.policy();wrong=dict(p['upstream']);wrong['Uni-Mol']='unexpected'
        with self.assertRaises(ValueError):fn(p['initialization']['sha256'],p,wrong)

if __name__=='__main__':unittest.main()
