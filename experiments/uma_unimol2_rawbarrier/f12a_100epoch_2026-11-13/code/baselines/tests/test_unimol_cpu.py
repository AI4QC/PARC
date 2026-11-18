"""Dependency-aware CPU checks. No scientific model inference or GPU allocation."""
import importlib.util
import sys
from pathlib import Path
import tempfile
import unittest
import argparse

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))

@unittest.skipUnless(importlib.util.find_spec('torch'),'Requires prepared baseline environment')
class UniMolCPUTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import unimol
        unimol.imports();cls.u=unimol

    def test_geometry_only_features_match_upstream_dropped_graph(self):
        u=self.u;np=u.np;torch=u.torch
        r=dict(atoms=['C','H','O'],coordinates=[[0.,0.,0.],[1.,1.,1.],[2.,0.,0.]])
        got=u.tensor_features(r)
        actual=u.features.get_graph_features(np.ones((2,3),dtype=np.int32),np.array([[0,1],[1,0]],dtype=np.int32),np.ones((2,9),dtype=np.int32),True)
        for k,v in actual.items():self.assertTrue(torch.equal(got[k],v),k)
        self.assertEqual(got['src_token'].tolist(),[6,8])
        self.assertEqual(got['src_pos'].tolist(),[[-1,0,0],[1,0,0]])

    def test_optimizer_and_rng_resume_reproduces_next_update(self):
        u=self.u;t=u.torch;t.manual_seed(17)
        model=t.nn.Linear(2,1);opt=t.optim.Adam(model.parameters(),lr=.001)
        def step(m,o):
            x=t.randn(4,2);y=t.randn(4,1);o.zero_grad();loss=((m(x)-y)**2).mean();loss.backward();o.step();return float(loss.detach())
        step(model,opt)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'state.pt';u.save_torch(p,dict(model=model.state_dict(),optimizer=opt.state_dict(),rng=u.rng_state()))
            loss=step(model,opt)
            state=t.load(p,map_location='cpu',weights_only=False)
            restored=t.nn.Linear(2,1);ropt=t.optim.Adam(restored.parameters(),lr=.001)
            restored.load_state_dict(state['model']);ropt.load_state_dict(state['optimizer']);u.restore_rng(state['rng'])
            self.assertEqual(loss,step(restored,ropt))
            for x,y in zip(model.parameters(),restored.parameters()):self.assertTrue(t.equal(x,y))

    def test_official_model_adapter_with_synthetic_tiny_network(self):
        u=self.u;t=u.torch
        args=argparse.Namespace(mode='train',encoder_layers=1,encoder_embed_dim=48,
            encoder_attention_heads=4,encoder_ffn_embed_dim=64,pair_embed_dim=16,
            pair_hidden_dim=4,dropout=0.,attention_dropout=0.,emb_dropout=0.,droppath_prob=0.)
        model=u.UM(args,None);model.register_classification_head(u.HEAD,num_classes=1)
        rows=[dict(reaction='synthetic',target=2.,atoms=['C','O'],coordinates=[[0.,0.,0.],[1.,0.,0.]])]
        ff=[u.tensor_features(rows[0])];data,y=u.batch(rows,ff,[0],'cpu')
        out=model(data,features_only=True,classification_head_name=u.HEAD)[0].reshape(-1)
        loss=t.nn.functional.smooth_l1_loss(out,y);loss.backward()
        self.assertTrue(t.isfinite(loss));self.assertIsNotNone(model.classification_heads[u.HEAD].out_proj.weight.grad)
        preds,metric=u.predict(model,rows,ff,1.,2.,'cpu')
        self.assertEqual(preds[0]['reaction'],'synthetic');self.assertEqual(metric['N'],1)

if __name__=='__main__':unittest.main()
