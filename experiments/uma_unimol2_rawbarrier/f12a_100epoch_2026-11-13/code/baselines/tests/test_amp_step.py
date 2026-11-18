"""A finite loss with AMP overflow must not corrupt or terminate training."""
import sys
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import torch
import unimol
unimol.torch=torch

class AmpStepTests(unittest.TestCase):
    def setup_step(self, enabled=True):
        model=torch.nn.Linear(1,1,bias=False)
        with torch.no_grad():model.weight.fill_(1.)
        opt=torch.optim.SGD(model.parameters(),lr=.1)
        scaler=torch.amp.GradScaler('cpu',enabled=enabled,init_scale=65536.,growth_interval=256)
        scaler.scale(model(torch.ones(1,1)).sum()).backward()
        return model,opt,scaler

    def test_overflow_reduces_scale_without_optimizer_update_then_recovers(self):
        model,opt,scaler=self.setup_step()
        model.weight.grad.fill_(float('inf'))
        result=unimol.amp_optimizer_step(model,opt,scaler)
        self.assertFalse(result['applied'])
        self.assertEqual(scaler.get_scale(),32768.)
        self.assertEqual(model.weight.item(),1.)
        opt.zero_grad(set_to_none=True)
        scaler.scale(model(torch.ones(1,1)).sum()).backward()
        result=unimol.amp_optimizer_step(model,opt,scaler)
        self.assertTrue(result['applied'])
        self.assertAlmostEqual(model.weight.item(),.9,places=5)

    def test_nan_gradient_is_skipped_without_corrupting_weights(self):
        model,opt,scaler=self.setup_step()
        model.weight.grad.fill_(float('nan'))
        self.assertFalse(unimol.amp_optimizer_step(model,opt,scaler)['applied'])
        self.assertTrue(torch.isfinite(model.weight).all())
        self.assertEqual(model.weight.item(),1.)

    def test_unscaled_nonfinite_gradient_remains_fatal(self):
        model,opt,scaler=self.setup_step(enabled=False)
        model.weight.grad.fill_(float('inf'))
        with self.assertRaises((ValueError,RuntimeError)):
            unimol.amp_optimizer_step(model,opt,scaler)
        self.assertEqual(model.weight.item(),1.)

    def test_finite_elements_with_overflowing_norm_do_not_silently_update(self):
        model=torch.nn.Linear(2,1,bias=False)
        with torch.no_grad():model.weight.fill_(1.)
        opt=torch.optim.SGD(model.parameters(),lr=.1)
        scaler=torch.amp.GradScaler('cpu',init_scale=1.)
        scaler.scale(model(torch.ones(1,2)).sum()).backward()
        model.weight.grad.fill_(3e38)
        with self.assertRaises((ValueError,RuntimeError)):
            unimol.amp_optimizer_step(model,opt,scaler)
        self.assertTrue(torch.equal(model.weight,torch.ones_like(model.weight)))

if __name__=='__main__':unittest.main()
