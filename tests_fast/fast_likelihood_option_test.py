"""The YAML likelihood switch is independent of batching and cached plans."""

import os
import pickle
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from pyorbit import fast
from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input


def parse_options(mc, **parameters):
    config = {
        'output': 'fast_likelihood_test',
        'inputs': {},
        'models': {},
        'common': {},
        'parameters': parameters,
        'solver': {},
    }
    pars_input(config, mc, reload_emcee=True)


class FastLikelihoodOptionTest(unittest.TestCase):
    def test_default_and_reload_with_cached_plan(self):
        plan = SimpleNamespace(fingerprint='test-fast-likelihood')
        with patch.dict(os.environ, {'PYORBIT_FAST': '1'}), patch.dict(fast._PLANS, {plan.fingerprint: plan}):
            mc = ModelContainerEmcee()
            parse_options(mc, fast_vectorize=False)
            self.assertTrue(fast.enabled(mc))
            self.assertTrue(fast.attach_known_plan(mc, plan.fingerprint))
            self.assertTrue(pickle.loads(pickle.dumps(mc)).fast_available())

            for vectorize in (False, True):
                with self.subTest(fast_vectorize=vectorize), patch.object(fast, '_import_compiler') as compiler:
                    parse_options(mc, fast_likelihood=False, fast_vectorize=vectorize)
                    self.assertFalse(mc.fast_available())
                    self.assertFalse(mc.fast_setup(verbose=False))
                    self.assertFalse(fast.batched_gp_candidate(mc))
                    self.assertFalse(fast.attach_known_plan(mc, plan.fingerprint))
                    compiler.assert_not_called()
                    restored = pickle.loads(pickle.dumps(mc))
                    self.assertFalse(fast.enabled(restored))
                    self.assertFalse(restored.fast_available())

            parse_options(mc)
            with patch.object(fast, '_import_compiler') as compiler:
                compiler.return_value.build_plan.return_value = plan
                self.assertTrue(mc.fast_setup(verbose=False))
                compiler.return_value.build_plan.assert_called_once()

    def test_environment_can_disable_yaml_true(self):
        mc = ModelContainerEmcee()
        parse_options(mc, fast_likelihood=True)
        with patch.dict(os.environ, {'PYORBIT_FAST': '0'}), patch.object(fast, '_import_compiler') as compiler:
            self.assertFalse(mc.fast_setup(verbose=False))
            compiler.assert_not_called()


if __name__ == '__main__':
    unittest.main()
