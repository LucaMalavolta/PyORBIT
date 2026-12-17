"""Regression tests for interrupted emcee checkpoint writes."""

from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from pyorbit.subroutines import io_subroutines


def save_checkpoint(directory, steps):
    mc = SimpleNamespace(emcee_dir_output=directory, emcee_parameters={})
    sampler = SimpleNamespace(
        chain=np.full((2, steps, 1), steps),
        lnprobability=np.full((2, steps), -steps),
        blobs=np.full((steps, 2), steps),
        acceptance_fraction=np.ones(2),
    )
    io_subroutines.emcee_save_to_cpickle(
        mc, None, None, None, steps, sampler, {}, samples=steps, prefix='test'
    )


class CheckpointTests(unittest.TestCase):
    def assert_checkpoint(self, directory, steps):
        mc, _, _, _, chain, lnprob, _, _, lnprior = io_subroutines.emcee_load_from_cpickle(
            directory, prefix='test'
        )
        self.assertEqual(mc.emcee_parameters['nsteps'], steps)
        np.testing.assert_array_equal(chain, np.full((2, steps, 1), steps))
        np.testing.assert_array_equal(lnprob, np.full((2, steps), -steps))
        np.testing.assert_array_equal(lnprior, np.full((steps, 2), steps))

        state, sampler = io_subroutines.emcee_simpler_load_from_cpickle(directory, prefix='test')
        self.assertEqual(state, steps)
        np.testing.assert_array_equal(sampler.chain, chain)

    def test_interruption_while_writing(self):
        dump = io_subroutines.pickle.dump

        def write_prior_then_interrupt(value, stream):
            dump(value, stream)
            if Path(stream.name).name == 'test_sampler_lnprior.p':
                raise InterruptedError('checkpoint write interrupted')

        with TemporaryDirectory() as directory:
            save_checkpoint(directory, 3)
            with patch.object(io_subroutines.pickle, 'dump', side_effect=write_prior_then_interrupt):
                with self.assertRaises(InterruptedError):
                    save_checkpoint(directory, 5)
            self.assert_checkpoint(directory, 3)

    def test_interruption_while_publishing_and_retry(self):
        replace = io_subroutines.os.replace

        def publish_prior_then_interrupt(source, destination):
            replace(source, destination)
            if Path(destination).name == 'test_sampler_lnprior.p':
                raise InterruptedError('checkpoint publication interrupted')

        with TemporaryDirectory() as directory:
            save_checkpoint(directory, 3)
            with patch.object(io_subroutines.os, 'replace', side_effect=publish_prior_then_interrupt):
                with self.assertRaises(InterruptedError):
                    save_checkpoint(directory, 5)
            self.assert_checkpoint(directory, 3)

            save_checkpoint(directory, 5)
            self.assert_checkpoint(directory, 5)


if __name__ == '__main__':
    unittest.main()
