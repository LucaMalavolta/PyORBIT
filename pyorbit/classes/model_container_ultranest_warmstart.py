from pyorbit.classes.model_container_ultranest import ModelContainerUltranest


class ModelContainerUltranestWarmstart(ModelContainerUltranest):
    """Container retained for existing warm-start pickles."""

    def __init__(self):
        super().__init__()

        """ pyde/emcee variabless """
        self.pyde_dir_output = None
        self.emcee_dir_output = None

        self.emcee_warmup_parameters = {'nsave': 0,
                                 'npop_mult': 2,
                                 'thin': 100,
                                 'nsteps': 20000,
                                 'nburn': 10000,
                                 'multirun': None,
                                 'multirun_iter': 20,
                                 'shutdown_jitter': False,
                                 'use_threading_pool': True,
                                 'starts_relative_dispersion': True
                                }

        self.pyde_warmup_parameters = {'ngen': 50000,
                                'npop_mult': 2,
                                'shutdown_jitter': False,
                                'use_threading_pool': True,
                                }
