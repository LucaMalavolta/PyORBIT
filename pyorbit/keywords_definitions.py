keywords_reference_time = {'Tref', 'T_ref', 'tref', 't_ref',
    'reference_time', 'reference_epoch'}

keywords_offset_reference_time = {'bjd_offset', 'time_offset', 'offset_bjd', 'offset_time',
    'tref_offset', 'offset_tref', 'Tref_offset', 'offset_Tref', 
    'reference_time_offset', 'offset_reference_time', 'reference_epoch_offset', 'offset_reference_epoch'}

keywords_gaia_reference_time = {'Gaia_Tref', 'Gaia_tref', 'gaia_tref', 'gaia_Tref',
    'Gaia_reference_time', 'gaia_reference_time', 'Gaia_reference_epoch', 'gaia_reference_epoch'}



keywords_stellar_rotation = ['use_stellar_rotation',
                            'use_stellar_rotation_period',
                            'use_rotation_period',
                            'use_rotation']

keywords_stellar_activity_decay = ['use_stellar_activity_decay',
                            'use_activity_decay',
                            'use_stellar_decay',
                            'use_decay']

keywords_differential_rotation = ['use_stellar_differential_rotation',
                                'use_differential_rotation'
]

keywords_shared_hyperparameters = ['use_shared_hyperparameters',
                        'shared_hyperparameters',
                        'use_common_hyperparameters',
                        'common_hyperparameters']

# Matern 3/2
keywords_shared_timescale = ['use_shared_rho',
                        'shared_rho',
                        'use_common_rho',
                        'common_rho',
                        'use_shared_scale',
                        'shared_scale',
                        'use_common_scale',
                        'common_scale'
                        'use_shared_timescale',
                        'shared_timescale',
                        'use_common_timescale',
                        'common_timescale']


keywords_shared_decay = ['use_shared_tau',
                        'shared_tau',
                        'use_common_tau',
                        'common_tau',
                        'use_shared_decay',
                        'shared_decay',
                        'use_common_decay',
                        'common_decay'
                        'use_shared_timedecay',
                        'shared_timedecay',
                        'use_common_timedecay',
                        'common_timedecay']


""" Keuwords for celerite2_SHO model"""
keywords_change_variable_names = [
            'use_quasiperiod_notation',
            'use_quasiperiodic_notation',
            'use_GPquasiperiod_notation',
            'use_GPquasiperiodic_notation',
            'use_Prot_Pdec_notation',
            'use_Prot_Pdec',
            'use_gp_notation'
        ]

keywords_activity_Prot = ['use_activity_Prot', 'use_Prot']
keywords_activity_Pdec = ['use_activity_Pdec', 'use_Pdec']

keywords_shared_ttv = ['use_shared_ttvs', 'use_shared_ttv',
                        'use_shared_TTVs', 'use_shared_TTV',
                        'shared_ttvs', 'shared_ttv',
                        'shared_TTVs', 'shared_TTV']

keywords_detrending_common_parameters = ['use_common_parameters',
                                        'common_parameters',
                                        'use_common_model',
                                        'common_model']

keywords_tc_list = ['Tc_predictions', 'tc_predictions', 'Tc_prediction', 'tc_prediction', 'Tc_pred', 'tc_pred',
                    'tc_list', 'Tc_list', 'tclist', 'Tclist',
                    'ttv_tc_list', 'TTV_Tc_list', 'TTV_tc_list']

keywords_tc_tolerance = ['Tc_tolerance', 'tc_tolerance', 'Tc_tol', 'tc_tol', 'Tc_tols', 'tc_tols', 
                            'ttv_tc_tolerance', 'TTV_Tc_tolerance', 'TTV_tc_tolerance']


keywords_tc_flag = ['tc_flag', 'Tc_flag', 'tcflag', 'Tcflag',
                    'ttv_tc_flag', 'TTV_Tc_flag', 'TTV_tc_flag']

keywords_common_detrending = ['use_common_parameters', 'common_parameters', 'use_common_model', 'common_model']


keywords_supersample = ['supersample_factor',
                        'supersample',
                        'supersampling',
                        'oversample_factor',
                        'oversample',
                        'oversampling',
                        'sample_factor',
                        'sample',
                        'sampling'
                        'nsample_factor',
                        'nsample',
                        'nsampling'
                    ]

keywords_exptime = ['exposure_time',
                    'exposure',
                    'exp_time',
                    'exptime',
                    'obs_duration',
                    'integration',
                ]

kwywords_wavebounds = [
    'wavelength_range',
    'wavelength_boundaries',
]

""" TTV keywords"""

keywords_tc_boundaries = ['Tc_boundaries',
            'Tc_bounds',
            'T_boundaries',
            'T_bounds',
            'TC_boundaries',
            'TC_bounds',
        ]

keywords_tc_priors = ['Tc_priors',
            'T_priors',
            'TC_priors',
        ]

#NEW added in PyORBIT version 12
keywords_rv_min = ['rv_min', 'rvmin', 'rv_start']
keywords_rv_max = ['rv_max', 'rvmax', 'rv_end']
keywords_rv_step = ['rv_step', 'rv_steps', 'rv_end']
keywords_use_stellar_lines = ['use_stellar_line', 
    'use_shared_line_parameters',
    'use_stellar_lines',
    'use_stellar_line_parameters']


keywords_use_stellar_macroturbulence = ['use_stellar_macroturbulence', 
    'use_shared_macroturbulence',
    'use_star_macroturbulence']


keywords_use_rv_offset = ['use_rv_offset', 
    'fit_rv_offset',
    'use_star_velocity',
    'fit_star_velocity',
    'use_rv_zero',
    'fit_rv_zero',
    'fit_ccf_center']

keywords_use_instrument_rv_offset = ['use_instrument_rv_offset', 
    'fit_instrument_rv_offset',
    'use_instrument_star_velocity',
    'fit_instrument_star_velocity',
    'use_instrument_rv_zero_point',
    'fit_instrument_rv_zero_point',
    'use_instrument_rv_zero',
    'fit_instrument_rv_zero',
    'fit_instrument_ccf_center']

keywords_use_dataset_rv_offset = ['use_dataset_rv_offset', 
    'fit_dataset_rv_offset',
    'use_dataset_star_velocity',
    'fit_dataset_star_velocity',
    'use_dataset_rv_zero_point',
    'fit_dataset_rv_zero_point',
    'use_dataset_rv_zero',
    'fit_dataset_rv_zero',
    'fit_dataset_ccf_center']
