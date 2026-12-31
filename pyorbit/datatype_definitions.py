accepted_extensions = ['.yaml', '.yml', '.conf', '.config', '.input', ]
extended_dataset_keylist = ['expanded_dataset', 'extended_dataset', 'dataset_2d', 'dataset_expanded', 'dataset_extended', '2d_dataset']
external_dataset_keylist = ['external_dataset', 'dataset_external', 'external']
# Trying to guess all the possible mistakes....
datatype_definition = {
    'radial_velocity': ['RV', 'RVs', 'rv', 'rvs'],
    'transit_time': ['transit_time', 'transit_times', 'Tcent', 'TCent', 'Tc', 'TC', 'T0', 'TT'],
    'transit_duration': ['transit_duration', 'transit_durations', 'Tdur', 'TDur', 'Td', 'TD', 'T_dur', 'T_Dur'],
    'astrometry': ['astrometry', 'Astrometry', 'AstroMetry', 'Astro', 'astro', 'AM', 'Gaia', 'gaia', 'gaiadr4', 'gaia_dr4', 'Gaiadr4', 'Gaia_dr4', 'Gaia_DR4'],
    'H-alpha': ['H', 'HA', 'h', 'ha', 'Halpha', 'H-alpha','H_alpha', 'halpha', 'h-alpha', 'h_alpha'],
    'photometry': ['P', 'Ph', 'p', 'ph', 'PHOT', 'Phot', 'phot', 'Photometry', 'photometry'],
    'FWHM': ['FWHM', 'fwhm'],
    'BIS': ['BIS', 'bis'],
    'EWs': ['EWs', 'EW', 'ew', 'ews', 'equivalent_width', 'equivalent_widths', 'eq_width', 'eq_widths'],
    'activity': ['Activity', 'activity', 'act_index', 'Act_index', 'activity_index', 'Activity_index'],
    'Ca_HK': ['Ca', 'Cahk', 'CaHK', 'Ca_hk', 'Ca_HK',
              'logR', 'logRhk', 'logRHK', 'logR_hk', 'logR_HK',
              'log(R)', 'log(Rhk)', 'log(RHK)', 'log(R_hk)', 'log(R_HK)'],
    'S_index': ['S', 'S_index', 'S_ind', 'Shk', 'SHK', 'S_HK', 'S_hk',
        'Sindex', 'Sind', 'sindex', 's_index', 's_ind'],
    'spectral_profile': ['spectral_profile', 'Spectral_profile', 'SpectralProfile', 'spectralprofile',
                         'CCF', 'CCFs', 'ccf', 'ccfs'],
    #'orbitize': ['orbitize', 'Orbitize', 'ORBITIZE'],
}


def canonical_dataset_kind(kind):
    """Resolve an input alias to the internal dataset kind."""
    for name, aliases in datatype_definition.items():
        if kind in aliases:
            return name
    return kind


skip_plot = ['orbtize']
skip_model_plot = ['astrometry']

spectral_datatype = ["spectral_profile"]

activity_datatype = ['H-alpha', 'FWHM', 'BIS', 'EWs', 'activity', 'Ca_HK', 'S_index']
activity_noderivative = ['H-alpha', 'FWHM', 'EWs', 'Ca_HK', 'S_index']
