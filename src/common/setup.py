#!/bin/python3
import argparse
if True:
   detectors = {
        0 : { #adc index 0 = sis367
            4: {
                'Name' : 'GB2',
                'Type' : 'HPGe',
                'Cal' : [-3.88212896, 4.23611362], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx':  'No Clover leaf',
                'idx' : 0,
                'addback_corr':  'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            5: {
                'Name' : 'G1',
                'Type' : 'HPGe',
                'Cal' :[0.00825562, 1.5316906 ], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx':  'No Clover leaf',
                'idx' : 1,
                'addback_corr': 'No Clover leaf',
                'time_offset': 43,
                'time_cutoff': 85, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            6: {
                'Name' : 'GB4',
                'Type' : 'HPGe',
                'Cal' : [0.03394666, 1.00027399], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx':  'No Clover leaf',
                'idx' : 2,
                'addback_corr': 'No Clover leaf',
                'time_offset': 50,
                'time_cutoff': 85, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            7: {
                'Name' : 'G3',
                'Type' : 'HPGe',
                'Cal' : [4.15260576, 3.98311319], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 3,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            9: {
                'Name' : 'ZeroDegree',
                'Type' : 'HPGe',
                'Cal' : [1.170692e+03, 3.414224e+00],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 4,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            12: {
                'Name' : 'B2E2',
                'Type' : 'Clover',
                'Cal' : [-0.43236175,  1.94728984],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 0,
                'idx' : 5,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            13: {
                'Name' : 'B2E1',
                'Type' : 'Clover',
                'Cal' : [0.82492178, 1.95256411],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 0,
                'idx' : 6,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            14: {
                'Name' : 'B2E4',
                'Type' : 'Clover',
                'Cal' : [-1.74314903, 2.02307394],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 0,
                'idx' : 7,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            15: {
                'Name' : 'B2E3',
                'Type' : 'Clover',
                'Cal' : [-0.53150539, 1.93080467],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 0,
                'idx' : 8,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
        },
        1 : {
            4: {
                'Name' : 'B4E2',
                'Type' : 'Clover',
                'Cal' : [-0.98138997,  1.96594087],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 1,
                'idx' : 9,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            5: {
                'Name' : 'B4E1',
                'Type' : 'Clover',
                'Cal' : [0.15373287, 2.03782344],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 1,
                'idx' : 10,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            6: {
                'Name' : 'B4E4',
                'Type' : 'Clover',
                'Cal' : [-1.21958714,  1.95389967],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 1,
                'idx' : 11,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            7: {
                'Name' : 'B4E3',
                'Type' : 'Clover',
                'Cal' : [0.14543061, 1.9600793 ],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 1,
                'idx' : 12,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            8: {
                'Name' : '1E2',
                'Type' : 'Clover',
                'Cal' : [-0.64072302,  1.96176424],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 2,
                'idx' : 13,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            9: {
                'Name' : '1E1',
                'Type' : 'Clover',
                'Cal' : [0.1107643 , 1.87286837],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 2,
                'idx' : 14,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            10: {
                'Name' : '1E4',
                'Type' : 'Clover',
                'Cal' : [0.07982585, 1.83148037],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 2,
                'idx' : 15,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            11: {
                'Name' : '1E3',
                'Type' : 'Clover',
                'Cal' : [1.22959696, 2.02405052],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 2,
                'idx' : 16,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            12: {
                'Name' : '3E2',
                'Type' : 'Clover',
                'Cal' : [0.17679811, 1.94898077], #[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 3,
                'idx' : 17,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            13: {
                'Name' : '3E1',
                'Type' : 'Clover',
                'Cal' : [-0.54841637, 1.96960279],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 3,
                'idx' : 18,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            14: {
                'Name' : '3E4',
                'Type' : 'Clover',
                'Cal' : [-0.43106687, 1.97596665],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 3,
                'idx' : 19,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
            15: {
                'Name' : '3E3',
                'Type' : 'Clover',
                'Cal' : [1.3009134, 1.95770929],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 3,
                'idx' : 20,
                'addback_corr': 0,
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 80000000, 
                'bindwidth': 5000
            },
        },
        2: {
            0: {
                'Name' : 'GC2',
                'Type' : 'CeBr',
                'Cal' : [24.19780412, 0.32380187],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 21,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            2: {
                'Name' : 'GC8',
                'Type' : 'CeBr',
                'Cal' : [17.43144219, 0.23084074],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 22,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            3: {
                'Name' : 'GC4',
                'Type' : 'CeBr',
                'Cal' : [5.2757692, 0.26163623],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 23,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            4: {
                'Name' : 'GL7',
                'Type' : 'LaBr',
                'Cal' : [-43.02987919, 0.22773738],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 24,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            5: {
                'Name' : 'GL5',
                'Type' : 'LaBr',
                'Cal' : [-11.45228954, 0.27365748],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 25,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            6: {
                'Name' : 'GLB8',
                'Type' : 'LaBr',
                'Cal' : [9.54418402, 0.40630218],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 26,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            7: {
                'Name' : 'GLB6',
                'Type' : 'LaBr',
                'Cal' : [-5.61207275, 0.82278643],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 27,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            8: {
                'Name' : 'L7',
                'Type' : 'LaBr',
                'Cal' :[-7.00830379, 0.03419407],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 28,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 0.1
            },
            9: {
                'Name' : 'L5',
                'Type' : 'LaBr',
                'Cal' : [-15.62332551, 0.36298129],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 29,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            10: {
                'Name' : 'LBM',
                'Type' : 'LaBr',
                'Cal' : [-0.1637156, 0.12095134],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 30,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 0.1
            },
            11: {
                'Name' : 'LBI',
                'Type' : 'LaBr',
                'Cal' : [4.67346153, 0.30804178],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 31,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            12: {
                'Name' : 'CG',
                'Type' : 'CeBr',
                'Cal' : [8.79843892, 0.02546655],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 32,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 0.1
            },
            13: {
                'Name' : 'CC',
                'Type' : 'CeBr',
                'Cal' : [6.41544104, 0.2514429 ],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 33,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            14: {
                'Name' : 'RF',
                'Type' : 'RF',
                'Cal' : [0, 1],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 34,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
            15: {
                'Name' : 'C0',
                'Type' : 'CeBr',
                'Cal' : [7.70379507, 0.26213906],#[- 7.959665e+02, 3.660702e+00], #1st entry is offset, second is slope
                'Angles': [0, 0], #first is azimuthal angle, second is polar angle in degree
                'Clov_idx': 'No Clover leaf',
                'idx' : 35,
                'addback_corr': 'No Clover leaf',
                'time_offset': 0,
                'time_cutoff': 0, 
                'binmax': 100000, 
                'bindwidth': 1
            },
        }
    }

def get_setup(adc, ch, what):
 
    if what == 'Name':
        return f"{detectors[int(adc)] [int(ch)] ['Name']}"
    elif what == 'Type':
        return f"{detectors[int(adc)] [int(ch)] ['Type']}"
    elif what == 'idx':
        return detectors[int(adc)] [int(ch)] ['idx']
    elif what == 'Cal':
        return detectors[int(adc)] [int(ch)] ['Cal']
    elif what == 'Angles':
        return detectors[int(adc)] [int(ch)] ['Angles']
    elif what == 'Clov_idx':
        return detectors[int(adc)] [int(ch)] ['Clov_idx']
    else: 
        return f"{detectors[int(adc)] [int(ch)]}"


def get_params_det(det):

    det_dict = {
        'adc': [],
        'ch' : [],
        'cal': [],
        'name': []
    }
    for adc in range(2):
        for ch in range(16):
            try:
                name = get_setup(adc, ch, 'Name')
                if name  == 'L1':

                    det_dict['adc'] = adc
                    det_dict['ch'].append(ch)
                    det_dict['cal'].append(get_setup(adc, ch, 'Cal'))
                    det_dict['name'].append(name)
                elif name == 'L3':
                    det_dict['adc'] = adc
                    det_dict['ch'].append(ch)
                    det_dict['cal'].append(get_setup(adc, ch, 'Cal'))
                    det_dict['name'].append(name)

                elif int(name[0]) == int(det):
                    det_dict['adc'] = adc
                    det_dict['ch'].append(ch)
                    det_dict['cal'].append(get_setup(adc, ch, 'Cal'))
                    det_dict['name'].append(name)
                
            except Exception as e: 
                continue


def get_type_by_name(name):
    for adc, channels in detectors.items():
        for ch, info in channels.items():
            if info['Name'] == name:
                return info['Type']
    return None  