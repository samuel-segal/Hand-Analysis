import numpy as np
from geometry_def import *

import matplotlib.pyplot as plt



def get_stresses(y_vals, effective_widths, absolute_widths, thickness, unit_weight, wind_forces, point_loads, N=1000):
    dH = total_height / N

    area = thickness * effective_widths
    inertia = 1/12 * thickness ** 3 * effective_widths


   
    normal = np.zeros(y_vals.shape)
    shear = np.zeros(y_vals.shape)
    moment = np.zeros(y_vals.shape)
    for i in range(len(moment)-1, 0, -1):
        normal[i-1] = normal[i] + dH * effective_widths[i] * thickness * unit_weight
        for (py, load) in point_loads:
            if y_vals[i-1] < py and y_vals[i] >= py:
                normal[i-1] = normal[i-1] + load


        shear[i-1] = shear[i] + dH * wind_forces[i] * absolute_widths[i]
        moment[i-1] = moment[i] + dH * shear[i]

    max_normal = normal / area + moment * thickness /2 /inertia
    min_normal = normal / area - moment * thickness /2 /inertia
    avg_normal = normal / area

    return {
        'y': y_vals,
        'normal_force': normal,
        'shear_force': shear,
        'moment': moment,
        'max_normal_stress': max_normal,
        'min_normal_stress': min_normal,
        'avg_normal_stress': avg_normal
    }

if __name__ == '__main__':

    thickness = 36 #in
    unit_weight = 130 * 12**-3 #pci




    y_vals = np.linspace(0, total_height, 1000)
    N = 1000
    effective_widths = get_effective_width(y_vals, N, absolute=False)
    absolute_widths = get_effective_width(y_vals, N, absolute=True)


    historic_wind_force = 25.6 * 12**-2 #psi
    historic_wind = historic_wind_force * np.ones(y_vals.shape)
    wind_force = 33 * 12**-2
    wind_vec = wind_force * np.ones(y_vals.shape)


    #Vertical Point Loads
    point_loads = [
        [total_height / 2, 100000]
    ]


    stress_dict = get_stresses(y_vals, effective_widths, absolute_widths, thickness, unit_weight, wind_vec, point_loads, N)

    fig, (axN, axV, axM) = plt.subplots(3)


    axN.set_ylabel('Normal Force')
    axN.plot(y_vals, stress_dict['normal_force'])

    axV.set_ylabel('Shear Force')
    axV.plot(y_vals, stress_dict['shear_force'])

    axM.set_ylabel('Moment')
    axM.plot(y_vals, stress_dict['moment'])
    plt.show()


    plt.plot(y_vals, stress_dict['max_normal_stress'], label='Max Normal')
    plt.plot(y_vals, stress_dict['min_normal_stress'], label='Min Normal')
    plt.plot(y_vals, stress_dict['avg_normal_stress'], label='Avg Normal')
    plt.legend()
    plt.show()