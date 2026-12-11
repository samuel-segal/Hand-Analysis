import numpy as np
from geometry_def import *

import matplotlib.pyplot as plt

def get_normal(y_vals, effective_widths, absolute_widths, thicknesses, unit_weight, point_loads, N=1000):
    H = np.max(y_vals) - np.min(y_vals)
    dH = H / N
        
    normal = np.zeros(y_vals.shape)
    for i in range(len(normal)-1, 0, -1):
        normal[i-1] = normal[i] + dH * effective_widths[i] * thicknesses[i] * unit_weight
        for (py, load) in point_loads:
            if y_vals[i-1] < py and y_vals[i] >= py:
                normal[i-1] = normal[i-1] + load
    return normal
        

#Cantilever Approximation
def get_lateral_forces(y_vals, effective_widths, absolute_widths, wind_pressure, N=1000):
    H = np.max(y_vals) - np.min(y_vals)
    dH = H / N
    
    shear = np.zeros(y_vals.shape)
    moment = np.zeros(y_vals.shape)
    
    for i in range(len(moment)-1, 0, -1):
        shear[i-1] = shear[i] + dH * wind_pressure[i] * absolute_widths[i]
        moment[i-1] = moment[i] + dH * shear[i]

    return shear, moment

def get_lateral_forces_simply_supported(y_vals, effective_widths, absolute_widths, wind_pressure, N=1000):
    H = np.max(y_vals) - np.min(y_vals)
    dH = H / N

    shear = np.zeros(y_vals.shape)
    moment = np.zeros(y_vals.shape)

    total_force = dH * np.sum(wind_pressure * absolute_widths)
    total_moment = dH * np.sum(
        wind_pressure * absolute_widths * y_vals
    )

    print(f'Force and moment {total_force=} {total_moment=}')

    B = total_moment / H
    A = total_force - B

    shear[0] = -A
    moment[0] = 0
    for i in range(1, len(shear)):
        shear[i] = shear[i-1] + wind_pressure[i] * absolute_widths[i] * dH
        moment[i] = moment[i-1] + dH * shear[i]

    return shear, moment
    

def get_stresses(y_vals, effective_widths, thicknesses, normal, shear, moment):
    area = thicknesses * effective_widths
    inertia = 1/12 * thicknesses ** 3 * effective_widths
    
    max_normal = normal / area + moment * (thicknesses /2) /inertia
    min_normal = normal / area - moment * (thicknesses /2) /inertia
    avg_normal = normal / area

    return {
        'y': y_vals,
        'normal_force': normal,
        'shear_force': shear,
        'moment': moment,
        'max_normal_stress': max_normal,
        'min_normal_stress': min_normal,
        'avg_normal_stress': avg_normal,
    }



def output_loading_dict(ld):
    D = ld['D']
    L = ld['L']
    Lr = ld['Lr']
    W_s = ld['W_s']
    W_m = ld['W_m']
    no_vec = np.zeros(y_vals.shape)
    
    loading_combinations = {
        'D': (D, no_vec, no_vec),
        'D+L': (D+L, no_vec, no_vec),
        'D+Lr': (D+Lr, no_vec, no_vec),
        'D+0.75L+0.75Lr': (D+0.75*L+0.75*Lr, 0, no_vec),
        'D+0.6W': (D, 0.6*W_s, 0.6*W_m),
        'D+0.75L+0.75(0.6W)+0.75Lr': (D+0.75*L+0.75*Lr, 0.75*0.6*W_s, 0.75*0.6*W_m),
        '0.6D+0.6W': (D, 0.6*W_s, 0.6*W_m)
    }

    for name, combo in loading_combinations.items():
        normal, shear, moment = combo
        stress_dict = get_stresses(y_vals, effective_widths, thicknesses, normal, shear, moment)

        plt.plot(y_vals/12, stress_dict['min_normal_stress'], label='Minimum', color='blue')
        plt.plot(y_vals/12, stress_dict['max_normal_stress'], label='Maximum', color='red')
        plt.plot(y_vals/12, stress_dict['avg_normal_stress'], label='Average', color='black')

        if not np.all(moment == 0):
            plt.legend()
            plt.axhline(color='gray', linestyle='--')
        
        title_name = f'{ld['title']}\n {name}'
        plt.title(title_name)
        save_name = title_name.replace('(', '_').replace(')', '_').replace('\n','')
        plt.xlabel('Height (ft)')
        plt.ylabel('Normal Stress (psi)')
        
        plt.savefig(f'output_graphs/{save_name}.png', bbox_inches='tight')

        
        # plt.show()
        plt.cla()


if __name__ == '__main__':
    
    N = 1000
    y_vals = np.linspace(0, total_height, N)
    effective_widths = get_effective_width(y_vals, N, absolute=False)
    absolute_widths = get_effective_width(y_vals, N, absolute=True)

    thicknesses = 18 * np.ones(y_vals.shape) #in
    masonry_unit_weight = 120 * 12**-3 #pci

    no_wind = np.zeros(y_vals.shape)
    no_loads = []


    #Calculates the dead load
    dead_load_normal = get_normal(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        thicknesses=thicknesses,
        unit_weight=masonry_unit_weight,
        point_loads=no_loads,
        N=N
    )

    plt.plot(y_vals/12, dead_load_normal)
    plt.title('Dead Load Normal Force')
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Load (lb)')
    plt.show()


    #----Live Loads----
    second_floor_y = 205
    third_floor_y = 357
    #----Forces according to Baltimore 1908 standards----
    live_min_balt_point_loads = [
        [second_floor_y, 3045],
        [third_floor_y, 5075]
    ]

    live_max_balt_point_loads = [
        [second_floor_y, 45300],
        [third_floor_y, 75000]
    ]

    live_min_balt_normal = get_normal(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        thicknesses=thicknesses,
        unit_weight=0,
        point_loads=live_min_balt_point_loads
    )

    live_max_balt_normal = get_normal(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        thicknesses=thicknesses,
        unit_weight=0,
        point_loads=live_max_balt_point_loads
    )

    #----Forces according to ASCE 7----
    live_min_asce_point_loads = [
        [second_floor_y, 2405],
        [third_floor_y, 4060]
    ]

    live_max_asce_point_loads = [
        [second_floor_y, 37790],
        [third_floor_y, 60400]
    ]
    
    live_min_asce_normal = get_normal(
            y_vals=y_vals,
            effective_widths=effective_widths,
            absolute_widths=absolute_widths,
            thicknesses=thicknesses,
            unit_weight=0,
            point_loads=live_min_asce_point_loads
        )
    
    live_max_asce_normal = get_normal(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        thicknesses=thicknesses,
        unit_weight=0,
        point_loads=live_max_asce_point_loads
    )

    plt.plot(y_vals/12, live_min_balt_normal, label='Balt, N-S')
    plt.plot(y_vals/12, live_max_balt_normal, label='Balt, E-W')
    plt.plot(y_vals/12, live_min_asce_normal, label='ASCE, N-S')
    plt.plot(y_vals/12, live_max_asce_normal, label='ASCE, E-W')
    plt.legend()
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Load (lb)')
    plt.title('Live Loading')
    plt.show()


    #----Roof loads----
    roof_y = 651 - 45 #For integration purposes
    roof_load = [[roof_y, 8235]]

    roof_normal = get_normal(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        thicknesses=thicknesses,
        unit_weight=0,
        point_loads=roof_load
    )

    plt.plot(y_vals, roof_normal)
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Load (lb)')
    plt.title('Roof Loading')
    plt.show()
   
    #----Wind Loads----
    wind_force_balt = 30 * 12**-2 #psi
    wind_vec_balt = wind_force_balt * np.ones(y_vals.shape)
    

    shear_balt, moment_balt = get_lateral_forces(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        wind_pressure=wind_vec_balt,
        N=N
    )

    
    wind_force_asce = 12.5 * 12**-2 #psi
    wind_vec_asce = wind_force_asce * np.ones(y_vals.shape)
    
    
    shear_asce, moment_asce = get_lateral_forces(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        wind_pressure=wind_vec_asce,
        N=N
    )
    
    plt.plot(y_vals /12, shear_balt, label='Balt')
    plt.plot(y_vals /12, shear_asce, label='ASCE')
    
    plt.legend()
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Load (lb)')
    plt.title('Wind Shear')
    plt.show()



    plt.plot(y_vals /12, moment_balt / 12, label='Balt')
    plt.plot(y_vals /12, moment_asce / 12, label='ASCE')
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Moment (lb * ft)')
    plt.legend()
    plt.title('Wind Moment')
    plt.show()

    plt.plot(live_min_balt_normal - live_min_asce_normal)
    plt.show()

    load_dict_balt_min = {
        'title': 'Baltimore 1908 Loading (N-S joists, Cantilever)',
        'D': dead_load_normal,
        'L': live_min_balt_normal,
        'Lr': roof_normal,
        'W_s': shear_balt,
        'W_m': moment_balt
    }

    load_dict_balt_max = {
        'title': 'Baltimore 1908 Loading (E-W joists, Cantilever)',
        'D': dead_load_normal,
        'L': live_max_balt_normal,
        'Lr': roof_normal,
        'W_s': shear_balt,
        'W_m': moment_balt
    }

    load_dict_asce_min = {
        'title': 'ASCE Loading (N-S joists, Cantilever)',
        'D': dead_load_normal,
        'L': live_min_asce_normal,
        'Lr': roof_normal,
        'W_s': shear_asce,
        'W_m': moment_asce
    }

    load_dict_asce_max = {
        'title': 'ASCE Loading (E-W joists, Cantilever)',
        'D': dead_load_normal,
        'L': live_max_asce_normal,
        'Lr': roof_normal,
        'W_s': shear_asce,
        'W_m': moment_asce
    }

    dict_list = [
        load_dict_balt_min,
        load_dict_balt_max,
        load_dict_asce_min,
        load_dict_asce_max
    ]

    for loading_dict in dict_list:
        output_loading_dict(loading_dict)
    #Now we do it with the simply supported assumption
    load_dict_balt_min['W_s'], load_dict_balt_min['W_m'] = get_lateral_forces_simply_supported(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        wind_pressure=wind_vec_balt,
        N=N
    )
    load_dict_balt_max['W_s'], load_dict_balt_max['W_m'] = get_lateral_forces_simply_supported(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        wind_pressure=wind_vec_balt,
        N=N
    )
    load_dict_asce_min['W_s'], load_dict_asce_min['W_m'] = get_lateral_forces_simply_supported(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        wind_pressure=wind_vec_asce,
        N=N
    )
    load_dict_asce_max['W_s'], load_dict_asce_max['W_m'] = get_lateral_forces_simply_supported(
        y_vals=y_vals,
        effective_widths=effective_widths,
        absolute_widths=absolute_widths,
        wind_pressure=wind_vec_asce,
        N=N
    )

    for loading_dict in dict_list:
        loading_dict['title'] = loading_dict['title'].replace('Cantilever', 'Simply Supported')
        output_loading_dict(loading_dict)

    plt.plot(y_vals/12, load_dict_balt_max['W_s'], label='Balt')
    plt.plot(y_vals/12, load_dict_asce_max['W_s'], label='ASCE')
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Load (lb)')
    plt.title('Wind Shear')
    plt.legend()
    plt.show()
    
    plt.plot(y_vals/12, load_dict_balt_max['W_m'] / 12, label='Balt')
    plt.plot(y_vals/12, load_dict_asce_max['W_m'] / 12, label='ASCE')
    plt.xlabel('Elevation (ft)')
    plt.ylabel('Load (lb * ft)')
    plt.title('Wind Moment')
    plt.legend()
    plt.show()