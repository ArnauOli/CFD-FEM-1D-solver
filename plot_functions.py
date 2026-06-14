import os
import glob
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


"""
 HERE THE PLOTTING FUNCTIONS ARE CREATED! 

 The following functions can be found in here: 

    1. Docu list. Returns an array with all the docs results

    2. Extract ite and time: The iteration and physical time are obtained

    2. Mesh position: This function returns a snapshot of the mesh position!

    3. Solutions position: This function returns a snapshot of the solution at a 
       given time, where the position of the nodes can be clearly seen. 

       
"""

def docu_list(folder_dir):
    pattern = os.path.join(folder_dir, "results_*_t_*") # All results file have this structure
    documents_array = glob.glob(pattern) # List of all the docs with this pattern
    return documents_array

def extract_ite_time(filepath):
    filename = os.path.basename(filepath) # (Returns the name of the txt)

    # Here the re.search function is used. It searches for textes with the specified
    # structures. With a .group, we can recover the content: 
    match = re.search(r"results_(\d+)_t_(\d+\.?\d*)", filename)
    
    if match:
        iteration = int(match.group(1))
        time = float(match.group(2))
        return iteration, time
    else: 
        return None, None
    
def docu_and_info(folder):
    # Returns the list of snapshots sorted by iteration
    # We get the docu list: 
    documents = docu_list(folder)
    docu_size = len(documents)
    info_list = np.empty((docu_size, 3), dtype=object)

    for i, document in enumerate(documents):
        ite, t = extract_ite_time(document)
        row_info = [ite, t, document]
        info_list[i, :] = row_info
    
    info_list = info_list[info_list[:, 0].argsort()]
    return info_list


def mesh_snapshot(folder, ite, output_folder):

    docu_list = docu_and_info(folder)

    # We look for the results file that contains the iteration. 
    filepath = None
    t_phys = None

    for row in docu_list:
        if row[0] == ite:       
            t_phys = row[1]      
            filepath = row[2]    
            break
            
    if filepath is None:
        print(f"Error: Iteration {ite} was not present in the results.")
        return

    # 3. We read the snapshot info
    df = pd.read_csv(filepath, sep=r'\s+').rename(columns=str.strip)
    
    x = df['X_pos']
    E = df['stifness_E']
    F = df['force_L']

    # 4. CREATION OF THE THREE PLOTS: 
    # sharex=True makes sinchronus zoom
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    
    # --- FIRST PLOT: VERTICAL LINES FOR THE MESH POSITION: 
    ax1.vlines(x, 0, 1, colors='gray', linestyles='-', lw=0.8, alpha=0.7)
    ax1.get_yaxis().set_visible(False) # No y axis, 1D mesh
    ax1.set_title(f"Nodes position in the 1D mesh | Total nodes: {len(x)}")
    ax1.grid(False)

    # --- Plot 2: (stifness_E) ---
    ax2.plot(x, E, color='blue', marker='o', markersize=3, linestyle='-', lw=1.5)
    ax2.set_ylabel('Stifness (E)')
    ax2.set_title('Stifness values')
    ax2.grid(True, linestyle='--', alpha=0.5)

    # --- Plot 3: Compression fore location (force_L) ---
    ax3.plot(x, F, color='red', marker='s', markersize=3, linestyle='-', lw=1.5)
    ax3.set_ylabel('Force (L)')
    ax3.set_xlabel('X Position')
    ax3.set_title('Node applied force')
    ax3.grid(True, linestyle='--', alpha=0.5)

    # 5. Títol superior general de la finestra i ajust de marges
    plt.suptitle(f"Snapshot analysis - Iteration {ite} | Physical time: {t_phys:.4f}", fontsize=14, fontweight='bold')
    plt.tight_layout() # Evita que els títols i etiquetes se superposin
    
    # Mostrem la finestra amb els 3 gràfics
    add_text = f"Mesh snap t {t_phys} ite {ite}.svg"
    save_name = output_folder + add_text
    plt.savefig(save_name)
    

def plot_results(folder, ite, output_folder):

    docu_list = docu_and_info(folder)

    # We look for the results file that contains the iteration. 
    filepath = None
    t_phys = None

    for row in docu_list:
        if row[0] == ite:       
            t_phys = row[1]      
            filepath = row[2]    
            break

    if filepath is None:
        print(f"Error: Iteration {ite} was not found.")
        return

    columns = pd.read_csv(filepath, sep=r'\s+').rename(columns=str.strip)
    
    x = columns['X_pos']
    rho = columns['rho']
    vel = columns['vel']
    p = columns['p']

    
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 9), sharex=True)

    # --- PLOT 1: Rho ---
    # Vertical lines
    ax1.vlines(x, ymin=rho.min()*0.9, ymax=rho.max()*1.1, colors='lightgray', linestyles='-', lw=0.5, zorder=1)
    # Solution
    ax1.plot(x, rho, color='black', marker='o', markersize=2, lw=1.5, zorder=2, label='Densitat ($\rho$)')
    ax1.set_ylabel('Density ($\\rho$)')
    ax1.set_title('Density Profile')
    ax1.grid(True, linestyle=':', alpha=0.5)

    # --- PLOT 2: Vel ---
    ax2.vlines(x, ymin=vel.min()-0.1, ymax=vel.max()+0.1, colors='lightgray', linestyles='-', lw=0.5, zorder=1)
    ax2.plot(x, vel, color='teal', marker='o', markersize=2, lw=1.5, zorder=2, label='Velocitat ($u$)')
    ax2.set_ylabel('Velocity ($v$)')
    ax2.set_title('Velocity Profile')
    ax2.grid(True, linestyle=':', alpha=0.5)

    # --- PLOT 3: P ---
    ax3.vlines(x, ymin=p.min()*0.9, ymax=p.max()*1.1, colors='lightgray', linestyles='-', lw=0.5, zorder=1)
    ax3.plot(x, p, color='crimson', marker='o', markersize=2, lw=1.5, zorder=2, label='Pressió ($p$)')
    ax3.set_ylabel('Pressure ($p$)')
    ax3.set_xlabel('X Position')
    ax3.set_title('Pressure Profile')
    ax3.grid(True, linestyle=':', alpha=0.5)

    # 2. Title
    plt.suptitle(f"Fluid Variables - Iteration {ite} | Time: {t_phys:.4f}", fontsize=14, fontweight='bold')
    plt.tight_layout()

    # 3. Save plot
    filename = f"Fluid_variables_t_{t_phys:.4f}_ite_{ite:04d}.svg"
    save_name = os.path.join(output_folder, filename)
    
    plt.savefig(save_name)
    plt.close()
    

    
