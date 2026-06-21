import os
import glob
import re
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from plot_functions import mesh_snapshot, plot_results
# =========================================================================================

#      WELCOME TO THE PLOTTING FUNCTIONS! HERE IS WHERE I MAKE THE PLOTS!

# =========================================================================================
#!/home/arnau/Shock_Tube_Solver/venv/bin/python


# Mesh plotting: 
output_dir = "plot_results/"
results_folder = "results"
ite = 294
os.makedirs(output_dir, exist_ok=True)

mesh_snapshot(results_folder, ite, output_dir)
plot_results(results_folder, ite, output_dir)