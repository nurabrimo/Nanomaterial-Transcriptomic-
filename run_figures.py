"""Redraw Figures 1-9, the table of contents graphic, and Figures S1-S10 from the saved results: python run_figures.py"""
import os, subprocess, sys
root = os.path.dirname(os.path.abspath(__file__)); env = dict(os.environ, NANO_ROOT=root, MPLBACKEND="Agg")
for s in ["figs_v4.py", "fig1_v5.py", "fig_heat_v4.py", "fig5_v4.py", "fig6_v4.py", "91_fig_correction.py", "80_si_figures.py", "fig_toc_acs.py"]:
    print("running", s, flush=True)
    subprocess.run([sys.executable, os.path.join(root, "code", s)], cwd=root, env=env, check=True, stdout=subprocess.DEVNULL)
print("done: see figures4 and figures_si")
