import matplotlib as mpl, matplotlib.pyplot as plt
INK = '#3B2F2A'; TERRA = '#B8462F'; BLUE = '#3A6B8C'; OCHRE = '#E0A93B'; SAGE = '#6FA287'; PLUM = '#5E3350'; GREY = '#D8D0C6'; MID = '#9A8F84'; LIGHT = '#F4EFE8'
MM = 1 / 25.4
def setup():
    mpl.rcParams.update({'font.family': 'Arial', 'font.size': 7.5, 'axes.labelsize': 8, 'axes.titlesize': 8.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
                         'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK, 'ytick.color': INK, 'axes.linewidth': 0.7, 'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
                         'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
                         'figure.dpi': 150, 'savefig.dpi': 400, 'lines.linewidth': 1.0, 'patch.linewidth': 0.6})
def panel(ax, letter, title=None, dx=-0.02, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10.5, fontweight='bold', va='bottom', ha='right')
    if title: ax.text(dx + 0.02, dy, title, transform=ax.transAxes, fontsize=8.5, fontweight='bold', va='bottom', ha='left')
def save(fig, name):
    import os
    d = os.path.expandvars('$NANO_ROOT/figures')
    fig.savefig(f'{d}/{name}.png', dpi=400, bbox_inches='tight', facecolor='white'); fig.savefig(f'{d}/{name}.pdf', bbox_inches='tight', facecolor='white')
    fig.savefig(f'{d}/{name}_preview.png', dpi=110, bbox_inches='tight', facecolor='white'); plt.close(fig)
NICE = {'MECH5': 'Cell-mechanics module (5 genes)', 'YAP/TAZ targets': 'YAP/TAZ targets (22 genes)', 'CORDENONSI_YAP_CONSERVED_SIGNATURE': 'YAP conserved signature', 'GOBP_STRESS_FIBER_ASSEMBLY': 'Stress fiber assembly',
        'GOCC_CELL_SUBSTRATE_JUNCTION': 'Cell-substrate junction', 'GOBP_FOCAL_ADHESION_ASSEMBLY': 'Focal adhesion assembly', 'GOCC_ACTIN_FILAMENT_BUNDLE': 'Actin filament bundle', 'GOCC_CAVEOLA': 'Caveola',
        'GOCC_CORTICAL_ACTIN_CYTOSKELETON': 'Cortical actin cytoskeleton', 'GOBP_ACTOMYOSIN_STRUCTURE_ORGANIZATION': 'Actomyosin organization', 'REACTOME_RHO_GTPASES_ACTIVATE_ROCKS': 'RHO GTPases activate ROCKs',
        'REACTOME_SMOOTH_MUSCLE_CONTRACTION': 'Smooth muscle contraction', 'REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS': 'Integrin cell-surface interactions', 'GOCC_NUCLEAR_LAMINA': 'Nuclear lamina'}
def nice(s):
    if s in NICE: return NICE[s]
    return s.replace('HALLMARK_', '').replace('_', ' ').capitalize().replace('Tnfa', 'TNFα').replace('nfkb', 'NF-κB').replace('Il2 stat5', 'IL2–STAT5').replace('Il6 jak stat3', 'IL6–JAK–STAT3').replace('Mtorc1', 'mTORC1').replace('P53', 'p53').replace('Kras', 'KRAS').replace('Uv ', 'UV ')
