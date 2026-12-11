# In[Libraries]
import sys
from pathlib import Path
import openmc

# In[Run Options]
EMPTY_GROOVES = "cardinal"      # "none" (8 rods), "cardinal" (0/90/180/270 deg) or "diagonal"
if len(sys.argv) > 1 and sys.argv[1] in ("none", "cardinal", "diagonal"):
    EMPTY_GROOVES = sys.argv[1]  # e.g. python openmc/krusty_vtb.py diagonal

# In[Load the model converted by openmc_serpent_adapter]
REPO = Path(__file__).resolve().parents[1]
model = openmc.Model.from_model_xml(REPO / "openmc" / "krusty_vtb_adapter" / "model.xml")
cells = model.geometry.get_all_cells()
air = model.geometry.get_all_universes()[99]       # Serpent universe 99 = air

# In[Empty 4 of the 8 grooves (experiment: 4 support rods, 4 open channels)]
# Support-rod cells in the Serpent file, one block of 8 per axial section,
# always in the order e, n, w, s, ne, nw, sw, se
ROD_SECTIONS = {"lower axial reflector": 102, "fuel": 229, "upper axial reflector": 252,
                "borated plug": 292, "lower flange": 322, "upper flange": 352, "below hanger": 389}
OFFSET = {"none": (), "cardinal": (0, 1, 2, 3), "diagonal": (4, 5, 6, 7)}

for first_id in ROD_SECTIONS.values():
    for k in OFFSET[EMPTY_GROOVES]:
        cells[first_id + k].fill = air
print(f"Empty grooves: {EMPTY_GROOVES} ({len(OFFSET[EMPTY_GROOVES]) * len(ROD_SECTIONS)} rod cells set to air)")

# In[Settings]
model.settings.particles = 50000    # histories per batch
model.settings.batches = 300
model.settings.inactive = 50
model.settings.source = openmc.IndependentSource(
    space=openmc.stats.Box([-5.4991, -5.4991, 0.0], [5.4991, 5.4991, 25.0012]),
    constraints={"fissionable": True})   # start neutrons in the fuel

# In[Geometry Plots]
ax = model.geometry.plot(basis="xy", origin=(0, 0, 12.5), width=(14, 14),
                         pixels=(800, 800), color_by="material")
ax.figure.savefig(REPO / "results" / f"vtb_core_{EMPTY_GROOVES}.png", dpi=120)

# In[Run]
sp_path = model.run(cwd=REPO / f"krusty_vtb_{EMPTY_GROOVES}")
with openmc.StatePoint(sp_path) as sp:
    print(f"k = {sp.keff.n:.5f} +/- {sp.keff.s:.5f}  (VTB 4-rod MCNP 1.00076, Serpent 1.00081)")
