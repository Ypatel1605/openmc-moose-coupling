import openmc
import sys

# In[Case switch: run once with False (bare core), then with True (BeO reflector)]
REFLECTOR = "--reflector" in sys.argv

# In[Dimensions [cm], from the KRUSTY benchmark]
R_FUEL_IN  = 3.98780 / 2      # central hole radius
R_FUEL_OUT = 10.99820 / 2     # fuel outer radius
H_FUEL     = 25.00122         # core height
R_REFL_IN  = 14.48562 / 2     # BeO reflector inner radius
R_REFL_OUT = R_REFL_IN + 11.80719

# In[Material: U-7.65Mo fuel, 93.1 wt% U-235]
fuel = openmc.Material(name="U-7.65Mo")
fuel.set_density("g/cm3", 17.34)
fuel.add_element("U", 0.9235, "wo", enrichment=93.1)
fuel.add_element("Mo", 0.0765, "wo")
fuel.temperature = 300

# In[Material: BeO reflector, with thermal scattering data (MCNP's MT card)]
beo = openmc.Material(name="BeO")
beo.set_density("g/cm3", 2.86)
beo.add_element("Be", 1.0, "ao")
beo.add_element("O", 1.0, "ao")
beo.add_s_alpha_beta("c_Be_in_BeO")
beo.add_s_alpha_beta("c_O_in_BeO")
beo.temperature = 300

# In[Surfaces]
fuel_in  = openmc.ZCylinder(r=R_FUEL_IN)
fuel_out = openmc.ZCylinder(r=R_FUEL_OUT)
refl_in  = openmc.ZCylinder(r=R_REFL_IN)
refl_out = openmc.ZCylinder(r=R_REFL_OUT, boundary_type="vacuum")
bottom   = openmc.ZPlane(z0=-H_FUEL / 2, boundary_type="vacuum")
top      = openmc.ZPlane(z0=+H_FUEL / 2, boundary_type="vacuum")
axial    = +bottom & -top

# In[Cells: central hole, fuel annulus, gap (for heat pipes), reflector]
hole = openmc.Cell(name="central hole", region=-fuel_in & axial)
core = openmc.Cell(name="fuel", fill=fuel, region=+fuel_in & -fuel_out & axial)
gap  = openmc.Cell(name="gap", region=+fuel_out & -refl_in & axial)
refl = openmc.Cell(name="reflector", fill=beo if REFLECTOR else None,
                   region=+refl_in & -refl_out & axial)
geometry = openmc.Geometry([hole, core, gap, refl])

# In[Settings]
settings = openmc.Settings()
settings.batches = 150        # total cycles
settings.inactive = 50        # cycles discarded while the source converges
settings.particles = 20000    # histories per cycle
settings.source = openmc.IndependentSource(
    space=openmc.stats.Box([-R_FUEL_OUT, -R_FUEL_OUT, -H_FUEL / 2],
                           [ R_FUEL_OUT,  R_FUEL_OUT,  H_FUEL / 2]),
    constraints={"fissionable": True})

model = openmc.Model(geometry=geometry, materials=openmc.Materials([fuel, beo]), settings=settings)

# In[Geometry check plots]
for basis in ("xy", "xz"):
    ax = model.geometry.plot(basis=basis, width=(2 * R_REFL_OUT, 2 * R_REFL_OUT),
                             pixels=(600, 600), color_by="material")
    ax.figure.savefig(f"results/krusty_{basis}.png", dpi=120)

# In[Run]
model.run(cwd="krusty_reflected" if REFLECTOR else "krusty_bare")