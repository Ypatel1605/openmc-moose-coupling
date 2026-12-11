# In[Libraries]
import argparse
from pathlib import Path
import numpy as np
import openmc

# In[Run Options]
parser = argparse.ArgumentParser()
parser.add_argument("--empty-grooves", choices=["none", "cardinal", "diagonal"], default="cardinal",
                    help="which 4 grooves have no support rod (experiment: 4 rods, 4 open channels)")
parser.add_argument("--no-source", action="store_true", help="remove the AmBe source and holder")
parser.add_argument("--particles", type=int, default=50000)
parser.add_argument("--batches", type=int, default=300)
parser.add_argument("--inactive", type=int, default=50)
parser.add_argument("--plot-only", action="store_true")
args, _ = parser.parse_known_args()
REPO = Path(__file__).resolve().parents[1]

# In[Dimensions [cm], from the VTB Serpent model]
Z_FUEL_TOP  = 25.0012
R_HOLE      = 1.99390                # central hole in the fuel
R_FUEL      = 5.49910                # fuel outer radius
R_LAYER     = 5.28591                # grooves open into slots outside this radius
R_GROOVE_C  = 5.19938                # radius of the 8 groove centers
R_ROD       = 0.63500                # support rod (heat pipe positions)
W_FUEL_SLOT = 0.64770                # groove radius = slot half-width, in the fuel
W_SLOT      = 0.95250                # groove radius = slot half-width, elsewhere
R_PLUG      = 6.35000                # axial reflectors, bore shield plug
R_BOUNDARY  = 50.96002               # outer radius of the problem
Z_BOTTOM, Z_TOP = -35.0, 49.1414     # bottom and top of the problem

# In[Fuel zones for coupling: 7 radial x 6 axial]
FUEL_R = [R_HOLE, 2.6, 3.175, 3.6, 4.1, 4.45168, R_LAYER, R_FUEL]
FUEL_Z = [0.0, 4.0, 8.33374, 12.0, 16.6675, 20.0, Z_FUEL_TOP]

GROOVE_DIRS = {"e": 0, "ne": 45, "n": 90, "nw": 135, "w": 180, "sw": 225, "s": 270, "se": 315}
EMPTY = {"none": (), "cardinal": ("e", "n", "w", "s"), "diagonal": ("ne", "nw", "sw", "se")}

# In[Materials Make Function: builds a material from element or nuclide atom fractions]
def make(name, atom_density, composition, sab=()):
    # atom_density in atoms/b-cm, composition = {element or nuclide: atom fraction}
    m = openmc.Material(name=name)
    for key, frac in composition.items():
        if key[-1].isdigit():
            m.add_nuclide(key, frac, "ao")       # e.g. "U235"
        else:
            m.add_element(key, frac, "ao")       # natural element, e.g. "Fe"
    m.set_density("atom/b-cm", atom_density)
    for table in sab:
        m.add_s_alpha_beta(table)
    m.temperature = 300
    return m

# In[Materials]
# U-7.65Mo fuel, one composition per fuel piece (bottom, middle, top)
FUEL_PIECES = {
    "bottom": (0.0496314, {"U233": 8.35e-6, "U234": 0.0084335, "U235": 0.77048, "U236": 0.0035024,
                           "U238": 0.04467, "Mo": 0.1669, "C": 0.0050456, "Si": 0.00053757,
                           "Fe": 0.00022635, "Ni": 0.00019743}),
    "middle": (0.0498516, {"U233": 8.27e-6, "U234": 0.0084938, "U235": 0.76314, "U236": 0.0045662,
                           "U238": 0.043575, "Mo": 0.16989, "C": 0.008974, "Si": 0.00091663,
                           "Fe": 0.0002561, "Ni": 0.00018426}),
    "top":    (0.0495875, {"U233": 8.36e-6, "U234": 0.0084064, "U235": 0.77158, "U236": 0.0033615,
                           "U238": 0.044868, "Mo": 0.16617, "C": 0.0047341, "Si": 0.00044546,
                           "Fe": 0.00022404, "Ni": 0.0002036}),
}
PIECE_OF_ZONE = ["bottom", "bottom", "middle", "middle", "top", "top"]   # axial zone -> piece

# Structural and reflector materials (compositions from the Serpent file)
SS304 = {"Fe": 0.69593, "Cr": 0.19198, "Ni": 0.080408, "Mn": 0.014195, "Si": 0.0050122,
         "Cu": 0.0040793, "N": 0.0029305, "Mo": 0.0018953, "Co": 0.0013789, "C": 0.001133,
         "P": 0.000587, "S": 0.00047253}
SS316 = {"Fe": 0.69477, "Cr": 0.18218, "Ni": 0.086345, "Mn": 0.017675, "Si": 0.011983,
         "Cu": 0.0031255, "Mo": 0.0021567, "C": 0.00091868, "P": 0.0004453, "N": 0.00039389}
CARBON_STEEL = {"Fe": 0.95671, "C": 0.018734, "Cr": 0.0085498, "Mn": 0.0074925, "Si": 0.0042992,
                "Cu": 0.0014683, "Mo": 0.00085816, "Ni": 0.0005611, "Al": 0.00050852,
                "N": 0.00034873, "V": 0.00032321, "P": 0.00014175}
ALUMINUM = {"Al": 0.97856, "Mg": 0.010256, "Si": 0.0070423, "Fe": 0.0016496, "Cu": 0.0011512,
            "Cr": 0.00057319, "Mn": 0.00044385, "Zn": 0.00020715, "Ti": 0.00011318}
BEO = {"Be": 0.50003, "O": 0.49974, "S": 0.00023631}
BEO_SAB = ("c_Be_in_BeO", "c_O_in_BeO")
B4C = {"B": 0.79852, "C": 0.20148}

mat = {
    "air":                        make("air", 4.55529e-5, {"N": 0.61806, "O": 0.23644, "H": 0.1417,
                                                           "Ar": 0.0036794, "C": 0.00011841}),
    "Al":                         make("Al", 0.058918, ALUMINUM),
    "Al_AmBe_holder":             make("Al_AmBe_holder", 0.060012, ALUMINUM),
    "AmBe":                       make("AmBe", 0.00231854, {"Be": 0.91715, "O": 0.055197, "Am241": 0.027654}),
    "beo_axial_plug_top":         make("beo_axial_plug_top", 0.119673, BEO, BEO_SAB),   # lower axial reflector
    "beo_axial_refl_top":         make("beo_axial_refl_top", 0.12152, BEO, BEO_SAB),    # upper axial reflector
    "beo_radial_refl_inner":      make("beo_radial_refl_inner", 0.13382, BEO, BEO_SAB),
    "beo_radial_refl_outer":      make("beo_radial_refl_outer", 0.1347, BEO, BEO_SAB),
    "b4c_shield":                 make("b4c_shield", 0.102484, B4C),
    "b4c_platen":                 make("b4c_platen", 0.101473, B4C),
    "bore_shield_axial_bottom_t": make("bore_shield_axial_bottom_t", 0.0864603, SS304),
    "bore_shield_axial_bottom_b": make("bore_shield_axial_bottom_b", 0.0464603, SS304),
    "dig_spacer_bottom":          make("dig_spacer_bottom", 0.0866869, SS304),
    "hanger_top":                 make("hanger_top", 0.0863841, SS304),
    "support_rod":                make("support_rod", 0.0851987, SS304),
    "ss_level_plate":             make("ss_level_plate", 0.0857797, SS304),
    "ss_low_level_plate":         make("ss_low_level_plate", 0.0874651, SS304),
    "top_ring_shield_outer":      make("top_ring_shield_outer", 0.0874466, SS304),
    "top_ring_shield_inner":      make("top_ring_shield_inner", 0.0874978, SS304),
    "rad_shield":                 make("rad_shield", 0.0875251, SS304),
    "comet_plate":                make("comet_plate", 0.0858057, CARBON_STEEL),
    "ss316":                      make("ss316", 0.0862294, SS316),
}

# One material per fuel zone, so each zone can get its own temperature and density later
fuel_zone_mat = {}
for i in range(len(FUEL_R) - 1):
    for j in range(len(FUEL_Z) - 1):
        density, comp = FUEL_PIECES[PIECE_OF_ZONE[j]]
        fuel_zone_mat[i, j] = make(f"fuel_r{i + 1}_z{j + 1}", density, comp)

# In[Geometry]
# Geometry definitions: shared surfaces, vacuum boundary and simple shapes
outer = openmc.ZCylinder(r=R_BOUNDARY, boundary_type="vacuum")
bottom = openmc.ZPlane(z0=Z_BOTTOM, boundary_type="vacuum")
top = openmc.ZPlane(z0=Z_TOP, boundary_type="vacuum")
_planes = {Z_BOTTOM: bottom, Z_TOP: top}                  # every part touching the boundary
_cyls = {(round(R_BOUNDARY, 6), 0.0, 0.0): outer}         # reuses these vacuum surfaces

def zplane(z):
    if z not in _planes:
        _planes[z] = openmc.ZPlane(z0=z)
    return _planes[z]

def zcyl(r, x0=0.0, y0=0.0):
    key = (round(r, 6), round(x0, 6), round(y0, 6))
    if key not in _cyls:
        _cyls[key] = openmc.ZCylinder(x0=x0, y0=y0, r=r)
    return _cyls[key]

def slab(z1, z2):
    return +zplane(z1) & -zplane(z2)

def disk(r, z1, z2):
    return -zcyl(r) & slab(z1, z2)

def ring(r_in, r_out, z1, z2):
    return +zcyl(r_in) & -zcyl(r_out) & slab(z1, z2)

def box(x1, x2, y1, y2, z1, z2):
    return (+openmc.XPlane(x0=x1) & -openmc.XPlane(x0=x2) &
            +openmc.YPlane(y0=y1) & -openmc.YPlane(y0=y2) & slab(z1, z2))

def groove_xy(direction, radius=R_GROOVE_C):
    a = np.radians(GROOVE_DIRS[direction])
    return radius * np.cos(a), radius * np.sin(a)

def keyholes(w, r_out):
    # 8 grooves: round channel of radius w plus a slot of half-width w out to r_out
    shapes = []
    for d, deg in GROOVE_DIRS.items():
        a = np.radians(deg)
        x0, y0 = groove_xy(d)
        side_lo = openmc.Plane(a=-np.sin(a), b=np.cos(a), d=-w)
        side_hi = openmc.Plane(a=-np.sin(a), b=np.cos(a), d=+w)
        outward = openmc.Plane(a=np.cos(a), b=np.sin(a), d=0.0)
        slot = +side_lo & -side_hi & +outward & +zcyl(R_LAYER) & -zcyl(r_out)
        shapes.append(-zcyl(w, x0, y0) | slot)
    return openmc.Union(shapes)

# Component list: every solid part (air is added automatically at the end)
components = []          # (name, material, region, z_low, z_high)

def add(name, material, region, z1, z2):
    components.append((name, material, region, z1, z2))

KEY_FUEL = keyholes(W_FUEL_SLOT, R_FUEL)

# Radial shield, comet plate and the platen under the core
add("comet_plate", mat["comet_plate"], ring(20.48002, R_BOUNDARY, -27.935, -25.395), -27.935, -25.395)
add("radial_shield_block", mat["rad_shield"], ring(20.48002, R_BOUNDARY, -25.395, 37.7113), -25.395, 37.7113)
add("platen_refl_1", mat["ss_level_plate"], disk(19.84375, -27.935, -20.4776), -27.935, -20.4776)
add("platen_b4C", mat["b4c_platen"], disk(19.84375, -20.4776, -15.3976), -20.4776, -15.3976)
add("platen_ss_upper_plate", mat["ss_level_plate"], ring(7.14058, 19.84375, -15.3976, -5.2376), -15.3976, -5.2376)

# Radial BeO reflector (sits on the platen) and the steel center ring
add("radial_refl_inner", mat["beo_radial_refl_inner"], ring(7.14058, 12.7, -5.2376, 23.3667), -5.2376, 23.3667)
add("radial_refl_outer", mat["beo_radial_refl_outer"], ring(12.7, 19.05, -5.2376, 23.3667), -5.2376, 23.3667)
add("center_ring", mat["ss316"], ring(7.04913, 7.14058, -15.3976, Z_FUEL_TOP), -15.3976, Z_FUEL_TOP)

# Below the core: end plate, retaining plate with its rods, lower axial BeO reflector
add("end_plate", mat["bore_shield_axial_bottom_t"], disk(R_PLUG, -14.1351, -12.065), -14.1351, -12.065)
add("low_retaining_plate_spacer", mat["dig_spacer_bottom"], disk(3.175, -12.065, -10.16), -12.065, -10.16)
retaining_rods = []
for d in GROOVE_DIRS:
    r_pos = R_GROOVE_C if len(d) == 1 else 5.08000          # diagonal rods sit at r = 5.08 here
    x0, y0 = groove_xy(d, r_pos)
    rod = -zcyl(0.47625, x0, y0) & slab(-12.065, -10.16)
    retaining_rods.append(rod)
    add(f"rd_across_retaining_plate_{d}", mat["support_rod"], rod, -12.065, -10.16)
not_rods = ~openmc.Union(retaining_rods)
add("low_retaining_plate_bottom", mat["bore_shield_axial_bottom_b"],
    ring(3.175, R_PLUG, -12.065, -10.795) & not_rods, -12.065, -10.795)
add("low_retaining_plate_top", mat["bore_shield_axial_bottom_t"],
    ring(3.175, R_PLUG, -10.795, -10.16) & not_rods, -10.795, -10.16)

key = keyholes(W_SLOT, R_PLUG)
add("low_axial_ref", mat["beo_axial_plug_top"], ring(3.175, R_PLUG, -10.16, 0.0) & ~key, -10.16, 0.0)
add("low_refl_inner", mat["beo_axial_plug_top"], ring(0.33655, 3.175, -10.16, -0.15748), -10.16, -0.15748)

# Fuel: 42 zones, with the keyhole grooves cut out of the outer zones
for i in range(len(FUEL_R) - 1):
    for j in range(len(FUEL_Z) - 1):
        region = ring(FUEL_R[i], FUEL_R[i + 1], FUEL_Z[j], FUEL_Z[j + 1])
        if FUEL_R[i + 1] > R_GROOVE_C - W_FUEL_SLOT:            # only the zones the grooves cross
            region = region & ~KEY_FUEL
        add(f"fuel_r{i + 1}_z{j + 1}", fuel_zone_mat[i, j], region, FUEL_Z[j], FUEL_Z[j + 1])
add("jacket", mat["Al"], ring(6.0325, R_PLUG, 0.0, Z_FUEL_TOP), 0.0, Z_FUEL_TOP)

# Above the core: upper axial BeO reflector, bore shield plug, B4C flanges, hanger
key = keyholes(W_SLOT, R_PLUG)
add("top_axial_ref_plug", mat["beo_axial_refl_top"],
    ring(0.55944, R_PLUG, Z_FUEL_TOP, 28.8366) & ~key, Z_FUEL_TOP, 28.8366)
add("top_axial_ref_no_plug", mat["beo_axial_refl_top"], disk(R_PLUG, 28.8366, 35.1612) & ~key, 28.8366, 35.1612)
add("top_axial_borated_plug", mat["bore_shield_axial_bottom_t"], disk(R_PLUG, 35.1612, 38.9712) & ~key, 35.1612, 38.9712)
add("top_axial_borated_flange_low", mat["b4c_shield"], disk(R_PLUG, 38.9712, 40.8762) & ~key, 38.9712, 40.8762)
add("top_axial_borated_flange_top", mat["b4c_shield"],
    disk(7.3025, 40.8762, 44.0613) & ~keyholes(W_SLOT, 7.3025), 40.8762, 44.0613)
add("square_hanger_low_stage", mat["hanger_top"],
    ring(R_HOLE, 10.4775, 44.0613, 47.8714) & ~keyholes(W_SLOT, 10.4775), 44.0613, 47.8714)

# Top shield rings around the upper reflector
add("top_ring_inner_l", mat["top_ring_shield_inner"], ring(7.04913, 15.22413, 31.3613, 32.324), 31.3613, 32.324)
add("top_ring_inner_h", mat["top_ring_shield_inner"], ring(7.04913, 10.4775, 32.324, 36.769), 32.324, 36.769)
add("top_ring_outer_l", mat["top_ring_shield_outer"], ring(15.22413, 20.48002, 31.3613, 32.324), 31.3613, 32.324)
add("top_ring_outer_h", mat["top_ring_shield_outer"], ring(10.4775, 20.48002, 32.324, 37.7113), 32.324, 37.7113)
add("top_ring_inner_b4C", mat["b4c_shield"], ring(7.874, 10.4775, 36.769, 40.8762), 36.769, 40.8762)

# Top support plates (square), B4C bars and the hanger top
outside_bore = +zcyl(10.4775) & -zcyl(R_BOUNDARY)
add("ss_low_plate", mat["ss_low_level_plate"], box(-38.1, 38.1, -31.75, 31.75, 37.7113, 38.9712) & outside_bore, 37.7113, 38.9712)
add("B4C_inner_plate", mat["b4c_shield"], box(-38.1, 38.1, -31.75, 31.75, 38.9712, 44.0613) & outside_bore, 38.9712, 44.0613)
add("B4C_side_bar_s", mat["b4c_shield"], box(-38.1, 38.1, -46.99, -31.75, 37.7113, 42.7913) & -zcyl(R_BOUNDARY), 37.7113, 42.7913)
add("B4C_side_bar_n", mat["b4c_shield"], box(-38.1, 38.1, 31.75, 46.99, 37.7113, 42.7913) & -zcyl(R_BOUNDARY), 37.7113, 42.7913)
add("ss_upper_plate", mat["ss_level_plate"], box(-38.1, 38.1, -46.99, 46.99, 44.0613, 47.8714) & outside_bore, 44.0613, 47.8714)
add("square_hanger_top", mat["hanger_top"], box(-12.7, 12.7, -12.7, 12.7, 47.8714, Z_TOP) & +zcyl(R_HOLE), 47.8714, Z_TOP)

# Support rods in the 8 grooves (4 of them emptied to match the experiment)
for d in GROOVE_DIRS:
    if d in EMPTY[args.empty_grooves]:
        continue
    x0, y0 = groove_xy(d)
    add(f"support_rod_{d}", mat["support_rod"], -zcyl(R_ROD, x0, y0) & slab(-10.16, 47.8714), -10.16, 47.8714)

# AmBe neutron source in its aluminum box, hanging in the central hole
if not args.no_source:
    add("AmBe_source", mat["AmBe"], disk(0.69, 10.3801, 14.1801), 10.3801, 14.1801)
    add("AmBe_clad", mat["ss316"], ring(0.69, 1.0033, 9.85012, 14.7101) | disk(0.69, 9.85012, 10.3801)
        | disk(0.69, 14.1801, 14.7101), 9.85012, 14.7101)
    add("source_box", mat["Al_AmBe_holder"], ring(1.0033, 1.41288, 9.85012, 14.7101)
        | disk(1.41288, 9.62152, 9.85012) | disk(1.41288, 14.7101, 14.9514), 9.62152, 14.9514)
    add("source_holder_rod", mat["Al_AmBe_holder"], disk(0.33655, -10.16, 9.62152), -10.16, 9.62152)

# Air: everything else inside the boundary, built slab by slab for fast tracking
AIR_SLABS = [Z_BOTTOM, -27.935, -15.3976, -10.16, 0.0, 12.0, Z_FUEL_TOP, 31.3613, 37.7113, 44.0613, Z_TOP]
cells = [openmc.Cell(name=name, fill=m, region=reg) for name, m, reg, _, _ in components]
for z1, z2 in zip(AIR_SLABS[:-1], AIR_SLABS[1:]):
    solids = [reg for _, _, reg, a, b in components if a < z2 and b > z1]   # parts touching this slab
    region = -outer & slab(z1, z2)
    if solids:
        region = region & ~openmc.Union(solids)
    cells.append(openmc.Cell(name=f"air_{z1:g}_{z2:g}", fill=mat["air"], region=region))
geometry = openmc.Geometry(cells)
all_materials = openmc.Materials(list(mat.values()) + list(fuel_zone_mat.values()))
print(f"{len(components)} components, {len(cells)} cells, {len(all_materials)} materials; "
      f"empty grooves: {args.empty_grooves}; source: {not args.no_source}")

# In[Settings]
settings = openmc.Settings()
settings.particles = args.particles
settings.batches = args.batches
settings.inactive = args.inactive
settings.source = openmc.IndependentSource(
    space=openmc.stats.Box([-R_FUEL, -R_FUEL, 0.0], [R_FUEL, R_FUEL, Z_FUEL_TOP]),
    constraints={"fissionable": True})
settings.temperature = {"method": "nearest", "tolerance": 10}
model = openmc.Model(geometry=geometry, materials=all_materials, settings=settings)

# In[Geometry Plots]
def color(m):
    n = m.name.lower()
    return ((220, 60, 40) if n.startswith("fuel") else (90, 180, 90) if "beo" in n
            else (40, 40, 40) if "b4c" in n else (235, 235, 245) if n == "air"
            else (200, 200, 120) if n.startswith("al") else (150, 150, 170))

colors = {m: color(m) for m in all_materials}
(REPO / "results").mkdir(exist_ok=True)
for fname, kw in {"model_xy_core.png": dict(basis="xy", origin=(0, 0, 12.5), width=(14, 14)),
                  "model_xz_full.png": dict(basis="xz", origin=(0, 0, 7), width=(104, 86))}.items():
    ax = model.geometry.plot(pixels=(900, 900), color_by="material", colors=colors, **kw)
    ax.figure.savefig(REPO / "results" / fname, dpi=120)
if args.plot_only:
    raise SystemExit

# In[Run]
sp_path = model.run(cwd=REPO / f"krusty_model_{args.empty_grooves}")
with openmc.StatePoint(sp_path) as sp:
    k = sp.keff
print(f"krusty_model ({args.empty_grooves}): k = {k.n:.5f} +/- {k.s:.5f}")
