import openmc

# In[Material: HEU metal, ~94% U-235]
heu = openmc.Material(name="HEU")
heu.set_density("g/cm3", 18.74)
heu.add_nuclide("U235", 0.9371, "wo")
heu.add_nuclide("U238", 0.0527, "wo")
heu.add_nuclide("U234", 0.0102, "wo")

# In[Geometry: bare sphere at the critical radius, vacuum outside]
sphere = openmc.Sphere(r=8.7407, boundary_type="vacuum")
core = openmc.Cell(fill=heu, region=-sphere)
geometry = openmc.Geometry([core])

# In[Settings: the equivalent of MCNP's KCODE card]
settings = openmc.Settings()
settings.batches = 150        # total cycles
settings.inactive = 50        # cycles discarded while the source converges
settings.particles = 10000    # histories per cycle
settings.source = openmc.IndependentSource(space=openmc.stats.Point())

model = openmc.Model(geometry=geometry, materials=openmc.Materials([heu]), settings=settings)
model.run(cwd="godiva_run")