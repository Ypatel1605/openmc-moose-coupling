# OpenMC–MOOSE Coupling for the KRUSTY Heat-Pipe Reactor

> **Status: work in progress.** The OpenMC neutronics model is complete and validated.
> The coupling to a MOOSE thermal model is under development (see [Roadmap](#roadmap)).

This project builds a coupled neutronics–thermal model of **KRUSTY** (Kilowatt Reactor Using
Stirling TechnologY), the heat-pipe-cooled space reactor that NASA and DOE tested at the
Nevada National Security Site in 2017–2018. The goal is to capture KRUSTY's dominant
reactivity feedback, **thermal expansion of the fuel**, by passing power from OpenMC (Monte
Carlo neutron transport) to MOOSE (finite-element heat conduction) and temperatures back,
through a Python driver.

![k-eff comparison](results/keff_comparison.png)

## Results so far

### 1. Setup check: Godiva benchmark

| Model | k-eff |
|---|---|
| Bare HEU sphere at the critical radius (`openmc/godiva.py`) | 0.99958 ± 0.00064 |

Within 1σ of critical, which confirms the OpenMC installation and ENDF/B-VIII.0 data.

### 2. KRUSTY: why the reflector matters (`openmc/krusty.py`)

| Model | k-eff |
|---|---|
| Bare U-7.65Mo fuel annulus | 0.638 |
| + radial BeO reflector | 0.903 |

On its own the 32 kg core leaks most of its neutrons and is far subcritical. The BeO
reflector adds about 46,000 pcm, which is why KRUSTY was controlled by raising and lowering
the radial reflector. (The remaining gap to critical comes from the axial reflectors and
shields, which are left out of this simple model.)

### 3. KRUSTY component-critical experiment: validated models

Both models represent the component-critical configuration of Sanchez et al. (2020), with
4 stainless-steel support rods in the 8 heat-pipe grooves and the AmBe source in place.

| Model (ENDF/B-VIII.0) | k-eff | Calc. − meas. |
|---|---|---|
| **OpenMC, readable model** (`openmc/krusty_model.py`, 100 cells) | **1.00095 ± 0.00024** | +27 pcm |
| **OpenMC, VTB model via `openmc_serpent_adapter`** (`openmc/krusty_vtb.py`, 430 cells) | **1.00090 ± 0.00023** | +22 pcm |
| VTB simplified MCNP6 | 1.00076 | +8 pcm |
| VTB Serpent | 1.00081 | +13 pcm |
| **Experiment, configuration 1** | **1.00068** | — |

- **Code-to-code:** OpenMC agrees with MCNP6 and Serpent on the same model to within about 15 pcm.
- **Model-to-model:** the readable model matches the full 430-cell conversion to within 5 ± 33 pcm.
- **Model-to-experiment:** both OpenMC models are within 30 pcm of the measured critical state.

Which 4 of the 8 grooves held rods is not stated in the experiment paper. Leaving the
diagonal grooves empty instead of the cardinal ones gives 1.00128 ± 0.00025, and filling all
8 gives 1.00438 ± 0.00022, so the 4 extra steel rods next to the fuel are worth about 350 pcm.

<p align="center">
<img src="results/model_xy_core.png" width="45%">
<img src="results/model_xz_full.png" width="45%">
</p>

*Left: core cross-section at mid-height. Fuel (red) with 8 keyhole grooves (4 holding steel
rods), aluminum jacket, AmBe source in the central hole, radial BeO reflector (green).
Right: side view with axial BeO reflectors, B4C and steel shields.*

## Model description

**Readable model (`openmc/krusty_model.py`).** Every dimension and material is taken from the
INL Virtual Test Bed (VTB) KRUSTY Serpent model, rebuilt as one cell per physical part:

- **Fuel:** U-7.65Mo, 93 % enriched, 32.2 kg annulus (ID 4.0 cm, OD 11.0 cm, 25 cm tall)
  with 8 keyhole grooves for heat pipes / support rods.
- **Reflectors:** BeO above, below and around the core, with thermal-scattering data.
- **Shields and structure:** B4C and stainless-steel shields, platen, retaining plates, hanger.
- **Materials:** compositions from the Serpent file, keeping every element above 0.01 at.%.
- **Fuel zones for coupling:** the fuel is split into **7 radial × 6 axial = 42 zones**, each
  with its own material, so MOOSE can assign each zone its own temperature and density.

**Reference model (`openmc/krusty_vtb_adapter/model.xml`).** The VTB Serpent input converted
with OpenMC's [`openmc_serpent_adapter`](https://github.com/openmc-dev/openmc_serpent_adapter).
Two edits were made to a copy of the input first: Serpent's `inf` surface was replaced by a
10 km sphere (not supported by the adapter), and the BeO thermal-scattering names `be_o`/`o_be`
were changed to `be-o`/`o-be` so they map to OpenMC's `c_Be_in_BeO`/`c_O_in_BeO`.

## Roadmap

- [x] OpenMC installation verified (Godiva)
- [x] KRUSTY reference model (VTB, via `openmc_serpent_adapter`) validated against MCNP6, Serpent and experiment
- [x] Readable KRUSTY model with 42 fuel zones, verified against the reference model
- [ ] Fission power tally in the 42 fuel zones, normalized to reactor power (heat source for MOOSE)
- [ ] MOOSE heat-conduction model of the fuel with heat-pipe heat removal
      (builds on [sodium-heat-pipe-moose](https://github.com/Ypatel1605/sodium-heat-pipe-moose))
- [ ] Python driver, one-way coupling: OpenMC power → MOOSE temperature
- [ ] Two-way coupling: MOOSE temperatures → OpenMC (Doppler + thermal-expansion density changes),
      iterated with under-relaxation to convergence
- [ ] Temperature reactivity coefficients, compared with published KRUSTY results

## Repository layout

```
openmc/
  godiva.py                     Godiva benchmark (setup check)
  krusty.py                     simple KRUSTY core: bare vs BeO-reflected
  krusty_model.py               readable KRUSTY model, 42 fuel zones
  krusty_vtb.py                 runs the VTB reference model
  krusty_vtb_adapter/model.xml  VTB Serpent model converted to OpenMC
results/                        figures
moose/, driver/                 coupling work (in progress)
```

## Running

Requires [OpenMC](https://docs.openmc.org) (tested with 0.15.3) and the ENDF/B-VIII.0 HDF5
library, with `OPENMC_CROSS_SECTIONS` pointing to its `cross_sections.xml`.

```bash
python openmc/godiva.py
python openmc/krusty.py                # bare core
python openmc/krusty.py --reflector    # with BeO reflector
python openmc/krusty_model.py          # readable model: plots + k-eff
python openmc/krusty_vtb.py cardinal   # reference model: none | cardinal | diagonal
```

## References

- R. Sanchez et al., "Kilowatt Reactor Using Stirling TechnologY (KRUSTY) Component-Critical
  Experiments," *Nuclear Technology* 206:sup1, S56–S67 (2020). doi:10.1080/00295450.2020.1722553
- INL Virtual Test Bed, KRUSTY models (Y. Cao, ANL):
  [virtualtestbed.inl.gov/microreactors/KRUSTY](https://virtualtestbed.inl.gov/microreactors/KRUSTY/Model_Description.html),
  files at [idaholab/virtual_test_bed](https://github.com/idaholab/virtual_test_bed)
- ICSBEP benchmark HEU-MET-FAST-101 (KRUSTY component criticals), NEA
- W. R. Kendrick and B. Forget, "Coupled neutronic-thermal-mechanical simulation of the KRUSTY
  heat pipe microreactor," *Frontiers in Nuclear Engineering* (2025)
- P. K. Romano et al., "OpenMC: A state-of-the-art Monte Carlo code for research and
  development," *Annals of Nuclear Energy* 82, 90–97 (2015)

## License

Scripts in this repository: MIT (see `LICENSE`). `openmc/krusty_vtb_adapter/model.xml` is
derived from the INL Virtual Test Bed KRUSTY Serpent model, distributed under LGPL-2.1.

## Author

Yug Patel, Ph.D. student in Nuclear Engineering, Texas A&M University
