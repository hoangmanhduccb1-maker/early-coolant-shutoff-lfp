# Early coolant shut-off in fast charging of cold-plate-cooled LFP cells

Model code and results for the manuscript *Early coolant shut-off in fast charging of cold-plate-cooled lithium iron
phosphate cells: Colder coolant and less ageing at equal lithium plating margin* by Manh Duc Hoang (not yet peer reviewed).

A 20 Ah LFP/graphite pouch cell (A123 AMP20M1HD-A) is charged at 3C on a 15-channel cold plate. The study compares
continuous pumping with a pump that stops after 180 s. This is a purely numerical study: no anode potential has been
measured on this cell.

## Main results


| Quantity                                                                                 | Value                                                  |
| ---------------------------------------------------------------------------------------- | ------------------------------------------------------ |
| Coolant that gives the same plating margin, shut-off against continuous pumping at 25 °C | 5.3 °C colder (68 parameter sets: 4.4 to 7.0)          |
| Lowest inlet temperature at which 3C is within the manufacturer's limit                  | 18.5 °C with shut-off, 23.9 °C continuous              |
| Plating margin with coolant at 10 °C, 3-D model                                          | 61.9 mV with shut-off, 46.7 mV continuous              |
| Ageing at equal margin, 25 °C basis                                                      | 10 % lower or 4 % lower, depending on the ageing model |




## Check the numbers

```
pip install -r requirements.txt
python verify.py
```

`verify.py` compares stored results with the paper and runs the 2-D model again for the reference parameter set.
It was run with Python 3.13.

## Rerun the 3-D cases

With OpenFOAM v2512 loaded (for example `source /usr/lib/openfoam/openfoam2512/etc/bashrc`):

```
sh openfoam/rerun.sh
python compare_rerun.py
```

The first command builds the mesh, solves the flow and the transient temperature for both plates at 10 and 29 °C, and writes
to `openfoam/rerun/`. `sh openfoam/rerun.sh sau_Z 10` runs a single case. The heat source schedules come from
`results_3d/`. The second command computes the plating margin and compares it with the stored results.

## Contents

- `model/`: electrochemical (PyBaMM), 2-D and 12-layer models, parameter screening and all parameter studies.
Run the scripts from inside this folder. Comments and some file names are in Vietnamese.
- `model/cache/`: stored results that the scripts read. These are Python pickle files made by the scripts here; the
same results are in `data/` as CSV.
- `openfoam/`: mesh and case generator, flow run and the independent monolithic thermal solver for the 3-D cold plate;
`fine_mesh/` holds the generator of the mesh with 1.26 million cells. Written for OpenFOAM v2512.
- `results_3d/`: heat source schedules, temperatures and channel flows of the 3-D runs.
- `data/`: results as CSV.
- `figures/`: figures of the manuscript. The plotting scripts are not included.


| Script in `model/`                                  | Used for                                                                         |
| --------------------------------------------------- | -------------------------------------------------------------------------------- |
| `dfn.py`, `amp20.py`, `vung.py`, `rom.py`, `dyn.py` | DFN model, 2-D cell and cold plate model                                         |
| `prada_screen.py`, `prada_eis.py`, `bo_moi.py`      | sampling and screening of parameter sets, reference set                          |
| `bai_2d.py`                                         | coolant temperature, shut-off time, 128 schedules, single deviations, mesh check |
| `neo2.py`, `neo4.py`, `neo7.py`                     | comparison with the manufacturer's current limits                                |
| `neo5.py`, `curve_moi.py`, `curve_patch.py`         | other graphite potential curves                                                  |
| `neo6.py`                                           | equivalent coolant temperature for single changes                                |
| `moc_hang.py`                                       | margin relative to the manufacturer's limit                                      |
| `sac_bang2.py`                                      | charging at the manufacturer's current limits                                    |
| `luat_moi.py`                                       | latest shut-off time                                                             |
| `lao_lanh.py`, `lao_mu.py`, `lao_song.py`           | tests of the ageing model                                                        |
| `ba_chieu_neo.py`, `ba_chieu_mep.py`, `kiem_3d.py`  | coupling to the 3-D runs, mesh, time step and edge loss checks                   |


In file names of the 3-D runs, `tat` means shut-off after 180 s, `lt` continuous pumping, `sau_Z` the chosen plate  
(8 mm headers, diagonal ports) and `phang_U` the plate with the least even flow (2 mm headers, ports on the same side).

## Sources of input data

Cell data and current limits come from A123 documents, kinetics from Prada et al. (2013) and electrode potential curves
from the parameter sets in PyBaMM. The manuscript gives the full references.

## Licence

MIT, see `LICENSE`.