# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(CURDIR)/test:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-atlas-waves tutorial-global-manifolds tutorial-floquet-parameterization tutorial-invariant-tori tutorial-torus-stability-mesh atlas2d atlaskd invariant-manifolds parameterization invariant-tori mesh-export
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_atlas_waves.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_global_manifolds.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_floquet_parameterization.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_invariant_tori.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_torus_stability_mesh.jl
measure:
	$(JULIA) --startup-file=no -O0 --project=test docs/measure.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/measure_tutorials.jl
	$(MAKE) figures
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(PYTHON) -B docs/plots/draw_tutorials.py
test:
	$(JULIA) --startup-file=no --project=test test/runtests.jl
