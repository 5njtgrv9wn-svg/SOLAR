.PHONY: all mesh fluids solver check check-cpu check-metal clean sample validate validate-cpu
all: mesh fluids solver
mesh fluids solver:
	$(MAKE) -C $@
check-cpu: all
	python3 solver/tests/riemann_reference.py --check
	python3 solver/tools/shock_tracker.py --check
	python3 solver/tools/memory.py --self-check
	python3 solver/tests/test_provenance.py
	python3 solver/tests/test_run_table.py
	python3 solver/tests/test_bubble_3d.py
	python3 solver/tests/test_bubble_shape.py
	python3 solver/tests/test_trajectory.py
	python3 solver/tests/test_viscous_wave.py
	python3 solver/tests/test_shock_sphere.py
	python3 solver/tests/test_shock_sphere_plot.py
	python3 solver/tests/test_planar_impact.py
	python3 solver/tests/test_contact_travel.py
	python3 solver/tests/test_tubes.py
	python3 solver/tests/test_pair_drop.py
	python3 solver/tests/test_block_scale.py
	python3 solver/tests/test_deformation.py
	python3 solver/tests/test_deformation_plot.py
	python3 solver/tests/test_vtk.py
	python3 solver/tests/test_viewer.py
	python3 solver/tests/test_surface.py
	$(MAKE) -C mesh test
	$(MAKE) -C fluids check-cpu
	$(MAKE) -C solver check
	python3 solver/tests/cli.py
	python3 solver/tests/test_settling.py
	python3 solver/tests/test_restart.py
check-metal: all
	$(MAKE) -C fluids check
	$(MAKE) -C solver check-metal
	python3 solver/tests/cli.py --metal
	python3 solver/tests/test_settling.py --metal
	python3 solver/tests/test_restart.py --metal
check: check-cpu
ifeq ($(shell uname -s),Darwin)
	$(MAKE) check-metal
endif
validate-cpu: all
	python3 solver/tools/validate.py
validate: all
ifeq ($(shell uname -s),Darwin)
	python3 solver/tools/validate.py --metal
else
	python3 solver/tools/validate.py
endif
sample: all
	python3 solver/tools/benchmark.py hysing1 --levels coarse
clean:
	$(MAKE) -C solver clean
	$(MAKE) -C fluids clean
	rm -rf mesh/bin
