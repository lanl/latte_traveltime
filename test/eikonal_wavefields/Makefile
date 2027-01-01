
# Builds and runs the model programs of three examples; the models and
# geometries go to run/<example>
examples = relocation_2d tloc_fracture topo_2d

all: $(examples:%=run/%/model/vp.bin)

# options
moddir = run
flitdir = $(HOME)/src/flit
rgmdir = $(HOME)/src/rgm

include $(flitdir)/src/Makefile.in
inc = $(base_inc) \
	-I$(flitdir)/lib \
	-I$(rgmdir)/lib
lflags = $(rgmdir)/lib/librgm.a \
	$(flitdir)/lib/libflit.a \
	$(base_lflags)
fflags = $(base_fflags)

run/%/model/vp.bin:
	mkdir -p run/$*
	$(fc) -o run/$*/exec $(fflags) $(inc) $(wildcard ../../example/$*/create_*.f90) $(lflags)
	cd run/$* && ./exec

clean:
	-@rm -rf run
