# Top-level makefile of a MadNkLO (Torino) output. The executables are built
# in each <contribution>/SubProcesses/P* directory (see run_all.py).
# The first target only prints this note, so that a bare 'make' does not clean.
all:
	@echo "Build in <contribution>/SubProcesses/P*; 'make clean' cleans all of them (and Source)"

.PHONY: all clean

clean:
	rm -f MCatNLO/objects/*
	rm -rf MCatNLO/RUN*
	rm -f *.log
	cd Source; make clean
	for dir in `ls -d *_*/Source/DHELAS`; do cd $$dir; make clean; cd ../../../; done
	rm -f SubProcesses/collect_events
	rm -f SubProcesses/combine_jobs
	rm -f SubProcesses/*.o
	for dir in `ls -d SubProcesses/P*`; do cd $$dir; make clean; cd ../../; done
	for dir in `ls -d LO_*/SubProcesses/P*`; do cd $$dir; make clean; cd ../../../; done
	for dir in `ls -d NLO_V*/SubProcesses/P*`; do cd $$dir; make clean; cd ../../../; done
	for dir in `ls -d NLO_R*/SubProcesses/P*`; do cd $$dir; make clean; cd ../../../; done
	for dir in `ls -d NNLO_VV*/SubProcesses/P*`; do cd $$dir; make clean; cd ../../../; done
	for dir in `ls -d NNLO_RV*/SubProcesses/P*`; do cd $$dir; make clean; cd ../../../; done
	for dir in `ls -d NNLO_RR*/SubProcesses/P*`; do cd $$dir; make clean; cd ../../../; done

