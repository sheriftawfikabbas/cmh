for f in */gs/;
do
	cd $f
	echo $f;
	cp ../../run_qsub_gs .
	qsub run_qsub_gs
	cd ..;
	cd ..;
done;

