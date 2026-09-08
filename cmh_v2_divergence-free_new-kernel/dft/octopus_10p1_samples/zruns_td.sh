for f in */td/;
do
	cd $f
	echo $f;
	cp ../../run_qsub_gs .
	cp -r ../gs/restart .
	qsub run_qsub_gs
	cd ..;
	cd ..;
done;

