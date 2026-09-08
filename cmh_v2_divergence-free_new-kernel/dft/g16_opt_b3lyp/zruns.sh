for f in */;
do
	cd $f
	echo $f;
	cp ../run_qsub .
	qsub run_qsub
	cd ..;
done;

