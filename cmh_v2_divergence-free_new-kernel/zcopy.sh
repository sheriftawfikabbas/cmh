
for f in x*divfree;
do
    cd $f
    echo $f;
    cp z_0.png ../PNGs/$f-z_0.png;
    cp z_200.png ../PNGs/$f-z_200.png;
    cp z_400.png ../PNGs/$f-z_400.png;
    cp z_100.png ../PNGs/$f-z_100.png;
    cd ..;
done;

