
base_dir=$HOME/data2/CIBR/
datadir=$base_dir/datasets/gnw/

for x in `ls $datadir/gnw156*.h5` ; do
    fbase=`basename $x .h5`
    #echo qsub arboreto_sim_local_phnx.pbs -N arboreto_${fbase}_run -v "fbase=$fbase"
    #qsub arboreto_sim_local_phnx.pbs -N arboreto_${fbase}_run -v "fbase=$fbase"
    if [ ! -f $base_dir/output/mrnet/gnw/$fbase/network.mat ] ; then
    echo qsub mrnet_sim_local_phnx.pbs -N mrnet_${fbase}_run -v "fbase=$fbase"
    #qsub mrnet_sim_local_phnx.pbs -N mrnet_${fbase}_run -v "fbase=$fbase"
    fi
done


exit

for x in `ls $datadir/*.h5` ; do
    fbase=`basename $x .h5`
    echo qsub arboreto_sim_local_phnx.pbs -N arboreto_${fbase}_run -v "fbase=$fbase"
    qsub arboreto_sim_local_phnx.pbs -N arboreto_${fbase}_run -v "fbase=$fbase"
done

for x in `ls $datadir/*.h5` ; do
    fbase=`basename $x .h5`
    echo qsub mrnet_sim_local_phnx.pbs -N mrnet_${fbase}_run -v "fbase=$fbase"
    qsub mrnet_sim_local_phnx.pbs -N mrnet_${fbase}_run -v "fbase=$fbase"
done
