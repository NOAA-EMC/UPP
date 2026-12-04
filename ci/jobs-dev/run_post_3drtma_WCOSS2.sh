#!/bin/bash 
 
#PBS -o out.post.3drtma
#PBS -e out.post.3drtma
#PBS -N 3drtma_test
#PBS -l walltime=00:30:00
#PBS -q debug
#PBS -A GFS-DEV
#PBS -l select=2:ncpus=48
#PBS -V

set -x

# specify computation resources
export threads=1
export OMP_NUM_THREADS=$threads
export APRUN="mpiexec -l -n 96 -ppn 48 --cpu-bind core --depth 1"

echo "starting time"
date

############################################
# Loading modules
############################################
module reset
module use ${svndir}/modulefiles
module load wcoss2_intel
module load cray-pals/1.0.12
module load libjpeg/9c
module load prod_util/2.0.14
module load wgrib2/2.0.8
module list

msg="Starting 3drtma test"
postmsg "$logfile" "$msg"

export POSTGPEXEC=${svndir}/exec/upp.x

# specify forecast start time and hour
export startdate=2026120100
export fhr=000

# specify your running and output directory
export DATA=$rundir/3drtma_${startdate}
rm -rf $DATA; mkdir -p $DATA
cd $DATA

export NEWDATE=$startdate
export YY=`echo ${NEWDATE} | cut -c1-4`
export MM=`echo ${NEWDATE} | cut -c5-6`
export DD=`echo ${NEWDATE} | cut -c7-8`
export HH=`echo ${NEWDATE} | cut -c9-10`
export min=00

cat > itag <<EOF
&model_inputs
fileName='$homedir/data_in/3drtma/mpassit.${YY}-${MM}-${DD}_${HH}.${min}.00.nc'
fileNameFlux='$homedir/data_in/3drtma/mpassit.${YY}-${MM}-${DD}_${HH}.${min}.00.nc'
IOFORM='netcdfpara'
grib='grib2'
DateStr='${YY}-${MM}-${DD}_${HH}:${min}:00'
MODELNAME='RAPR'
SUBMODELNAME='MPAS'
/
&NAMPGB
numx=2
/
EOF

# copy fix data
cp ${svndir}/parm/params_grib2_tbl_new params_grib2_tbl_new
cp ${svndir}/parm/3drtma/postxconfig-NT-3drtma_v2.txt postxconfig-NT.txt
cp ${svndir}/fix/nam_micro_lookup.dat eta_micro_lookup.dat

# Run the UPP
${APRUN} ${POSTGPEXEC} < itag > outpost_3drtma_${NEWDATE}

################################################
# Compare with baseline data
################################################
fhr=`expr $fhr + 0`
fhr2=`printf "%02d" $fhr`

# 3DRTMA post processing generates 3 files
filelist="POSTNAT.GrbF${fhr2} \
          POSTTWO.GrbF${fhr2} \
          POSTPRS.GrbF${fhr2}"

for file in $filelist; do
export filein2=$file
ls -l ${filein2}
export err=$?

if [ $err = "0" ] ; then
 # use cmp to see if new pgb files are identical to the control one
 cmp ${filein2} $homedir/data_out/3drtma/${filein2}.${machine}

 # if not bit-identical, use cmp_grib2_grib2 to compare each grib record
 export err1=$?
 if [ $err1 -eq 0 ] ; then
  msg="3drtma test: your new post executable generates bit-identical ${filein2} as the develop branch"
  echo $msg
 else
  msg="3drtma test: your new post executable did not generate bit-identical ${filein2} as the develop branch"
  echo $msg
  $cmp_grib2_grib2 $homedir/data_out/3drtma/${filein2}.${machine} ${filein2} > ${filein2}.diff
 fi
else
 msg="3drtma test: post failed using your new post executable to generate ${filein2}"
 echo $msg 2>&1 | tee -a TEST_ERROR
fi

postmsg "$logfile" "$msg"
done

echo "PROGRAM IS COMPLETE!!!!!" 2>&1 | tee SUCCESS
msg="Ending 3drtma test"
postmsg "$logfile" "$msg"
