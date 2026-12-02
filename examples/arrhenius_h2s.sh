#!/bin/bash
#
# Convert a HiCHAN restart file to a stag4dns restart file on one Arrhenius node (rsconv h2s), and print the
# lines for the stag4dns input file.
#
# Build the converter once (login node):   cd $HOME && git clone https://github.com/GeertBrethouwer/converter_and_spectra.git
#                                          cd converter_and_spectra && make
# Set the variables below (or pass them on the command line), then submit from any directory:
#   sbatch -A <your-account> --export=ALL,HICHAN=/scratch/geert/run/data/restart,NX=384,NZ=288 $HOME/converter_and_spectra/examples/arrhenius_h2s.sh
#
#SBATCH -J h2s
#SBATCH -p gpu
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=72
#SBATCH --gpus-per-node=1
#SBATCH -t 01:00:00

# ---- settings
HICHAN=${HICHAN:-/scratch/geert/hichan_run/data/restart}   # HiCHAN restart: <name> of <name>.bin + <name>.hdr
OUT=${OUT:-$(dirname $HICHAN)/restart_s4}                   # stag4dns restart to write (<OUT>.bin + <OUT>.hdr)
NX=${NX:-}            # stag4dns x grid points; empty: as HiCHAN's nx (Fourier modes). About 1.5x for the same
NZ=${NZ:-}            #   resolution with 4th-order finite differences; nx/p1, nz/p2 >= 3
NSCAL=${NSCAL:-}      # keep only the first NSCAL scalars; empty: all
YFILE=${YFILE:-}      # y-grid file of a grid_type = 'file' run
RS=${RS:-$HOME/converter_and_spectra/rsconv}

# ---- checks
H=${HICHAN%.bin}; H=${H%.hdr}
make -s -C $(dirname $RS) rsconv > /dev/null || { echo "building rsconv in $(dirname $RS) FAILED"; exit 1; }
for f in $RS $H.bin $H.hdr; do
  [ -e $f ] || { echo "not found: $f"; exit 1; }
done
if [ -e $OUT.bin ]; then echo "$OUT.bin exists: remove it or set OUT"; exit 1; fi
read nx ny nz ns < <(awk 'NR==2' $H.hdr)
[ -n "$NX" ] || NX=$nx
[ -n "$NZ" ] || NZ=$nz
[ -n "$NSCAL" ] || NSCAL=$ns
need=$(( 8 * NX * (ny - 1) * NZ * (4 + NSCAL) ))
free=$(df -B1 --output=avail $(dirname $OUT) | tail -1)
echo "output needs about $(( need / 1000000000 )) GB, free on $(dirname $OUT): $(( free / 1000000000 )) GB"
[ $free -gt $need ] || { echo "not enough disk space"; exit 1; }

# ---- convert (prints the &grid / &init lines for the stag4dns input file)
OPTS="--nx $NX --nz $NZ --nscal $NSCAL --threads $SLURM_CPUS_PER_TASK"
[ -n "$YFILE" ] && OPTS="$OPTS --yfile $YFILE"
echo "== $RS h2s $H $OUT $OPTS"
start=$(date +%s)
srun $RS h2s $H $OUT $OPTS || { echo "conversion FAILED"; exit 1; }
echo "conversion took $(( $(date +%s) - start )) s"
$RS info $OUT
echo "(plus the &physics, &scalars and &output settings of the HiCHAN run: the input format is the same)"
