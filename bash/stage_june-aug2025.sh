export PATH=$PATH:/home/maca/bin


for expid in "iwsq" "iwqk";do

mars << EOF

stage,
anoffset=9,
class=rd,
date=2025-06-01/to/2025-08-22,
expver=${expid},
levtype=sfc,
param=39.128/40.128/41.128/167.128,
step=96/108/120/132/144/156/168/180/192/204/216/228/240,
stream=lwda,
time=00:00:00/12:00:00,
type=fc
EOF
done
