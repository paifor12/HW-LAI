#!/bin/bash
module load cdo
pdata="/perm/ecmv7171/data/new/"
fin="${pdata}land-sea_mask"

cdo -R -f nc -setgridtype,regular "${fin}.grb" "${fin}.nc"


cdo sellonlatbox,-10,4,36,44 "${fin}.nc" "${pdata}land-sea_mask_exp_IP.nc"
cdo sellonlatbox,-12,2,49,60 "${fin}.nc" "${pdata}land-sea_mask_exp_UK.nc"
cdo sellonlatbox,-5.5,8.5,42,51 "${fin}.nc" "${pdata}land-sea_mask_exp_FR.nc"
cdo sellonlatbox,4.5,15.5,45,55 "${fin}.nc" "${pdata}land-sea_mask_exp_CE.nc"
cdo sellonlatbox,-12,20,36,60 "${fin}.nc" "${pdata}land-sea_mask_exp_WMED.nc"


