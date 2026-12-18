#!/bin/bash
module load cdo

fin="/perm/ecmv7171/data/LAI/CLI_month_laih.nc"
fout="/perm/ecmv7171/data/LAI_iwsq_month_hveg"

cdo sellonlatbox,-10,4,36,44 "${fin}" "${fout}_IP.nc"
cdo sellonlatbox,-12,2,49,60 "${fin}" "${fout}_UK.nc"
cdo sellonlatbox,-5.5,8.5,42,51 "${fin}" "${fout}_FR.nc"
cdo sellonlatbox,4.5,15.5,45,55 "${fin}" "${fout}_CE.nc"
cdo sellonlatbox,-12,20,36,60 "${fin}" "${fout}_WMED.nc"


