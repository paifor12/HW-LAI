#!/bin/bash
module load cdo
pdata="/perm/ecmv7171/data/new/"
fin="${pdata}HWD_iwsq"

cdo sellonlatbox,-10,4,36,44 "${fin}_WMED.nc" "${fin}_IP.nc"
cdo sellonlatbox,-12,2,49,60 "${fin}_WMED.nc" "${fin}_UK.nc"
cdo sellonlatbox,-5.5,8.5,42,51 "${fin}_WMED.nc" "${fin}_FR.nc"
cdo sellonlatbox,4.5,15.5,45,55 "${fin}_WMED.nc" "${fin}_CE.nc"

fin="${pdata}HWD_iwqk"

cdo sellonlatbox,-10,4,36,44 "${fin}_WMED.nc" "${fin}_IP.nc"
cdo sellonlatbox,-12,2,49,60 "${fin}_WMED.nc" "${fin}_UK.nc"
cdo sellonlatbox,-5.5,8.5,42,51 "${fin}_WMED.nc" "${fin}_FR.nc"
cdo sellonlatbox,4.5,15.5,45,55 "${fin}_WMED.nc" "${fin}_CE.nc"


