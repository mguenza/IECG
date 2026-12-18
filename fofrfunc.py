#!/usr/bin/python
# Copyright (C) University of Oregon
# SPDX-License-Identifier: GPL-3.0-only
# function to perform inverse numerical Fourier Transform
# Takes reciprocal-space data as input and outputs real-space data
# INPUTS:
# datkx - vector of x-value in reciprocal space
# datky - vector of y-values in reciprocal space
# datry - vector of y-values in real space
from numpy import *
from math import *
from scipy import special
from scipy.integrate import trapezoid
from numpy import sin
def fofrfunc(datkx, datky, datrx):
    datry = arange(len(datrx))
    datry = datry*0.0
    funk = datky*(datkx**(2.0))
    datry[0] = 1.0/(2.0*pi**2.0)*trapezoid(funk,datkx)
    i=1
    while i < len(datrx):
        funk = datky*sin(datkx*datrx[i])*datkx
        datry[i] = 1.0/(2.0*pi**2.0)*1.0/datrx[i]*trapezoid(funk,datkx)
        i += 1
    return datry
