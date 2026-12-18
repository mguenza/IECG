#!/usr/bin/python
# Copyright (C) University of Oregon
# SPDX-License-Identifier: GPL-3.0-only
# DERIVTIF Performs numerical differentiation
# Takes tabulated values of function and outputs
# corresponding values for the derivative using 
# a local cubic polynomial through four data nodes.
# INPUTS:
# datfx - vector of x-value
# datfy - vector of y-values
# datdy - vector of y-values for derivative
def derivtif(rval, vccdr):
    from numpy import zeros
    from numpy import polyfit
    datfx = rval
    datfy = vccdr
    sizev = len(datfx)
    datdy = zeros(sizev)
    if sizev < 4:
        raise ValueError("At least four points are required")
    for i in range(sizev-3):
        coef = polyfit(datfx[i:i+4],datfy[i:i+4],3)
        if i == 0:
            datdy[0] = 3.0*coef[0]*datfx[0]**2.0 + 2.0*coef[1]*datfx[0] + coef[2]
            datdy[1] = 3.0*coef[0]*datfx[1]**2.0 + 2.0*coef[1]*datfx[1] + coef[2]
            datdy[2] = 3.0*coef[0]*datfx[2]**2.0 + 2.0*coef[1]*datfx[2] + coef[2]
        else:
            datdy[i+2] = 3.0*coef[0]*datfx[i+2]**2.0 + 2.0*coef[1]*datfx[i+2] + coef[2]
   
    coef = polyfit(datfx[-4:], datfy[-4:], 3)
    for j in (sizev-2, sizev-1):
        datdy[j] = 3.0*coef[0]*datfx[j]**2.0 + 2.0*coef[1]*datfx[j] + coef[2]
    return datdy
