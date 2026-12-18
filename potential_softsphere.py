#!/usr/bin/env python3
# Copyright (C) University of Oregon
# SPDX-License-Identifier: GPL-3.0-only
# This script will calculate the effective potential for soft spheres with the parameters specified in 'in.params' See documentation for more information.
#
# Written by J. McCarty, modified from older version written by A. Clark.
# Historical 2018 extension: M. Dinpajooh.
# Python 3 soft-sphere update: M. G. Guenza (2022).
#

print ('importing libraries')

# reading input data from file
from numpy import *
import numpy as np
from math import *
from scipy import special
from pathlib import Path
from iecg_utils import force_cutoff, check_rdf, ensure_new_output
print ('reading input parameters')
datain = loadtxt('in.params')
if datain.shape != (9,) or not np.isfinite(datain).all():
    raise ValueError("Invalid input: expected 9 finite values in in.params")
if datain[0] <= 0 or datain[1] <= 0 or datain[1] != int(datain[1]):
    raise ValueError("Density must be positive and monomer count a positive integer")
dens=datain[0]
print((('density='),dens))  
nmon=datain[1]
print((('mono='),nmon))
Rgyr2=datain[2]
print((('Rgyr2='),Rgyr2))
cnot=datain[3]
print((('co='),cnot))
temp=datain[4]
print((('temp='),temp))
ct=datain[5]
print((('cut='),ct))
ens=datain[6]
if Rgyr2 <= 0 or temp <= 0 or cnot >= 0 or ct not in (1,2,3,4) or ens not in (1,2) or datain[7] <= 0 or datain[8] <= 0:
    raise ValueError("Require positive Rg^2, temperature, mass, timestep; negative c0; cutoff index 1-4; ensemble 1 or 2")
if ens==1:
    ensemb='NVT'

if ens==2:
    ensemb='NVE'

monomass=datain[7]
print((('monomer mass='), monomass))
timestep=datain[8]
print((('timestep (fs) ='),timestep))
timestep=str(timestep)
Rgyr=sqrt(Rgyr2)
print((('Rg'),Rgyr))
mass=monomass*nmon
mass=str(mass)
print((('setting up'),ensemb,('ensemble')))

# prepare output files
prefix = 'potl_softsphere'
suffix = '_dens_' + str(dens)
name = prefix + str(int(nmon)) + suffix
print((('nome file'),name,prefix,str(nmon),suffix))
import subprocess
direct = "pair_N"+str(int(nmon))+suffix+"_T"+str(temp)+"_cut"+str(int(ct))
ensure_new_output("DATA_OUT_SoftSphere", direct)
subprocess.check_call(["mkdir","-p", "DATA_OUT_SoftSphere"])


# function to calculate potential
def func_potl(N,T,rhom,Rgyr,c0):
    from numpy import exp
    from scipy.fftpack import fft
    import fofrfunc
    from numpy import log
    import derivtif

    Navo= 6.022*10**(23.0)   
    kB = 3.297627*10**(-27.0)   # in Kcal/K
    kBT = kB*T*Navo       # in Kcal/mol
    #
    rhoc = rhom/N    # chain number density
    rhor = rhoc*Rgyr**(3.0)  # reduce density
    #   for specific c0 value
    ckk0 = c0/Rgyr**(3.0) # in reduced units
    #   Algorithm parameters
    knum = 4001 # number of k-values
    klim = 40.0 # largest k-value
    delk = float(klim/(knum-1)) # increment step
    # initialize abscissae in k-space
    kval = arange(knum-1)
    kval = kval*delk
    # in real space
    rval = arange(4001)
    rval = rval*0.01
    part = arange(4001)
    for i in range(0,4001):
        part[i]=i+1
   
    # Calculate Debye from factor
    wmmdk = empty_like(kval)
    q = kval[1:]
    wmmdk[1:] = 2.0*N/q**(4.0)*(exp(-q**(2.0))-1.0+q**(2.0))
    wmmdk[0]=N # analytic k=0 limit
    dataout = column_stack((kval,wmmdk))
    savetxt('wmmk.txt',dataout)
    # monomers distribution about c.o.m.
    wcmgk = empty_like(kval)
    wcmgk[1:] = sqrt(pi)/q*N*special.erf(q/2.0)*exp(-q**(2.0)/12.0)
    wcmgk[0] = N
    dataout = column_stack((kval,wcmgk))
    savetxt('wcmk.txt',dataout)
    ###############################################
    # Calculate hcck and ccck from (paper here) 
    hmmdk = wmmdk**(2.0)*ckk0/(1.0-wmmdk*N*rhor*ckk0)
    hccdk = (wcmgk/wmmdk)**(2.0)*hmmdk
    dataout = column_stack((kval,hccdk))
    savetxt('hcck.txt',dataout)
    cccdk = hccdk/(1.0+rhor*hccdk)
    ################################################
    # Numerical Fourier Transform 
    hccdr = fofrfunc.fofrfunc(kval, hccdk, rval)
    dataout = column_stack((rval*Rgyr,hccdr))
    savetxt('hccr.txt',dataout)
    cccdr = fofrfunc.fofrfunc(kval, cccdk, rval)
    dataout = column_stack((rval*Rgyr,cccdr))
    savetxt('cccr.txt',dataout)
    # correlation funtions written in real-units (not Rg units)
    # HNC potential
    check_rdf(hccdr)
    vccdr = hccdr - log(hccdr+1) - cccdr
    dccdr = derivtif.derivtif(rval, vccdr)
    vccdr = vccdr*kBT # energy in Kcal/mol
    dccdr = -1.0*dccdr*float(kBT/Rgyr) # force in Kcal/(mol*A)
    rval[0] = 1.0*10**(-23.0) # to avoid r=0 LAMMPS error
    rvalr = rval*Rgyr # distance in A	
    # write out potential to check
    dataout = column_stack((rvalr,vccdr))
    savetxt('vccr.txt',dataout)
    # write potential file in LAMMPS format
    l=len(rvalr)
    val=str(l)
    txt=' N       ' + val    
    hdrtxt ='soft_potl\n'
    hdrtxt += txt
    hdrtxt += '\n'
#    hdrtxt += '\n'
    dataout = column_stack((part,rvalr,vccdr,dccdr))

    savetxt(name,dataout,header=hdrtxt, comments='', fmt=('%12.0i   %24.16e %24.16E %24.16E'))
    dataout = column_stack((rvalr,dccdr))
    savetxt('dccr.txt',dataout)
    return (rvalr,dccdr)

# function to find roots of force. This determines where the potential is truncated
#function to write start config file
def start_conf(N, rhom, P):
    from numpy import kron

    suff = '_dens_' + str(rhom)
    print ('suff',suff)
    flnm = 'startconf_'+str(int(N)) + suff
    Npart = P**3
    Lbox = (Npart*N/rhom)**(1.0/3.0) # box size
    L = Lbox/2.0 # half box size
    lc = Lbox/float(P) # lattic constant
    leng= round((L-lc/2.0)*2.0/lc+1.0)
    leng=int(leng)
    cord = arange(leng)
    cord = -(L-lc/2)+cord*lc 
    print ('cord',cord) 
    print ('ones',int(P**2)) 
    xcord = kron(cord,ones(int(P**2)))
    print ('uffa')
    ycord = kron(cord,ones(int(P)))
    ycord = kron(ones(int(P)),ycord)
    zcord = kron(ones(int(P**2)),cord)
    index = arange(int(Npart))
    index = index+1
    print ('Npart',Npart)
    ptype = ones(int(Npart))
    print ('ptype',ptype)
    # preparing output file
    dataout = column_stack((index,ptype,xcord,ycord,zcord))
    nparts=str(int(Npart))
    bxmin=str(-1*L)
    bxmax=str(L)
    txta='        '+nparts+'  atoms\n'
     
    hdrtxt ='# Coordinate file for starting configuration\n'
    hdrtxt += txta
    hdrtxt += '           1  atom types\n'
    hdrtxt += '  '+bxmin+'     '+bxmax+'    xlo xhi\n'
    hdrtxt += '  '+bxmin+'     '+bxmax+'    ylo yhi\n'
    hdrtxt += '  '+bxmin+'     '+bxmax+'    zlo zhi\n'
    hdrtxt += ' Atoms\n'
#    hdrtxt += '\n'

    savetxt(flnm,dataout, comments='', header=hdrtxt, fmt=('%12.0i %10.0i %12.6f %12.6f %12.6f'))
   
    

# calculate potential and print the potential
print ('soft sphere potential is being calculated')
data=func_potl(nmon,temp,dens,Rgyr,cnot)
datax=data[0]
datay=data[1]
# Calculate rcut for force and print # particles in cubic box
print ('particles are being placed in simulation box')
selected = int(ct)
cutoff, Pb = force_cutoff(datax, datay, selected, dens, nmon)
ct = selected-1
srcut = str(cutoff)
# write starting configuration file
print ('setting up LAMMPS configuration file')
print (nmon,dens,Pb)
start_conf(int(nmon),dens,Pb)
# Setting up LAMMPS script
print ('Setting up LAMMPS script')
suff = '_dens_' + str(dens)
flnm = 'startconf_'+str(int(nmon)) + suff
rdtln = 'read_data '+flnm
fo = open('in.soft',"w+")
fo.write("#lammps script for soft-sphere polymer simulation\n \n######################\n# 1. INITIALIZATION\n######################\n\n")
fo.write("atom_style atomic\n\n")
fo.write("boundary p p p\n\n")
fo.write("units real\n\n")
fo.write("#######################\n# 2. ATOM DEFINITION\n#######################\n\n")
fo.write(rdtln)
fo.write("\n\n################\n# 3. SETTINGS\n################\n\n")
fo.write("mass 1 ")
fo.write(mass)
fo.write("\n\npair_style table lookup 100000\n\n")
fo.write("pair_coeff 1 1 ")
fo.write(name)
fo.write(' soft_potl ')
fo.write(srcut)
fo.write("\n\nneigh_modify one 100000\n\n")
fo.write("neigh_modify page 1000000\n\n")
fo.write("velocity all create ")
stemp=str(int(temp))
stempb=str(int(temp+5))
fo.write(stemp)
fo.write(" 5\n\n")
fo.write("fix 1 all nve\n\n") 
fo.write("fix 2 all temp/rescale 50 ")
fo.write(stempb)
fo.write(" ")
fo.write(stemp)
fo.write(" 1.0e-5 1.0\n\n")
fo.write("thermo_style custom step temp ke pe etotal press pxx pyy pzz pxy pxz pyz\n\n")
fo.write("thermo_modify lost warn\n\n")
fo.write("thermo 10\n\n")
fo.write("restart 1000 restart.dat\n\n")
fo.write("timestep ")
fo.write(timestep)
fo.write("\n\n")
fo.write("run 6000\n\n")
print ('NVT')
if ensemb=='NVT': 
    fo.write("unfix 1\n\n")
    fo.write("unfix 2\n\n")
    fo.write("fix 3 all nvt temp ")
    fo.write(stemp)
    fo.write(" ")
    fo.write(stemp)
    fo.write(" 20\n\n")
    fo.write("dump gigo all atom 50 dump.cords_xyz.dat\n\n")
    fo.write("dump_modify gigo scale no\n\n")
    fo.write("dump vfgigo all custom 50 dump.velo.dat id vx vy vz fx fy fz\n\n")
    fo.write("thermo_style custom step temp ke pe etotal press pxx pyy pzz pxy pxz pyz\n\n")
    fo.write("thermo_modify lost warn\n\n")
    fo.write("thermo 10\n\n")
    fo.write("restart 1000 restart.dat\n\n")
    fo.write("timestep ")
    fo.write(timestep)
    fo.write("\n\n")
    fo.write("run 10000")

elif ensemb=='NVE':
    fo.write("unfix 2\n\n")
    fo.write("dump gigo all atom 50 dump.cords_xyz.dat\n\n")
    fo.write("dump_modify gigo scale no\n\n")
    fo.write("dump vfgigo all custom 50 dump.velo.dat id vx vy vz fx fy fz\n\n")
    fo.write("thermo_style custom step temp ke pe etotal press pxx pyy pzz pxy pxz pyz\n\n")
    fo.write("thermo_modify lost warn\n\n")
    fo.write("thermo 10\n\n")
    fo.write("restart 1000 restart.dat\n\n")
    fo.write("timestep ")
    fo.write(timestep)
    fo.write("\n\n")
    fo.write("run 10000")

else: 
    print("no ensemble specified")
   
fo.write("\n\n")

fo.write("write_restart FINALCONFIG ")

fo.close()
# Putting files in output directory
#subprocess.check_call(["cd", "DATA_OUT"])
direct='pair_N'+str(int(nmon)) + suffix+'_T'+str(temp)+'_cut'+str(ct+1)
subprocess.check_call(["mkdir", direct])
subprocess.check_call(["mv",name,direct])
subprocess.check_call(["mv",flnm,direct])
subprocess.check_call(["mv","in.soft",direct])
subprocess.check_call(["cp","in.params",direct])
subprocess.check_call(["mv","hcck.txt",direct])
subprocess.check_call(["mv","hccr.txt",direct])
subprocess.check_call(["mv","wmmk.txt",direct])
subprocess.check_call(["mv","wcmk.txt",direct])
subprocess.check_call(["mv","cccr.txt",direct])
subprocess.check_call(["mv","vccr.txt",direct])
subprocess.check_call(["mv","dccr.txt",direct])
subprocess.check_call(["mv",direct,"DATA_OUT_SoftSphere"])
