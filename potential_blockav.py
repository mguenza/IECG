#!/usr/bin/env python3
# Copyright (C) University of Oregon
# SPDX-License-Identifier: GPL-3.0-only
# Written by J. McCarty, modified from older version written by A. Clark.
# Extended and modified by M. Dinpajooh in 2018.
# Multiblob Python 3 update: Hayden Brandt.
# Established constant-c0 implementation.

print("************************************************************************")
print("*************************   potential_blockav  *************************")
print("************************************************************************")

print('importing libraries')

from numpy import *
import numpy as np
from math import *
from scipy import special
from pathlib import Path
from iecg_utils import force_cutoff, check_rdf, ensure_new_output
print('reading input parameters')
datain = loadtxt('in.params')
if datain.shape != (10,) or not np.isfinite(datain).all():
    raise ValueError("Invalid input: expected 10 finite values in in.params")
if datain[0] <= 0 or datain[1] <= 0 or datain[1] != int(datain[1]):
    raise ValueError("Density must be positive and monomer count a positive integer")
dens=datain[0]
print('density=',dens)
nmon=datain[1]
print('mono=',nmon)
blobs=datain[2]
print('number of blobs=',blobs)
Rgyr2=datain[3]
print('Rgyr2=',Rgyr2)
cnot=datain[4]
print('co=',cnot)
temp=datain[5]
print('temp=',temp)
delr=datain[6]
print('deltar for tabulated potential in Ang=',delr)
delk=datain[7]
print('delk for tabulated potential in Ang-1', delk)
knum=int(datain[8])
print('number of integration points', knum)

ens=datain[9]
if Rgyr2 <= 0 or temp <= 0 or cnot >= 0 or delr <= 0 or delk <= 0 or knum < 5 or datain[8] != knum or blobs < 3 or blobs != int(blobs) or blobs > nmon or ens not in (1,2):
    raise ValueError("Require 3 or more integer blobs (<=N), negative c0, positive Rg^2, T and grid steps, >=5 integer grid points, ensemble 1 or 2")
blobs = int(blobs)
if ens==1:
    ensemb='NVT'
if ens==2:
    ensemb='NVE'

ct=1
monomass=14
print('monomer mass for CH2 units for LAMMPS config file=', monomass)
timestep=10
print('CG timestep for LAMMPS scripts=',timestep,'fs')

Rgyr=sqrt(Rgyr2)
Rgyrb=Rgyr/sqrt(blobs)
print('Rgb',Rgyrb)
mass=monomass*nmon/blobs
mass=str(mass)
timestep=str(timestep)

prefix = 'potl_mbave'
prefixb = 'bond_mbave'
prefixc = 'pmf_mbave'
prefixd = 'Vang_mbave'
suffix = '_dens_' + str(dens)
name = prefix + str(int(nmon)) + suffix
nmbond = prefixb + str(int(nmon)) + suffix
pmfname = prefixc + str(int(nmon)) + suffix
nmang = prefixd + str(int(nmon)) + suffix
import subprocess
direct = "pair"+str(int(nmon))+suffix+"_T"+str(temp)+"_cut1_"+str(blobs)+"block_bave"
ensure_new_output("DATA_OUT_MB_AVE", direct)
subprocess.check_call(["mkdir","-p", "DATA_OUT_MB_AVE"])

def func_potl(N,blobs,T,rhom,Rgyr,c0,delr,delk,knum):
    from numpy import exp
    from numpy import zeros
    from scipy.fftpack import fft
    import fofrfunc
    from numpy import log
    import derivtif

    from numpy import cos
    from numpy import arccos
    from numpy import sin
    from numpy import sqrt

    Navo= 6.022*10**(23.0)   
    kB = 3.297627*10**(-27.0)
    kBT = kB*T*Navo
    numb=N/blobs
    Rgyrb=Rgyr/sqrt(blobs)

    rhoc = rhom/N
    rhob = rhom/numb
    rhor = rhoc*Rgyrb**(3.0)
    rhomr = rhom*Rgyrb**(3.0)
    rhobc = rhob*Rgyrb**(3.0)

    ckk0 = c0/Rgyrb**(3.0)
    gamma=-numb*ckk0*rhomr
    print('gamma',gamma)

    kval = arange(knum-1)
    kval = kval*delk
    rval = arange(knum)
    rval = rval*delr
    part = arange(knum)
    for i in range(0,int(knum)):
        part[i]=i+1

    Wmmdk = zeros(knum-1)
    Wmmdk[0]=1.0
    for i in range(1,int(knum-1)):
        Wmmdk[i] = 2.0*(exp(-blobs*kval[i]**(2.0))-1.0+blobs*kval[i]**(2.0))/(blobs**(2.0)*kval[i]**(4.0))
    dataout = column_stack((kval,Wmmdk))
    savetxt('Wmmk.dat',dataout)

    Wcm0 = zeros(knum-1)
    Wcm0[0] = blobs
    for i in range(1,int(knum-1)):
        Wcm0[i] = sqrt(pi)/kval[i]*special.erf(kval[i]/2.0)*exp(-kval[i]**(2.0)/12.0)

    Wcm1 = zeros(knum-1)
    Wcm1[0] = 0
    for i in range(1,int(knum-1)):
        Wcm1[i]=2.0*(exp(-blobs*kval[i]**(2.0))+blobs-1.0-blobs*exp(-kval[i]**2.0))*exp(-kval[i]*kval[i]/3.0)/(blobs*blobs*kval[i]*kval[i]*(1.0-exp(-kval[i]**2.0)))
    Wbmav=Wcm0/(float(blobs))+Wcm1
    dataout = column_stack((kval,Wbmav))
    savetxt('Wbmavk.dat',dataout)

    denY=Wmmdk*blobs
    denZ=denY**(2.0)
    nmr=(blobs*Wbmav)**2

    X0=nmr/(denY)
    X1=nmr/(denZ)
    X2=nmr/(denY**3.0)

    hbbk=-numb*gamma*nmr/(1.0+blobs*gamma*Wmmdk)/rhom

    Wbbk = zeros(knum-1)
    Wbbk[0]=blobs
    for i in range(1,int(knum-1)):
        Wbbk[i]=1.0+2.0*(exp(-blobs*kval[i]**(2.0))+blobs-1.0-blobs*exp(-kval[i]**(2.0)))*exp(-2.0*kval[i]*kval[i]/3.0)/(blobs*(1-exp(-kval[i]*kval[i]))**2.0)
    dataout = column_stack((kval,Wbbk))
    savetxt('Wbbk.dat',dataout)

    D2=Wbbk*(Wbbk+rhob*hbbk)
    cbbk=hbbk/(Wbbk*(Wbbk+rhob*hbbk))

    if blobs != 1:
       WbbkAA = zeros(knum-1)
       WbbkAA[0]=1
       for i in range(1,int(knum-1)):
         WbbkAA[i] =  (blobs-3)*exp(-(8.0/3.0)*kval[i]*Rgyrb*kval[i]*Rgyrb)
         WbbkAA[i] =  WbbkAA[i] + exp(-(((3.0*blobs+2)/3.0)*kval[i]*Rgyrb*kval[i]*Rgyrb))
         WbbkAA[i] =  WbbkAA[i] - (blobs-2)*exp(-(11.0/3.0)*kval[i]*Rgyrb*kval[i]*Rgyrb)
         WbbkAA[i] =  WbbkAA[i] / ( ( 1.0-exp(-kval[i]*Rgyrb*kval[i]*Rgyrb) ) )**2
       dataout = column_stack((kval,WbbkAA))
       savetxt('Wbbkintra.dat',dataout)
       WbbrAA = fofrfunc.fofrfunc(kval, WbbkAA, rval)
       dataout = column_stack((rval,WbbrAA))
       savetxt('Wbbrintra.dat',dataout)

    cbbk[0]=hbbk[0]/(1+rhoc*hbbk[0])/blobs**2
    dataout = column_stack((kval,hbbk))
    savetxt('hbbk.dat',dataout)
    dataout = column_stack((kval/Rgyrb,cbbk))
    savetxt('cbbk.dat',dataout)

    Zbbk=blobs*(Wmmdk-(Wbmav*Wbmav/(Wbbk/blobs)))

    hbbr = fofrfunc.fofrfunc(kval, hbbk, rval)
    hbbr = hbbr/(Rgyrb**3)
    dataout = column_stack((rval*Rgyrb,hbbr))
    savetxt('hbbr.dat',dataout)
    cbbr = fofrfunc.fofrfunc(kval, cbbk, rval)
    cbbr = cbbr/(Rgyrb**3)
    dataout = column_stack((rval*Rgyrb,cbbr))
    savetxt('cbbr.dat',dataout)

    check_rdf(hbbr)
    vccdr = hbbr - log(hbbr+1) - cbbr

    dccdr = derivtif.derivtif(rval, vccdr)
    vpmf = -log(hbbr+1)
    dvpmf = derivtif.derivtif(rval, vpmf)
    vccdr = vccdr*kBT
    vpmf = vpmf*kBT

    dataout = column_stack((rval,vpmf))
    savetxt('PMFbbr.dat',dataout)

    dccdr = -1.0*dccdr*float(kBT/Rgyrb)
    dvpmf = -1.0*dvpmf*float(kBT/Rgyrb)
    rval[0] = 1.0*10**(-23.0)
    rvalr = rval*Rgyrb
    dataout = column_stack((rvalr,vccdr))
    savetxt('Ubbr.dat',dataout)

    Vmfexv = vccdr-vpmf
    Fmfexv = dccdr-dvpmf
    dataout = column_stack((rvalr,Vmfexv))
    savetxt('Ubbexv.dat',dataout)
    dataout = column_stack((rvalr,Fmfexv))
    savetxt('Fbbexv.dat',dataout)

    Vmfbnd = Vmfexv+kBT*3.0*rvalr*rvalr/(8.0)/(Rgyrb*Rgyrb)
    Fmfbnd = Fmfexv-2.0*kBT*3.0*rvalr/(8.0)/(Rgyrb*Rgyrb)

    l=len(rvalr)
    val=str(l)
    txt=' N       ' + val    
    hdrtxt ='Vbave\n'
    hdrtxt += txt
    hdrtxt += '\n'
    hdrtxt += '\n'
    dataout = column_stack((part,rvalr,vccdr,dccdr))
    savetxt(name,dataout, header=hdrtxt, fmt=('%12.0i   %24.16e %24.16E %24.16E'), comments="")
    dataout = column_stack((rvalr,dccdr))
    savetxt('Fbbr.dat',dataout)

    f_bond = open(nmbond,'w')
    hdrtxt ='Vbond\n'
    hdrtxt += txt
    hdrtxt += '\n'
    hdrtxt += '\n'
    dataout = column_stack((part,rvalr,Vmfbnd,Fmfbnd))
    savetxt(f_bond,dataout, header=hdrtxt, fmt=('%12.0i   %24.16e %24.16E %24.16E'), comments="")
    f_bond.close()

    f_pmf = open(pmfname,'w')
    hdrtxt = 'pmf\n'
    hdrtxt += txt
    hdrtxt += '\n'
    hdrtxt += '\n'
    dataout = column_stack((part,rvalr,Vmfexv,Fmfexv))
    savetxt(f_pmf,dataout, header=hdrtxt, fmt=('%12.0i   %24.16e %24.16E %24.16E'), comments="")
    f_pmf.close()

    print('computing angle potential between blobs')

    a=-0.25
    pnts=4000
    delo=pi/float(pnts)
    smomega=arange(pnts)
    smomega=smomega+1
    smomega=smomega*delo
    acval=arccos(-a*cos(smomega))
    pn1=((1-a**2)**(3.0/2.0)*sin(smomega))/(pi*(1-a**2*cos(smomega)*cos(smomega))**2.0)
    pn2=(1+2*a*a*cos(smomega)*cos(smomega))*acval/(sqrt(1-a*a*cos(smomega)*cos(smomega)))
    pn3=3*a*cos(smomega)
    pn=pn1*(pn2+pn3)/sin(smomega)
    norm=pn1*(pn2+pn3)
    Vang=-kBT*log(pn)
    degrees=smomega*180.0/pi
    degrees.sort()
    degrees[0]=0.0
    nang = arange(pnts)
    for i in range(0,pnts):
        nang[i]=i+1   

    dang = -derivtif.derivtif(degrees, Vang)
    f_ang = open(nmang,'w')
    hdrtxt = 'Vang_tri\n'
    txt=' N       ' + str(pnts)
    hdrtxt += txt
    hdrtxt += '\n'
    hdrtxt += '\n'
    dataout = column_stack((nang,degrees,Vang,dang))
    savetxt(f_ang,dataout, header=hdrtxt, fmt=('%12.0i %24.16e %24.16E %24.16E'), comments="")
    dataout = column_stack((degrees,norm,pn))
    savetxt('ang_dist.dat',dataout, comments="")
    f_ang.close()
    return (rvalr,dccdr)

#function to write start config file
def start_conf(N, rho_m, P,blobs):
    from numpy import kron

    suff = '_dens_' + str(rho_m)
    flnm = 'startconf_'+str(int(N)) + suff
    Npoly = P**3
    Npart = blobs*Npoly
    Lbox = (Npoly*N/rho_m)**(1.0/3.0) # box size
    print("BOX SIZE:" + str(Lbox))
    L = Lbox/2.0 # half box size
    lc = Lbox/float(P) # lattic constant
    leng= round((L-lc/2.0)*2.0/lc+1.0)
    leng=int(leng)
    cord = arange(leng)
    cord = -(L-lc/2)+cord*lc
    xcord = kron(cord,ones(P**2))
    ycord = kron(cord,ones(P))
    ycord = kron(ones(P),ycord)
    zcord = kron(ones(P**2),cord)
    index = arange(int(Npart))
    index = index+1
    ptype = ones(Npart+1)
    ptype = ((index-1)//blobs)+1
    mtype = ones(Npart)
#    for i in range(int(Npart)):
#       if ((i+1)%blobs)>=2:
#          mtype[i]=2


    xcordm = ones(Npart)
    ycordm = ones(Npart)
    zcordm = ones(Npart)
    dang=2.0*pi/blobs  # place all atoms in a chain on a ring around the lattice site
    for i in range(int(Npart)):
        m=i%blobs
        xds=lc*sin(m*dang)/4.0
        yds=lc*cos(m*dang)/4.0
        j=int(ptype[i])
        xcordm[i]=xcord[j-1]+xds
        ycordm[i]=ycord[j-1]+yds
        zcordm[i]=zcord[j-1]


    # preparing output file
    dataout = column_stack((index,ptype,mtype,xcordm,ycordm,zcordm))
#    dataout = column_stack((index,ptype,mtype))
    nparts=str(int(Npart))
    nbonds=str(int(Npoly*(blobs-1)))
    nangle=str(int(Npoly*(blobs-2)))
    bxmin=str(-1*L)
    bxmax=str(L)
    txta='        '+nparts+'  atoms\n'
    txtb='        '+nbonds+'  bonds\n'
    txtc='        '+nangle+'  angles\n'

    hdrtxt ='# Coordinate file for starting configuration\n'
    hdrtxt += txta
    hdrtxt += txtb
    hdrtxt += txtc
    hdrtxt += '           1  atom types\n'
    hdrtxt += '           1  bond types\n'
    hdrtxt += '           1  angle types\n'
    hdrtxt += '  '+bxmin+'     '+bxmax+'    xlo xhi\n'
    hdrtxt += '  '+bxmin+'     '+bxmax+'    ylo yhi\n'
    hdrtxt += '  '+bxmin+'     '+bxmax+'    zlo zhi\n'
    hdrtxt += ' Atoms\n'
    hdrtxt += '\n'
    savetxt(flnm,dataout, header=hdrtxt, fmt=('%12.0i %10.0i %10.0i %12.6f %12.6f %12.6f'), comments="")
    f_inp = open(flnm,'a')
    hdrtxt = '\n Bonds\n'
    hdrtxt += '\n'
    indbn = arange(int(nbonds))
    indbn = indbn+1
    btypes = ones(int(nbonds))
    bnda = arange(int(nbonds))
    bndb = arange(int(nbonds))
    n=0
    m=0
    for j in range(1,int(Npoly)+1):
       for k in range(1,int(blobs)+1):
          n=n+1
          if k != int(blobs):
             m=m+1
             indbn[m-1]=m
             btypes[m-1]=1
             bnda[m-1]=n
             bndb[m-1]=n+1

    dataout=column_stack((indbn,btypes,bnda,bndb))
    savetxt(f_inp,dataout,header=hdrtxt,fmt=('%12.0i %10.0i %10.0i %10.0i'), comments="")
    f_inp.close()
    f_inp = open(flnm,'a')
    hdrtxt = '\n Angles\n'
    hdrtxt += '\n'
    indang = arange(int(nangle))
    indang = indang+1
    angtypes = ones(int(nangle))
    anga = arange(int(nangle))
    angb = arange(int(nangle))
    angc = arange(int(nangle))
    ctr=1
    for j in range(0,int(Npoly)):
       for k in range(0,int(blobs)-2):
          n=(j)*int(blobs)+k+1
          indang[ctr-1]=ctr
          angtypes[ctr-1]=1
          anga[ctr-1]=n
          angb[ctr-1]=n+1
          angc[ctr-1]=n+2
          ctr=ctr+1

    dataout=column_stack((indang,angtypes,anga,angb,angc))
    savetxt(f_inp,dataout,header=hdrtxt,fmt=('%12.0i %10.0i %10.0i %10.0i %10.0i'), comments="")
    f_inp.close()


# calculate potential and print the potential
print("calculating potential for ", blobs, " blobs")
data=func_potl(nmon,blobs,temp,dens,Rgyr,cnot,delr,delk,knum)
datax=data[0]
datay=data[1]
# Calculate rcut for force and print # particles in cubic box
print("estimating number of particles to place in simulation box")
cutoff, Pb = force_cutoff(datax, datay, 1, dens, nmon, factor=1.2)
ct = 0
print("SUGGESTED CUTOFF IS:", cutoff)
with open('sigmaF.dat', 'w') as fcut:
    fcut.write("Suggested cutoff (Angstrom): " + str(cutoff) + "\n")

# Restore the original ring-on-lattice starting configuration generator.
print("writing LAMMPS starting configuration")
start_conf(nmon,dens,Pb,blobs)
# Setting up LAMMPS script
suff = '_dens_' + str(dens)
flnm = 'startconf_'+str(int(nmon)) + suff
rdtln = 'read_data '+flnm
fo = open('in.soft',"w+")
fo.write("#lammps script for block-averaged polymer simulation\n \n######################\n# 1. INITIALIZATION\n#####################\n\n")
fo.write("atom_style molecular\n\n")
fo.write("boundary p p p\n\n")
fo.write("units real\n\n")
fo.write("#######################\n# 2. ATOM DEFINITION\n#######################\n\n")
fo.write(rdtln)
fo.write("\n\n################\n# 3. SETTINGS\n################\n\n")
fo.write("mass 1 ")
fo.write(mass)
fo.write("\n\nbond_style table linear 100000\n")
fo.write("bond_coeff 1 ")
fo.write(nmbond)
fo.write(' Vbond \n\n')
fo.write("\n\nangle_style table linear 100000\n")
fo.write("angle_coeff 1 ")
fo.write(nmang)
fo.write(' Vang_tri \n\n')
fo.write('dihedral_style none\n\n')
fo.write("\n\npair_style table lookup 100000\n\n")
fo.write("pair_coeff 1 1 ")
fo.write(name)
fo.write(' Vbave ')
fo.write(str(cutoff))
fo.write("\n\nspecial_bonds lj 0.0 0.0 1.0\n\n")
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
    fo.write("compute 1 all property/local aatom1 aatom2 aatom3\n")
    fo.write("compute 2 all angle/local theta eng\n")
    fo.write("dump 1 all local 1000 angles.dump index c_1[1] c_1[2] c_1[3] c_2[1] c_2[2]\n")
    fo.write("compute 3 all property/local batom1 batom2\n")
    fo.write("compute 4 all bond/local dist eng\n")
    fo.write("dump 2 all local 1000 bonds.dump index c_3[1] c_3[2] c_4[1] c_4[2]\n")
    fo.write("thermo_style custom step temp ke pe etotal press pxx pyy pzz pxy pxz pyz\n\n")
    fo.write("thermo_modify lost warn\n\n")
    fo.write("thermo 10\n\n")
    fo.write("restart 1000 restart.dat\n\n")
    fo.write("timestep ")
    fo.write(timestep)
    fo.write("\n\n")
    fo.write("run 60000")


elif ensemb=='NVE':
    fo.write("unfix 2\n\n")
    fo.write("dump gigo all atom 50 dump.cords_xyz.dat\n\n")
    fo.write("dump_modify gigo scale no\n\n")
    fo.write("dump vfgigo all custom 50 dump.velo.dat id vx vy vz fx fy fz\n\n")
    fo.write("compute 1 all property/local aatom1 aatom2 aatom3\n")
    fo.write("compute 2 all angle/local theta eng\n")
    fo.write("dump 1 all local 1000 angles.dump index c_1[1] c_1[2] c_1[3] c_2[1] c_2[2]\n")
    fo.write("compute 3 all property/local batom1 batom2\n")
    fo.write("compute 4 all bond/local dist eng\n")
    fo.write("dump 2 all local 1000 bonds.dump index c_3[1] c_3[2] c_4[1] c_4[2]\n")
    fo.write("thermo_style custom step temp ke pe etotal press pxx pyy pzz pxy pxz pyz\n\n")
    fo.write("thermo_modify lost warn\n\n")
    fo.write("thermo 10\n\n")
    fo.write("restart 1000 restart.dat\n\n")
    fo.write("timestep ")
    fo.write(timestep)
    fo.write("\n\n")
    fo.write("run 60000")


else:
    print("no ensemble specified")


fo.close()
# Putting files in output directory
#subprocess.check_call(["cd", "DATA_OUT"])
direct='pair'+str(int(nmon)) + suffix+'_T'+str(temp)+'_cut'+str(ct+1)+'_'+str(int(blobs))+'block_bave'
subprocess.check_call(["mkdir", direct])
subprocess.check_call(["mv",name,direct])
subprocess.check_call(["mv",nmbond,direct])
subprocess.check_call(["mv",nmang,direct])
subprocess.check_call(["mv",flnm,direct])
subprocess.check_call(["mv",pmfname,direct])
subprocess.check_call(["mv","in.soft",direct])
subprocess.check_call(["cp","in.params",direct])
subprocess.check_call(["mv","hbbr.dat",direct])
subprocess.check_call(["mv","hbbk.dat",direct])
subprocess.check_call(["mv","ang_dist.dat",direct])
subprocess.check_call(["mv","Wbbk.dat",direct])
subprocess.check_call(["mv","Wbbkintra.dat",direct])
subprocess.check_call(["mv","Wbbrintra.dat",direct])
subprocess.check_call(["mv","Wbmavk.dat",direct])
subprocess.check_call(["mv","Wmmk.dat",direct])
subprocess.check_call(["mv","Ubbr.dat",direct])
subprocess.check_call(["mv","Ubbexv.dat",direct])
subprocess.check_call(["mv","Fbbexv.dat",direct])
subprocess.check_call(["mv","Fbbr.dat",direct])
subprocess.check_call(["mv","PMFbbr.dat",direct])
subprocess.check_call(["mv","cbbk.dat",direct])
subprocess.check_call(["mv","cbbr.dat",direct])
subprocess.check_call(["mv","sigmaF.dat",direct])
subprocess.check_call(["mv",direct,"DATA_OUT_MB_AVE"])


