#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jan 24 18:50:45 2025

@author: Debbrota Mallick
Some scripts are revised from xlw's code
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import matplotlib
matplotlib.rcParams.update({'font.size': 9, 'font.sans-serif': 'Arial'})
from matplotlib.ticker import AutoMinorLocator
import utilities_CB_cr as ut

df = pd.read_csv('CB_Cr_CrModel.csv')

s = df.s.values
s1 = df.s1.values
n = df.n.values
e = df.n.values
delt = df.delta.values
cr6frac = df.cr6frac.values
crt = df.crtot.values # tot dissolved data
d53crt = df.d53crtot.values
cr6 = df.cr6.values # cr6 data
# calc starting values
startcr6End1 = ut.getstartcr6(crt[0], cr6frac[0])
startcr6End2 = ut.getstartcr6(crt[-2], cr6frac[-10])
startcr3End1 = ut.getstartcr3(crt[0],cr6frac[0])
startcr3End2 = ut.getstartcr3(crt[-2],cr6frac[-10])
startd53cr6End1ini = ut.getstartd53cr6ini(cr6frac[0], delt[0])
startd53cr6End1 = ut.getstartd53cr6(ut.getstartd53cr6ini(cr6frac[0], delt[0]),d53crt [0])
startd53cr6End2 = ut.getstartd53cr6(ut.getstartd53cr6ini(cr6frac[-10], delt[-10]),d53crt [-2])
startd53cr3End1 = ut.getstartd53cr3 (startd53cr6End1, delt[0])
startd53cr3End2 = ut.getstartd53cr3 (startd53cr6End2, delt[-10])
waterMassFracEnd1 = ut.getWaterMassFracEnd1(s,s[0],s[-1]) # cr6
waterMassFracEnd11 = ut.getWaterMassFracEnd1(s1,s1[0],s1[-2])
x=np.array(startcr6End1)
y=np.array(startcr6End2)
cr6mixStart = ut.mixCr(waterMassFracEnd11,x,y)
a=np.array(startd53cr6End1)
b=np.array(startd53cr6End2)
d53cr6mixStart = ut.mixD53(waterMassFracEnd11,a,b )
c=np.array(startcr3End1)
d=np.array(startcr3End2)
cr3mixStart = ut.mixCr(waterMassFracEnd11, c, d) # cr3
g=np.array(startd53cr3End1)
h=np.array(startd53cr3End2)
d53cr3mixStart = ut.mixD53(waterMassFracEnd11,g, h)
crTmixStart = ut.mixCr(waterMassFracEnd1, crt[0], crt[-2]) # total cr
d53crTmixStart = ut.mixD53(ut.getCrMassFracEnd1(waterMassFracEnd1, crt[0], crt[-2]), d53crt[0], d53crt[-2])

cr6remainPortion = [i/j for i, j in zip(crt, crTmixStart)]
e=-1.4
d53cr6remain = [(i+1000)*j**(e/1000) - 1000 for i, j in zip(d53cr6mixStart, cr6remainPortion)]
d53cr3accumlated = [(i - j*k)/(1-k) for i, j, k in zip(d53cr6mixStart, d53cr6remain, cr6remainPortion)]
cr6remaining = [(i * j) for i, j in zip(cr6mixStart, cr6remainPortion)]
cr3newsurvivalafterreduction = [i * (1 - j) for i, j in zip(cr6mixStart, cr6remainPortion)]
n=0.9
cr3newsurvival = [i * (1 - n) for i in cr3newsurvivalafterreduction]
cr3 = [(i + j) for i, j in zip(cr3mixStart, cr3newsurvival)]
crtotModeled = [i + j + k*(1 - n) for i, j, k in zip(cr6remaining, cr3mixStart, cr3newsurvival)]
d53crTotModeled = [(i*j+k*l*(1-n)+o*p)/q for i,j,k,l,o,p,q in zip(d53cr6remain, cr6remaining, d53cr3accumlated, cr3newsurvival, d53cr3mixStart, cr3mixStart, crtotModeled)]

print(d53crTotModeled)

v = [0.59, 0.63, 0.21, 0.24, -0.04, -0.09, -0.13, -0.19, -0.14, -0.12, 0]


#plotting
fig = plt.figure(figsize=(7,3)) # manually adjust x,y dimension of plot canvas
#fig.suptitle('CBdepthprofile')
fig.subplots_adjust(wspace=0.5, hspace=0.3) # space between subplots in [inch]

### Sub-Plot 1

ax = fig.add_subplot(1,2,1) ## (total number of rows,columns, index of this subplot)
plt.text(0.05,0.90,'A',transform=ax.transAxes)
plt.plot(s, crTmixStart,'-',color='k', markersize='5', linewidth='1', label = 'Simple mixing model') # column names of the data and depth values, last argument is for the line properties.
plt.plot(df['Sal_two_m'], df['Cr_two_nM'],'s', color='blue', markersize='4.5', linewidth='1')
y1error = (df['CrT_error_C5'])
plt.errorbar(df['Sal_two_m'], df['Cr_two_nM'], yerr=y1error, fmt='bs', mfc='white', elinewidth=1, label='Cast 5')
plt.plot(df['Salinity_one_m'], df['Cr_one_nM'],'o', color='red', markersize='5', linewidth='1')
yerror = (df['CrT_error_C10'])
plt.errorbar(df['Salinity_one_m'], df['Cr_one_nM'], yerr=yerror,fmt='ro', mfc='white', elinewidth=1,label= 'Cast 10')
plt.plot(s1,crtotModeled,'--', color='maroon', markersize='5.5', linewidth='1', label= 'Reduction mixing model')
plt.ylabel('Cr (nmol kg$^{-1}$)', fontsize=12) # only for the first subplot!!!
plt.title('DO(µM)', fontsize=12) # Title of this subplot
plt.xlabel('Salinity (PSU)', fontsize=12)
plt.locator_params(axis='x', tight=False, nbins=3) # adjustment of ticks on the x-axis of this subplot, tight=False/True, nbins=count of bins

plt.ylim(ymax=1.5) # manually set the range for the depth axis. set the max depth here.
plt.ylim(ymin=0) # manually set the range for the depth axis. set the min depth here.

plt.legend(loc='lower left', fontsize=7)
ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_minor_locator(AutoMinorLocator(2))

## Subplot 2
ax = fig.add_subplot(1,2,2) ## (total number of rows,columns, index of this subplot)
plt.text(0.05,0.90,'B',transform=ax.transAxes)
plt.plot(s, d53crTmixStart,'-',color='k', markersize='5.5', linewidth='1', label = 'Simple mixing model') # column names of the data and depth values, last argument is for the line properties.
plt.plot(df['Salinity_one_m'], df['d53cr_one'],'o', color='red', markersize='5', linewidth='1', label= 'Cast 1')
yerror = (df['d53Cr_error_C10'])
plt.errorbar(df['Salinity_one_m'], df['d53cr_one'], yerr=yerror,fmt='ro', mfc='white', elinewidth=1)
plt.plot(s1,v,'--', color='maroon', markersize='5.5', linewidth='1', label= 'Reduction mixing model')
plt.plot(df['Sal_two_m'], df['d53cr_two'],'s', color='blue', markersize='4.5', linewidth='1')
y1error = (df['d53Cr_error_C5'])
plt.errorbar(df['Sal_two_m'], df['d53cr_two'], yerr=y1error, fmt='bs', mfc='white', elinewidth=1, label='Cast 2')

plt.ylabel('$\delta^{53}$Cr (‰)', fontsize=12) # only for the first subplot!!!
#plt.title('DO(µM)', fontsize=12) # Title of this subplot
plt.xlabel('Salinity (PSU)', fontsize=12)
plt.locator_params(axis='x', tight=False, nbins=3) # adjustment of ticks on the x-axis of this subplot, tight=False/True, nbins=count of bins
#plt.grid(True) # turn on/off the grid for this subplot
#plt.grid(linestyle='dotted')
plt.ylim(ymax=1.0) # manually set the range for the depth axis. set the max depth here.
plt.ylim(ymin=-0.5) # manually set the range for the depth axis. set the min depth here.
#plt.gca().invert_yaxis() # inverts the y-axis. Dont change this unless you want to change bottom/top.
#leg = ax.legend(fontsize=8)
#plt.legend(loc='lower right', fontsize=8)
ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_minor_locator(AutoMinorLocator(2))

plt.savefig("plot.svg")
plt.savefig("plot.png",dpi=(1500/8),bbox_inches='tight',pad_inches = 0.1)


plt.show()