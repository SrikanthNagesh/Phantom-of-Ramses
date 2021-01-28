import numpy as np	
import matplotlib.pyplot as plt

data = np.loadtxt('sfr.dat',skiprows=2)
time = np.array(data[1:,0])
SFR = np.array(data[1:,1])


print(min(SFR))
nbin = 50 
plt.plot(time)

#plt.xticks(np.arange(min(time), max(time), 100))
#plt.yscale('log')
plt.xlim(1e6,2000e6)
plt.show() 
