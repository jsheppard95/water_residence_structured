"""
fft.py
Script to plot FFT of Thr4-Glu135 distance
Jackson Sheppard
"""
import numpy as np
import matplotlib.pyplot as plt

infile = "implicit_solv/andrea/100-200ns/sim-3kbar/Thr4_Glu135_CA_dist_tot.xvg"

T_TOT = 100000  # Run time in ps

# Load data
_, r = np.loadtxt(infile, comments=["@", "#"], unpack=True)  # distance in nm
r_avg = np.mean(r)
dr = r - r_avg
time = np.linspace(0, T_TOT, len(r))  # time in ps

NFFT = 32768  # Nearest power of 2
X = np.fft.fft(dr, n=NFFT)
X_shift = np.fft.fftshift(X)

n_vals = np.arange(-NFFT/2, NFFT/2)
freqs = n_vals / T_TOT  # Frequencies in ps^-1
power = np.abs(X_shift)

f1, ax1 = plt.subplots()
ax1.plot(time, dr)
ax1.set_xlabel("Time (ps)")
ax1.set_ylabel("Distance (Mean Subtracted) (nm)")
ax1.set_title("Thr4-Glu135 Absolute Distance Deviation")
f1.show()

f2, ax2 = plt.subplots()
ax2.plot(freqs, power)
ax2.set_xlabel("Frequency (THz = ps^-1)")
ax2.set_xlim((0, 1.6e-4))
ax2.set_ylabel("Power Spectrum, |X(f)|")
ax2.set_title("Thr4-Glu135 Distance Power Spectrum")
f2.show()
plt.show()