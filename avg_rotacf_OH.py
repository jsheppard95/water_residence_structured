"""
Averages rotacf's for OH vectors, those computed by
`compute_rotacf_OH.py
"""
import os
import numpy as np
import matplotlib.pyplot as plt

rotacf_dir = "rotacf_OH_out/"
all_rotacf = []
# Iterate through rotacf files and read into array
cnt = 0
for file in os.listdir(rotacf_dir):
    f = os.path.join(rotacf_dir, file)
    t, rotacf = np.loadtxt(f, comments=["#", "@", "&"], unpack=True)
    all_rotacf.append(rotacf)
    cnt +=1

all_rotacf = np.asarray(all_rotacf)
avg_rotacf = np.mean(all_rotacf, axis=0)

f1, ax1 = plt.subplots()
ax1.plot(t/1000, avg_rotacf)
ax1.set_xlabel("Time (ns)")
ax1.set_ylabel("R(t)")
ax1.set_title("1 bar, Average Rotational Correlation Function of OH Vector")
f1.show()

plt.show()
