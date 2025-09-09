import numpy as np
import matplotlib.pyplot as plt

# Toy ON/OFF series (1=ON, 0=OFF)
arr = np.array([1,1,1,0,0,0,1,1,1,1,0,0,0,0,1,1,0,1,1,1], dtype=int)
L = len(arr)

def survival_function(arr, tmax):
    """Autocorrelation-style survival (normalize over ON frames)."""
    C = np.zeros(tmax, float)
    for lag in range(tmax):
        nwin = L - lag
        if nwin <= 0:
            continue
        a0 = arr[:nwin]
        at = arr[lag:]
        den = a0.sum()
        num = (a0 & at).sum()
        C[lag] = num/den if den > 0 else 0
    return C

def survival_from_starts(arr, tmax):
    """Run-length survival (conditioned on starts)."""
    C = np.zeros(tmax, float)
    n_runs = 0
    i = 0
    while i < L:
        if arr[i]:
            run_len = 1
            i += 1
            while i < L and arr[i]:
                run_len += 1
                i += 1
            m = min(run_len, tmax)
            C[:m] += 1
            n_runs += 1
        else:
            i += 1
    if n_runs > 0:
        C /= n_runs
    return C

tmax = L
C_auto = survival_function(arr, tmax)
C_start = survival_from_starts(arr, tmax)

plt.figure(figsize=(6,4))
plt.plot(C_auto, 'o-', label="survival_function (autocorr)")
plt.plot(C_start, 's-', label="survival_from_starts (run-based)")
plt.xlabel("Lag (frames)")
plt.ylabel("C(t)")
plt.title("Toy ON/OFF sequence")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

C_auto_integral = C_auto.sum()
C_start_integral = C_start.sum()

print(C_auto_integral, C_start_integral)
