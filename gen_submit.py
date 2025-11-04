"""
gen_submit.py
"""

start_res = 403
end_res = 546

with open("submit.sh", "w") as f:
    for i in range(start_res, end_res+1):
        f.write(f"srun --ntasks 1 --exclusive -c 1 python3 3body_backbone.py {i} &\n")
    for i in range(start_res, end_res+1):
        f.write(f"srun --ntasks 1 --exclusive -c 1 python3 3body_sidechain.py {i} &\n")
