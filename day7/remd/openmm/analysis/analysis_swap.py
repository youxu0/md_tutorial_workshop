from scipy.stats.mstats import trimboth

import numpy as np
import os, sys

sysname = sys.argv[1]
for temp in [280, 300, 340]:
    print(f"======================== {temp}k ========================")
    path = os.path.join(os.getcwd(), f"openmm/aaqaa3_hj/rest2_{sysname}/{temp}k")

    with open(f'{path}/process0.log') as f:
        lines = f.readlines()

    flag_record = {}
    gap_record = {}

    success_tot = 0
    attempt_tot = 0
    rate = 0
    count = 0

    for line in lines:
        if 'swapping rate is' in line:
            words = line.split()
            success, attempt = words[3].split('/')
            success_tot += int(success)
            attempt_tot += int(attempt)
            rate += float(words[5])
            count += 1


    walk = np.loadtxt(f'{path}/walk', dtype=int)[5000:, 1:]
    num_steps, num_replicas = walk.shape
    arr = np.vstack([np.arange(num_replicas), walk])
    curr = arr[1:]
    prev = arr[:-1]
    M = np.zeros((num_replicas, num_replicas), dtype=int)
    # Count symmetric updates
    np.add.at(M, (curr.flatten(), prev.flatten()), 1)
    M_sym = M + M.T
    dom = M.sum(axis=1) + M.sum(axis=0)
    safe_dom = np.where(dom > 0, dom, 1)
    P = M_sym / safe_dom[:, None]
    indices = np.where(dom == 0)[0]
    P[indices, indices] = 1.0
    formatted_str = np.array2string(P, formatter={'float_kind': lambda x: f"{x:.3f}"})
    print("=== Swap Rate ===")
    print("Transition Probability Matrix:")
    print(formatted_str)
    print(f"Diagonal: {np.array2string(np.diagonal(P), precision=3, separator=', ', suppress_small=True)}")

    print(f'Overall swap rate = {success_tot/attempt_tot:.6f}; avg = {rate/count:.6f}')
    print(f'Avg neighbor swap rate: {np.mean(np.diagonal(P, offset=1)):.4f}\n')

    time_per_step = 0.002 * 5000  # ps per iteration
    min_coverage = 0.6  # require ≥80% of replicas visited during trip

    # === RESULT CONTAINER ===
    round_trip_times = []

    for rep_id in range(num_replicas):
        # Track the replica index of this state over time
        traj = walk[:, rep_id]

        # Find all times when it was at index 0 or N-1
        at_0 = np.where(traj == 0)[0]
        at_N = np.where(traj == num_replicas - 1)[0]

        i = 0
        while i < len(at_0) - 1:
            t_start = at_0[i]

            # Search for first tN after t_start
            j = np.searchsorted(at_N, t_start, side='right')
            if j == len(at_N):
                break
            t_mid = at_N[j]

            # Search for next t0 after t_mid
            k = np.searchsorted(at_0, t_mid, side='right')
            if k == len(at_0):
                break
            t_end = at_0[k]

            # Extract the trip trajectory and check replica coverage
            trip_fwd = traj[t_start:t_mid+1]
            trip_bwd = traj[t_mid:t_end+1]
            visited_fwd = np.unique(trip_fwd)
            visited_bwd = np.unique(trip_bwd)
            coverage_fwd = len(visited_fwd) / num_replicas
            coverage_bwd = len(visited_bwd) / num_replicas

            if coverage_fwd >= min_coverage and coverage_bwd >= min_coverage:
                rt_time = (t_end - t_start) * time_per_step  # in ps
                round_trip_times.append(rt_time)

            i = k  # move forward

    # === ANALYSIS ===
    rt_times_ns = np.array(round_trip_times) / 1000  # convert to ns
    median_rt = np.median(rt_times_ns)
    mean_rt = rt_times_ns.mean()
    trimmed_rt10 = trimboth(rt_times_ns, proportiontocut=0.1)  # trims 10% on each side
    trimmed_rt5 = trimboth(rt_times_ns, proportiontocut=0.05)  # trims 10% on each side

    print("=== Round Trip Time ===")
    print(f"Valid round-trips found: {len(rt_times_ns)}")
    print(f"10% Trimmed mean round-trip time = {trimmed_rt10.mean():.2f}±{trimmed_rt10.std():.2f} ns")
    print(f"5% Trimmed mean round-trip time = {trimmed_rt5.mean():.2f}±{trimmed_rt5.std():.2f} ns")
    print(f"Mean round-trip time: {mean_rt:.2f}±{rt_times_ns.std():.2f} ns (check for outliers)")
    print(f"Median round-trip time: {median_rt:.2f} ns\n")