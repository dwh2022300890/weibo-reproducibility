"""Run the paired neighborhood experiment with the archived lattice update rules."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import instrumented_simulate as sim

TAU, HORIZON, M = 10, 50, 3
BRS = (0.15, 0.30, 0.50)

def run_one(rep):
    seed = int(np.random.SeedSequence([sim.MASTER, rep]).generate_state(1, dtype=np.uint64)[0])
    rng = np.random.default_rng(seed)
    o = int(rng.integers(sim.N))
    v = np.arange(sim.N)
    dist = abs(v // sim.SIZE - o // sim.SIZE) + abs(v % sim.SIZE - o % sim.SIZE)
    priority = rng.permutation(v[dist >= sim.DISTANCE])
    _ = rng.integers(1, 6)
    shapes = [(2, sim.T, sim.N, 4), (2, sim.T, sim.N), (2, sim.T, sim.N, 4)]
    prefix = [rng.random(d, dtype=np.float32) for d in shapes]
    suffix = [rng.random((d[0], HORIZON - sim.T, *d[2:]), dtype=np.float32) for d in shapes]
    noise = tuple(np.concatenate((x, y), axis=1) for x, y in zip(prefix, suffix))
    rows = []
    for br in BRS:
        independent_cache = {}
        for bo in sim.GRID:
            shared = sim.case(o, priority, M, TAU, True, "replace", bo, br, noise)
            chosen = tuple(shared["chosen"])
            assert len(chosen) == M
            # Original-layer spreading never affects R in the independent control.
            # beta_O=0 lets identical seed sets reuse the exact same independent R trajectory.
            if chosen not in independent_cache:
                independent_cache[chosen] = sim.case(o, priority, M, TAU, False, "replace",
                                                      0.0, br, noise, forced_seeds=chosen)
            independent = independent_cache[chosen]
            frozen = sim.case(o, priority, M, TAU, True, "replace", bo, br, noise,
                              forced_seeds=chosen, freeze_original=True)
            assert frozen["chosen"] == independent["chosen"] == list(chosen)
            assert frozen["original_before_activation"] == shared["original_before_activation"]
            assert frozen["occupied_neighbors"] == shared["occupied_neighbors"]
            assert frozen["no"] == shared["original_before_activation"]
            s, i, f = [list(map(int, z["repost_sizes"].split(";"))) for z in (shared, independent, frozen)]
            if bo == 0:
                # At Manhattan distance >=5 the original seed cannot block the first step,
                # but remains an unavailable node for R in both shared arms.
                assert s == f and shared["original_before_activation"] == 1
            for j, node in enumerate(chosen):
                nbr = sim.ADJ[node]
                degree = int((nbr >= 0).sum())
                dd = abs(v//sim.SIZE-node//sim.SIZE) + abs(v%sim.SIZE-node%sim.SIZE)
                d2 = int(((dd > 0) & (dd <= 2)).sum())
                rows.append(dict(replicate=rep, rng_seed=seed, beta_o=bo, beta_r=br,
                                 original_seed=o, source=j+1, repost_seed=node,
                                 distance_to_original=int(dist[node]),
                                 min_repost_seed_distance=min(int(dd[x]) for x in chosen if x != node),
                                 source_count=M, horizon_original=HORIZON, horizon_repost=HORIZON-TAU,
                                 original_nodes_at_tau=shared["original_before_activation"],
                                 degree=degree, occupied_neighbors=shared["occupied_neighbors"][j],
                                 neighborhood2_size=d2, occupied_radius2=shared["occupied_radius2"][j],
                                 shared_repost_size=s[j], independent_same_seed_repost_size=i[j],
                                 frozen_original_repost_size=f[j],
                                 archived_step40_repost_size=shared["sizes_at_step40"][j]))
    return rows

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--start', type=int, default=0)
    p.add_argument('--stop', type=int, default=200)
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    with args.output.open('x', newline='') as f, ProcessPoolExecutor(max_workers=args.workers) as executor:
        for k, rows in enumerate(executor.map(run_one, range(args.start,args.stop), chunksize=1)):
            if k == 0:
                writer=csv.DictWriter(f, fieldnames=list(rows[0]))
                writer.writeheader()
            writer.writerows(rows)
            if (k+1)%20==0:
                f.flush()
                print(k+1, "replicates complete", flush=True)
    print("Completed", args.stop-args.start, "replicates", flush=True)

if __name__ == '__main__':
    main()
