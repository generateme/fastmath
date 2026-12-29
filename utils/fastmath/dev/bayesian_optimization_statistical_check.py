"""Spec 4.6.4 (SHOULD): bayes_opt side of the statistical check of fastmath `bayesian-optimization`.

Run: cd /home/ts/penv && uv run python /home/ts/clojure/fastmath/utils/fastmath/dev/bayesian_optimization_statistical_check.py
The fastmath side: utils/fastmath/dev/bayesian_optimization_statistical_check.clj (same settings).

Settings: maximize -branin on [-5,10]x[0,15] and -(sin x + sin(10x/3)) (Gavana problem02) on [2.7,7.5];
3 initial points, 15 steps, 20 seeds; EI with xi 0.001; GP Matern 5/2 with the fixed length scale 1/sqrt(2)
(fastmath theta 1), alpha 1e-8, normalize_y True, no hyperparameter optimization.
Measured: the gap (optimum - best value) after the last step, median and largest over the seeds.
Expectation stated before the run: the medians of the gap differ by at most a factor of 3 on each problem
(the same model; the libraries differ in the initial design and the optimizer of the acquisition function).
"""
import math, json
import numpy as np
from bayes_opt import BayesianOptimization
from bayes_opt.acquisition import ExpectedImprovement
from sklearn.gaussian_process.kernels import Matern

def branin(x, y):
    return -((y - 5.1 / (4 * math.pi ** 2) * x * x + 5 / math.pi * x - 6) ** 2 + 10 * (1 - 1 / (8 * math.pi)) * math.cos(x) + 10)

def gavana2(x):
    return -(math.sin(x) + math.sin(10.0 * x / 3.0))

PROBLEMS = {"branin": (branin, {"x": (-5, 10), "y": (0, 15)}, -0.39788735772973816),
            "problem02": (gavana2, {"x": (2.7, 7.5)}, 1.899599349152113)}

out = {}
for name, (f, pb, opt) in PROBLEMS.items():
    gaps = []
    for seed in range(20):
        bo = BayesianOptimization(f=f, pbounds=pb, acquisition_function=ExpectedImprovement(xi=0.001),
                                  random_state=seed, verbose=0, allow_duplicate_points=True)
        bo.set_gp_params(kernel=Matern(length_scale=1 / math.sqrt(2), nu=2.5), optimizer=None, alpha=1e-8, normalize_y=True)
        bo.maximize(init_points=3, n_iter=15)
        gaps.append(opt - bo.max["target"])
    out[name] = {"median": float(np.median(gaps)), "max": float(np.max(gaps))}
print(json.dumps(out))
