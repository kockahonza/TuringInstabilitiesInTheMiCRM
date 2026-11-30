# Code to reproduce the figures for "Nutrient limitation drives Turing instabilities in cross-feeding microbial communities"

All the plots used in figure panels are in `figures/` and are produced by jupyter notebooks in `notebooks/` with the SI panels produced in `notebooks/si_and_extras/`.
Many of those use data from more computationally demanding simulations which are in `cluster_env/runs/`.

There are a couple of naming differences from the paper due to how we wrote the code originally, first of which is that the model parameters are named differently.
This is as summarized here:

| Paper | $n_i$ | $r_\alpha$ | $K_\alpha$ | $\kappa_\alpha$ | $c_{i\alpha}$ | $l_{i\alpha}$ | $m_i$ | $B_{i\alpha\beta}$ | $D_i$ | $D_\alpha$ |
|---|---|---|---|---|---|---|---|---|---|---|
| Code | $N_i$ | $R_\alpha$ | $K_\alpha$ | $r_\alpha$ | $c_{i\alpha}$ | $l_{i\alpha}$ | $m_i$ | $D_{i\alpha\beta}$ | `DN` | `DI` (supplied resource), `DR` (cross-fed) |

Secondly, as discussed in the paper there are two models that we use.
The full model as described in the paper (randomly generated communities) is referred to as "single influx" or SI throughout the code and the coarse-grained model from the paper is often referred to as the "minimal model" or MM.
