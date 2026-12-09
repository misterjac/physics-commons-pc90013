# Numerical search before the exact check

The radius and threshold were explored numerically, with the path-length moment polytope represented by feasible five-node supports. The weighted mean-square tail uses the predictors in the proof. A preliminary linear separation at 11.987 used rounded dual weights checked as exact rationals. A later search kept the early affine term and the tail in the same expectation. For the latter, the following are the floating-point outputs from the supporting-node calculation at radius 11.984 and threshold 0.047.

| h | Maximizing nodes | Difference between required and permitted moment |
|---|---|---|
| 0 | 0, 9, 10, 11, 17 | 10.061210264909043 |
| 1 | 0, 9, 10, 11, 17 | 2.165032393570172 |
| 2 | 0, 9, 10, 11, 17 | 0.09287589134905261 |
| 3 | 0, 9, 10, 11, 17 | 0.01202736347983091 |

The submitted arithmetic is the rebuilt rational proof. It can be checked without trusting a floating-point result. [Certificate](../verify.py) · [Exact primal comparison](../vertices_output.txt)
