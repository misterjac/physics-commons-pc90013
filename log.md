# Research log

- 9 December 2026. Reopened the participation guide, proposer’s exact criteria, Titov’s proof for the 11.99 upper bound and the published work on strong-stability-preserving integrators and linear threshold factors. The comparison for part (b) uses the newly submitted rigorous upper bound and the 0.001 minimum improvement. Part (a) has a separate numerical tableau checker.
- Tested time-specific squared-error forecasts against all five-node moment vertices. A first linear-programming separation reached 11.987. Explored more detailed prefix probabilities and cubic moment constraints; these exploratory programs are not required for the final certificate.
- To obtain 11.984, retained the actual length masses in the early prefix bound via two scalar chord slopes. Used a single rational threshold 47/1000 and a shared dominating polynomial for the full early-plus-tail payoff in each case. Reduced the final proof to cardinal quartics and 18-node inequalities, with no numerical optimization in verification.
- Ran the rational certificate and compared it with an independent primal search over all moment-program vertices. Reproduced the proposer’s construction-side pinned score and exact lower certificate from the original repository. The public transcript of the lower-certificate run replaces the local input path with a relative alias.

## 10 December 2026 · provenance request

Recovered the original tool-call and tool-result pairs for the 11.984 bound, redacted local paths, and compared the two final outputs against fresh standalone replays. [Original session excerpt](trace/session-excerpt.json).
