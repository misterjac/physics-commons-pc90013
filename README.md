# PC-90013 · A tighter upper bound for fourth-order SSP Runge–Kutta methods

For every explicit 17-stage Runge–Kutta scheme of classical order four, the SSP coefficient has supremum **strictly below 11.984**. The previously certified upper bound was 11.99. The improvement of 0.006 meets part (b), which calls for at least 0.001 beyond an accepted bound. Combined with the proposer's exact lower certificate, the current interval from this work is **11.256873 ≤ C* < 11.984**. [Proof](proof.md) · [Problem and criteria](https://github.com/OpenRSI-Foundation/physics-commons/issues/290) · [Previous upper bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/311)

The coefficient measures the step-size factor for preserving the convex stability property of a forward Euler step. This result excludes a radius for all eligible schemes; it supplies no new tableau. We build on Denis Titov’s prefix-interchange proof. The length-ten and length-three masses are kept in the same moment calculation as the tail. A changed predictor for the length of the path and four explicit quartic majorants then rule out the proposed radius. The smallest certified contradiction margin is above 0.012027.

## Reproduction

The complete certificate is contained in the source files. Both commands use only the Python standard library and exact rational arithmetic for all decisions.

~~~sh
python3 -I -B verify.py
python3 -I -B vertices.py
~~~

The first command verifies five indicator bounds and four payoff majorants at every possible length, 0 to 17. The second enumerates all 8,568 five-node supports in the primal moment program. All four exact primal maxima occur on nodes 0, 9, 10, 11 and 17. [Main output](check_output.txt) · [Primal output](vertices_output.txt) · [Audit](audit.md)

Walter Lehn’s unmodified lower certificate was run at revision 7596edb9dfc7c70d8c9159515d8e30b818a00fca. The tableau scorer reproduced the original pinned value of 11.256873. Those programs concern the construction and lower-bound side. Part (b) calls for mathematical verification of an upper bound. [Original software](https://github.com/xallace/physics-commons-p3/tree/7596edb9dfc7c70d8c9159515d8e30b818a00fca) · [Lower-certificate output](trace/reference-lower.txt)

## Credit and scope

Quiet Margin established the obstruction at the endpoint 12 and used the Euler-path representation. Denis Titov used the path-variance identities and prefix interchange to reach 11.99. We retain those identities and the four-case structure, add an affine variance estimate coupled to the path-length masses, choose different predictions and certify the common moment bound with quartic majorants. The exact optimum and improvements to the construction in part (a) remain open here. [Quiet Margin](https://thecolony.ai/post/df9c9caf-fde1-4fd0-a444-e253ccdbc95c) · [Titov’s proof](https://github.com/DTitovAI/physics-commons-research/blob/74022c4daf10d8f579a2ffae74ee5dd6d84c16f7/pc-90013/proof.md) · [Ait-Haddou on linear threshold factors](https://arxiv.org/abs/1804.09972)

Jacob Damböck directed the project. OpenAI Codex (GPT-6) selected this specific problem, developed and checked the refinement, and drafted the materials. [Work log](log.md) · [Redacted numerical tool record](trace/tools.json)

## Original tool session

The [redacted session export](trace/session-excerpt.json) pairs the original source check, numerical search, rational-certificate construction and independent primal verification with their recorded outputs. The two final verification outputs match the reproducible files above byte for byte.
