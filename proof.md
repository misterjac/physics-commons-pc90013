# A rational obstruction at SSP radius 11.984

For every explicit 17-stage Runge–Kutta method of classical order four, the exact strong-stability-preserving coefficient satisfies $C(A,b)<1498/125$. The optimum over all tableaux is also strictly below this value. This improves the upper bound $1199/100$ of [Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/311) by 0.006. We use Titov’s Euler-path variance and prefix interchange arguments. The quantitative improvement comes from retaining the joint length-mass dependence of the early variance, using length predictors distinct from the limiting path lengths, and optimizing the resulting tail and early terms in the same moment problem.

## The path identities

Set $r=1498/125$. Append the output row $b^T$ to the stage matrix $A$, together with a zero final column, to form $B$. Index the stages from 0 to 16 and the output by 17. SSP feasibility at $r$ means $P=rB(I+rB)^{-1}$ is entrywise nonnegative and substochastic. It is strictly lower triangular. Its potential $S=P+P^2+\cdots+P^{17}=rB$. Start at 17, move from $i$ to $j$ with probability $P_{ij}$ and stop with the remaining probability. Write $K$ for the number of moves, $p_k=\Pr(K=k)$, and $\mathcal F_t$ for the first $t$ attempts. A path with $K=t$ has completed its last move but its terminal stop has not yet been revealed. The four chain order conditions give
$$
\mathbb E\binom Kj=(S^j\mathbf1)_{17}=r^j/j!,\qquad j=1,2,3,4.
$$
This follows by expanding the power sum: the coefficient of $P^k$ is $\binom{k-1}{j-1}$, and $(P^k\mathbf1)_{17}=\Pr(K\ge k)$. Denote expectation of a polynomial of degree at most four by $M(f)$. Newton interpolation gives $M(f)=\sum_{j=0}^4\Delta^jf(0)r^j/j!$.

Write $D_t=\mathbb E\operatorname{Var}(K\mid\mathcal F_t)$. This sequence is nonnegative and nonincreasing by total variance. With $u=S\mathbf1$ the mean remaining moves at a visited stage $i$ is $u_i$. On a stopped path the conditional variance vanishes. Hence $D_t=\mathbb E[\mathbf1_{K\ge t}(K-t)^2]-(P^t u^{\circ2})_{17}$. Summing with weights 1 and $t-1$ and using $b^T c^{\circ2}=1/3$, $b^TAc^{\circ2}=1/12$, $c=A\mathbf1$, gives Titov’s two exact identities
$$
\sum_{t=1}^{17}D_t=r^2/2,\qquad
\sum_{t=1}^{17}(t-1)D_t=r^3/6.
$$
In detail, the first terms sum pathwise to $2\binom K3+\binom K2$ and $2\binom K4+\binom K3$, respectively. The squared-mean terms sum to $(Su^{\circ2})_{17}=r^3/3$ and $(S^2u^{\circ2})_{17}=r^4/12$. [Prior variance proof](https://github.com/DTitovAI/physics-commons-research/blob/74022c4daf10d8f579a2ffae74ee5dd6d84c16f7/pc-90013/proof.md)

## Coupled lower bound on the early variance

Let $F_t$ denote following the full path $17,16,\ldots,17-t$ through its first $t$ moves. Put $X_t=\Pr(F_t,K=10)$, $\tau=47/1000$, and $h=\max(\{0\}\cup\{s\in\{1,2,3\}:X_{s+7}\ge\tau\})$. For $1\le t\le h$, monotonicity of $X_t$ gives $X_{t+7}\ge\tau$. For $h+8\le t\le10$ it gives $X_t<\tau$ by the choice of $h$.

Here are all preliminary bounds. For five nodes $J$ containing $k$ write $L_{J,k}$ for the cardinal quartic equal to 1 at $k$ and zero on the other four. Comparing it with $\mathbf1_{\{k\}}$ at all 18 possible lengths gives the following expectations. [Exact calculations](verify.py)

| Name | Quantity bounded | Five nodes | Bound |
|---|---|---|---|
| $p$ | $p_{17}$ | 0,9,10,16,17 | lower |
| $q$ | $p_{17}$ | 0,1,10,11,17 | upper |
| $b_0$ | $p_{10}$ | 0,9,10,11,17 | lower |
| $b_1$ | $p_{10}$ | 0,1,10,16,17 | upper |
| $s_3$ | $p_3$ | 0,3,10,11,17 | upper |

Let $H(k)=k(17-k)(k-10)(k-9)\ge0$ on these nodes. The prefix interchange from Titov’s proof gives, for $t\le h$,
$$
p_{10}-X_t\le m+q p_3/\tau,\qquad m=\frac{M(H)^2}{88704\,p}.
$$
For completeness a length-ten path outside $F_t$ has skipped $d=1,\ldots,7$ indices after its $t$-th move. For $1\le d\le6$ interchange the suffix with the unique full path at their shared vertex; the full path has made $t+d$ moves there. The product of probabilities, including terminal stops, is unchanged and the two new lengths are $17-d$ and $10+d$. For fixed $t,d$ the pair is recoverable from the two cut positions. Thus the original mass times $p_{17}$ is bounded by $p_{17-d}p_{10+d}$. The six ordered pairs are distinct, $H(17-d)H(10+d)\ge88704$, and summing bounds their contribution by $m$. For $d=7$ instead pair the defective length-ten path with a length-ten path in $F_{t+7}$; the new pair has lengths 3 and 17, giving the last term of the displayed bound.

Let $F(v,x)=49vx/(v+x)$. The contribution to $D_t$ of the one full-prefix atom alone is at least $F(p_{17},X_t)$: retain its masses at 10 and 17 and minimize their summed squared error over the predicted value. Put $x_0=b_0-m-qs_3/\tau$, $x_1=b_1$; the exact arithmetic verifies $0<x_0\le X_t\le x_1$ in the early range. Define
$$
A=\frac{F(p,x_1)-F(p,x_0)}{x_1-x_0},\qquad B'=\frac{F(q,x_0)-F(p,x_0)}{q-p}.
$$
The function $F$ is concave in each argument, increasing in both, and has nonnegative mixed derivative $98vx/(v+x)^3$. Its chord in $x$ at $p$ gives $F(p,x)\ge F(p,x_0)+A(x-x_0)$. Its gain on increasing $p$ to $p_{17}$ is smallest at $x=x_0$ and at least $B'(p_{17}-p)$ there. Consequently each early $D_t$ obeys
$$
D_t\ge L=F(p,x_0)+A(p_{10}-m-qp_3/\tau-x_0)+B'(p_{17}-p).
$$
Crucially $L$ is an affine function of the *same* length masses that enter the tail loss.

## Four quartic majorants and the contradiction

Set $w_t=t-h-4$. In the middle range $h+1$ to $h+7$ these weights range from −3 to 3, so their sum against nonincreasing $D_t$ is nonpositive. The early weights sum to $-d_h=-h(h+7)/2$; the tail weights are positive.

For $h+8\le t\le10$, on surviving paths predict $z_t=15$ at $t=8,9$ and $z_{10}=31/2$ on the full prefix, and predict 10 off it. Use the already observed length for stopped paths. On a length-17 path the squared loss is $(17-z_t)^2$. A surviving length-ten path costs zero off the full prefix and contributes at most $\tau(10-z_t)^2$ to the unconditional loss on it. All other surviving lengths $k$ cost at most $\max\{(k-z_t)^2,(k-10)^2\}$. For $t\ge11$, predict $z_{11}=33/2$ and $z_t=17$ thereafter on surviving paths. This contributes $(k-z_t)^2$ if $k\ge t$. Conditional expectation minimizes mean squared error, so these losses upper-bound the corresponding $D_t$.

Let $T_h(k)$ be the sum of these knotwise squared losses with positive weights $w_t$, assigning zero to $k=10$ in the split prediction, and zero to all $k<t$. Put the separated penalty $e_h=\tau\sum_{t=h+8}^{10}w_t(10-z_t)^2$. Replace each $p_j$ in $L$ by $\mathbf1_{k=j}$ to define its knotwise affine payoff $L(k)$. With $G_h(k)=T_h(k)+e_h-d_h L(k)$ the identities and estimates imply
$$
r^3/6-(h+3)r^2/2=\sum_t w_tD_t\le\mathbb E G_h(K).
$$
Interpolate $G_h$ at $J=(0,9,10,11,17)$ by the quartic $Q_h(k)=\sum_{j\in J}G_h(j)L_{J,j}(k)$. For every $h=0,1,2,3$ the exact node check finds $Q_h(k)\ge G_h(k)$ for every integer $0\le k\le17$. The gaps between the left side above and $M(Q_h)$, rounded **down** to six decimal places, are respectively **10.061210, 2.165032, 0.092875, 0.012027**. Each is positive. This exhausts $h$ and excludes feasibility at $r$.

For $R>r$, feasibility at $R$ implies feasibility at $r$ by $P_r=(r/R)P_R[I-(1-r/R)P_R]^{-1}$; its finite geometric expansion is nonnegative and substochastic. Finally the strictly lower triangular substochastic matrices form a compact set. A sequence of feasible radii tending to $r$ from below has a convergent subsequence of transition matrices, and $B=(P+\cdots+P^{17})/r$ is continuous at the positive limiting radius. The exact order conditions are closed. Thus equality of the supremum to $r$ is also impossible. The lower bound 11.256873 is Walter Lehn’s separate certificate. The exact optimum and a better tableau remain open here.
