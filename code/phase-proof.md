# A certificate for the five code lengths

## Input and scope

Wegener and Jorswieck (2026, §VII-B, Table I) report error probabilities
$0.22,0.07,0.016,0.004,0.001$ for code lengths $325,350,375,400,425$.
Their source is a simulation of 200-bit transmissions over a binary
symmetric channel with crossover probability 0.05, using a 5G low-density
parity-check code and 20 decoder iterations. We take all five rows of their
ordinary-age table into the exponential problem, including 325 even when
its repetition is unstable. Their exponential Table II omits 325.

The analysis takes the specified probabilities and the independent loss model
as inputs. We have no raw counts or replication of the physical-layer experiment.
The sensitivity analysis lets each probability vary independently within half
a unit in the last printed decimal. This rectangular set is a deterministic
stress test. It carries no probability or confidence level.

From the directory containing the code and data folders, run both commands
with Python 3.11 or later. They use only the standard library.

```sh
python3 code/phase.py
python3 code/rounding.py
```

The first command verifies the printed inputs and writes `data/phase.csv`.
The second imports the polynomial utilities from the first, checks the whole
sensitivity region and writes `data/rounding.csv`. Rational brackets in $z$
are the certificates. Decimal conversions to $\alpha$ are for display.

## The scaled problem

Write $z=\exp(25\alpha)>1$, index lengths by $k=13,\ldots,17$ and set
$n_k=25k$, $a_k=z^k-1$, $b_k=\epsilon_k z^k$. The boundary state is
$x=\mathbb E[\exp(\alpha\Delta)-1]$. For a symbol $k$, the update is
$x'=a_k+b_k x$ and the scaled cost is $a_k(1+x)$. Divide total scaled
cost by total duration to get $J$, which is $\alpha$ times the time-average
exponential penalty. When $b_k<1$, put
$m_k=a_k/(1-b_k)$ and $J_k=a_k(1+m_k)/n_k$.

We use two results from the main proof. The infimum equals the infimum over
stable periodic schedules. In a pair with $j$ stable, repeating $j$ is
optimal precisely when the residual of inserting $i$ satisfies

$$
R_{i\mid j}=a_i(1+2m_j)-(1-b_i)m_j^2-(i/j)a_j(1+m_j)\geq0.
$$

These results allow a phase certificate without approximating an infinite
schedule by a grid of frequencies.

## Replacing a mode in all periodic schedules

For a menu with a stable mode, let $L$ be the minimum stable $m_k$. Let
$U$ be the maximum $m_k$ if every mode is stable, and $+\infty$ otherwise.
Every map $x\mapsto a_k+b_kx$ preserves $[L,U]$. In a stable periodic word
the product of multipliers is less than one. The unique periodic solution is
in this interval, by iterating the period from $L$. The same argument
applies to the reverse recursion $y_t=a_{k_t}+b_{k_t}y_{t+1}$.

To delete $i$ in favour of $j$, let $\lambda$ be the infimum over stable
periodic words of the retained menu. Interpolate a single position from
$i$ to $j$ by replacing each of $a,b,n$ at that position by its linear
interpolant. This is a calculation of two endpoint costs. The intermediate
coefficients need no physical implementation. For every shorter-mode
deletion the multiplier decreases. For every longer-mode deletion all
remaining multipliers are less than one. In either case the period stays
stable. Its forward and reverse fixed points stay in $[L,U]$, by invariance
of this interval under the interpolated map.

Let $F$ be total scaled cost minus $\lambda$ times total duration over the
period. Differentiate along the interpolant. Substituting
$a_{k_t}=y_t-b_{k_t}y_{t+1}$ into the terms $\sum_t a_{k_t}\dot x_t$
and shifting cyclically leaves
$\sum_t y_{t+1}(\dot x_{t+1}-b_{k_t}\dot x_t)$, with only the varied
position contributing. Thus $-\dot F$ at the varied position $t$ is

$$
H=(a_i-a_j)(1+x+y)+(b_i-b_j)xy-\lambda(n_i-n_j),
\qquad x=x_t,\quad y=y_{t+1}.
$$

When $H\ge0$ throughout the rectangle, replacing the symbol cannot
increase $F$. Replace all deleted symbols one at a time. The final word has
$F\ge0$ by the choice of $\lambda$, so the original one has $F\ge0$ too.
The retained and original infima therefore agree. We may delete multiple
symbols in the same argument when $j$ remains and the bounds hold for the
same $\lambda$.

### Shorter-mode tests

Suppose the current menu consists of $i,\ldots,17$ and $j=i+1$. Since
$L\ge a_i$ and $L$ is a fixed point of some map,

$$
L\ge \ell=\min_{t\ge i}(a_t+b_t a_i),\qquad
\lambda\ge \frac{a_i(1+\ell)}{25i}.
$$

The latter uses the increase of $(e^{\alpha n}-1)/n$ in $n$.
Write $u=a_i-a_j$ and $v=b_i-b_j$. Check $v>0$ and, for every
candidate $w=a_t+b_t a_i$, check

$$
u+vw>0,\qquad u(1+2w)+vw^2+a_i(1+w)/i>0.
$$

At $w=\ell$ these tests ensure that $H$ increases in each coordinate on
$[\ell,\infty)^2$ and is positive at its lower corner. In the sensitivity
test use the smallest possible $v$ and the smallest possible $b_t$ for each
candidate, even when those extremes cannot occur together. These choices
give valid lower bounds on $v,\ell$ and $\lambda$. The two tests at the
smallest lower candidate suffice by the same monotonicity argument.

### Longer-mode tests

The menu now begins with $j-1$, and all multipliers are below one.
Delete every $i>j$ in favour of $j$. Since $\lambda\le J_j$, substitute
$J_j$ in $H$ for a lower bound. The expression is affine in each of $x,y$
when the other is held fixed. It suffices to test the corners of $[L,U]^2$.
The script tests every pair of fixed points, which includes all those
corners. In the sensitivity calculation use the smallest possible
$b_i-b_j$, the largest possible $J_j$ and all pairs of fixed points at the
endpoints of the error intervals. These contain the corners of the enlarged
rectangle for all the codebooks.

## Exact arithmetic

For a polynomial $P$ of degree $d$ on a rational interval $[l,r]$, let
$D$ clear the denominators of $l,r$. The code computes the coefficients of

$$
D^d(1+t)^d P\left(\frac{l+rt}{1+t}\right).
$$

Positive $t$ covers the open interval. Coefficients of a single nonzero
sign certify that sign inside. Endpoints are checked separately, allowing
zero at $z=1$ since $\alpha>0$. One sign change and opposite signs at
rational bracketing points certify exactly one root by Descartes' rule
and continuity. Bisection uses exact integer signs.

For the printed table, `phase.py` removes successive shortest modes
$13,14,15,16$ on $z\ge1,1.10,1.26,1.40$ respectively, up to $1.51$.
Within the first two intervals it then removes modes above $15,16$
respectively. The first three intervals therefore retain the stable pairs
$14/15,15/16,16/17$. Each pair admits two ordered endpoint roots. Between
them both residuals are negative. At either root the corresponding constant
is optimal. Above the last interval only 425 remains until its own
stability boundary $z=1000^{1/17}$. At and above this point every
multiplier is at least one, so every state sequence diverges at least
linearly in block count. These conclusions use 81 positive-polynomial
checks and seven root isolations.

## Uniform sensitivity

The closed intervals for $\epsilon_k$, indexed in increasing order of
duration, are

$$
[.215,.225],\quad [.065,.075],\quad [.0155,.0165],\quad
[.0035,.0045],\quad [.0005,.0015].
$$

For this region, `rounding.py` uses the intervals delimited by
$1,1.11,1.27,1.40,1.57$. It deletes shortest modes $13,14,15$ at the first
three left endpoints, with the same longer-mode deletions as above. It
retains $16/17$ on the last interval as well. Once $z\ge1.40$ it checks
$R_{16\mid17}>0$ whenever 17 is stable. This is valid even when 16 is
unstable. The ordering of all adjacent multipliers up to $1.57$ and the
divergence of every mode by $1.57$ are checked over the whole box.

For each pair define $P=M j D_j^2 R_{i\mid j}$, where
$M=2000$, $D_j=M(1-b_j)$. This is a polynomial of degree at most one in
$\epsilon_i$ and two in $\epsilon_j$. The Bernstein representation on
the two error intervals is a convex combination of six control polynomials.
At each endpoint of $\epsilon_i$, write $P_0,P_{1/2},P_1$ for its values
at the lower endpoint, midpoint and upper endpoint of $\epsilon_j$. Twice
the three control polynomials at that $\epsilon_i$ are

$$
2P_0,\quad 4P_{1/2}-P_0-P_1,\quad 2P_1.
$$

For each control the code checks opposite endpoint signs of
$P/[z^{25}(z-1)^2]$, using the second derivative at $z=1$ after
verifying a double zero. It also checks that

$$
z(z-1)P'-(27z-25)P
$$

has the sign of $j-i$ throughout the interval. This is the sign test
for the derivative of the normalised polynomial. The same strict
monotonicity and endpoint signs hold for every convex combination,
so each residual has exactly one crossing. Both modes are stable in
each crossing interval.

The onset precedes the exit for every fixed table. Indeed, for two stable
modes,
$R_{i\mid j}=n_i(J_i-J_j)-(1-b_i)(m_i-m_j)^2$.
At a zero of one residual the other is strictly negative unless the
fixed points and costs coincide. Coincidence would require
$a_i/i=a_j/j$ for unequal lengths, impossible for $z>1$.

To locate the extreme crossings, first hold $z$ fixed. A residual is
strictly increasing in $\epsilon_i$. Its derivative with respect to $m_j$
at a root is

$$
2\left[(i/j)a_j-a_i\right](1+m_j)/m_j-(i/j)a_j.
$$

This follows by writing the residual as
$(a_i-(i/j)a_j)(1+m_j)+m_j[a_i-(1-b_i)m_j]$.
For $i>j$ this derivative is negative. For $i<j$ the code checks
$i a_j^2>2z^j(i a_j-j a_i)$, which suffices since $m_j\ge a_j$.
As $m_j$ increases in $\epsilon_j$, the residual decreases with
$\epsilon_j$ at the root. Combining these signs with the strict crossing
direction gives the same rule for both boundaries. Each moves to smaller
$z$ as the shorter mode becomes less reliable and to larger $z$ as the
longer mode becomes less reliable. Thus the two opposing corners give
the exact extrema. The script checks 183 polynomial signs and brackets
all 14 extreme roots.

For each pair the earliest possible exit precedes the latest possible
onset. Every table needs a mixed schedule in three separate intervals,
but none of the three intervals contains a common penalty parameter
that requires mixing for all tables. Printed precision alone cannot
certify at which particular parameter a deployment would need a mixture.

## Sharp maximum benefit of scheduling on the printed table

Run `python3 code/gain.py` for this additional certificate. Its output
`data/gain.csv` encloses the maximum percentage reduction relative to
the best constant in each mixed interval, over the full range of finite
penalties. The calculation here uses the nominal printed rates only.

Consider one of the remaining stable pairs $i,j=i+1$. Put $u=1-b_i$,
$v=1-b_j$, $w=1-b_i b_j$. In a periodic word with $p>0$ copies of $i$
and $q$ of $j$, write $s=q/p$ and let $r_t$ be the periodic solution of

$$
r_{t+1}=u+b_i r_t\ \text{on }i,\qquad r_{t+1}=b_j r_t\ \text{on }j.
$$

Then $x_t=m_j+(m_i-m_j)r_t$. The scaled cost on a symbol $k$ is exactly
$n_k J_k + m_k(x_t-x_{t+1})$. Summation around the cycle gives total cost

$$
p n_i J_i+q n_j J_j-(m_i-m_j)^2 F,\qquad
F=\sum_{t:k_t=i}u(1-r_t).
$$

Write $B(t)$ for the continuous, piecewise linear interpolation of
$b_j^k$ at nonnegative integers $k$. For each occurrence of $i$, expand
$r_t$ as a sum over previous occurrences of $i$. The contribution of
the $h$th preceding one is $u b_i^{h-1} b_j^k$ where $k$ counts intervening
$j$ symbols. For this fixed $h$ the mean of those counts is $hs$ since
each inter-occurrence gap is counted $h$ times. Convexity of $B$ gives

$$
F/p\le H(s)=u-u^2\sum_{h\ge1} b_i^{h-1} B(hs).
$$

Equality holds at $s=1$ for alternation. The function $H$ is concave.
Geometric summation and differentiation from either side give

$$
H(1)=uv/w,\qquad H'_-(1)=u^2v/w^2,\qquad H'_+(1)=b_j u^2v/w^2.
$$

The derivatives are justified by the summable majorant
$u^2 v h b_i^{h-1}$. For $q\le p$ use the supporting line of slope
$H'_-(1)$, and for $q\ge p$ use that of slope $H'_+(1)$. Equivalently,

$$
F\le
\begin{cases}
qH(1)+(p-q)b_i u v^2/w^2 & q\le p,\\
pH(1)+(q-p)b_j v u^2/w^2 & q\ge p.
\end{cases}
$$

Consequently the optimal scaled cost per time is at least the minimum of
the alternating cost $J_{ij}$ and the two auxiliary costs

$$
T_i=J_i-\frac{(m_i-m_j)^2 b_i u v^2}{n_i w^2},\qquad
T_j=J_j-\frac{(m_i-m_j)^2 b_j v u^2}{n_j w^2}.
$$

Indeed the bound on each side is a duration-weighted average of
$J_{ij}$ and one auxiliary cost. A word using $j$ alone also satisfies
the bound. Periodic approximation extends it to all schedules.

For transparency, the alternating cost is

$$
J_{ij}=\frac{(a_i+a_j)w+2a_i a_j+b_j a_i^2+b_i a_j^2}
{w(n_i+n_j)}.
$$

For each pair `gain.py` first isolates the unique root of $J_i-J_j$
between the onset and exit. It checks that $J_{ij}/J_i$ strictly decreases
up to this crossing and $J_{ij}/J_j$ strictly increases thereafter.
Specifically it applies the polynomial sign test to the derivative
numerator on each interval, extending the endpoints outwards to their
rational brackets. The script also checks throughout the corresponding
intervals that both $T_i$ and $T_j$ strictly exceed
$(1-M)\min(J_i,J_j)$, with the respective values
$M=0.00130,0.00980,0.02107$. Each $M$ lies strictly below the actual
fractional improvement from alternation at the crossing. To check that
strict gap, the script expands the numerator and denominator of the
alternating ratio at the lower rational end of the crossing bracket and
bounds each term by its signed range over the bracket.

The best constant from all five lengths costs at most $\min(J_i,J_j)$,
so using the pair as comparator gives an upper bound on any percentage
improvement relative to all five. At the crossing the script checks that
no other constant is cheaper. The supporting-line bounds then prove that
alternation attains the greatest possible relative improvement exactly
at that crossing. Outside the mixed intervals the improvement is zero.
The overall maximum lies between **2.107952476358% and 2.107952476359%**
and is attained by alternating 400 and 425. This is a bound on the model
criterion for these five specified probabilities. The number of decimal
places measures numerical enclosure of the model solution alone.

## Reference

Wegener, M., & Jorswieck, E. A. (2026, August 3). *Open-loop transmission
with discrete blocklengths: Characterization of AoI-optimal schedules*
[Preprint]. arXiv. https://arxiv.org/abs/2608.02231

## Addendum on sampling uncertainty

Run `python3 code/sampling.py` separately from the rounding script. We assume a fixed set of five lengths and fixed-size binomial sampling with nearest rounding. Each marginal interval contains the 99% Clopper–Pearson interval for **every** count compatible with the rounded proportion. For the upper tail starting at k the next-mass ratio is (N−k)p/[(k+1)(1−p)]. For the lower tail it is k(1−p)/[(N−k+1)p]. Each decreases outwards. At the stated probability endpoints the mass at k divided by one minus the corresponding ratio is strictly below 1/200 by integer comparison. Inversion and Bonferroni give at least 95% simultaneous coverage, without requiring independence across the five sets of trials.

The new probability numerators with denominator 200000 are [42520,45492], [12710,15312], [2956,3452], [632,982], [74,350]. We split the third interval at 3204 and the fourth at 720, 806 and 898. The resulting eight closed rectangles cover the entire box. Every endpoint numerator is even, so the midpoint in the Bernstein calculation is exact. Each rectangle uses the earlier robust deletion tests and the same control-polynomial argument. In order of increasing fourth interval, use the last pair's right endpoints 1.42, 1.41, 1.40 and 1.39 in Z. Its left endpoint is 1.269 for the upper half of the third interval and 1.270, 1.270, 1.280, 1.280 for the lower half. The first cut is 1.12. Test the last constant through 1.61. For the residual of 16 inserted into 17 use power 26 instead of 25 in the normaliser. Its derivative test is then z(z−1)P′−(28z−26)P. This changes no roots.

This proves three windows for every table and gives the simultaneous ranges in data/sampling.csv. The numerical maximum of 2.1079525% from the preceding section applies **only to the printed rates**. The broader box need not have that maximum. For a fixed policy the objective is monotone in every failure probability, so minimising at all five upper endpoints solves the minimax cost problem. At Z=1.358 the stable anchor 425 passes the common-sign residual test with all five modes. Using another box or minimising regret may give a different answer.
