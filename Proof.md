# The proximal Popov method

**Weak convergence for the sharp stepsize range $`0<\beta L<1/\sqrt3`$**

We prove weak convergence of both sequences and square summability of their displacements in a real Hilbert space. The argument uses the supporting planes supplied by the two proximal calls and the geometry of chords on the graph of the field. Its one computer-assisted ingredient is a comparison of two quadratic forms. The appendix gives the certificate and its exact integer verification.

**Background.** Popov introduced the method for saddle points [1]. In the projected past extragradient method of Gorbunov, Taylor and Gidel [2], the predictor uses the preceding field value and the corrector uses the new one. Taking $g$ to be the indicator of a nonempty closed convex set gives those two projection updates, with a difference in initialization. Their predictor at index zero is set equal to the starting point. Here we compute it from an arbitrary previous query. Their analysis allows the field to be defined on the constraint set. We use a field on all of $H$ because the proof evaluates it at auxiliary points that can lie outside the domain of $g$.

## 1. Theorem and geometry of the endpoint

Let $H$ be a real Hilbert space. Suppose that $g:H\to(-\infty,+\infty]$ is proper, lower semicontinuous and convex, and that $F:H\to H$ is monotone and $L$-Lipschitz, with $`L>0`$. Assume that the inclusion

```math
                 0\in\partial g(z)+F(z)
```

has a solution. We use $`\mathrm{prox}_{\beta g}(a)`$ for the unique minimizer of $`\beta g(w)+\Vert w-a\Vert^2/2`$.

**Theorem.** Choose arbitrary $`x_0,y_{-1}\in H`$. For $k\ge0$ let

```math
\begin{aligned}
y_k     &=\mathrm{prox}_{\beta g}\bigl(x_k-\beta F(y_{k-1})\bigr),\\
x_{k+1} &=\mathrm{prox}_{\beta g}\bigl(x_k-\beta F(y_k)\bigr).
\end{aligned} \tag{1}
```

If $`0<\beta L<1/\sqrt3`$, both sequences are bounded and converge weakly to the same solution. Moreover,

```math
 \sum_{k=0}^{\infty}\left(
 \Vert y_k-y_{k-1}\Vert^2+\Vert x_k-y_k\Vert^2+\Vert x_{k+1}-x_k\Vert^2
 \right)<\infty .
```

The endpoint cannot be included, even in the plane with $g=0$.

**Why a hexagon occurs.** Identify the plane with $\mathbb C$ using its real inner product. Take $F(w)=-\mathrm i Lw$, a clockwise quarter turn followed by scaling. At $\beta L=1/\sqrt3$ put $q=(1+\mathrm i\sqrt3)/2$ and set

```math
 x_k=q^k,\qquad y_k=(2-\bar q)x_k .
```

These formulas prescribe $`x_0=1`$ and $`y_{-1}=(2-\bar q)\bar q`$. Indeed, $`\beta F(y_k)=(1-q)x_k`$, so the corrector gives $`x_{k+1}=q x_k`$ and the predictor gives $`y_k=2x_k-x_{k-1}`$. The correctors traverse a regular unit hexagon. The predictors traverse another, rotated by $30^\circ$ and enlarged by $\sqrt3$.

![The two regular hexagons at the endpoint. Both arrows start at the same corrector.](figures/hexagons.svg)

On this motion the step from $`x_k`$ to $`x_{k+1}`$ is perpendicular to the radius through $`y_k`$. Every field chord attains equality in both monotonicity and the critical Lipschitz bound. This suggests looking for a lower bound proportional to $1-3\beta^2L^2$.

## 2. What the proximal steps give

Absorb the stepsize into $h=\beta g$ and $f=\beta F$, and put $t=\beta L$. Both calls in (1) start at $`x_k`$. They supply supporting slopes at two different points,

```math
\begin{aligned}
 p_k &= x_k-y_k-f(y_{k-1}) \in \partial h(y_k),\\
 n_k &= x_k-x_{k+1}-f(y_k) \in \partial h(x_{k+1}).
\end{aligned}
```

The gap from a supporting plane of slope $p$ at $a$ to the graph at $b$ is

```math
 G(a,p;b)=h(b)-h(a)-\langle p,b-a\rangle.
```

It is nonnegative when $p\in\partial h(a)$. We will also use the formula for proposed slopes, in which case it can have either sign.

**Distance and work.** For a solution $z$ put $`D_k(z)=\Vert x_k-z\Vert^2/2`$. Separate the part of the distance decrease that is independent of $z$ by defining

```math
 W_k=\tfrac12\Vert x_{k+1}-x_k\Vert^2+
 \langle f(y_k),x_{k+1}-y_k\rangle+h(x_{k+1})-h(y_k).
```

Expanding the squared distance and inserting $`n_k`$ gives

```math
\begin{aligned}
 D_k(z)-D_{k+1}(z)-W_k
     &=G(x_{k+1},n_k;z)+s_k(z),\\
 s_k(z)&=h(y_k)-h(z)+\langle f(y_k),y_k-z\rangle\ge0.
\end{aligned} \tag{2}
```

Indeed $`s_k(z)`$ is the sum of $`G(z,-f(z);y_k)`$ and the monotonicity product between $`y_k`$ and $z$.

At the predictor, put $`\delta_k=f(y_k)-f(y_{k-1})`$. Completing the square gives

```math
\begin{aligned}
 W_k={}&G(y_k,p_k;x_{k+1})+\tfrac12\Vert x_k-y_k\Vert^2\\
       &+\tfrac12\Vert x_{k+1}-y_k+\delta_k\Vert^2-\tfrac12\Vert\delta_k\Vert^2 .
\end{aligned} \tag{3}
```

Thus the only possible loss in this estimate comes from the change in the field answer. Nonexpansiveness of the proximal map, applied to the two inputs at the same step, gives

```math
 \Vert x_{k+1}-y_k\Vert\le\Vert\delta_k\Vert\le t\Vert y_k-y_{k-1}\Vert. \tag{4}
```

Equations (2)–(4) reduce the problem to square summability of the predictor steps. The difficulty is that (3) alone allows a loss at every step. Convexity lets us test each supporting plane against *all* the other points, including points reached several steps later. We use that freedom in one comparison summed over a list.

## 3. The comparison on a finite list

Use a list indexed modulo an arbitrary positive integer $p$. This convention lets us shift a sum without end terms. No periodicity of the trajectory in (1) is assumed.

Choose arbitrary $`x_k,y_k`$ on the list, with $`y_k,x_{k+1}\in\mathrm{dom}h`$. Write $`v_k=f(y_k)`$. Compute $`p_k,n_k,W_k`$ by the formulas above using the cyclic predecessors. The computed slopes need not be subgradients. Label the two outputs and their proposed slopes by

```math
 (Z_k^0,P_k^0)=(y_k,p_k),\qquad (Z_k^1,P_k^1)=(x_{k+1},n_k).
```

A comparison from label $a$ to label $b$ at displacement $j$ tests the plane at $`Z_k^a`$ against $`Z_{k+j}^b`$.

**Cyclic comparison.** There are fixed nonnegative weights $`w_{abj}`$, zero for $`|j|>20`$, such that

```math
 \sum_{a,b,j}(b-a)w_{abj}=1 \tag{5}
```

and

```math
\begin{aligned}
 \mathcal A
 &:=\sum_k W_k-
   \sum_{k,a,b,j}w_{abj}\,G(Z_k^a,P_k^a;Z_{k+j}^b)\\
 &\ge \tfrac38(1-3t^2)\sum_k\Vert y_k-y_{k-1}\Vert^2 .
\end{aligned} \tag{6}
```

The weights work for every length, dimension and field with $t\le 1/\sqrt3$.

**Why impose (5)?** Summing the height differences in any row gives $`(b-a)\sum_k(h(x_{k+1})-h(y_k))`$. Thus (5) cancels the heights exactly. What remains is the quadratic form

```math
\begin{aligned}
 \mathcal A={}&\sum_k\left(\tfrac12\Vert x_{k+1}-x_k\Vert^2+
                  \langle v_k,x_{k+1}-y_k\rangle\right)\\
 &-\sum_{k,a,b,j}w_{abj}
       \langle P_k^a,Z_k^a-Z_{k+j}^b\rangle .
\end{aligned} \tag{7}
```

The expression in (7) makes sense even for independently chosen $x,y,v$. The role of convexity is to ensure that on genuine steps the gaps subtracted in (6) have the right sign.

### 3.1. Chords and auxiliary points

For a chord with input difference $d$ and answer difference $b$, the two useful inequalities are

```math
 \Vert d\Vert^2-3\Vert b\Vert^2\ge(1-3t^2)\Vert d\Vert^2,
 \qquad 2\langle d,b\rangle\ge0. \tag{8}
```

These hold when the answers come from $f$. The first measures how far the chord is from attaining the critical Lipschitz bound. The second measures the component of the answer difference along the chord.

Many chords can meet at one point. All of them must use the **same** answer there. To retain this information, join the predictors and some auxiliary points by a finite graph. Give each vertex a position and a proposed answer. At predictor vertices these pairs are fixed as $`(y_k,v_k)`$. At auxiliary vertices both entries are free.

For each edge $e$ write $`d_e,b_e`$ for the differences of positions and proposed answers across it, with the same orientation. Give it nonnegative weights $`\alpha_e,\gamma_e`$, at least one positive. Sum

```math
 \mathcal S=\sum_e\left[
 \alpha_e(\Vert d_e\Vert^2-3\Vert b_e\Vert^2)+2\gamma_e\langle d_e,b_e\rangle
 \right].
```

Choose the auxiliary entries so that the first variation of $\mathcal S$ in every free variable vanishes. At each free vertex the equations are

```math
 \sum_{e}(\alpha_e d_e+\gamma_e b_e)=0,\qquad
 \sum_{e}(\gamma_e d_e-3\alpha_e b_e)=0, \tag{9}
```

where incident differences point from the neighbor to that vertex.

There is a unique such choice if every vertex is connected to a predictor. Set all prescribed pairs to zero in the homogeneous system. Pair the first equation with the position and the second with the negative of the answer. Sum over vertices. The mixed terms cancel, leaving

```math
                 \sum_e\alpha_e(\Vert d_e\Vert^2+3\Vert b_e\Vert^2)=0 .
```

All differences on edges with $`\alpha_e>0`$ vanish. The remaining equations are the ordinary weighted averaging equations for each entry with weights $`\gamma_e`$. Pairing each with its own entry forces the remaining differences to vanish. Connectivity proves uniqueness. The system is a finite square scalar matrix acting on vectors in $H$, so scalar invertibility gives existence in any Hilbert space.

Write $\Phi(y,v)$ for the stationary value. It is quadratic since (9) is linear.

**Why stationarity helps.** Keep the stationary positions and replace every proposed auxiliary answer by the actual field value there. This uses the assumption that $F$ is defined everywhere. If the changes are $\eta$ and the predictors already have their true answers, the change in $\mathcal S$ is exactly

```math
                  -3\sum_e\alpha_e\Vert\Delta_e\eta\Vert^2\le0,
```

where $`\Delta_e\eta`$ is the difference across the edge. The linear term vanishes by (9). Now (8) applies simultaneously on all edges. In particular,

```math
             \Phi(y,f(y))\ge(1-3t^2)\sum_e\alpha_e\Vert d_e\Vert^2 . \tag{10}
```

### 3.2. The one certified comparison

The appendix supplies weights satisfying (5) and a graph as above for which

```math
              \boxed{\mathcal A(x,y,v)\ge\Phi(y,v)} \tag{11}
```

on **arbitrary** cyclic lists $x,y,v$. This is the computer-assisted inequality. Its proof is independent of the field and the convex function. The weights and graph were found by search. The appendix specifies them exactly and verifies them without any search or numerical tolerance.

Here is the feature of the graph needed to extract a strict bound from (10). For each $k$ a path of edges with positive $`\alpha_e`$ joins $`y_k`$ to $`y_{k+1}`$. The first two edges have weights at least $6/5$ and $2$. The second part offers a direct edge of weight at least $1/6$ and a detour with weights at least $11/10$ and $7/5$. These edges are counted separately for each $k$.

![Five edges joining successive predictors. Fractions give lower bounds on weights. Open circles carry the auxiliary labels from the appendix.](figures/paths.svg)

Two successive edges of weights $a,b$ control their total chord with weight $ab/(a+b)$, by completing the square at the common point. Parallel weights add. Each part therefore controls its chord with weight at least $3/4$, and the two parts together give $3/8$. Summing over $k$ proves

```math
              \sum_e\alpha_e\Vert d_e\Vert^2\ge
              \tfrac38\sum_k\Vert y_k-y_{k-1}\Vert^2 .
```

Equations (10) and (11) yield (6).

## 4. Returning to the actual iteration

Fix a solution $z$ and put $`c=3(1-3t^2)/8>0`$. Closing an arbitrary trajectory into a cycle could introduce a large final error. We first close a run that stays at $z$ after finitely many steps, then approximate every finite prefix of the original run by such runs.

### 4.1. If the iteration reaches the solution and stays there

First suppose $`x_k=y_k=z`$ for every $k\ge K$. Form a cyclic list of the output pairs $`(y_k,x_{k+1})`$ for $`0\le k<K+21`$. The last 21 pairs are copies of $(z,z)$, enough to accommodate every displacement in the support rows. Thus the predecessor used at the first step of the comparison is the solution. The original initial data still determine the actual first outputs.

Only the two computed slopes at step zero can differ from genuine supporting slopes. Their changes, cyclic minus actual, are

```math
 -\bigl(x_0-z-f(y_{-1})+f(z)\bigr),\qquad -(x_0-z).
```

For $a=0,1$ define the two finite sums of chords

```math
 C_a=\sum_{b,j}w_{abj}(Z_0^a-Z_j^b),
```

taking $`Z_j^b=z`$ for $`j<0`$. These sums make sense for any run and use only a fixed initial segment. Define

```math
 B=\langle x_0-z-f(y_{-1})+f(z),C_0\rangle+
   \langle x_0-z,x_1-z+C_1\rangle .
```

The cyclic value of $`W_0`$ differs from the true one by

```math
 \tfrac12\Vert x_1-z\Vert^2-\tfrac12\Vert x_1-x_0\Vert^2
       =\langle x_0-z,x_1-z\rangle-D_0(z).
```

The two slope changes contribute the two chord pairings in $B$ to (6). All gaps computed with the true slopes are nonnegative, including those crossing the cut. Consequently

```math
 \mathcal A\le\sum_{k\ge0} W_k+B-D_0(z)
              \le B-\sum_{k\ge0}s_k(z),
```

where the second inequality telescopes (2). The first cyclic predictor difference is $`y_0-z`$. We obtain

```math
 c\left(\Vert y_0-z\Vert^2+\sum_{k\ge1}\Vert y_k-y_{k-1}\Vert^2\right)
       +\sum_{k\ge0}s_k(z)\le B . \tag{12}
```

The entire cost of closing the list is thus a quantity determined near the start. Neither $`h(x_0)`$ nor $`h(y_{-1})`$ occurs.

### 4.2. Making the solution reachable

We now remove the stopping assumption. For $`\epsilon>0`$ replace $h$ in both proximal calls by

```math
                 h_\epsilon(w)=h(w)+\epsilon\Vert w-z\Vert.
```

This adds a ball of radius $\epsilon$ to the subdifferential at $z$. Since $-f(z)\in\partial h(z)$, the new proximal map sends the whole closed ball of radius $\epsilon$ about $z-f(z)$ to $z$. Thus whenever

```math
          \Vert x_k-z\Vert+t\Vert y_{k-1}-z\Vert<\epsilon, \tag{13}
```

both outputs equal $z$ and all subsequent outputs stay there.

Every finite prefix depends continuously on $\epsilon\ge0$. Indeed, for $`u=\mathrm{prox}_{h_\epsilon}(a)`$ the subgradient sum rule gives
$a-u=p+\epsilon q$, with $p\in\partial h(u)$ and $`q\in\partial\Vert\cdot-z\Vert(u)`$, $`\Vert q\Vert\le1`$. The norm term is continuous everywhere. Thus
$`u=\mathrm{prox}_{h_\eta}(a+(\eta-\epsilon)q)`$, and nonexpansiveness gives

```math
 \Vert\mathrm{prox}_{h_\epsilon}(a)-\mathrm{prox}_{h_\eta}(b)\Vert
 \le\Vert a-b\Vert+|\epsilon-\eta|.
```

In particular the initial quantity $`B_\epsilon`$ varies continuously.

Consider the set of positive $\epsilon$ for which the run stops at $z$ in finite time. By (13) it contains all sufficiently large parameters. It is open because any stopped run eventually satisfies (13) strictly.

It is also closed relative to $(0,\infty)$. Suppose stopping parameters approach $`\epsilon>0`$. At each such parameter $\eta$, the term $`s_k(z)`$ in (12) for the perturbed problem is at least $`\eta\Vert y_k^\eta-z\Vert`$ by (2) for the original penalty. Thus, for every fixed $N$,

```math
 \eta\sum_{k=0}^N\Vert y_k^\eta-z\Vert\le B_\eta .
```

Pass to the limit and then let $N$ increase. It follows that $`y_k^\epsilon\to z`$, and (4) gives $`x_k^\epsilon\to z`$. The run therefore enters (13) and stops. Connectedness proves finite stopping for every positive parameter.

Finally discard the nonnegative $`s_k`$ terms in (12), restrict the remaining sum to a finite prefix and let $\epsilon\downarrow0$. Taking the supremum over prefixes yields

```math
 c\left(\Vert y_0-z\Vert^2+\sum_{k\ge1}\Vert y_k-y_{k-1}\Vert^2\right)\le B . \tag{14}
```

This proves the desired summability. The actual first difference $`y_0-y_{-1}`$ contributes just one finite term.

## 5. Boundedness and weak convergence

We have $`\sum_k\Vert\delta_k\Vert^2<\infty`$. For every solution $z$, (2) and (3) show that

```math
 D_k(z)+\tfrac12\sum_{j\ge k}\Vert\delta_j\Vert^2
```

decreases by at least $`\Vert x_k-y_k\Vert^2/2`$ at each step. Hence $`D_k(z)`$ has a limit, $`(x_k)`$ is bounded, and $`\sum_k\Vert x_k-y_k\Vert^2<\infty`$. This also bounds $`(y_k)`$. Equation (4) and the triangle inequality give $`\sum_k\Vert x_{k+1}-x_k\Vert^2<\infty`$.

The predictor residual satisfies

```math
 p_k+f(y_k)=x_k-y_k+\delta_k\longrightarrow0
 \quad\text{in norm}.
```

Suppose a subsequence of $`y_k`$ converges weakly to $v$. Set $`w=\mathrm{prox}_h(v-f(v))`$. By monotonicity of $\partial h$ and $f$,

```math
 \langle y_k-w,\ p_k+f(y_k)-(v-w-f(v)+f(w))\rangle\ge0 .
```

Pass to the limit along this subsequence, using boundedness and strong convergence of the residual. We obtain

```math
 (1-t)\Vert v-w\Vert^2\le
 \Vert v-w\Vert^2-\langle v-w,f(v)-f(w)\rangle\le0 .
```

Thus $v=w$ solves the inclusion. No weak continuity of $F$ has been used.

Since $`x_k-y_k\to0`$, both sequences have the same weak cluster points. For two such points $`v_1,v_2`$, the difference
$`\Vert x_k-v_1\Vert^2-\Vert x_k-v_2\Vert^2`$ has a limit and is affine in $`x_k`$. Evaluating along the two subsequences gives the opposite values $`\pm\Vert v_1-v_2\Vert^2`$. Thus $`v_1=v_2`$. Every subsequence of a bounded sequence in a Hilbert space has a weakly convergent subsequence. Uniqueness now gives weak convergence of both full sequences. $\square$

## References

[1] L. D. Popov. [A modification of the Arrow–Hurwicz method for search of saddle points](https://doi.org/10.1007/BF01141092). *Mathematical Notes 28, 845–848 (1980).*

[2] E. Gorbunov, A. Taylor and G. Gidel. [Last-Iterate Convergence of Optimistic Gradient Method for Monotone Variational Inequalities](https://arxiv.org/abs/2205.08446). *Advances in Neural Information Processing Systems 35 (2022).*

# Appendix. The quadratic comparison

This appendix proves (11). Its input consists of two tables of positive integer masses. Its output is a sign check for a single real polynomial on $[-2,2]$. Everything in the check is integer arithmetic, including the divisions with zero remainder. No eigenvalue approximation or sampling of the interval is used.

**Reproduction.** The files [integers.txt](certificate/integers.txt) and [verify.py](certificate/verify.py) contain the data and a checker for Python 3.8 or later using only the standard library. From the project root run

~~~sh
python3 certificate/verify.py
~~~

The final line on success reads “All exact checks passed.” The rest of the appendix explains what is verified and why it suffices.

## A.1. The two tables

The first line of the data file is $432000000,\ 20,\ 219$ with whitespace separators. Put $M=432000000$.

**Supporting planes.** The next 20 rows have the form $(a,b,j,m)$. They specify $`w_{abj}=m/M`$ in (7), with unlisted weights zero. Direct summation gives $\sum(b-a)m=M$, as required by (5).

**Field comparisons.** There is one terminal label $0$ and 107 auxiliary labels, each copied at every position of the list. The pair at $(0,k)$ is $`(y_k,v_k)`$. Each of the remaining 219 rows $(i,j,l,b,m)$ puts an edge from $(i,k)$ to $(j,k+l)$ for every $k$, with weight

```math
 (\alpha_e,\gamma_e)=\frac{99999965\,m}{10^{15}}
 \begin{cases}
 (1,0)& b=0,\\
 (0,1)& b=1.
 \end{cases}
```

Two further comparisons between successive terminal pairs are specified in A.3. All indices in a cyclic list are taken modulo its length, retaining multiplicities. The graph on labels is connected, so following a path to label 0 connects each vertex to a terminal. The paths in §3.2 go from $(0,k)$ through $(30,k)$ to $(24,k)$ and then to $(0,k+1)$, directly and through $(31,k)$. The checker verifies all five weight bounds.

**How the certificate was chosen.** The search varied the support comparisons and the graph together. The balance in (5) removes the function values. The hexagon in §1 imposes equality in (11), which fixes the normalization in (A4). These conditions leave many choices. For example, one earlier comparison tested the supporting plane at $`x_{k+1}`$ against $`y_{k+23}`$. Adding a monotonicity comparison and adjusting the weights allowed us to remove that test and keep all support shifts within 20 steps.

The added edge illustrates how the two tables interact. At index $k$, auxiliary labels 44 and 68 have Lipschitz comparisons to $`y_{k+2}`$ and $`y_{k+3}`$, respectively. Label 44 at $k$ is compared by monotonicity to label 68 at both $k-9$ and $k+7$, with equal weights. The corresponding predictors are $`y_{k-6}`$ and $`y_{k+10}`$, equally spaced about the index $k+2$. Both comparisons use the same proposed answer at label 44. The search supplied the particular integer weights. The proof below verifies the final choice independently of how it was found.

## A.2. The supporting-plane matrix

Let $U$ advance a list, $`(Uy)_k=y_{k+1}`$, and put $`S=U^{-1}=U^*`$. List inner products sum over $k$. Write $`u_k=x_{k+1}`$ in this appendix, so $x=Su$. In the algebra let $s$ stand for $U$, and let star reverse powers of $s$. Set

```math
                X=s+s^{-1},\qquad Q=2-X .
```

The symmetric operator $`U+U^*`$ on the time indices has eigenvalues in $[-2,2]$ since $U$ is orthogonal. A real polynomial in $X$ that is nonnegative on this interval gives a positive semidefinite operator. The same holds for rational functions with strictly positive denominators. This uses only the finite-dimensional spectral theorem for a real symmetric matrix on the indices, even when the entries of a list belong to an infinite-dimensional space.

Write $`m_{abj}=Mw_{abj}`$ and collect the four families of rows as

```math
\begin{aligned}
 A&=\sum_j[m_{00j}(1-s^j)+m_{01j}],&
 B&=\sum_j m_{01j}s^j,\\
 C&=\sum_j m_{10j}s^j,&
 T&=M+\sum_j[m_{10j}+m_{11j}(1-s^j)].
\end{aligned}
```

Using $`\frac12\Vert u-Su\Vert^2=\langle u-Su,u\rangle`$, (7) becomes

```math
\begin{aligned}
 M\mathcal A={}&-M\langle v,y\rangle-
 \langle Su-y-Sv,Ay-Bu\rangle\\
 &-\langle Su-u-v,Tu-Cy\rangle .
\end{aligned} \tag{A1}
```

For the expansion define

```math
\begin{aligned}
 E&=-sA-(1-s)C-B^*,& F_0&=sA-C-M,\\
 Z&=T-sB,&
 r&=sB+(1-s)T+[sB+(1-s)T]^* .
\end{aligned}
```

In the order $y,v,u$ the matrix of $2M\mathcal A$ is

```math
 K_0=\begin{pmatrix}
 A+A^*&F_0^*&E^*\\
 F_0&0&Z\\
 E&Z^*&r
 \end{pmatrix}.
```

The integer rows give the simple last pivot

```math
        r=2M\left(\frac{41}{12}+\frac{43}{32}Q+
                                      \frac{17}{32}Q^2\right)>0. \tag{A2}
```

## A.3. Eliminating the free vertices

Use the symbol $J=\mathrm i\sqrt3$, so $J^2=-3$. This encodes the two real entries of a vertex in a single vector. With the **bilinear** extension of the real inner product, an edge contributes

```math
 \mathrm{Re}\left[
   (\alpha_e-J\gamma_e/3)\langle d_e+Jb_e,d_e+Jb_e\rangle
 \right].
```

The stationarity equations (9) are exactly the vanishing of the sum of the weighted complex differences at each free vertex.

Let $`e_i`$ be the coordinate vectors on the labels. For the second table, before the two extra comparisons, use the integer matrix

```math
 \mathsf G=\sum_{(i,j,l,b,m)}
 g_{bm}(e_i-s^{-l}e_j)(e_i-s^l e_j)^{\mathsf T},\qquad
 g_{0m}=3m,\quad g_{1m}=-Jm.
```

The factor omitted here is $99999965/(3\cdot10^{15})$. Let $D$ be the determinant after deleting row and column 0, and let $W=\det\mathsf G$. Reversal $s\mapsto s^{-1}$ transposes the matrix, **without** conjugating $J$. Thus both determinants are polynomials in $X$ with coefficients in $\mathbb Z[J]$. Indeed $s^k+s^{-k}$ is generated by $`L_0=2,L_1=X,L_{k+1}=XL_k-L_{k-1}`$.

**The denominator never vanishes.** For $-2\le X\le2$ take a root $s$ of $s+s^{-1}=X$, so $`|s|=1`$. Set the terminal coordinate to zero. In the ordinary Hermitian product, the real part of the quadratic form of $(1+\mathrm i)\mathsf G$ is a sum of squared moduli $`|z_i-s^l z_j|^2`$ with strictly positive weights. Vanishing propagates the terminal zero across the connected graph. This proves $D\ne0$. In particular $`|D|^2`$ is strictly positive throughout the interval. Substitution of the shift is therefore legitimate, using the adjugate and the real denominator $`|D|^2`$.

Solving the free equations gives the terminal coefficient by a Schur complement,

```math
 R_0(X)=\frac{99999965\,W}{3\cdot10^{15}D}.
```

Write the final coefficient as $R=\mathcal L-J\mathcal H/3$. Taking the real part on $y+Jv$ gives the stationary form

```math
 \Phi=\langle y,\mathcal L y\rangle-3\langle v,\mathcal L v\rangle+
                          2\langle v,\mathcal H y\rangle . \tag{A3}
```

**Why the graph is normalized at $X=1$.** The example in §1 has zero slopes and zero work. Its two field chord quantities vanish, and (A3) also vanishes since $X=1$ on this hexagon, $`3\Vert v\Vert^2=\Vert y\Vert^2`$ and $\langle v,y\rangle=0$. A positive semidefinite difference must annihilate an equality vector. On the plane of the example $s=q=(1+J)/2$, $v=-Jy/3$ and $u=(3+J)y/6$. The second row of the difference matrix thus forces

```math
 \mathcal H(1)+J\mathcal L(1)
 =\frac{F_0(q)+Z(q)(3+J)/6}{2M}
 =\frac{37}{40}+J\frac{57}{40}.
```

The last equality follows by summing the support rows. A comparison on successive terminals contributes a multiple of $Q$, and $Q(1)=1$. We therefore take

```math
 R=R_0+Q\left(\frac{57}{40}-\frac{37J}{120}-R_0(1)\right). \tag{A4}
```

The two coefficients of the parentheses in the basis $1,-J/3$ are precisely the two extra edge weights. A.5 verifies that both are positive.

## A.4. Why a single determinant suffices

By (A1) and (A3) the matrix of $2M(\mathcal A-\Phi)$ is

```math
 K=\begin{pmatrix}
 A+A^*-2M\mathcal L&F_0^*-2M\mathcal H&E^*\\
 F_0-2M\mathcal H&6M\mathcal L&Z\\
 E&Z^*&r
 \end{pmatrix}.
```

Complete the square in $u$ using (A2) and multiply the remaining matrix by $r$. With

```math
 m=r(A+A^*)-E^*E,\qquad k=Z^*Z,\qquad N=rF_0-ZE
```

the result is

```math
 H_2=\begin{pmatrix}
 m-2Mr\mathcal L & N^*-2Mr\mathcal H\\
 N-2Mr\mathcal H & 6Mr\mathcal L-k
 \end{pmatrix},\qquad \det H_2=r\det K .
```

The calculation below proves that for a strictly positive denominator $\rho$,

```math
 \rho\det K=(2-X)^2(X-1)^2 P(X),\qquad P(X)>0
       \quad(-2\le X\le2). \tag{A5}
```

The two factors have geometric meaning. On constant lists $X=2$. On the hexagons in §1, $X=1$.

For scalar $X$ choose $s$ of modulus one as above. The matrix $`H_2`$ is now Hermitian. At $X=1$ the second diagonal is positive since

```math
 r(1)=4572000000,\quad k(1)=3386529000000000000,\quad
 \mathcal L(1)=57/40 .
```

Where the determinant is positive this diagonal cannot vanish. By continuity it stays positive on $[-2,2)$, and the first diagonal there is nonnegative by the determinant inequality. Both diagonals are nonnegative at $2$ by continuity.

The two diagonals and determinant are real rational functions of $X$. They remain positive semidefinite after substituting the shift, by A.2. Add $\epsilon I$ to both diagonals. The new determinant is nonnegative and the second diagonal is invertible. All the blocks commute, so completing the square gives positivity of the resulting matrix. Let $\epsilon\downarrow0$, divide by $r$ and restore the square in $u$. This proves (11) once (A5) is verified.

## A.5. The exact calculation

**Elimination.** The checker represents a Laurent polynomial by its integer coefficient pairs for $1,J$. It computes $W,D$ by eliminating one free label at a time. Each piece stores its interior determinant as denominator and this determinant times its remaining boundary matrix as numerator. Initially each edge is a piece of denominator one.

To eliminate a label $\ell$, collect the pieces containing it. Their already eliminated interiors are disjoint, so the joint interior determinant is the product $`d_*`$ of the denominators. Write their summed boundary matrix as $`T_*/d_*`$ and let $`p_*=(T_*)_{\ell\ell}`$. The pivot $`p_*/d_*`$ changes the determinant to $`p_*`$. Replace those pieces by one with denominator $`p_*`$ and numerator entries

```math
 \frac{p_*(T_*)_{ij}-(T_*)_{i\ell}(T_*)_{\ell j}}{d_*}.
```

This is the Schur complement identity. Its numerator entries after division are bordered minors. The divisions are checked for zero remainder. The pivots are nonzero by the same grounded argument as in A.3 for principal submatrices. With only vertex 0 left, joining the remaining pieces gives $W,D$ of respective degrees $148,124$ in $X$.

**Normalization.** Initially put

```math
 a+Jb=99999965\,M W,\qquad c+Jd=3\cdot10^{15}D .
```

These are polynomial coefficients local to this calculation. To implement (A4) set

```math
\begin{aligned}
 t_0&=(c^2+3d^2)(1),\\
 j&=171Mt_0-120(ac+3bd)(1),\\
 l&=-37Mt_0-120(bc-ad)(1).
\end{aligned}
```

The two added weights are $`j/(120Mt_0)`$ and $`-3l/(120Mt_0)`$. Multiplication by $10^{12}$ and rounding down gives $44447$ and $521248$, respectively. This verifies their positive signs. Simultaneously replace

```math
\begin{aligned}
 a&\leftarrow120t_0 a+Q(jc-3ld),&
 b&\leftarrow120t_0 b+Q(jd+lc),\\
 c&\leftarrow120t_0 c,&d&\leftarrow120t_0 d .
\end{aligned}
```

Then $MR=(a+Jb)/(c+Jd)$ and $`\rho=c^2+3d^2>0`$.

**Determinant.** Define

```math
 H_0=(A+A^*)k+rF_0^*F_0-F_0^*ZE-(F_0^*ZE)^* .
```

The identity $`mk+N^*N=rH_0`$ follows by expansion. Substituting $M\mathcal L=(ac+3bd)/\rho$ and $M\mathcal H=-3(bc-ad)/\rho$ into $`\det H_2`$ gives

```math
\begin{aligned}
 \rho\det K={}&-H_0\rho+2(3m+k)(ac+3bd)\\
              &-6(N+N^*)(bc-ad)-12r(a^2+3b^2).
\end{aligned}
```

Exact division by $Q^2(X-1)^2$ gives a real symmetric Laurent polynomial of degree 305 with zero remainder. Write it as

```math
 P(X)=h_0+\sum_{i=1}^{305}h_i L_i(X),\qquad h_0>0,
```

using the recurrence in A.3.

**Sign on the entire interval.** For each consecutive pair $`a_0,b_0`$ in the table define

```math
 C(z)=(16+16z)^{305}P\left(\frac{a_0+b_0z}{16+16z}\right).
```

Positive coefficients of $C$ prove positivity on $`[a_0/16,b_0/16]`$. Indeed $z\ge0$ covers the interval up to the right endpoint, where the leading coefficient gives the sign.

The last column records the minimum, over $0\le i\le305$, of

```math
 \left\lfloor\frac{10^{10}[z^i]C(z)}
 {16^{305}h_0\binom{305}{i}}\right\rfloor .
```

| $`a_0`$ | $`b_0`$ | Minimum |
|------:|------:|--------:|
| -32 | -28 | 121288 |
| -28 | -24 | 3002283 |
| -24 | -16 | 2756626 |
| -16 | -8 | 2856175 |
| -8 | 0 | 7096148 |
| 0 | 4 | 463067594 |
| 4 | 8 | 253911 |
| 8 | 16 | 2119341406 |
| 16 | 20 | 25153027026 |
| 20 | 22 | 1749446849 |
| 22 | 23 | 12680304 |
| 23 | 24 | 1941547 |
| 24 | 26 | 90919071 |
| 26 | 28 | 1202666 |
| 28 | 30 | 945401 |
| 30 | 32 | 143170 |

To compute these coefficients write $`P(X)=\sum_i c_i X^i`$. Initialize $`V=c_{305}`$ and $G=1$. For $i=304,\ldots,0$ first replace $G$ by $16(1+z)G$, then replace $V$ by $`(a_0+b_0z)V+c_iG`$. At the end $V=C$. This is Horner's rule with the denominators cleared.

All 16 minima are positive and the intervals cover $[-2,2]$. This proves (A5), completing the verification of (11) and the theorem. $\square$
