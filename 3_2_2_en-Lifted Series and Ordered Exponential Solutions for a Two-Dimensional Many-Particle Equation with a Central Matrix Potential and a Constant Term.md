# Lifted Series and Ordered Exponential Solutions for a Two-Dimensional Many-Particle Equation with a Central Matrix Potential and a Constant Term

**Abstract.** We study a two-dimensional many-particle equation with a central matrix potential and a constant term $E Q(\iota)$. We assign pairwise anticommuting auxiliary matrices to the active particle pairs and the constant term. Using the two eigenspaces of $\sigma_1$, we construct two families of lifted series, one with matrix powers on the right and the other with scalar powers on the right. Assume that at least one pair is active and that the two particles in each active pair have equal weights in each coordinate direction. By comparing degrees of homogeneity, coefficients of simple poles, and constant terms, we show that either series satisfies the lifted equation if and only if $\kappa\ne 0$, $\alpha=-1/2$, $c_{u,v}^2=-q_uq_v/\kappa$, and $e_\varepsilon^2=-\varepsilon E/\kappa$. We express both solutions as ordered exponentials by keeping each spectral projection in its prescribed position. For a single active pair, we derive explicit coefficients for all even and odd terms. When $n=q=1$ and the differential operator is of first order, both series reduce to the ordinary exponential series and give an analytic solution of the corresponding first-order equation.

**Zhang L et al.** (December 23, 2026)

**Author contribution statement.** I led the development of the central idea and the overall approach to the derivation. ChatGPT derived the tensor lift and the individual formulas, verified the results numerically, and wrote the manuscript.

## 1. The Equation and Ordered Products for Particle Pairs

Let $N\ge 1$ be the number of particles, and let $(x_1,\ldots,x_N,y_1,\ldots,y_N)$ be $2N$ independent real coordinates. For particle $u$, the charge $q_u$ is a prescribed real number. Set $C_{u,v}=q_uq_v$. Take the matrix order to be $n=2$ and the commutation phase to be $q=-1$, with the convention $q^a=\exp(\pi i a)$. The constant complex matrices satisfy $\sigma_1^2=\sigma_2^2=I_2$ and $q\sigma_1\sigma_2=\sigma_2\sigma_1$. For a given constant scalar $E\in\mathbb C$ and each $\iota\in\mathbb Z$, consider

$$
\begin{aligned}
&\nabla^2Q(\iota)+V(\iota)Q(\iota+1)+E Q(\iota)=0,\\
&\nabla=\sum_{k=1}^N(\partial_{x_k}+\partial_{y_k}),\qquad
\nabla^2=\sum_{k=1}^N(\partial_{x_k}^2+\partial_{y_k}^2),\\
&V(\iota)=\sum_{u<v}V_{u,v}(\iota),\\
&V_{u,v}(\iota)=C_{u,v}\bigl[\sigma_1(x_u-x_v)+q^{\iota+1}\sigma_2(y_u-y_v)\bigr]^{-1},\\
&V_{u,v}(\iota)^2=\frac{C_{u,v}^2}{(x_u-x_v)^2+(y_u-y_v)^2}\,I_2.
\end{aligned}
$$

(1)

In (1), $\nabla$ denotes the sum of all first partial derivatives, and $\nabla^2$ denotes the sum of the pure second partial derivatives. In particular, $\nabla^2$ contains no mixed derivatives and therefore differs from applying $\nabla$ twice. Since $\sigma_1\sigma_2+\sigma_2\sigma_1=0$ and $q^{2(\iota+1)}=1$, the square of the matrix in brackets is $[(x_u-x_v)^2+(y_u-y_v)^2]I_2$. Inverting this expression and multiplying by $C_{u,v}^2$ gives the square of the potential matrix for a single pair.

The sum over particle pairs runs over $1\le u<v\le N$. Terms with zero coefficients are omitted from the potential before any matrix inversion. On a nonempty open set where (1) is defined, we extend the potential matrix to $V(\iota)\otimes I_d$ and seek a matrix solution of order $2d$, denoted by $Q_d(\iota)$, where $d$ is the order of the auxiliary matrices.

For $2\alpha\in\mathbb Z$, define

$$
\begin{aligned}
K_{u,v}(\iota)&=(x_u-x_v)I_2+q^\iota(y_u-y_v)\sigma_2\sigma_1^{-1},\\
S_{u,v}(\iota,\alpha)&=K_{u,v}(\iota)^\alpha \sigma_1^\alpha.
\end{aligned}
$$

(2)

The matrix $q^\iota \sigma_2\sigma_1^{-1}$ squares to $-I_2$ and anticommutes with $\sigma_1$. Thus $\sigma_1$ interchanges the eigenspaces of the first matrix corresponding to $i,-i$. The matrices $K_{u,v}(\iota)$ share a coordinate-independent eigenbasis and have eigenvalues $(x_u-x_v)\pm i(y_u-y_v)$. In a local complex neighborhood where the base matrices are invertible, fix a holomorphic branch of the logarithm for each eigenvalue and use the same branch for all powers of a given base. For $\sigma_1$, choose the logarithms of the eigenvalues $1,-1$ to be $0,\pi i$, respectively.

The identity $\sigma_1^{-1}K_{u,v}(\iota)\sigma_1=K_{u,v}(\iota+1)$ allows us to transport the chosen branches by conjugation. For any integer $\xi$, we have

$$
\begin{aligned}
K_{u,v}(\iota)^\alpha \sigma_1^\xi&=\sigma_1^\xi K_{u,v}(\iota+\xi)^\alpha,\\
S_{u,v}(\iota+\xi,1)&=\sigma_1^{-\xi}K_{u,v}(\iota)\sigma_1^{\xi+1},\\
S_{u,v}(\iota+1,1)^{-1}&=K_{u,v}(\iota)^{-1}\sigma_1^{-1}=S_{u,v}(\iota,-1).
\end{aligned}
$$

(3)

For a positive integer $\alpha$, multiply the factors in the second line from left to right in the order $\xi=0,\ldots,\alpha-1$. Adjacent powers of $\sigma_1$ cancel, and the resulting ordered product is the one in (2). The third line follows by inverting $S_{u,v}(\iota+1,1)=\sigma_1K_{u,v}(\iota)$. Combining (1) with the third line gives $V(\iota)\sigma_1=\sum_{u<v}C_{u,v}K_{u,v}(\iota)^{-1}$. Since $\sigma_1^2=I_2$, shifting the starting index twice restores all spectral powers to their original values.

## 2. Tensor Lifting and Two Families of Series

Let $c_{u,v}$ be complex constants to be determined. A pair is **active** if $C_{u,v}\ne 0$. For all other pairs, set $c_{u,v}=0$. All subsequent sums over particle pairs include only active pairs.

Assign an auxiliary matrix $\Gamma_{u,v}$ to each active pair and a further matrix $\Gamma_0$ to the constant term. Start with auxiliary matrices of order $d=1$. If the total number of matrices required is odd, the initial family consists only of the one-dimensional identity matrix $1$; if it is even, the initial family is empty. At each step, replace every matrix $\Gamma$ in the family by $\sigma_1\otimes\Gamma$, adjoin $\sigma_2\otimes I_d$ and $i\sigma_1\sigma_2\otimes I_d$, and then double $d$. Stop when the family reaches the required size. For example, if all three pairs of three particles are active, four auxiliary matrices are required, including $\Gamma_0$, and $d=4$.

The three matrices $\sigma_1,\sigma_2,i\sigma_1\sigma_2$ anticommute pairwise, and each squares to $I_2$. The second tensor factor preserves the relations among the original matrices, while the first ensures that each new matrix anticommutes with all the others. Induction shows that in the full family, including $\Gamma_0$, any two distinct auxiliary matrices $\Gamma,\Gamma'$ satisfy

$$
\Gamma^2=I_d,\qquad \Gamma\Gamma'+\Gamma'\Gamma=0.
$$

(4)

For $\varepsilon=1,-1$, let $e_\varepsilon$ be complex constants to be determined and define two families of matrices of order $2d$. By (2), $K_{u,v}(\iota)^\alpha=S_{u,v}(\iota,\alpha)\sigma_1^{-\alpha}$. These matrices are diagonal in the common eigenbasis. In the expansion of the ordinary square, the two cross terms for any two distinct particle pairs have identical first tensor factors, while their second tensor factors sum to zero by (4). The cross terms involving $\Gamma_0$ and $\Gamma_{u,v}$ also cancel in pairs. Hence

$$
\begin{aligned}
\mathcal{K}_\varepsilon(\iota)&=\sum_{u<v}c_{u,v}K_{u,v}(\iota)^\alpha\otimes\Gamma_{u,v}
+e_\varepsilon I_2\otimes\Gamma_0,\\
\mathcal{K}_\varepsilon(\iota)^2&=\left(\sum_{u<v}c_{u,v}^2K_{u,v}(\iota)^{2\alpha}+e_\varepsilon^2 I_2\right)\otimes I_d.
\end{aligned}
$$

(5)

Choose complex constants $p_1,\ldots,p_{2N}$ and $\iota_1$ such that $p_u=p_v$ and $p_{N+u}=p_{N+v}$ for each active pair. For any nonnegative integer $j$, define the ordered matrix product and the scalar linear function by

$$
\begin{aligned}
R(\iota_1,j)&=\prod_{\xi=0}^{j-1}\left(\sigma_1\sum_{k=1}^N p_kx_k+q^{\iota_1+\xi}\sigma_2\sum_{k=1}^N p_{N+k}y_k\right)\\
&=[R(\iota_1,1)\sigma_1^{-1}]^j \sigma_1^j,\\
R&=\sum_{k=1}^N(p_kx_k+p_{N+k}y_k).
\end{aligned}
$$

(6)

The factors in the matrix product are ordered from left to right by increasing $\xi$. As in (3), cancellation of adjacent powers of $\sigma_1$ gives the second line. The empty product is $I_2$, and the zeroth power of a scalar is $1$. The identity $R(\iota_1,1)\sigma_1^{-1}=(\sum_k p_kx_k)I_2+q^{\iota_1}(\sum_k p_{N+k}y_k)\sigma_2\sigma_1^{-1}$ shows that the ordinary power in the ordered product acts on $R(\iota_1,1)\sigma_1^{-1}$. In general, the entire product cannot be written as $R(\iota_1,1)^j$. If $p_{N+k}=0$ for every index, all factors coincide and $R(\iota_1,j)=R(\iota_1,1)^j$.

The potential term shifts the starting index, whereas the constant term leaves it unchanged. Equation (3) represents this shift as conjugation by $\sigma_1$. To make the rightmost $\sigma_1$ act as a scalar on each branch, introduce the spectral projections

$$
P_\varepsilon=\frac{1}{2}(I_2+\varepsilon \sigma_1),\qquad
\sigma_1 P_\varepsilon=\varepsilon P_\varepsilon,\qquad
P_1+P_{-1}=I_2,\quad P_1P_{-1}=0.
$$

(7)

The identity $\sigma_1^2=I_2$ immediately implies (7). Since $\sigma_2\sigma_1=-\sigma_1\sigma_2$ and $\sigma_2^2=I_2$, the matrix $\sigma_2$ interchanges the two eigenspaces of $\sigma_1$. Both projections therefore have rank one. In both constructions below, we take $Q_d(\iota)=Q_{d,1}(\iota)+Q_{d,-1}(\iota)$ and place $P_\varepsilon$ immediately after the lifted matrix power.

### 2.1 Right Multiplication by Matrix Powers (Ordered Products)

$$
Q_{d,\varepsilon}(\iota)=\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}_\varepsilon(\iota)^j
\bigl(P_\varepsilon \sigma_1^{\alpha j}[R(\iota_1,1)\sigma_1^{-1}]^j \sigma_1^j\otimes I_d\bigr).
$$

(8)

### 2.2 Right Multiplication by Scalar Powers

$$
Q_{d,\varepsilon}(\iota)=\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}_\varepsilon(\iota)^j
\bigl(P_\varepsilon \sigma_1^{\alpha j}\otimes I_d\bigr)R^j.
$$

(9)

In what follows, $R_j$ denotes either $R(\iota_1,j)$ or $R^j$, according to the choice of right factor. Each term is holomorphic in the chosen complex neighborhood. On every compact subset, the norms of $\mathcal{K}_\varepsilon(\iota)^j$, $\sigma_1^{\alpha j}$, and $R_j$ grow at most geometrically. The factorial denominators ensure absolute and locally uniform convergence, so we may differentiate term by term.

## 3. Sums of First and Second Partial Derivatives and Determination of the Coefficients

Temporarily suppress the starting index $\iota$. Differentiating entry by entry in the common eigenbasis gives $\partial_{x_u}K_{u,v}^\alpha=-\partial_{x_v}K_{u,v}^\alpha=\alpha K_{u,v}^{\alpha-1}$. All other partial derivatives with respect to the $x$-coordinates vanish. The constant term in (5) has zero derivative. The product rule and the translation invariance of the coordinate differences within each pair give

$$
\begin{aligned}
&\partial_{y_k}K_{u,v}^\alpha=q^\iota \sigma_2\sigma_1^{-1}\partial_{x_k}K_{u,v}^\alpha,\\
&\partial_{x_k}\mathcal{K}_\varepsilon^j=\sum_{\xi=0}^{j-1}\mathcal{K}_\varepsilon^\xi(\partial_{x_k}\mathcal{K}_\varepsilon)\mathcal{K}_\varepsilon^{j-1-\xi},\\
&\partial_{y_k}\mathcal{K}_\varepsilon^j=(q^\iota \sigma_2\sigma_1^{-1}\otimes I_d)\partial_{x_k}\mathcal{K}_\varepsilon^j,\\
&\nabla K_{u,v}^\alpha=0,\qquad \nabla^2 K_{u,v}^\alpha=0,\\
&\nabla S_{u,v}(\iota,\alpha)=0,\qquad \nabla^2 S_{u,v}(\iota,\alpha)=0,\\
&\nabla \mathcal{K}_\varepsilon^j=0,\qquad \nabla^2 \mathcal{K}_\varepsilon^j=0.
\end{aligned}
$$

(10)

For $j=0$, the empty sum is zero. The third line of (10) uses the fact that $q^\iota \sigma_2\sigma_1^{-1}\otimes I_d$ commutes with $\mathcal{K}_\varepsilon$. For each pair, the two derivatives with respect to the x-coordinates cancel, as do those with respect to the y-coordinates. Thus $\nabla K_{u,v}^\alpha=0$, and the product rule gives $\nabla \mathcal{K}_\varepsilon^j=0$. Since $q^\iota \sigma_2\sigma_1^{-1}$ squares to $-I_2$, differentiating once more with respect to $y_k$ and interchanging the order of mixed derivatives gives $\partial_{y_k}^2 K_{u,v}^\alpha=-\partial_{x_k}^2 K_{u,v}^\alpha$ and $\partial_{y_k}^2\mathcal{K}_\varepsilon^j=-\partial_{x_k}^2\mathcal{K}_\varepsilon^j$. Summing over $k$ shows that the sums of pure second derivatives vanish. In particular, setting $\alpha=1$ gives $\nabla K_{u,v}=\nabla^2 K_{u,v}=0$. By (2), both derivative sums still vanish after multiplying $K_{u,v}(\iota)^\alpha$ on the right by the constant matrix $\sigma_1^\alpha$.

Sum the second and third lines of (10) using the x- and y-coordinate weights, respectively. The contributions from each pair contain the factors $p_u-p_v$ and $p_{N+u}-p_{N+v}$, respectively, both of which vanish by the equal-weight assumption. Thus

$$
\sum_{k=1}^N p_k\partial_{x_k}\mathcal{K}_\varepsilon^j=
\sum_{k=1}^N p_{N+k}\partial_{y_k}\mathcal{K}_\varepsilon^j=0.
$$

(11)

In (6), $R(\iota_1,1)\sigma_1^{-1}$ and all its partial derivatives are linear combinations of $I_2$ and $\sigma_2\sigma_1^{-1}$, so they commute with one another. Hence, for $j\ge 1$,

$$
\begin{aligned}
\partial_{x_k}R(\iota_1,j)&=jp_kR(\iota_1,j-1)\sigma_1,\\
\partial_{y_k}R(\iota_1,j)&=jp_{N+k}q^{\iota_1}\sigma_2\sigma_1^{-1}R(\iota_1,j-1)\sigma_1,\\
\partial_{x_k}R^j&=jp_kR^{j-1},\qquad \partial_{y_k}R^j=jp_{N+k}R^{j-1}.
\end{aligned}
$$

(12)

Differentiating once more and using $(q^{\iota_1}\sigma_2\sigma_1^{-1})^2=-q^{2\iota_1}I_2$ and $\sigma_1^2=I_2$, we obtain, for $j\ge 2$,

$$
\begin{aligned}
\nabla^2R_j&=j(j-1)\kappa R_{j-2},\\
\kappa&=\sum_{k=1}^N(p_k^2-q^{2\iota_1}p_{N+k}^2)\qquad [R_j=R(\iota_1,j)],\\
\kappa&=\sum_{k=1}^N(p_k^2+p_{N+k}^2)\qquad\qquad [R_j=R^j].
\end{aligned}
$$

(13)

The squares of the complex weights in (13) are algebraic squares, not squared moduli. Apply the second-order product rule to (8) or (9). When both derivatives act on $\mathcal{K}_\varepsilon^j$, their sum vanishes by (10). When one derivative acts on each factor, all factors in (12) except the weights are independent of $k$. Factoring them out on the right in their original order leaves precisely the weighted sums of derivatives in (11). Thus only the second derivatives of $R_j$ contribute. The sums of pure second derivatives of the constant and linear terms vanish. In the term of index $j+2$, cancel $(j+2)(j+1)$ against the factorial in the denominator and use $\sigma_1^{2\alpha}P_\varepsilon=\varepsilon^{2\alpha}P_\varepsilon$ to obtain

$$
\begin{aligned}
\nabla^2Q_{d,\varepsilon}(\iota)
&=\kappa\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}_\varepsilon(\iota)^{j+2}
\bigl(P_\varepsilon \sigma_1^{\alpha(j+2)} R_j\otimes I_d\bigr)\\
&=\kappa\varepsilon^{2\alpha}\mathcal{K}_\varepsilon(\iota)^2 Q_{d,\varepsilon}(\iota).
\end{aligned}
$$

(14)

Equations (3) and (5) give $(\sigma_1\otimes I_d)\mathcal{K}_\varepsilon(\iota+1)^j=\mathcal{K}_\varepsilon(\iota)^j(\sigma_1\otimes I_d)$. Applying this identity term by term in (8) and (9), we find that the projection $P_\varepsilon$ immediately following the lifted power supplies the factor $\varepsilon$. Thus

$$
\begin{aligned}
(\sigma_1\otimes I_d)Q_{d,\varepsilon}(\iota+1)&=\varepsilon Q_{d,\varepsilon}(\iota),\\
(V(\iota)\otimes I_d)Q_{d,\varepsilon}(\iota+1)&=\varepsilon(V(\iota)\sigma_1\otimes I_d)Q_{d,\varepsilon}(\iota).
\end{aligned}
$$

(15)

Consider the lifted equation corresponding to (1):

$$
\nabla^2Q_d(\iota)+(V(\iota)\otimes I_d)Q_d(\iota+1)+E Q_d(\iota)=0.
$$

(16)

Substituting (5), (14), and (15) into (16) expresses the left-hand side as a sum of two branches. In each branch, the matrix multiplying $Q_{d,\varepsilon}(\iota)$ from the left is

$$
\left[\kappa\varepsilon^{2\alpha}\left(\sum_{u<v}c_{u,v}^2 K_{u,v}(\iota)^{2\alpha}+e_\varepsilon^2 I_2\right)
+\varepsilon V(\iota)\sigma_1+E I_2\right]\otimes I_d.
$$

(17)

First assume that at least one pair is active. To determine the coefficients from the sum of the two branches, hold the coordinate differences within each active pair fixed. If $p_k\ne 0$ for some index, translate all particles with x-coordinate weight $p_k$ by the same amount in the $x$-direction. For each active pair, either both particles move or neither does. Hence (17) remains unchanged, whereas $\sum_k p_kx_k$ varies with the displacement at a constant nonzero rate. Apply an independent translation of the same kind to the y-coordinates. If all weights in either direction vanish, the corresponding weighted sum is already zero.

Both series are entire functions of the displacements: only the right factors vary, and their norms grow at most geometrically on each compact subset. If (16) holds on a nonempty open set, it holds for small real displacements. The identity therefore extends to complex displacements, one variable at a time, so that we can make both weighted sums vanish simultaneously. All right factors with $j\ge 1$ then vanish, leaving only $P_\varepsilon\otimes I_d$ in each series. Multiplying the sum of the two branches on the right by $P_\varepsilon\otimes I_d$ and using (7) shows that the product of (17) with this projection is zero.

Since $2\alpha$ is an integer, the preceding equality is an identity of rational matrix functions. Clear the denominators and set $y_k=0$ for every index, keeping the $x_k$ independent. Then $K_{u,v}(\iota)=(x_u-x_v)I_2$, so (17) is a scalar multiple of the identity matrix. Since both projections are nonzero, we have, for each $\varepsilon$,

$$
\kappa\varepsilon^{2\alpha}\left[\sum_{u<v}c_{u,v}^2(x_u-x_v)^{2\alpha}+e_\varepsilon^2\right]
+\varepsilon\sum_{u<v}C_{u,v}(x_u-x_v)^{-1}=-E.
$$

(18)

Hold the other x-coordinates fixed and treat $x_u$ as the variable. In the partial fraction expansion of the potential, only the given pair contributes the factor $(x_u-x_v)^{-1}$, so the potential does not vanish identically. Under a common positive rescaling of all x-coordinates, the two coordinate-dependent terms in (18) are homogeneous of degrees $2\alpha$ and $-1$, respectively. Cancellation of the nonzero term of degree $-1$ requires $\kappa\ne 0$ and $2\alpha=-1$. It follows that $\varepsilon^{2\alpha}=\varepsilon$. Comparing the coefficients of the simple poles pair by pair and then comparing the constant terms gives

$$
\boxed{\kappa\ne 0,\qquad \alpha=-\frac{1}{2},\qquad c_{u,v}^2=-q_uq_v/\kappa,\qquad e_\varepsilon^2=-\varepsilon E/\kappa.}
$$

(19)

Conversely, (3), (5), and (19) give

$$
\mathcal{K}_\varepsilon(\iota)^2=
\bigl[-\kappa^{-1}(V(\iota)\sigma_1+\varepsilon E I_2)\bigr]\otimes I_d.
$$

(20)

Hence (17) vanishes identically. Each branch satisfies (16). By linearity, their sum also satisfies (16). Thus, if at least one pair is active and the equal-weight assumption holds, (19) is necessary and sufficient for the sum of the two branches in either (8) or (9) to satisfy (16). The sign of each square root can be chosen independently. For example, setting $p_k=p_{N+k}=1/\sqrt{2N}$ and $\iota_1=1/2$ gives $\kappa=1$ for both choices of right factor.

If no pair is active, as in the case $N=1$, then $V=0$. The only auxiliary matrix is $\Gamma_0=1$, so $d=1$, and (5) gives $\mathcal{K}_\varepsilon(\iota)=e_\varepsilon I_2$. By (14) and (16), the coefficient condition for each branch is $\kappa\varepsilon^{2\alpha}e_\varepsilon^2+E=0$. No nonzero potential term remains to constrain $\alpha$. Taking $\alpha=0$ and $\kappa\ne 0$ gives $e_1^2=e_{-1}^2=-E/\kappa$.

## 4. Ordered Exponential Solutions in the Presence of a Constant Term

### 4.1 The Power Rule for the Sum of the Two Branches

In (8) and (9), we take $R_j=R(\iota_1,j)$ and $R_j=R^j$, respectively. On the space of dimension $2d$, the matrix power on the right denotes $R(\iota_1,j)\otimes I_d$. In a product with $P_\varepsilon$, the scalar power stands for $R^j I_2$. The factor order in (6) and the spectral decomposition in (7) give the following identities for nonnegative integers $j,\xi$:

$$
\begin{aligned}
R(\iota_1,j+\xi)&=R(\iota_1,j)R(\iota_1+j,\xi),\qquad R^{j+\xi}=R^j R^\xi,\\
P_\varepsilon\sigma_1^{\alpha j}&=\varepsilon^{\alpha j}P_\varepsilon,\qquad
1^\alpha=1,\quad (-1)^\alpha=\exp(\pi i\alpha).
\end{aligned}
$$

(21)

The symbol $\ast$ separates the left and right factors. We define ordered powers on expressions that retain this factorization. First keep the two branches $\varepsilon=1,-1$ separate. Within each branch, combine powers of $\mathcal{K}_\varepsilon(\iota)$ and of $\sigma_1^\alpha$ separately, keeping the projection between them. Then concatenate the right factors according to (21). In the product of two such expressions, multiply the projections separately. Since $P_\varepsilon^2=P_\varepsilon$ and $P_1P_{-1}=P_{-1}P_1=0$, only products within the same branch survive. The degrees add, and the starting index of each successive right factor advances by the total degree of the preceding factors. This operation is associative.

At degree zero, each branch contributes $P_\varepsilon\otimes I_d$, and the two contributions sum to $I_2\otimes I_d$. Appending the linear term adds one factor of $\mathcal{K}_\varepsilon(\iota)$ on the far left of each branch and increases the exponent of $\sigma_1$ to the right of the projection by $\alpha$. Induction gives

$$
\begin{aligned}
&\left[\left(\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)
(P_\varepsilon\sigma_1^\alpha\otimes I_d)\right)\ast R_1\right]^{\ast j}\\
&\qquad=\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)^j
\bigl(P_\varepsilon\sigma_1^{\alpha j}R_j\otimes I_d\bigr).
\end{aligned}
$$

(22)

In an ordinary matrix product, we cannot in general move $P_\varepsilon$ past $\mathcal{K}_\varepsilon(\iota)$ or $R(\iota_1,j)$. Dividing (22) by $j!$ and summing from $j=0$ defines the ordered exponential $\exp_{\ast}$. By (8), the exponential solution with matrix powers on the right is

$$
\begin{aligned}
Q_d(\iota)&=\exp_{\ast}\left[\left(\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)
(P_\varepsilon\sigma_1^\alpha\otimes I_d)\right)\ast R(\iota_1,1)\right]\\
&=\sum_{j=0}^{\infty}\frac{1}{j!}\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)^j
\bigl(P_\varepsilon\sigma_1^{\alpha j}R(\iota_1,j)\otimes I_d\bigr).
\end{aligned}
$$

(23)

By (9), the exponential solution with scalar powers on the right is

$$
\begin{aligned}
Q_d(\iota)&=\exp_{\ast}\left[\left(\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)
(P_\varepsilon\sigma_1^\alpha\otimes I_d)\right)\ast R\right]\\
&=\sum_{j=0}^{\infty}\frac{1}{j!}\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)^j
\bigl(P_\varepsilon\sigma_1^{\alpha j}\otimes I_d\bigr)R^j.
\end{aligned}
$$

(24)

We can also express (24) directly in terms of ordinary matrix exponentials. By (21), the factor $\varepsilon^{\alpha j}R^j$ in each branch is a scalar and can therefore be combined with $\mathcal{K}_\varepsilon(\iota)^j$. Summing each branch separately while keeping its projection on the right gives

$$
Q_d(\iota)=\sum_{\varepsilon=\pm1}
\exp\bigl(\varepsilon^\alpha R\mathcal{K}_\varepsilon(\iota)\bigr)(P_\varepsilon\otimes I_d).
$$

(25)

### 4.2 Explicit Expansion for a Single Nonzero Pair Coefficient

Suppose that $(u,v)$ is the only pair for which $c_{u,v}\ne0$, and choose the parameters as in (19). When $E\ne0$, both $\Gamma_{u,v}$ and $\Gamma_0$ occur in (5). Two nonzero scalars cannot anticommute. The construction in Section 2 allows us to take $d=2$, $\Gamma_{u,v}=\sigma_2$, and $\Gamma_0=i\sigma_1\sigma_2$. Then $Q_d$ is a matrix of order four. Substituting (5) into the linear term of (22) and using $P_1+P_{-1}=I_2$ and $\sigma_1^{-1/2}P_{-1}=-iP_{-1}$ gives

$$
\begin{aligned}
&\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)(P_\varepsilon\sigma_1^{-1/2}\otimes I_d)\\
&\qquad=c_{u,v}S_{u,v}(\iota,-1/2)\otimes\Gamma_{u,v}
+(e_1P_1-i e_{-1}P_{-1})\otimes\Gamma_0.
\end{aligned}
$$

(26)

For a single active pair, (23) and (24) therefore take the common form

$$
\begin{aligned}
Q_d(\iota)=\exp_{\ast}\Bigl[\Bigl(&c_{u,v}S_{u,v}(\iota,-1/2)\otimes\Gamma_{u,v}\\
&+(e_1P_1-i e_{-1}P_{-1})\otimes\Gamma_0\Bigr)\ast R_1\Bigr].
\end{aligned}
$$

(27)

Choosing $R_1=R(\iota_1,1)$ gives matrix powers on the right, whereas choosing $R_1=R$ gives scalar powers on the right. We compute the ordered powers in (27) using the two branches on the left-hand side of (26). When $E\ne0$, equation (19) gives $e_{-1}^2=-e_1^2$. With $e_{-1}=i e_1$, the projection factor in (27) simplifies according to $e_1P_1-i e_{-1}P_{-1}=e_1 I_2$. If $e_{-1}=-i e_1$, the same factor is $e_1\sigma_1$.

To compute the terms of all degrees, first use anticommutation to cancel $\Gamma_{u,v}\Gamma_0+\Gamma_0\Gamma_{u,v}$ in the square. Then raise the square to the power $j$. Since $e_\varepsilon^2=-\varepsilon E/\kappa$, the binomial theorem gives

$$
\begin{aligned}
\mathcal{K}_\varepsilon(\iota)^{2j}
&=\left(c_{u,v}^2 K_{u,v}(\iota)^{-1}-\frac{\varepsilon E}{\kappa}I_2\right)^j\otimes I_d\\
&=\sum_{\xi=0}^{j}\binom{j}{\xi}\left(-\frac{E}{\kappa}\right)^\xi c_{u,v}^{2(j-\xi)}
\varepsilon^\xi K_{u,v}(\iota)^{\xi-j}\otimes I_d.
\end{aligned}
$$

(28)

For the even terms, multiply on the right by $P_\varepsilon\sigma_1^{-j}$ and use $\varepsilon^\xi P_\varepsilon=\sigma_1^\xi P_\varepsilon$ to obtain $K_{u,v}(\iota)^{\xi-j}\sigma_1^{\xi-j}P_\varepsilon$. Summing over the two branches and applying (2) gives

$$
\begin{aligned}
&\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)^{2j}(P_\varepsilon\sigma_1^{-j}\otimes I_d)\\
&\qquad=\sum_{\xi=0}^{j}\binom{j}{\xi}\left(-\frac{E}{\kappa}\right)^\xi c_{u,v}^{2(j-\xi)}
S_{u,v}(\iota,\xi-j)\otimes I_d.
\end{aligned}
$$

(29)

For the odd terms, start from (28) and multiply on the right first by $\mathcal{K}_\varepsilon(\iota)$ and then by $P_\varepsilon\sigma_1^{-j-1/2}\otimes I_d$. Relative to the even terms, the particle-pair contribution lowers the exponents of $K_{u,v}$ and $\sigma_1$ by $1/2$ each. The constant term lowers only the exponent of $\sigma_1$ by $1/2$, so the factor that remains to the right of $S_{u,v}(\iota,\xi-j)$ is $e_\varepsilon\sigma_1^{-1/2}P_\varepsilon$. Summing over the two branches gives

$$
\begin{aligned}
&\sum_{\varepsilon=\pm1}\mathcal{K}_\varepsilon(\iota)^{2j+1}(P_\varepsilon\sigma_1^{-j-1/2}\otimes I_d)\\
&=\sum_{\xi=0}^{j}\binom{j}{\xi}\left(-\frac{E}{\kappa}\right)^\xi c_{u,v}^{2(j-\xi)}
\Bigl[c_{u,v}S_{u,v}(\iota,\xi-j-1/2)\otimes\Gamma_{u,v}\\
&\qquad\qquad+S_{u,v}(\iota,\xi-j)(e_1P_1-i e_{-1}P_{-1})\otimes\Gamma_0\Bigr].
\end{aligned}
$$

(30)

Multiply (29) on the right by $R_{2j}$ and divide by $(2j)!$. Likewise, multiply (30) on the right by $R_{2j+1}$ and divide by $(2j+1)!$. Summing both series from $j=0$ recovers (27). In particular, the term of degree zero is $I_2\otimes I_d$, the left factor of the linear term is given by (26), and the quadratic term is $\bigl[(c_{u,v}^2 S_{u,v}(\iota,-1)-(E/\kappa)I_2)R_2\bigr]\otimes I_d/2$. The constant term affects both the even and the odd coefficients.

If $E=0$, then $e_1=e_{-1}=0$. Once we omit the vanishing constant term, a single active pair requires only $d=1$ and $\Gamma_{u,v}=1$. In both (29) and (30), only the term with $\xi=0$ remains, so both families of solutions reduce to

$$
\begin{aligned}
Q(\iota)&=\exp_{\ast}\bigl[c_{u,v}S_{u,v}(\iota,-1/2)\ast R_1\bigr]\\
&=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}S_{u,v}(\iota,-j/2)R_j.
\end{aligned}
$$

(31)

### 4.3 Verification by Substitution and the Case of Zero Potential

When at least one pair is active, choose the parameters in (23) and (24) according to (19). Apply (14) and (20) to each branch, then use (15) to restore the shift in the starting index. This gives

$$
\begin{aligned}
\nabla^2 Q_{d,\varepsilon}(\iota)
&=\kappa\varepsilon\mathcal{K}_\varepsilon(\iota)^2 Q_{d,\varepsilon}(\iota)\\
&=-\varepsilon\bigl(V(\iota)\sigma_1\otimes I_d\bigr)Q_{d,\varepsilon}(\iota)-E Q_{d,\varepsilon}(\iota)\\
&=-\bigl(V(\iota)\otimes I_d\bigr)Q_{d,\varepsilon}(\iota+1)-E Q_{d,\varepsilon}(\iota).
\end{aligned}
$$

(32)

Adding the two branches gives (16). The convergence estimates in Section 2 justify the termwise differentiation above.

If $c_{u,v}=0$ for every pair and $V=0$, take $d=1$, $\Gamma_0=1$, and $\alpha=0$. Section 3 gives $\kappa e_\varepsilon^2+E=0$. If we choose the same root $e_1=e_{-1}=e$ for both branches, then $e_1^jP_1+e_{-1}^jP_{-1}=e^j I_2$. Equations (23) and (24) give, respectively,

$$
\begin{aligned}
Q(\iota)&=\exp_{\ast}\bigl[eR(\iota_1,1)\bigr]
=\sum_{j=0}^{\infty}\frac{e^j}{j!}R(\iota_1,j),\\
Q(\iota)&=\exp(eR)I_2
=\sum_{j=0}^{\infty}\frac{e^j}{j!}R^j I_2.
\end{aligned}
$$

(33)

Each line uses the corresponding value of $\kappa$ from (13). The first line uses an ordered matrix product, whereas $R$ in the second line is a scalar. If the two branches use opposite nonzero roots, the odd terms retain the difference of the projections, $P_1-P_{-1}=\sigma_1$.

## 5. The First-Order Partial Differential Equation in the Scalar Case

Let the differential order and the matrix order both be $n$, and write the differential term in (1) as $\sum_{k=1}^N(\partial_{x_k}^n+\partial_{y_k}^n)Q(\iota)$. With $n=q=1$ and $\sigma_1=\sigma_2=1$, this term becomes $\nabla Q(\iota)$. Under the phase convention $q^a=\exp(2\pi i a)$, every integer $\iota$ satisfies $q^\iota=1$. Thus (2) is independent of the starting index, and the resulting solution satisfies $Q(\iota+1)=Q(\iota)=Q$. In (6), $q^{\iota_1+\xi}=q^{\iota_1}$. Absorbing the fixed factor $q^{\iota_1}$ into the y-coordinate weights gives $R_j=R^j$ for both choices of right factor.

Equation (7) gives $P_1=1$ and $P_{-1}=0$, so only the branch with $\varepsilon=1$ remains. In the first line of (5), first set $d=1$ and $\Gamma_{u,v}=\Gamma_0=1$. Add the terms before taking ordinary scalar powers as in (8) and (9). The constant $e_1$ enters the linear term directly. Each power retains all cross terms, and we determine the coefficients from the first-order equation. Wherever the scalar bases for all active pairs are nonzero, fix local branches of their powers. Equation (2) then gives

$$
\begin{aligned}
S_1&=\sum_{u<v}c_{u,v}(x_u-x_v+y_u-y_v)^\alpha+e_1,\qquad S_j=S_1^j,\\
Q&=\sum_{j=0}^{\infty}\frac{1}{j!}S_1^j R^j=\exp(S_1R).
\end{aligned}
$$

(34)

For the linear function $R$ in (6), the sum of its first partial derivatives determines $\kappa$. The corresponding first-order equation and its parameters are

$$
\begin{aligned}
&\nabla Q+(V+E)Q=0,\qquad V=\sum_{u<v}\frac{C_{u,v}}{x_u-x_v+y_u-y_v},\\
&\kappa=\nabla R=\sum_{k=1}^N(p_k+p_{N+k})\ne 0.
\end{aligned}
$$

(35)

Since $\nabla(x_u-x_v+y_u-y_v)=0$ and $E$ is constant, we have $\nabla V=0$ and $\nabla S_j=0$. The exponential series converges absolutely and uniformly on every compact subset of the chosen neighborhood. Its terms are holomorphic, so we may differentiate term by term. Using $\nabla R^j=j\kappa R^{j-1}$ for $j\ge 1$ in (34) gives

$$
\nabla Q=\kappa\sum_{j=0}^{\infty}\frac{1}{j!}S_{j+1}R^j=\kappa S_1Q.
$$

(36)

Since $Q=\exp(S_1R)\ne 0$, equation (35) is equivalent to $\kappa S_1=-(V+E)$. If at least one pair is active, the denominators vanish on distinct hyperplanes, so $V$ does not vanish identically. Scale all coordinates by the same positive factor close to $1$. To cancel the contribution of $V$, which is homogeneous of degree $-1$, we must have $\alpha=-1$. Comparing the coefficients of the simple poles pair by pair gives $c_{u,v}=-C_{u,v}/\kappa$. Comparing the constant terms gives $e_1=-E/\kappa$. The resulting first-order recurrence is $\kappa S_{j+1}=-(V+E)S_j$, with initial value $S_0=1$. Thus $Q$ reduces to the ordinary exponential series

$$
Q=\sum_{j=0}^{\infty}\frac{1}{j!}\left(-\frac{V+E}{\kappa}\right)^j R^j
=\exp\left(-\frac{(V+E)R}{\kappa}\right).
$$

(37)

Substituting $S_1=-(V+E)/\kappa$ into (36) gives $\nabla Q+(V+E)Q=(\kappa S_1+V+E)Q=0$. The ordinary power series in (37) therefore gives an analytic solution of (35) on any open set where the potential is defined.
