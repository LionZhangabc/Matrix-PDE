# Lifted Series and Ordered Exponential Solutions for a Two-Dimensional Many-Particle Equation with a Central Matrix Potential

**Abstract.** We consider inverse-distance interactions among finitely many particles in two dimensions. Pairwise anticommuting auxiliary matrices eliminate cross terms between distinct particle pairs when we square the matrix sum. We construct two families of lifted series, one with matrix powers on the right and the other with scalar powers on the right. Assume that at least one pair is active and that the two particles in each active pair have equal weights in each coordinate direction. Using a shift identity for the sum of pure second derivatives and comparing coefficients pair by pair, we show that either series satisfies the lifted equation if and only if $\kappa\ne 0$, $\alpha=-1/2$, and $c_{u,v}^2=-q_uq_v/\kappa$. Combining powers separately in the left and right factors yields two ordered exponential representations. For a single active pair, the left factor in the term indexed by $j$ is $c_{u,v}^j S_{u,v}(\iota,\alpha j)$. When $n=q=1$ and the differential operator is of first order, both series reduce to the ordinary exponential series and give an analytic solution of the corresponding first-order equation.

**Zhang L et al.** (December 23, 2026)

**Author contribution statement.** I led the development of the central idea and the overall approach to the derivation. ChatGPT derived the tensor lift and the individual formulas, verified the results numerically, and wrote the manuscript.

## 1. The Equation and Ordered Products for Particle Pairs

Let $N\ge 1$ be the number of particles, and let $(x_1,\ldots,x_N,y_1,\ldots,y_N)$ be $2N$ independent real coordinates. For particle $u$, the charge $q_u$ is a prescribed real number. Set $C_{u,v}=q_uq_v$. Take the matrix order to be $n=2$ and the commutation phase to be $q=-1$, with the convention $q^a=\exp(\pi i a)$. The constant complex matrices satisfy $\sigma_1^2=\sigma_2^2=I_2$ and $q\sigma_1\sigma_2=\sigma_2\sigma_1$. For $\iota\in\mathbb Z$, consider

$$
\begin{aligned}
&\nabla^2Q(\iota)+V(\iota)Q(\iota+1)=0,\\
&\nabla=\sum_{k=1}^N(\partial_{x_k}+\partial_{y_k}),\qquad
\nabla^2=\sum_{k=1}^N(\partial_{x_k}^2+\partial_{y_k}^2),\\
&V(\iota)=\sum_{u<v}V_{u,v}(\iota),\\
&V_{u,v}(\iota)=C_{u,v}\bigl[\sigma_1(x_u-x_v)+q^{\iota+1}\sigma_2(y_u-y_v)\bigr]^{-1},\\
&V_{u,v}(\iota)^2=\frac{C_{u,v}^2}{(x_u-x_v)^2+(y_u-y_v)^2}\,I_2.
\end{aligned}
$$

(1)

In (1), $\nabla$ denotes the sum of all first partial derivatives, and $\nabla^2$ denotes the sum of the pure second partial derivatives. In particular, $\nabla^2$ contains no mixed derivatives and therefore differs from applying $\nabla$ twice. Since $\sigma_1\sigma_2+\sigma_2\sigma_1=0$ and $q^{2(\iota+1)}=1$, the square of the matrix in brackets is $[(x_u-x_v)^2+(y_u-y_v)^2]I_2$. Inverting this expression and multiplying by $C_{u,v}^2$ gives the square of the potential matrix for a single pair.

The sum over particle pairs runs over $1\le u<v\le N$. Terms with zero coefficients are omitted from the potential before any matrix inversion. On a nonempty open set where (1) is defined, we extend the potential matrix to $V(\iota)\otimes I_d$ and seek a matrix solution of order $2d$, denoted by $Q_d(\iota)$, where $d$ is the order of the auxiliary matrices. If $C_{u,v}=0$ for every pair, as in the case $N=1$, it suffices to take $d=1$ and $Q_d(\iota)=I_2$. In what follows, assume that at least one pair satisfies $C_{u,v}\ne 0$.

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

Start with auxiliary matrices of order $d=1$. If the number of active pairs is odd, the initial family consists only of the one-dimensional identity matrix $1$; if it is even, the initial family is empty. At each step, replace every matrix $\Gamma$ in the family by $\sigma_1\otimes\Gamma$, adjoin $\sigma_2\otimes I_d$ and $i\sigma_1\sigma_2\otimes I_d$, and then double $d$. Stop when the number of matrices equals the number of active pairs. Assign one matrix to each active pair and denote it by $\Gamma_{u,v}$. For example, if all three pairs of three particles are active, the auxiliary matrices are $\sigma_1,\sigma_2,i\sigma_1\sigma_2$, and $d=2$.

The three matrices $\sigma_1,\sigma_2,i\sigma_1\sigma_2$ anticommute pairwise, and each squares to $I_2$. The second tensor factor preserves the relations among the original matrices, while the first ensures that each new matrix anticommutes with all the others. Induction gives

$$
\Gamma_{u,v}^2=I_d,\qquad
\Gamma_{u,v}\Gamma_{a,b}+\Gamma_{a,b}\Gamma_{u,v}=0\qquad ((u,v)\ne(a,b)).
$$

(4)

By (2), $K_{u,v}(\iota)^\alpha=S_{u,v}(\iota,\alpha)\sigma_1^{-\alpha}$. These matrices are diagonal in the common eigenbasis. In the ordinary square of the sum in the first line below, any two distinct active pairs contribute cross terms in both orders. The first tensor factors of these terms coincide, and the second tensor factors sum to zero by (4). Hence

$$
\begin{aligned}
\mathcal{K}(\iota)&=\sum_{u<v}c_{u,v} K_{u,v}(\iota)^\alpha\otimes\Gamma_{u,v},\\
\mathcal{K}(\iota)^2&=\left(\sum_{u<v}c_{u,v}^2 K_{u,v}(\iota)^{2\alpha}\right)\otimes I_d.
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

### 2.1 Right Multiplication by Matrix Powers (Ordered Products)

Place $\sigma_1^{\alpha j}$ to the right of the lifted matrix power, then multiply on the right by the ordered matrix product in (6). This gives the following series of matrices of order $2d$:

$$
Q_d(\iota)=\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}(\iota)^j
\bigl(\sigma_1^{\alpha j}[R(\iota_1,1)\sigma_1^{-1}]^j \sigma_1^j\otimes I_d\bigr).
$$

(7)

### 2.2 Right Multiplication by Scalar Powers

Taking the ordinary powers of the scalar $R$ in (6) as the right factors gives

$$
Q_d(\iota)=\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}(\iota)^j
\bigl(\sigma_1^{\alpha j}\otimes I_d\bigr)R^j.
$$

(8)

In what follows, $R_j$ denotes either $R(\iota_1,j)$ or $R^j$, according to the choice of right factor. Each term is holomorphic in the chosen complex neighborhood. On every compact subset, the norms of $\mathcal{K}(\iota)^j$, $\sigma_1^{\alpha j}$, and $R_j$ grow at most geometrically. The factorial denominators ensure absolute and locally uniform convergence, so we may differentiate term by term.

## 3. Sums of First and Second Partial Derivatives and Determination of the Coefficients

Temporarily suppress the starting index $\iota$. Differentiating entry by entry in the common eigenbasis gives $\partial_{x_u}K_{u,v}^\alpha=-\partial_{x_v}K_{u,v}^\alpha=\alpha K_{u,v}^{\alpha-1}$. All other partial derivatives with respect to the $x$-coordinates vanish. For each $k$, the matrix product rule gives

$$
\begin{aligned}
\partial_{y_k}K_{u,v}^\alpha&=q^\iota \sigma_2\sigma_1^{-1}\partial_{x_k}K_{u,v}^\alpha,\\
\partial_{x_k}\mathcal{K}^j&=\sum_{\xi=0}^{j-1}\mathcal{K}^\xi(\partial_{x_k}\mathcal{K})\mathcal{K}^{j-1-\xi},\\
\partial_{y_k}\mathcal{K}^j&=(q^\iota \sigma_2\sigma_1^{-1}\otimes I_d)\partial_{x_k}\mathcal{K}^j.
\end{aligned}
$$

(9)

For $j=0$, the empty sum is zero. The third line of (9) uses the fact that $q^\iota \sigma_2\sigma_1^{-1}\otimes I_d$ commutes with $\mathcal{K}$. For each pair, the two derivatives with respect to the x-coordinates cancel, as do those with respect to the y-coordinates. Thus $\nabla K_{u,v}^\alpha=0$, and the product rule gives $\nabla \mathcal{K}^j=0$. Since $q^\iota \sigma_2\sigma_1^{-1}$ squares to $-I_2$, differentiating once more with respect to $y_k$ and interchanging the order of mixed derivatives gives $\partial_{y_k}^2 K_{u,v}^\alpha=-\partial_{x_k}^2 K_{u,v}^\alpha$ and $\partial_{y_k}^2\mathcal{K}^j=-\partial_{x_k}^2\mathcal{K}^j$. Summing over $k$ shows that the sums of pure second derivatives vanish. In particular, setting $\alpha=1$ gives $\nabla K_{u,v}=\nabla^2 K_{u,v}=0$.

By (2), both derivative sums still vanish after multiplying $K_{u,v}(\iota)^\alpha$ on the right by the constant matrix $\sigma_1^\alpha$. Sum the second and third lines of (9) using the x- and y-coordinate weights, respectively. The contributions from each pair contain the factors $p_u-p_v$ and $p_{N+u}-p_{N+v}$, respectively, both of which vanish by the equal-weight assumption. Thus

$$
\begin{aligned}
&\nabla K_{u,v}^\alpha=0,\qquad \nabla^2 K_{u,v}^\alpha=0,\\
&\nabla S_{u,v}(\iota,\alpha)=0,\qquad \nabla^2 S_{u,v}(\iota,\alpha)=0,\\
&\nabla \mathcal{K}^j=0,\qquad \nabla^2 \mathcal{K}^j=0,\\
&\sum_{k=1}^N p_k\partial_{x_k}\mathcal{K}^j=
\sum_{k=1}^N p_{N+k}\partial_{y_k}\mathcal{K}^j=0.
\end{aligned}
$$

(10)

In (6), $R(\iota_1,1)\sigma_1^{-1}$ and all its partial derivatives are linear combinations of $I_2$ and $\sigma_2\sigma_1^{-1}$, so they commute with one another. Hence, for $j\ge 1$,

$$
\begin{aligned}
\partial_{x_k}R(\iota_1,j)&=jp_kR(\iota_1,j-1)\sigma_1,\\
\partial_{y_k}R(\iota_1,j)&=jp_{N+k}q^{\iota_1}\sigma_2\sigma_1^{-1}R(\iota_1,j-1)\sigma_1,\\
\partial_{x_k}R^j&=jp_kR^{j-1},\qquad \partial_{y_k}R^j=jp_{N+k}R^{j-1}.
\end{aligned}
$$

(11)

Differentiating once more and using $(q^{\iota_1}\sigma_2\sigma_1^{-1})^2=-q^{2\iota_1}I_2$ and $\sigma_1^2=I_2$, we obtain, for $j\ge 2$,

$$
\begin{aligned}
\nabla^2R_j&=j(j-1)\kappa R_{j-2},\\
\kappa&=\sum_{k=1}^N(p_k^2-q^{2\iota_1}p_{N+k}^2)\qquad [R_j=R(\iota_1,j)],\\
\kappa&=\sum_{k=1}^N(p_k^2+p_{N+k}^2)\qquad\qquad [R_j=R^j].
\end{aligned}
$$

(12)

The squares of the complex weights in (12) are algebraic squares, not squared moduli. Apply the second-order product rule to (7) or (8). When both derivatives act on $\mathcal{K}^j$, their sum vanishes by (10). When one derivative acts on each factor, all factors in (11) except the weights are independent of $k$. Factoring them out on the right in their original order leaves precisely the weighted sums of derivatives in (10). Thus only the second derivatives of $R_j$ contribute. The constant and linear terms contribute nothing. Simplifying the factorial in the term of index $j+2$ gives

$$
\begin{aligned}
\nabla^2Q_d(\iota)
&=\kappa\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}(\iota)^{j+2}\bigl(\sigma_1^{\alpha(j+2)}R_j\otimes I_d\bigr)\\
&=\kappa\mathcal{K}(\iota)^2(\sigma_1^{2\alpha}\otimes I_d)Q_d(\iota+2\alpha)\\
&=\kappa\left[\left(\sum_{u<v}c_{u,v}^2 S_{u,v}(\iota,2\alpha)\right)\otimes I_d\right]Q_d(\iota+2\alpha).
\end{aligned}
$$

(13)

To pass from the first line to the second, keep $\mathcal{K}(\iota)^2$ on the far left. Since $2\alpha$ is an integer, (3) gives $\mathcal{K}(\iota)^j(\sigma_1^{2\alpha}\otimes I_d)=(\sigma_1^{2\alpha}\otimes I_d)\mathcal{K}(\iota+2\alpha)^j$, with no shift in the right factor $R_j$. The third line follows from (5) and (2).

We require $\nabla^2Q_d(\iota)+(V(\iota)\otimes I_d)Q_d(\iota+1)=0$. If $p_k\ne 0$ for some index, translate all particles with x-coordinate weight $p_k$ by the same amount in the $x$-direction. For each active pair, either both particles move or neither does. Hence $V$ and, for every starting index, $\mathcal{K}$ remain unchanged, whereas $\sum_k p_kx_k$ varies with the displacement at a constant nonzero rate. Apply an independent translation of the same kind in the $y$-direction. If all weights in either direction vanish, the corresponding weighted sum is already zero.

After substitution of (13) into the lifted equation, only the right factors vary with the displacements. By local uniform convergence in (7) and (8), the resulting series are entire functions of the displacements. The identity holds for small real displacements and therefore extends to complex displacements, one variable at a time. We can thus make both weighted coordinate sums vanish simultaneously. All right factors with $j\ge 1$ then vanish, and both shifted series reduce to $I_2\otimes I_d$. Hence

$$
\kappa\sum_{u<v}c_{u,v}^2 S_{u,v}(\iota,2\alpha)
=-\sum_{u<v}C_{u,v}S_{u,v}(\iota,-1).
$$

(14)

Since $2\alpha$ is an integer, both sides of (14) are rational matrix functions. Clearing denominators turns the equality on a nonempty open set into a polynomial identity. Set $y_1=\cdots=y_N=0$ and keep the coordinates $x_k$ as independent variables. Then $S_{u,v}(\iota,2\alpha)=(x_u-x_v)^{2\alpha}\sigma_1^{2\alpha}$. For any $u<v$, expand in partial fractions with respect to $x_u$, treating all other x-coordinates as parameters. Only that pair can contribute a term whose denominator contains the factor $x_u-x_v$. Thus, if at least one pair satisfies $C_{u,v}\ne 0$, the right-hand side does not vanish identically, so $\kappa\ne 0$. The two sides are homogeneous in all the x-coordinates of degrees $2\alpha$ and $-1$, respectively. Hence $2\alpha=-1$. Comparing the coefficients of $(x_u-x_v)^{-1}$ pair by pair gives

$$
\boxed{\kappa\ne 0,\qquad \alpha=-\frac{1}{2},\qquad c_{u,v}^2=-C_{u,v}/\kappa=-q_uq_v/\kappa.}
$$

(15)

Conversely, substituting (15) into (13) and using $Q_d(\iota-1)=Q_d(\iota+1)$ gives the lifted equation. Thus, if at least one pair is active and the equal-weight assumption holds, (15) is necessary and sufficient for the series in (7) or (8) to satisfy the lifted equation. The sign of each nonzero square root can be chosen independently. For example, setting $p_k=p_{N+k}=1/\sqrt{2N}$ and $\iota_1=1/2$ gives $\kappa=1$ for both choices of right factor.

## 4. Exponential Representations for Right Multiplication by Matrix and Scalar Powers

### 4.1 The Power Rule for the Ordered Exponential

The series in (7) and (8) have the same left factors. By (2) and (5), the left factor of the linear term is $\mathcal{K}(\iota)(\sigma_1^\alpha\otimes I_d)=\sum_{u<v}c_{u,v}S_{u,v}(\iota,\alpha)\otimes\Gamma_{u,v}$. The corresponding right factor $R_1$ is $R(\iota_1,1)$ in the first series and $R$ in the second. For matrices of order $2d$, right multiplication by $R(\iota_1,j)$ means right multiplication by $R(\iota_1,j)\otimes I_d$, whereas the scalar $R^j$ multiplies the matrix directly.

First consider the powers on the right. Split the ordered product in (6) after the first $j$ factors. The first phase in the second part is $q^{\iota_1+j}$. Thus, for nonnegative integers $j,\xi$, we have

$$
\begin{aligned}
R(\iota_1,j+\xi)&=R(\iota_1,j)R(\iota_1+j,\xi),\\
R^{j+\xi}&=R^jR^\xi.
\end{aligned}
$$

(16)

The symbol $\ast$ separates the left and right factors. We define ordered powers on expressions that retain this factorization. On the left, combine powers of $\mathcal{K}(\iota)$ and of $\sigma_1^\alpha$ separately. On the right, concatenate the products according to (16). Combining terms of degrees $j$ and $\xi$ gives the factors $\mathcal{K}(\iota)^{j+\xi}$ and $\sigma_1^{\alpha(j+\xi)}$ on the left and $R_{j+\xi}$ on the right. When three terms are combined, the starting index of each depends only on the total degree of the preceding terms. The result is therefore independent of the grouping. Starting with the degree-zero term $I_2\otimes I_d$, we successively append the linear term to obtain

$$
\left[\mathcal{K}(\iota)(\sigma_1^\alpha\otimes I_d)\ast R_1\right]^{\ast j}
=\mathcal{K}(\iota)^j\bigl(\sigma_1^{\alpha j}R_j\otimes I_d\bigr).
$$

(17)

In (17), we interpret the scalar power on the right as $R^j I_2$. Dividing each ordered power by $j!$ and summing from $j=0$ defines the ordered exponential $\exp_{\ast}$. For right multiplication by matrix powers, (6) and (7) give

$$
\begin{aligned}
Q_d(\iota)&=\exp_{\ast}\left[\left(\sum_{u<v}c_{u,v}S_{u,v}(\iota,\alpha)\otimes\Gamma_{u,v}\right)\ast R(\iota_1,1)\right]\\
&=\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}(\iota)^j
\bigl(\sigma_1^{\alpha j}R(\iota_1,j)\otimes I_d\bigr).
\end{aligned}
$$

(18)

For right multiplication by scalar powers, (8) gives

$$
\begin{aligned}
Q_d(\iota)&=\exp_{\ast}\left[\left(\sum_{u<v}c_{u,v}S_{u,v}(\iota,\alpha)\otimes\Gamma_{u,v}\right)\ast R\right]\\
&=\sum_{j=0}^{\infty}\frac{1}{j!}\mathcal{K}(\iota)^j
\bigl(\sigma_1^{\alpha j}\otimes I_d\bigr)R^j.
\end{aligned}
$$

(19)

In (19), the two eigenvalues of $\sigma_1$ and the logarithm branches chosen in Section 1 give $\sigma_1^{\alpha j}=(I_2+\sigma_1)/2+q^{\alpha j}(I_2-\sigma_1)/2$. Summing the two contributions separately expresses the same solution in terms of ordinary matrix exponentials:

$$
\begin{aligned}
Q_d(\iota)={}&\frac{1}{2}\exp\bigl(R\mathcal{K}(\iota)\bigr)\bigl[(I_2+\sigma_1)\otimes I_d\bigr]\\
&+\frac{1}{2}\exp\bigl(q^\alpha R\mathcal{K}(\iota)\bigr)\bigl[(I_2-\sigma_1)\otimes I_d\bigr].
\end{aligned}
$$

(20)

Each spectral projection stands to the right of its corresponding exponential. Section 2 establishes the convergence of (18) and (19). With the respective values of $\kappa$ from (12) and the conditions in (15), equation (13) shows that both ordered exponentials satisfy the lifted equation.

### 4.2 Two Exponential Solutions for a Single Nonzero Pair Coefficient

Suppose that $(u,v)$ is the only pair for which $c_{u,v}\ne0$. The construction in Section 2 gives $d=1$ and $\Gamma_{u,v}=1$, so $Q_d(\iota)=Q(\iota)$. By (5), $\mathcal{K}(\iota)=c_{u,v}K_{u,v}(\iota)^\alpha$. Since all powers of the same base matrix use the same branch of the logarithm, the left factor in (17) simplifies to

$$
\begin{aligned}
\mathcal{K}(\iota)^j\sigma_1^{\alpha j}
&=c_{u,v}^j\bigl[K_{u,v}(\iota)^\alpha\bigr]^j\sigma_1^{\alpha j}\\
&=c_{u,v}^j K_{u,v}(\iota)^{\alpha j}\sigma_1^{\alpha j}
=c_{u,v}^j S_{u,v}(\iota,\alpha j).
\end{aligned}
$$

(21)

Substituting (21) into (18) gives the solution with matrix powers on the right:

$$
\begin{aligned}
Q(\iota)&=\exp_{\ast}\bigl[c_{u,v}S_{u,v}(\iota,\alpha)\ast R(\iota_1,1)\bigr]\\
&=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}S_{u,v}(\iota,\alpha j)R(\iota_1,j).
\end{aligned}
$$

(22)

Substituting (21) into (19) gives the solution with scalar powers on the right:

$$
\begin{aligned}
Q(\iota)&=\exp_{\ast}\bigl[c_{u,v}S_{u,v}(\iota,\alpha)\ast R\bigr]\\
&=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}S_{u,v}(\iota,\alpha j)R^j.
\end{aligned}
$$

(23)

Both series have the same term of degree zero, $I_2$. The quadratic term in (22) is $c_{u,v}^2 S_{u,v}(\iota,2\alpha)R(\iota_1,1)R(\iota_1+1,1)/2$, whereas that in (23) is $c_{u,v}^2 S_{u,v}(\iota,2\alpha)R^2/2$. In general, $S_{u,v}(\iota,2\alpha)\ne S_{u,v}(\iota,\alpha)^2$ because $\sigma_1^\alpha$ and $K_{u,v}(\iota)^\alpha$ need not commute. Thus the definition of $\exp_{\ast}$ must retain the factorization in (17).

### 4.3 Shifting the Starting Index and Verifying the Equation

For (22) and (23), equations (10) through (12) show that the only contribution to the sum of pure second derivatives comes from lowering the degree of the right factor by two. Since $2\alpha$ is an integer, we can use (3) to move $\sigma_1^{2\alpha}$ past $K_{u,v}(\iota+2\alpha)^{\alpha j}$, obtaining

$$
\begin{aligned}
S_{u,v}(\iota,2\alpha)S_{u,v}(\iota+2\alpha,\alpha j)
&=K_{u,v}(\iota)^{2\alpha}K_{u,v}(\iota)^{\alpha j}\sigma_1^{\alpha(j+2)}\\
&=S_{u,v}(\iota,\alpha(j+2)).
\end{aligned}
$$

(24)

Thus $R_j$ retains its original starting index, while the order $\alpha(j+2)$ on the left splits into $2\alpha$ and $\alpha j$. Set $\alpha=-1/2$ and $\kappa c_{u,v}^2=-C_{u,v}$. Equation (3) and periodicity with period two in the starting index then give

$$
\begin{aligned}
\nabla^2Q(\iota)
&=\kappa\sum_{j=0}^{\infty}\frac{c_{u,v}^{j+2}}{j!}S_{u,v}(\iota,\alpha(j+2))R_j\\
&=\kappa c_{u,v}^2 S_{u,v}(\iota,2\alpha)Q(\iota+2\alpha)\\
&=-C_{u,v}S_{u,v}(\iota,-1)Q(\iota-1)=-V(\iota)Q(\iota+1).
\end{aligned}
$$

(25)

Hence (22) and (23) each give a local analytic solution of (1).

## 5. The First-Order Partial Differential Equation in the Scalar Case

Let the differential order and the matrix order both be $n$, and write the differential term in (1) as $\sum_{k=1}^N(\partial_{x_k}^n+\partial_{y_k}^n)Q(\iota)$. With $n=q=1$ and $\sigma_1=\sigma_2=1$, this term becomes $\nabla Q(\iota)$. Under the phase convention $q^a=\exp(2\pi i a)$, every integer $\iota$ satisfies $q^\iota=1$. Thus (2) is independent of the starting index, and the resulting solution satisfies $Q(\iota+1)=Q(\iota)=Q$. In (6), $q^{\iota_1+\xi}=q^{\iota_1}$. Absorbing the fixed factor $q^{\iota_1}$ into the y-coordinate weights gives $R_j=R^j$ for both choices of right factor.

In the first line of (5), first set $d=1$ and $\Gamma_{u,v}=1$. Add the terms before taking ordinary scalar powers as in (7) and (8), retaining all cross terms between distinct particle pairs. We determine the coefficients from the first-order equation. Wherever the scalar bases for all active pairs are nonzero, fix local branches of their powers. Equation (2) then gives

$$
\begin{aligned}
S_1&=\sum_{u<v}c_{u,v}(x_u-x_v+y_u-y_v)^\alpha,\qquad S_j=S_1^j,\\
Q&=\sum_{j=0}^{\infty}\frac{1}{j!}S_1^j R^j=\exp(S_1R).
\end{aligned}
$$

(26)

For the linear function $R$ in (6), the sum of its first partial derivatives determines $\kappa$. The corresponding first-order equation and its parameters are

$$
\begin{aligned}
&\nabla Q+VQ=0,\qquad V=\sum_{u<v}\frac{C_{u,v}}{x_u-x_v+y_u-y_v},\\
&\kappa=\nabla R=\sum_{k=1}^N(p_k+p_{N+k})\ne 0.
\end{aligned}
$$

(27)

Since $\nabla(x_u-x_v+y_u-y_v)=0$, we have $\nabla V=0$ and $\nabla S_j=0$. The exponential series converges absolutely and uniformly on every compact subset of the chosen neighborhood. Its terms are holomorphic, so we may differentiate term by term. Using $\nabla R^j=j\kappa R^{j-1}$ for $j\ge 1$ in (26) gives

$$
\nabla Q=\kappa\sum_{j=0}^{\infty}\frac{1}{j!}S_{j+1}R^j=\kappa S_1Q.
$$

(28)

Since $Q=\exp(S_1R)\ne 0$, equation (27) is equivalent to $\kappa S_1=-V$. If at least one pair is active, the denominators vanish on distinct hyperplanes, so $V$ does not vanish identically. Scale all coordinates by the same positive factor close to $1$. Comparing the degrees of homogeneity on the two sides gives $\alpha=-1$. Comparing the coefficients of the simple poles pair by pair then gives $c_{u,v}=-C_{u,v}/\kappa$. The resulting first-order recurrence is $\kappa S_{j+1}=-V S_j$, with initial value $S_0=1$. Thus $Q$ reduces to the ordinary exponential series

$$
Q=\sum_{j=0}^{\infty}\frac{1}{j!}\left(-\frac{V}{\kappa}\right)^j R^j
=\exp\left(-\frac{V R}{\kappa}\right).
$$

(29)

Substituting $S_1=-V/\kappa$ into (28) gives $\nabla Q+VQ=(\kappa S_1+V)Q=0$. The ordinary power series in (29) therefore gives an analytic solution of (27) on any open set where the potential is defined.
