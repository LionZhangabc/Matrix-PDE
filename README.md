# Matrix Potentials and Ordered Exponential Solutions for Two-Dimensional Many-Particle PDEs

**English** | [简体中文](README_zh.md)

Dirac used anticommuting matrices to linearize the relativistic energy-momentum relation. We apply this idea to the **potential** in a two-dimensional many-particle PDE, representing each inverse-distance interaction by a matrix with no explicit square root.

The key is a matrix power function $S_{u,v}$ that retains its form under differentiation. Its first partial derivatives sum to zero, as do its pure second partial derivatives. With equal weights for the two particles in each interacting pair, the Laplacian acts only on the right factor of each term in the ordered exponential. For $\alpha=-1/2$, lowering the right power by two lets us factor out exactly the inverse power that appears in the potential.

**Scope: The locally analytic exponential solutions constructed here form specific families and do not exhaust the solution space.**

## From inverse distance to a matrix potential

Let $C_{u,v}=q_uq_v$ be the product of the charges of particles $u$ and $v$. Choose anticommuting matrices $\sigma_1,\sigma_2$ with $\sigma_1^2=\sigma_2^2=I_2$. Set $q=-1$ and use $q^a=\exp(\pi i a)$. For $\iota\in\mathbb{Z}$ and distinct particle positions, the pair potential and its square are

$$
\begin{aligned}
V_{u,v}(\iota)
&=C_{u,v}\bigl[\sigma_1(x_u-x_v)+q^{\iota+1}\sigma_2(y_u-y_v)\bigr]^{-1},\\
V_{u,v}(\iota)^2
&=\left(\frac{C_{u,v}}{\sqrt{(x_u-x_v)^2+(y_u-y_v)^2}}\right)^2 I_2.
\end{aligned}
$$

Anticommutation cancels the cross terms in the square. For $N$ particles, summing the nonzero pair potentials gives $V(\iota)=\sum_{u<v}V_{u,v}(\iota)$. With $E$ constant, the equation and differential operators are

$$
\begin{aligned}
&\nabla^2Q(\iota)+V(\iota)Q(\iota+1)+EQ(\iota)=0,\\
&\nabla=\sum_{k=1}^N(\partial_{x_k}+\partial_{y_k}),\qquad
\nabla^2=\sum_{k=1}^N(\partial_{x_k}^2+\partial_{y_k}^2).
\end{aligned}
$$

Here $\nabla$ denotes a sum of first derivatives, not a gradient vector. The Laplacian $\nabla^2$ is not the result of applying $\nabla$ twice.

## How differentiation preserves the form of the matrix power

Away from particle collisions, choose compatible local branches of the logarithm as in the first paper. For $2\alpha\in\mathbb{Z}$, define

$$
\begin{aligned}
K_{u,v}(\iota)&=(x_u-x_v)I_2+q^\iota(y_u-y_v)\sigma_2\sigma_1^{-1},\\
S_{u,v}(\iota,\alpha)&=K_{u,v}(\iota)^\alpha\sigma_1^\alpha.
\end{aligned}
$$

At $\alpha=-1$, the pair potential is $V_{u,v}(\iota)=C_{u,v}S_{u,v}(\iota,-1)$. For general $\alpha$, differentiation lowers the order by one and gives a member of the same family multiplied by constant factors:

$$
\begin{aligned}
\partial_{x_u}S_{u,v}(\iota,\alpha)
&=-\partial_{x_v}S_{u,v}(\iota,\alpha)
=\alpha S_{u,v}(\iota,\alpha-1)\sigma_1,\\
\partial_{y_k}S_{u,v}(\iota,\alpha)
&=q^\iota\sigma_2\sigma_1^{-1}\partial_{x_k}S_{u,v}(\iota,\alpha).
\end{aligned}
$$

**First derivatives cancel between particles.** Since $S_{u,v}$ depends only on coordinate differences, differentiating with respect to the two particles' coordinates in the same direction gives opposite signs.

**Pure second derivatives cancel between directions for each particle.** Since $(q^\iota\sigma_2\sigma_1^{-1})^2=-I_2$, differentiating once more gives $\partial_{y_k}^2S_{u,v}=-\partial_{x_k}^2S_{u,v}$. Thus

$$
\nabla S_{u,v}(\iota,\alpha)=0,\qquad
\nabla^2 S_{u,v}(\iota,\alpha)=0.
$$

## Building the ordered exponential with matrix powers on the right

Take $E=0$ and a single interacting pair $(u,v)$. Choose complex constants $p_1,\ldots,p_{2N}$ and $\iota_1$, with equal weights for the two particles in each direction: $p_u=p_v$ and $p_{N+u}=p_{N+v}$. Define

$$
\begin{aligned}
R(\iota_1,1)&=\sigma_1\sum_{k=1}^N p_kx_k+q^{\iota_1}\sigma_2\sum_{k=1}^N p_{N+k}y_k,\\
R(\iota_1,j)&=\prod_{\xi=0}^{j-1}R(\iota_1+\xi,1)
=\bigl[R(\iota_1,1)\sigma_1^{-1}\bigr]^j\sigma_1^j.
\end{aligned}
$$

Multiply the factors from left to right in increasing order of $\xi$, with empty product $I_2$. For a constant $c_{u,v}$ to be determined, pair the matrix power on the left with the ordered product on the right:

$$
\begin{aligned}
Q(\iota)
&=\exp_{\ast}\bigl[c_{u,v}S_{u,v}(\iota,\alpha)\ast R(\iota_1,1)\bigr]\\
&=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}S_{u,v}(\iota,\alpha j)R(\iota_1,j).
\end{aligned}
$$

The notation $\exp_{\ast}$ distinguishes the two power rules. For example, the quadratic term uses $S_{u,v}(\iota,2\alpha)$ on the left and $R(\iota_1,1)R(\iota_1+1,1)$ on the right. In general, neither is an ordinary matrix square of the corresponding first-order factor. On compact subsets of the chosen complex neighborhood, the numerators grow at most geometrically. The factorial denominator gives locally uniform convergence of the holomorphic series, so we can differentiate term by term.

## Why do only derivatives of the right factor remain?

**First derivatives.** Replacing $\alpha$ by $\alpha j$ leaves the identity $\nabla S_{u,v}(\iota,\alpha j)=0$ intact. The product rule gives

$$
\nabla Q(\iota)=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}
S_{u,v}(\iota,\alpha j)\,\nabla R(\iota_1,j).
$$

**Pure second derivatives.** The identity $\nabla^2 S_{u,v}(\iota,\alpha j)=0$ removes only the terms in which both derivatives act on the left. We must also account for the cross terms, where each factor is differentiated once. For the two horizontal coordinates, these terms add up to

$$
2\bigl(\partial_{x_u}S_{u,v}(\iota,\alpha j)\bigr)
\bigl(\partial_{x_u}R(\iota_1,j)-\partial_{x_v}R(\iota_1,j)\bigr)=0.
$$

The minus sign comes from the opposite derivatives of the left factor with respect to $x_u$ and $x_v$. The two derivatives of the right factor agree because $p_u=p_v$. The vertical cross terms cancel because $p_{N+u}=p_{N+v}$, and the left factor is independent of all other particles' coordinates. Hence

$$
\boxed{\displaystyle
\nabla^2 Q(\iota)=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}
S_{u,v}(\iota,\alpha j)\,\nabla^2 R(\iota_1,j).}
$$

## How lowering the right power by two produces the potential

The matrix $R(\iota_1,1)\sigma_1^{-1}$ and its partial derivatives are linear combinations of $I_2$ and $\sigma_2\sigma_1^{-1}$, so they commute. Differentiating the power representation of the ordered product gives, for $j\ge 1$,

$$
\begin{aligned}
\partial_{x_k}R(\iota_1,j)&=jp_kR(\iota_1,j-1)\sigma_1,\\
\partial_{y_k}R(\iota_1,j)&=jp_{N+k}q^{\iota_1}\sigma_2\sigma_1^{-1}R(\iota_1,j-1)\sigma_1.
\end{aligned}
$$

Differentiate again and sum. Since $(\sigma_2\sigma_1^{-1})^2=-I_2$, for $j\ge 2$ we obtain

$$
\begin{aligned}
\nabla^2R(\iota_1,j)&=j(j-1)\kappa R(\iota_1,j-2),\\
\kappa&=\sum_{k=1}^N\bigl(p_k^2-q^{2\iota_1}p_{N+k}^2\bigr).
\end{aligned}
$$

The constant and linear right factors have zero second derivatives. After canceling $j(j-1)$ against the factorial and reindexing, the coefficient of $R(\iota_1,j)$ comes from the term of degree $j+2$. Since $\sigma_1^{-1}K_{u,v}(\iota)\sigma_1=K_{u,v}(\iota+1)$ and $2\alpha\in\mathbb{Z}$, the left power factors in the following order:

$$
S_{u,v}(\iota,\alpha(j+2))
=S_{u,v}(\iota,2\alpha)S_{u,v}(\iota+2\alpha,\alpha j).
$$

The starting index $\iota_1$ of the right power stays fixed. Substituting into the series gives

$$
\begin{aligned}
\nabla^2Q(\iota)
&=\kappa\sum_{j=0}^{\infty}\frac{c_{u,v}^{j+2}}{j!}
S_{u,v}(\iota,\alpha(j+2))R(\iota_1,j)\\
&=\kappa c_{u,v}^2 S_{u,v}(\iota,2\alpha)Q(\iota+2\alpha).
\end{aligned}
$$

To match the inverse power in the potential, set $2\alpha=-1$, so $\alpha=-1/2$. For $\kappa\ne 0$, choose $c_{u,v}^2=-C_{u,v}/\kappa$. Periodicity in the starting index gives $Q(\iota-1)=Q(\iota+1)$, and therefore

$$
\nabla^2 Q(\iota)
=-C_{u,v}S_{u,v}(\iota,-1)Q(\iota+1)
=-V_{u,v}(\iota)Q(\iota+1).
$$

## Why this family is not the general solution

**The ordered exponentials above form a family of solutions, not the general solution.** Take $N=2$ and consider two distinct particles at opposite positions, $x_2=-x_1$ and $y_2=-y_1$. Equal weights imply $R(\iota_1,1)=0$. Every member of the displayed family therefore has the same value $Q(\iota)=I_2$ there.

A common horizontal translation leaves the potential unchanged because it depends only on coordinate differences. Differentiating the equation with respect to this translation shows that $(\partial_{x_1}+\partial_{x_2})Q(\iota)$ also solves the equation. Take $p_1=p_2=1$ and $p_3=p_4=0$. Differentiating before restricting to the positions above leaves only the linear term:

$$
(\partial_{x_1}+\partial_{x_2})Q(\iota)
=2c_{1,2}S_{1,2}(\iota,-1/2)\sigma_1\quad (x_2=-x_1,\ y_2=-y_1).
$$

For a fixed direction of separation, the right-hand side varies as the inverse square root of the distance between the particles. It cannot be identically equal to the identity matrix, so this solution lies outside the displayed exponential family.

## Manuscripts

The first paper also constructs exponential solutions with scalar powers on the right. For example, setting $R=x_u+x_v$ and replacing $R(\iota_1,j)$ by $R^j$ gives $\kappa=2$. For multiple interacting pairs, the first two papers introduce pairwise anticommuting auxiliary matrices in a tensor product space to cancel cross terms between distinct pairs. The second paper includes a constant term, and the third treats a free particle.

| Topic | English | 简体中文 |
| --- | --- | --- |
| Central matrix potentials without a constant term | [Paper 1](3_1_4_1_en.md) | [第一篇](3_1_4_1.md) |
| Adding a constant term to the equation | [Paper 2](3_1_5_1_en.md) | [第二篇](3_1_5_1.md) |
| Exponential solutions and the energy-momentum relation for a free particle | [Paper 3](3_1_7_en.md) | [第三篇](3_1_7.md) |
