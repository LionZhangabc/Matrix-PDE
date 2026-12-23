# Exponential Solutions and the Energy-Momentum Relation for a Single Free Particle in Two Dimensions

Following the preceding derivation, take $N=1$, $V=0$, $\alpha=0$, and $q=-1$, and set $\iota_1=0$ and $e_1=e_{-1}=e=1$. Fix $\iota$. For the matrix powers multiplying from the right, differentiation shifts the starting index from $0$ to $1$. Let $\sigma_1,\sigma_2,\sigma_3$ be the standard Pauli matrices and let $p_1,p_2$ be real. Assume $m\ge0$ and $c>0$. We use units in which $\hbar=1$ for the ordered exponentials and the first-order shift equation, and restore $\hbar$ when writing the physical plane waves.
2026.12.23 Zhang L et al. 本文idea与推导框架由本人主导完成，具体公式推导与数值验证、文章写作由chatgpt完成
## 1. Two Exponential Solutions of the Second-Order Equation

In the absence of a potential, the second-order equation from the preceding derivation reduces to

$$
\nabla^2 Q(\iota)+E Q(\iota)=0,\qquad \nabla^2=\partial_{x_1}^2+\partial_{y_1}^2.
$$

(1)

Here $E$ is the spectral parameter of the second-order equation. In the matrix power on the right, the factors are ordered from left to right by increasing $\xi$, and the zeroth power is $I_2$. The two choices of right factor are

$$
\begin{aligned}
R(0,j)&=\prod_{\xi=0}^{j-1}\bigl(p_1x_1\sigma_1+(-1)^\xi p_2y_1\sigma_2\bigr),\\
R^j&=(p_1x_1+p_2y_1)^j,\qquad R=p_1x_1+p_2y_1.
\end{aligned}
$$

(2)

Set $d=1$ and $\Gamma_0=1$. Since $P_{\varepsilon}=(I_2+\varepsilon\sigma_1)/2$, adding the two branches gives the coefficient

$$
e_1^jP_1+e_{-1}^jP_{-1}=P_1+P_{-1}=I_2.
$$

(3)

The relation $\kappa e^2+E=0$ from the preceding derivation gives

$$
\begin{aligned}
E&=-\kappa,\\
\kappa&=p_1^2-p_2^2\qquad [R(0,j)],\\
\kappa&=p_1^2+p_2^2\qquad [R^j I_2].
\end{aligned}
$$

(4)

Right multiplication by matrix powers yields the ordered exponential solution

$$
Q(\iota)=\exp_{\ast}[R(0,1)]
=\sum_{j=0}^{\infty}\frac{R(0,j)}{j!}.
$$

(5)

Right multiplication by scalar powers yields the ordinary exponential solution

$$
Q(\iota)=\sum_{j=0}^{\infty}\frac{R^j}{j!}I_2=\exp(R)I_2.
$$

(6)

For $m>0$, replace the spectral parameter $E$ in (1) by $2mE/\hbar^2$ and replace $R$ in (6) by $iR/\hbar$. The scalar factor $\exp[i(p_1x_1+p_2y_1)/\hbar]$ is then an unnormalized plane-wave solution of the time-independent Schrodinger equation for a single free particle in two dimensions, with energy $E=(p_1^2+p_2^2)/(2m)$.

## 2. Differentiation and the Shift in the Starting Index of the Matrix Powers

Replacing $(-1)^\xi$ by $(-1)^{1+\xi}$ in each factor of (2) gives $R(1,j)$. The identities $\sigma_1^2=I_2$ and $\sigma_1\sigma_2=-\sigma_2\sigma_1$ imply

$$
\begin{aligned}
R(1,j)&=\sigma_1 R(0,j)\sigma_1,\\
R(0,j)&=[R(0,1)\sigma_1]^j\sigma_1^j,\\
R(0,1)\sigma_1&=p_1x_1 I_2+p_2y_1\sigma_2\sigma_1.
\end{aligned}
$$

(7)

The matrix in the third line of (7) commutes with both of its partial derivatives. Thus, when we differentiate the ordinary power in the second line, the product rule yields $j$ identical terms. Using the first line to move the rightmost $\sigma_1$ to the left of the matrix power of lower degree, we obtain, for $j\ge1$,

$$
\begin{aligned}
\partial_{x_1}R(0,j)
&=jp_1 R(0,j-1)\sigma_1
=jp_1\sigma_1 R(1,j-1),\\
\partial_{y_1}R(0,j)
&=jp_2\sigma_2\sigma_1 R(0,j-1)\sigma_1
=jp_2\sigma_2 R(1,j-1).
\end{aligned}
$$

(8)

On any compact subset of the coordinate space, the factors and their partial derivatives are uniformly bounded. The factorial denominators ensure that both (5) and its derivative series converge absolutely and uniformly there. Differentiating term by term and relabeling the summation index $j-1$ as $j$ gives

$$
\begin{aligned}
\left(\frac{\partial Q(\iota)}{\partial x_1}+\frac{\partial Q(\iota)}{\partial y_1}\right)c
&=c(p_1\sigma_1+p_2\sigma_2)\sum_{j=1}^{\infty}\frac{j}{j!}R(1,j-1)\\
&=c(p_1\sigma_1+p_2\sigma_2)\sum_{j=0}^{\infty}\frac{R(1,j)}{j!}.
\end{aligned}
$$

(9)

Shifting the starting index of the right factor in (5) from $0$ to $1$ and using (7) gives

$$
Q(\iota+1)=\exp_{\ast}[R(1,1)]
=\sum_{j=0}^{\infty}\frac{R(1,j)}{j!}
=\sigma_1 Q(\iota)\sigma_1.
$$

(10)

Substitution into (9) yields the differentiation identity with a shifted index:

$$
\boxed{\left(\frac{\partial Q(\iota)}{\partial x_1}+\frac{\partial Q(\iota)}{\partial y_1}\right)c
=c(p_1\sigma_1+p_2\sigma_2)Q(\iota+1).}
$$

(11)

## 3. Energies and Solutions of the First-Order Shift Equation

For fixed $\iota$, combine (11) with the following first-order equation to determine the energy $E$ and the corresponding pair $Q(\iota)$ and $Q(\iota+1)$. Here $E$ is independent of the spectral parameter in (4).

$$
\boxed{\left(\frac{\partial Q(\iota)}{\partial x_1}+\frac{\partial Q(\iota)}{\partial y_1}\right)c
+mc^2\sigma_3 Q(\iota+1)=E Q(\iota+1).}
$$

(12)

Substituting (11) and collecting terms on the left gives

$$
\bigl[cp_1\sigma_1+cp_2\sigma_2+mc^2\sigma_3-E I_2\bigr]Q(\iota+1)=0.
$$

(13)

If at least one column of $Q(\iota+1)$ is not identically zero, the determinant of the coefficient matrix must vanish:

$$
\begin{aligned}
0&=\begin{vmatrix}
mc^2-E & c(p_1-ip_2)\\
c(p_1+ip_2) & -mc^2-E
\end{vmatrix}\\
&=(mc^2-E)(-mc^2-E)-c^2(p_1-ip_2)(p_1+ip_2)\\
&=E^2-m^2c^4-c^2(p_1^2+p_2^2).
\end{aligned}
$$

(14)

Solving for the energy gives

$$
\boxed{E=\pm\sqrt{m^2c^4+c^2(p_1^2+p_2^2)}.}
$$

(15)

The Dirac operator for a free particle in two dimensions is $-i\hbar c(\sigma_1\partial_{x_1}+\sigma_2\partial_{y_1})+mc^2\sigma_3$. When it acts on the product of the plane wave $\exp(iR/\hbar)$ and a constant column vector, the two momentum operators yield the respective eigenvalues $p_1,p_2$. The constant column vector must therefore satisfy the matrix equation in (13).

The ordered exponential in (10) equals $I_2$ at the origin. Substituting it directly into (13) would force the entire coefficient matrix to vanish. To ensure that every column satisfies (13), we multiply the ordered exponential on the left by a constant matrix. The anticommutation relations of the Pauli matrices and (15) give $[c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3]^2=E^2 I_2$. We may therefore choose the following constant matrix:

$$
E I_2+c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3
=\begin{pmatrix}
E+mc^2 & c(p_1-ip_2)\\
c(p_1+ip_2) & E-mc^2
\end{pmatrix}.
$$

(16)

Multiplying the coefficient matrix in (13) on the right by (16) gives the zero matrix. To preserve (11) after multiplying the two ordered exponentials by constant matrices, we use the anticommutation of $\sigma_3$ with both $\sigma_1,\sigma_2$ to move the factor produced by differentiation in (9) to the far left. The required identity is

$$
\begin{aligned}
&\bigl[E I_2+c(p_1\sigma_1+p_2\sigma_2)-mc^2\sigma_3\bigr](p_1\sigma_1+p_2\sigma_2)\\
&\quad=(p_1\sigma_1+p_2\sigma_2)\bigl[E I_2+c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3\bigr].
\end{aligned}
$$

(17)

If $m=p_1=p_2=0$, then $E=0$, and we may take $Q(\iota)=Q(\iota+1)=I_2$. In all other cases, (9), (16), and (17) give the following pair of ordered exponentials satisfying (11) and (12):

$$
\begin{aligned}
Q(\iota)&=\bigl[E I_2+c(p_1\sigma_1+p_2\sigma_2)-mc^2\sigma_3\bigr]\exp_{\ast}[R(0,1)],\\
Q(\iota+1)&=\bigl[E I_2+c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3\bigr]\exp_{\ast}[R(1,1)].
\end{aligned}
$$

(18)

Evaluate $Q(\iota+1)$ in (18) at $x_1=y_1=0$. Multiplying any nonzero column of the resulting matrix by $\exp[i(p_1x_1+p_2y_1)/\hbar]$ gives an unnormalized plane-wave solution of the time-independent Dirac equation for a single free particle in two dimensions.

## 4. Relation to Dirac's Method

For fixed $p_1,p_2,m,c$, the energy–momentum relation obtained by combining (11) and (12) is the same as that of the time-independent Dirac equation for a free particle in two dimensions; both the positive and negative branches are given by (15). The two approaches also lead to the same matrix eigenvalue problem (13). This agreement concerns the energy spectrum; it does not imply that the differential equations or the spatial forms of their solutions are identical.

Dirac's method starts from a first-order operator containing Pauli matrices and applies that operator once more (equivalently, it differentiates the first-order equation further and uses the corresponding matrix relations). Anticommutation then cancels the mixed-derivative terms. Here, the Pauli matrices are built into the matrix factors defining $R(0,j)$, from which the ordered exponential is constructed. By (8), differentiating $R(0,j)$ produces a factor $jp_1\sigma_1$ or $jp_2\sigma_2$ to the left of the degree-lowered, index-shifted power $R(1,j-1)$. Differentiating $Q(\iota)$ in (18) with respect to both coordinates and using (17) gives $(p_1\sigma_1+p_2\sigma_2)Q(\iota+1)$. Thus, the differentiation rule in the present construction already produces the Pauli-matrix factors; no additional left multiplication by Pauli matrices is applied to the derivative terms in (12).

For example, take $\hbar=1$, $m=p_2=0$, $p_1>0$, and $E=cp_1$. Since $(I_2+\sigma_1)\sigma_1=I_2+\sigma_1$, both matrix functions in (18) reduce to $cp_1(I_2+\sigma_1)\exp(p_1x_1)$, whereas the corresponding positive-energy Dirac plane wave contains the spatial factor $\exp(ip_1x_1)$. The momentum operator $-i\partial_{x_1}$ acting on these two exponential factors gives the multipliers $-ip_1$ and $p_1$, respectively. Thus, even with the same energy–momentum relation, the spatial dependence of the matrix functions constructed here can differ from that of a Dirac plane wave.

The cancellation of cross terms in both methods has the same algebraic basis. Squaring the free-particle Dirac operator eliminates the mixed-derivative term because $\sigma_1\sigma_2+\sigma_2\sigma_1=0$. Squaring $c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3$ in (13) eliminates the cross term proportional to $p_1p_2$ by the same anticommutation relation; the anticommutation of $\sigma_3$ with $\sigma_1,\sigma_2$ cancels the cross terms between the momentum and mass terms. This is the algebraic feature shared by the two constructions, not an identity of their solution families.

If a position-dependent many-particle matrix potential is added directly to a first-order operator, squaring it also requires handling derivatives of the potential and cross terms between potentials associated with distinct particle pairs. Free-particle linearization alone does not guarantee that these terms cancel. In the preceding derivations for two-dimensional many-particle central matrix potentials, ordered exponentials were constructed from $S_{u,v}$ and right matrix powers. Under the lifted equation and parameter conditions derived there, pairwise anticommuting auxiliary matrices cancel cross terms between distinct particle pairs, while the equal-weight conditions cancel the corresponding mixed-derivative terms. This yields a family of locally analytic exponential solutions of the lifted second-order PDE, not its general solution.
