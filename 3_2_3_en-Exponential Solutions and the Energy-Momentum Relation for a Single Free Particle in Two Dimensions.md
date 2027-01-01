# Exponential Solutions and the Energy-Momentum Relation for a Single Free Particle in Two Dimensions

We use the two types of right powers defined in the preceding papers. In the free-particle solution of the second paper, we take $N=1$, $V=0$, $\alpha=0$, and $q=-1$, and set $\iota_0=0$ and $e_1=e_{-1}=e=1$. Fix $\iota$. For the matrix powers multiplying from the right, differentiation shifts the starting index from $0$ to $1$. For scalar powers on the right, differentiation only lowers the degree. Let $\sigma_1,\sigma_2,\sigma_3$ be the standard Pauli matrices and let $p_1,p_2$ be real. Assume $m\ge0$ and $c>0$. We use units in which $\hbar=1$ for the ordered exponentials and the first-order shift equations, and restore $\hbar$ when writing the physical plane waves.

2027.1.1 Zhang L et al. I led the development of the idea and the framework of the derivation. ChatGPT carried out the detailed derivations and numerical checks and drafted the manuscript.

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

## 3. Matrix Powers on the Right: Energies and Solutions of the First-Order Shift Equation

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

The conjugation in (10) relates the two ordered exponentials before multiplication by the constant matrices. The left factors in (18) can differ, so the resulting pair satisfies (11) and (12) but need not satisfy the conjugation identity in (10).

Evaluate $Q(\iota+1)$ in (18) at $x_1=y_1=0$. Multiplying any nonzero column of the resulting matrix by $\exp[i(p_1x_1+p_2y_1)/\hbar]$ gives an unnormalized plane-wave solution of the time-independent Dirac equation for a single free particle in two dimensions.

## 4. Scalar Powers on the Right: Energies and Solutions of the First-Order Shift Equations

### 4.1 Differentiation and the Shift for Scalar Powers

In the two preceding derivations, $\iota$ is the starting index of the coefficient on the left, whereas $\iota_0$ is the starting index of the ordered matrix product on the right. In (10), $Q(\iota+1)$ denotes the ordered exponential obtained by moving the starting index of the matrix power on the right from $0$ to $1$. The scalar power $R^j$ in (2) contains no $\iota_0$, and the free-particle coefficient in (3) contains no $\iota$. Thus (6) is unchanged by the shift. Let $A$ be a constant complex matrix of order two, independent of the coordinates and the starting index. Multiplying the entire series in (6) on the left by $A$ gives

$$
Q(\iota)=Q(\iota+1)=\sum_{j=0}^{\infty}\frac{A R^j}{j!}=A\exp(R).
$$

(19)

For $j\ge1$, the differentiation rules for scalar powers in the preceding papers give $\partial_{x_1}R^j=jp_1R^{j-1}$ and $\partial_{y_1}R^j=jp_2R^{j-1}$. The exponential series and its derivative series converge absolutely and uniformly on every compact set. Termwise differentiation and the identity $j/j!=1/(j-1)!$ give

$$
\boxed{\partial_{x_1}Q(\iota)=p_1Q(\iota+1),\qquad
\partial_{y_1}Q(\iota)=p_2Q(\iota+1).}
$$

(20)

The notation $Q(\iota+1)$ here uses the shift invariance in (19). Unlike (8), differentiating a scalar power only lowers its degree. It produces neither a Pauli matrix nor a new starting index on the right. Retaining (12) would give $[c(p_1+p_2)I_2+mc^2\sigma_3]A=EA$, so a nonzero solution would yield $E=c(p_1+p_2)\pm mc^2$, generally different from (15).

### 4.2 Left and Right Actions of the Pauli Matrices and the Energy

Right multiplication by scalar powers specifies the order $A R^j$ in each term, not the side on which the Pauli matrices act. For each column to satisfy the eigenvalue equation in (13), the Pauli matrices must act from the left in both derivative terms and in the mass term:

$$
\boxed{c\left(\sigma_1\frac{\partial Q(\iota)}{\partial x_1}
+\sigma_2\frac{\partial Q(\iota)}{\partial y_1}\right)
+mc^2\sigma_3 Q(\iota+1)=E Q(\iota+1).}
$$

(21)

For an eigenvalue equation on each row, all three Pauli matrices act from the right:

$$
\boxed{c\left(\frac{\partial Q(\iota)}{\partial x_1}\sigma_1
+\frac{\partial Q(\iota)}{\partial y_1}\sigma_2\right)
+mc^2 Q(\iota+1)\sigma_3=E Q(\iota+1).}
$$

(22)

Let $H=c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3$. By (20), the left-hand sides of (21) and (22) are $H Q(\iota+1)$ and $Q(\iota+1)H$, respectively. Cancelling the nonzero scalar factor $\exp(R)$ in (19) gives the following respective conditions on the amplitude:

$$
(H-E I_2)A=0,\qquad A(H-E I_2)=0.
$$

(23)

For $A\ne0$, either condition requires $H-E I_2$ to be singular. By (14), the two actions give the same positive and negative energy branches:

$$
\boxed{E=\pm\sqrt{m^2c^4+c^2(p_1^2+p_2^2)}.}
$$

(24)

By (19), $Q(\iota+1)$ in (21) or (22) can be replaced by $Q(\iota)$. Apply the corresponding first-order operator once more. Right action reverses the order of the matrix products relative to left action, but the cross terms vanish in both cases because $\sigma_a\sigma_b+\sigma_b\sigma_a=0$ for $1\le a<b\le3$. Using $\sigma_a^2=I_2$ and (24) gives

$$
\nabla^2Q(\iota)+\frac{m^2c^4-E^2}{c^2}Q(\iota)=0,\qquad
\frac{m^2c^4-E^2}{c^2}=-(p_1^2+p_2^2).
$$

(25)

Thus the spectral parameter in (1) for scalar powers is $(m^2c^4-E^2)/c^2$, not the first-order energy $E$.

### 4.3 Amplitudes for a Fixed Exponential Factor and Solutions Common to Both Equations

If the amplitude $A=I_2$ in (6) satisfies either condition in (23), then $H=E I_2$. Comparing entries in the matrix in (14) shows that this is possible only for $m=p_1=p_2=0$. In this case $E=0$ and $R=0$, and both equations admit $Q(\iota)=Q(\iota+1)=A$ for every constant complex matrix $A$ of order two.

Otherwise $E\ne0$. Anticommutation of the Pauli matrices and (24) yield $H^2=E^2 I_2$, so $(H-E I_2)(E I_2+H)=(E I_2+H)(H-E I_2)=0$. Let $B$ be any constant complex matrix of order two. All solutions of (21) of the form (19) are

$$
\boxed{Q(\iota)=Q(\iota+1)=(E I_2+H)B\exp(R).}
$$

(26)

All solutions of (22) of the form (19) are

$$
\boxed{Q(\iota)=Q(\iota+1)=B(E I_2+H)\exp(R).}
$$

(27)

For a nonzero solution the corresponding matrix product must be nonzero. Conversely, if $HA=EA$, then $(E I_2+H)A=2EA$; if $AH=EA$, then $A(E I_2+H)=2EA$. Taking $B=A/(2E)$ in each case proves that (26) and (27) exhaust the respective sets of amplitudes.

Choosing $B=I_2$ and using (16) gives a common solution of the two equations:

$$
Q(\iota)=Q(\iota+1)=
\begin{pmatrix}
E+mc^2 & c(p_1-ip_2)\\
c(p_1+ip_2) & E-mc^2
\end{pmatrix}\exp(p_1x_1+p_2y_1).
$$

(28)

The matrix $(E I_2+H)/(2E)$ is a rank-one projection: it is idempotent and has trace $1$. If $A$ satisfies both conditions in (23), multiplication by this projection on either side leaves $A$ unchanged. In an eigenbasis of the projection, only the diagonal entry of $A$ corresponding to eigenvalue $1$ can be nonzero. Thus, for a fixed nonzero energy branch, the common solutions are exactly the scalar multiples of (28).

The two solution sets generally differ. For example, take $m=p_1=0$ and $p_2>0$, so $H=cp_2\sigma_2$. Direct multiplication gives

$$
A=\begin{pmatrix}1&i\\ i&-1\end{pmatrix},\qquad
\sigma_2 A=A,\qquad A\sigma_2=-A.
$$

(29)

The same function $A\exp(p_2y_1)$ has energy $E=cp_2$ in (21) but $E=-cp_2$ in (22). Even with scalar powers on the right, a Pauli matrix cannot in general be moved across the amplitude $A$.

### 4.4 Scalar Power Series with a Shift Exchanging Even and Odd Coefficients

In (19) each term $R^j/j!$ is multiplied on the left by the same matrix $A$. A larger family results if we retain (20) as the differentiation conditions linking the two values, keep the scalar-power second-order equation in (1) and (4), and allow the constant matrix coefficients to depend on the degree. First suppose $p_1^2+p_2^2>0$. Assume the first series below converges near $R=0$. Differentiating in a coordinate with nonzero weight and using (20) determines the second series:

$$
\begin{aligned}
Q(\iota)&=\sum_{j=0}^{\infty}\frac{A_j R^j}{j!},\\
Q(\iota+1)&=\sum_{j=0}^{\infty}\frac{A_{j+1}R^j}{j!}.
\end{aligned}
$$

(30)

Substitution of the first series into $\nabla^2Q(\iota)-(p_1^2+p_2^2)Q(\iota)=0$ and comparison of powers of $R$ give

$$
(p_1^2+p_2^2)\sum_{j=0}^{\infty}\frac{(A_{j+2}-A_j)R^j}{j!}=0,\qquad
A_{j+2}=A_j\quad(j\ge0).
$$

(31)

Every even coefficient equals $A_0$ and every odd coefficient equals $A_1$. Summing the two series gives solutions convergent for all $R$:

$$
\begin{aligned}
Q(\iota)&=A_0\cosh R+A_1\sinh R,\\
Q(\iota+1)&=A_1\cosh R+A_0\sinh R.
\end{aligned}
$$

(32)

By (20) and the linear independence of $\cosh R,\sinh R$, equation (21) holds if and only if $HA_s=EA_s$ for $s=0,1$; equation (22) holds if and only if $A_sH=EA_s$ for $s=0,1$. The energy of a nonzero solution is still given by (24). The two amplitudes can be chosen independently on the same energy branch, with the matrix order in (26) or (27), respectively. Setting $A_1=A_0$ recovers (19), while $A_1=-A_0$ gives $A_0\exp(-R)$ and $-A_0\exp(-R)$ before and after the shift. Setting $A_1=0$ and $A_0\ne0$ gives $A_0\cosh R$ and $A_0\sinh R$ before and after the shift. Here the shift exchanges the even and odd coefficients, not the starting index of $R^j$.

When $p_1=p_2=0$, we have $R=0$. Only the constant terms of the scalar power series remain, and (20) no longer determines the shifted value. If the two constants are independent in the equation at a fixed $\iota$, then $Q(\iota)$ is arbitrary. If $Q(\iota+1)\ne0$, it must satisfy the appropriate amplitude condition in (23), with $E=\pm mc^2$; if $Q(\iota+1)=0$, the first-order equation at that index places no restriction on $E$. For equal nonzero initial values, Section 4.3 still applies.

The energy constraint depends on how the two values are linked. For example, let $p_1^2+p_2^2>0$ and drop (20). At a fixed $\iota$, substituting $Q(\iota)=A\exp(R)$ and $Q(\iota+1)=B\exp(R)$ into (21) requires only $c(p_1\sigma_1+p_2\sigma_2)A=(E I_2-mc^2\sigma_3)B$. Since $(p_1\sigma_1+p_2\sigma_2)^2=(p_1^2+p_2^2)I_2$, any $E$ and $B$ determine a unique $A$. The same argument applies to (22). Thus a first-order equation at a single starting index alone does not imply (24).

## 5. Relation to Dirac's Method

Equations (11) and (12) for matrix powers and equations (20) and (21) for scalar powers both reduce to the column eigenvalue problem in (13). Equations (20) and (22) instead give a row eigenvalue problem. Since $H$ is Hermitian and $E$ is real, a row $w$ satisfying $wH=Ew$ has a conjugate transpose satisfying $H w^\dagger=E w^\dagger$. The three constructions therefore give the same energy–momentum relation, but their spatial dependence and amplitude conditions can differ.

For nonzero energy, let $u$ be any nonzero column of the amplitude in (26) or the conjugate transpose of any nonzero row of the amplitude in (27). In the column equation, replace the real exponential $\exp(R)$ by $\exp(iR/\hbar)$ and the two derivatives by $-i\hbar\partial_{x_1}$ and $-i\hbar\partial_{y_1}$, respectively. This gives the stationary Dirac plane wave $u\exp(iR/\hbar)$. Changing only the exponential would give the derivative multipliers $ip_1/\hbar$ and $ip_2/\hbar$, not $p_1,p_2$.

Dirac's method starts from a first-order operator containing Pauli matrices and applies that operator once more (equivalently, it differentiates the first-order equation further and uses the corresponding matrix relations). Anticommutation then cancels the mixed-derivative terms. For matrix powers on the right, the Pauli matrices are built into the matrix factors defining $R(0,j)$, from which the ordered exponential is constructed. By (8), differentiating $R(0,j)$ gives the shifted power $R(1,j-1)$ of lower degree, multiplied on the left by $jp_1\sigma_1$ or $jp_2\sigma_2$. Adding the two partial derivatives of $Q(\iota)$ in (18) and using (17) gives $(p_1\sigma_1+p_2\sigma_2)Q(\iota+1)$. Thus the derivative terms in (12) do not require any additional Pauli matrices. For scalar powers on the right, (20) gives only scalar weights, and the first-order operator in (21) or (22) supplies the Pauli matrices.

For example, take $\hbar=1$, $m=p_2=0$, $p_1>0$, and $E=cp_1$. Since $(I_2+\sigma_1)\sigma_1=I_2+\sigma_1$, both matrix functions in (18) reduce to $cp_1(I_2+\sigma_1)\exp(p_1x_1)$, whereas the corresponding positive-energy Dirac plane wave contains the spatial factor $\exp(ip_1x_1)$. The momentum operator $-i\partial_{x_1}$ acting on these two exponential factors gives the multipliers $-ip_1$ and $p_1$, respectively. Thus, even with the same energy–momentum relation, the spatial dependence of the matrix functions constructed here can differ from that of a Dirac plane wave.

The cancellation of cross terms in both methods has the same algebraic basis. Squaring the free-particle Dirac operator eliminates the mixed-derivative term because $\sigma_1\sigma_2+\sigma_2\sigma_1=0$. Squaring $c(p_1\sigma_1+p_2\sigma_2)+mc^2\sigma_3$ in (13) eliminates the cross term proportional to $p_1p_2$ by the same anticommutation relation; the anticommutation of $\sigma_3$ with $\sigma_1,\sigma_2$ cancels the cross terms between the momentum and mass terms. This is the algebraic feature shared by the two constructions, not an identity of their solution families.

If a position-dependent many-particle matrix potential is added directly to a first-order operator, squaring it also requires handling derivatives of the potential and cross terms between potentials associated with distinct particle pairs. Free-particle linearization alone does not guarantee that these terms cancel. In the preceding derivations for two-dimensional many-particle central matrix potentials, ordered exponentials were constructed from $S_{u,v}$ and either matrix or scalar powers on the right. Under the lifted equation and parameter conditions derived there, pairwise anticommuting auxiliary matrices cancel cross terms between distinct particle pairs, while the equal-weight conditions cancel the corresponding mixed-derivative terms. This yields a family of locally analytic exponential solutions of the lifted second-order PDE, not its general solution.
