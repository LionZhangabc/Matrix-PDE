# 二维多粒子偏微分方程的矩阵势与有序指数解

[English](README.md) | **简体中文**

狄拉克用反对易矩阵将相对论能量与动量的关系线性化。我们把这一思路用于二维多粒子偏微分方程中的**势函数**，用不显含根号的矩阵势表示粒子间的逆距离相互作用。

构造解的关键是矩阵幂函数 $S_{u,v}$。它具有求导自相似性，且一阶偏导之和与二阶纯偏导之和均为零。当相互作用的两个粒子在各方向上分别等权时，拉普拉斯算子只需作用于级数中每一项的右乘矩阵幂。取 $\alpha=-1/2$，右幂降低两阶后，恰好能从左因子中提出矩阵势所需的负一次幂。

**解的范围：这里构造的是局部解析的指数解族，并非通解，不包含方程的全部解。**

## 从逆距离势到矩阵势

设 $C_{u,v}=q_uq_v$ 为粒子 $u$ 与 $v$ 的电荷之积。取两个反对易矩阵 $\sigma_1,\sigma_2$，满足 $\sigma_1^2=\sigma_2^2=I_2$。令 $q=-1$，约定 $q^a=\exp(\pi i a)$。对 $\iota\in\mathbb{Z}$ 和位置不重合的粒子对，有

$$
\begin{aligned}
V_{u,v}(\iota)
&=C_{u,v}\bigl[\sigma_1(x_u-x_v)+q^{\iota+1}\sigma_2(y_u-y_v)\bigr]^{-1},\\
V_{u,v}(\iota)^2
&=\left(\frac{C_{u,v}}{\sqrt{(x_u-x_v)^2+(y_u-y_v)^2}}\right)^2 I_2.
\end{aligned}
$$

平方时，反对易性使交叉项相消。对 $N$ 个粒子，将各非零的粒子对势相加，记为 $V(\iota)=\sum_{u<v}V_{u,v}(\iota)$。设 $E$ 为常数，所研究的方程及微分算子为

$$
\begin{aligned}
&\nabla^2Q(\iota)+V(\iota)Q(\iota+1)+EQ(\iota)=0,\\
&\nabla=\sum_{k=1}^N(\partial_{x_k}+\partial_{y_k}),\qquad
\nabla^2=\sum_{k=1}^N(\partial_{x_k}^2+\partial_{y_k}^2).
\end{aligned}
$$

这里的 $\nabla$ 是一阶偏导之和，不是梯度向量；$\nabla^2$ 是拉普拉斯算子，不是将 $\nabla$ 连续作用两次。

## 矩阵幂函数的求导自相似性

在避开粒子重合点的局部邻域内，按第一篇论文的约定选取相容的对数分支。对 $2\alpha\in\mathbb{Z}$，定义

$$
\begin{aligned}
K_{u,v}(\iota)&=(x_u-x_v)I_2+q^\iota(y_u-y_v)\sigma_2\sigma_1^{-1},\\
S_{u,v}(\iota,\alpha)&=K_{u,v}(\iota)^\alpha\sigma_1^\alpha.
\end{aligned}
$$

当 $\alpha=-1$ 时，$V_{u,v}(\iota)=C_{u,v}S_{u,v}(\iota,-1)$。对一般的 $\alpha$，求导使幂的阶数降低一阶，所得函数仍可用同一族矩阵幂表示：

$$
\begin{aligned}
\partial_{x_u}S_{u,v}(\iota,\alpha)
&=-\partial_{x_v}S_{u,v}(\iota,\alpha)
=\alpha S_{u,v}(\iota,\alpha-1)\sigma_1,\\
\partial_{y_k}S_{u,v}(\iota,\alpha)
&=q^\iota\sigma_2\sigma_1^{-1}\partial_{x_k}S_{u,v}(\iota,\alpha).
\end{aligned}
$$

**一阶偏导在两个粒子之间相消。** 由于 $S_{u,v}$ 只依赖坐标差，对两个粒子同一方向的偏导互为相反数。

**二阶纯偏导在同一粒子的两个方向之间相消。** 由 $(q^\iota\sigma_2\sigma_1^{-1})^2=-I_2$，再求一次偏导得 $\partial_{y_k}^2S_{u,v}=-\partial_{x_k}^2S_{u,v}$。因此

$$
\nabla S_{u,v}(\iota,\alpha)=0,\qquad
\nabla^2 S_{u,v}(\iota,\alpha)=0.
$$

## 用右乘矩阵幂构造有序指数

以下取 $E=0$，只考虑一个有相互作用的粒子对 $(u,v)$。取复常数 $p_1,\ldots,p_{2N}$ 和 $\iota_1$，使两粒子在每个方向上的权重分别相等，即 $p_u=p_v$、$p_{N+u}=p_{N+v}$。定义

$$
\begin{aligned}
R(\iota_1,1)&=\sigma_1\sum_{k=1}^N p_kx_k+q^{\iota_1}\sigma_2\sum_{k=1}^N p_{N+k}y_k,\\
R(\iota_1,j)&=\prod_{\xi=0}^{j-1}R(\iota_1+\xi,1)
=\bigl[R(\iota_1,1)\sigma_1^{-1}\bigr]^j\sigma_1^j.
\end{aligned}
$$

各因子按 $\xi$ 递增的顺序从左至右相乘，空积为 $I_2$。取待定常数 $c_{u,v}$，将左侧幂函数与右侧有序积配成如下指数级数：

$$
\begin{aligned}
Q(\iota)
&=\exp_{\ast}\bigl[c_{u,v}S_{u,v}(\iota,\alpha)\ast R(\iota_1,1)\bigr]\\
&=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}S_{u,v}(\iota,\alpha j)R(\iota_1,j).
\end{aligned}
$$

$\exp_{\ast}$ 区分左右两侧的乘幂规则。例如，二次项的左幂为 $S_{u,v}(\iota,2\alpha)$，右幂为 $R(\iota_1,1)R(\iota_1+1,1)$，一般不能用普通矩阵平方代替。在所选复邻域的紧子集上，分子至多按几何级数增长，阶乘分母保证全纯级数局部一致收敛，因而可以逐项求导。

## 为什么求导后只剩右因子的导数？

**一阶偏导之和。** 将 $\alpha$ 换成 $\alpha j$ 后，左因子仍满足 $\nabla S_{u,v}(\iota,\alpha j)=0$。由乘积法则直接得到

$$
\nabla Q(\iota)=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}
S_{u,v}(\iota,\alpha j)\,\nabla R(\iota_1,j).
$$

**二阶纯偏导之和。** $\nabla^2 S_{u,v}(\iota,\alpha j)=0$ 只消去了两次求导都作用在左因子上的项。左右因子各求导一次的交叉项还需另行计算。以横坐标为例，两粒子的贡献之和是

$$
2\bigl(\partial_{x_u}S_{u,v}(\iota,\alpha j)\bigr)
\bigl(\partial_{x_u}R(\iota_1,j)-\partial_{x_v}R(\iota_1,j)\bigr)=0.
$$

括号中的减号来自左因子对 $x_u$ 和 $x_v$ 的偏导互为相反数。右因子的两个偏导则因 $p_u=p_v$ 而相等。纵坐标的交叉项同理由 $p_{N+u}=p_{N+v}$ 消去，其余粒子的坐标不出现在左因子中。因此

$$
\boxed{\displaystyle
\nabla^2 Q(\iota)=\sum_{j=0}^{\infty}\frac{c_{u,v}^j}{j!}
S_{u,v}(\iota,\alpha j)\,\nabla^2 R(\iota_1,j).}
$$

## 右幂降低两阶，如何得到矩阵势？

矩阵 $R(\iota_1,1)\sigma_1^{-1}$ 与它的各偏导均为 $I_2$ 和 $\sigma_2\sigma_1^{-1}$ 的线性组合，故彼此交换。对有序积的幂表示求导，当 $j\ge 1$ 时有

$$
\begin{aligned}
\partial_{x_k}R(\iota_1,j)&=jp_kR(\iota_1,j-1)\sigma_1,\\
\partial_{y_k}R(\iota_1,j)&=jp_{N+k}q^{\iota_1}\sigma_2\sigma_1^{-1}R(\iota_1,j-1)\sigma_1.
\end{aligned}
$$

再求一次偏导并求和。由于 $(\sigma_2\sigma_1^{-1})^2=-I_2$，当 $j\ge 2$ 时有

$$
\begin{aligned}
\nabla^2R(\iota_1,j)&=j(j-1)\kappa R(\iota_1,j-2),\\
\kappa&=\sum_{k=1}^N\bigl(p_k^2-q^{2\iota_1}p_{N+k}^2\bigr).
\end{aligned}
$$

零次和一次右幂的二阶导数为零。约去阶乘中的 $j(j-1)$ 并重新编号，右幂 $R(\iota_1,j)$ 的系数来自原级数的第 $j+2$ 次项。由 $\sigma_1^{-1}K_{u,v}(\iota)\sigma_1=K_{u,v}(\iota+1)$ 及 $2\alpha\in\mathbb{Z}$，左幂可按原乘法顺序分解为

$$
S_{u,v}(\iota,\alpha(j+2))
=S_{u,v}(\iota,2\alpha)S_{u,v}(\iota+2\alpha,\alpha j).
$$

右幂的起点 $\iota_1$ 不变。将上式代入级数，得到

$$
\begin{aligned}
\nabla^2Q(\iota)
&=\kappa\sum_{j=0}^{\infty}\frac{c_{u,v}^{j+2}}{j!}
S_{u,v}(\iota,\alpha(j+2))R(\iota_1,j)\\
&=\kappa c_{u,v}^2 S_{u,v}(\iota,2\alpha)Q(\iota+2\alpha).
\end{aligned}
$$

要使提取的因子与矩阵势中的负一次幂一致，取 $2\alpha=-1$，即 $\alpha=-1/2$。当 $\kappa\ne 0$ 时，令 $c_{u,v}^2=-C_{u,v}/\kappa$。由起点的二周期性 $Q(\iota-1)=Q(\iota+1)$，得到

$$
\nabla^2 Q(\iota)
=-C_{u,v}S_{u,v}(\iota,-1)Q(\iota+1)
=-V_{u,v}(\iota)Q(\iota+1).
$$

## 为什么这不是通解？

**上述推导给出的是一族有序指数解，并未包含全部解。** 以 $N=2$ 为例。在 $x_2=-x_1$、$y_2=-y_1$ 且两粒子不重合时，等权条件使 $R(\iota_1,1)=0$，所以这族解在这些位置都取 $Q(\iota)=I_2$。

势只依赖坐标差，两粒子沿横向同时平移时，势保持不变。因此，对方程两边关于平移量求导可知，$(\partial_{x_1}+\partial_{x_2})Q(\iota)$ 仍满足同一方程。取 $p_1=p_2=1$、$p_3=p_4=0$，先求导再代入上述位置，只有级数的一次项有贡献：

$$
(\partial_{x_1}+\partial_{x_2})Q(\iota)
=2c_{1,2}S_{1,2}(\iota,-1/2)\sigma_1\quad (x_2=-x_1,\ y_2=-y_1).
$$

固定两粒子连线的方向时，右端与粒子间距的平方根成反比，不可能恒等于单位矩阵。因此，这个解不属于上述指数解族。

## 论文目录

第一篇还给出右乘标量幂的指数解。例如取 $R=x_u+x_v$，将级数中的 $R(\iota_1,j)$ 换成 $R^j$，此时 $\kappa=2$。对于多个相互作用的粒子对，前两篇论文通过张量升维引入两两反对易的辅助矩阵，消去不同粒子对之间的交叉项。第二篇进一步处理常数项，第三篇讨论单自由粒子。

| 主题 | English | 简体中文 |
| --- | --- | --- |
| 不含常数项的中心矩阵势方程 | [Paper 1](3_1_4_1_en.md) | [第一篇](3_1_4_1.md) |
| 含常数项的中心矩阵势方程 | [Paper 2](3_1_5_1_en.md) | [第二篇](3_1_5_1.md) |
| 单自由粒子的指数解与能量动量关系 | [Paper 3](3_1_7_en.md) | [第三篇](3_1_7.md) |
