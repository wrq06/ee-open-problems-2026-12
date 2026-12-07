# 固定 Kirchhoff 指数下路径代数连通度的最优边权

**Wang, Ruiqi · Xi’an Jiaotong-Liverpool University**  
AI 辅助研究笔记 · 2026-12-07（北京时间）

## 问题与前人工作

对连通加权图 $(G,\omega)$，记 $\lambda_2(G;\omega)$ 为加权 Laplacian 的代数连通度，$Kf(G;\omega)=\sum_{i<j}r_{ij}$ 为 Kirchhoff 指数（全体点对有效电阻之和）。二者的乘积在边权整体缩放下不变。Cruz Ortega 与 Menéndez-Conde（[arXiv:2306.08187](https://arxiv.org/abs/2306.08187)，后刊于 [Pesquimat 26(2) (2023)](https://doi.org/10.15381/pesquimat.v26i2.24218)）提出：

> **猜想.** 在 $Kf$ 固定时使 $\lambda_2$ 最大的边权，总可选成图自同构不变的。

他们完整解决了路径 $P_3$、$P_4$，并写明其方法“并不显然推广到一般 $P_n$”。本笔记**证明该猜想对所有路径成立**，并给出最优边权与最优乘积的显式公式。公式在 $n=3,4$ 时与他们的推论逐项吻合（$P_3$ 的乘积 $4$，$P_4$ 的乘积 $10\bigl(2-4\sqrt{3}/5\bigr)$）；一般 $n$ 的闭式此前未见发表。对非路径图，原猜想仍开放。

## 主结论

视 $P_n$ 的边为 $e_j=\{j,j+1\}$（$1\le j\le n-1$），记边电阻 $r_j>0$、电导 $c_j=1/r_j$。路径上
\[
  Kf=\sum_{j=1}^{n-1} r_j\,j(n-j).
\]
令 $f(0)=f(n)=0$，且对 $1\le j\le n-1$
\[
  f(j)=\sqrt{j(n-j)},\qquad
  \Delta_j=2-\frac{f(j+1)}{f(j)}-\frac{f(j-1)}{f(j)}.
\]
（$f$ 在 $(0,n)$ 上严格凹，故 $\Delta_j>0$。）

**定理.** 对每个 $n\ge 2$，
\[
  \max_{r>0}\,\lambda_2(P_n;c)\,Kf(P_n;r)
  =\sum_{j=1}^{n-1} j(n-j)\,\Delta_j
  =\frac{n(n^2-1)}{3}-2\sum_{j=1}^{n-2}\sqrt{j(j+1)(n-j)(n-j-1)}.
\]
最大值在射线 $r_j=t\Delta_j$（$t>0$）上唯一达到；尤其最优边权满足 $r_j=r_{n-j}$（自同构不变）。等价地，在约束 $Kf=1$ 下
\[
  \max\lambda_2=M_n:=\sum_{j=1}^{n-1} j(n-j)\Delta_j.
\]

特别地：$M_2=2$，$M_3=4$，$M_4=20-8\sqrt3$，$M_5=28-8\sqrt6$。这与上述文献中 Corollary 5.2、Corollary 5.6 一致。

## 证明提要

### 1. 紧单纯形与面结构

约束 $Kf(r)=1$、$r\ge0$ 给出紧单纯形 $\Sigma$。边权全为正的点构成相对内部。若某坐标 $r_k=0$，则对应边被短路，$P_n$ 收缩为 $P_{n-1}$，且 Kirchhoff 指数与代数连通度变为该 $P_{n-1}$ 上的相应量。单纯形的面不含 $r_k=\infty$（否则 $Kf$ 无界）。故 $\Sigma$ 上 $\lambda_2$ 的最大值等于各路径面 $P_k$（$2\le k\le n$）上最大值之最大者。

### 2. 内部临界点的一阶条件

在相对内部，$c_j=1/r_j$。对规范化 Fiedler 向量 $x$（$\sum x_i=0$，$\|x\|_2=1$），Hellmann–Feynman 给出
\[
  \frac{\partial\lambda_2}{\partial c_j}=(x_j-x_{j+1})^2.
\]
约束梯度 $\partial Kf/\partial r_j=j(n-j)$。由 $dc_j=-c_j^2\,dr_j$，Lagrange 条件化为：存在 $\nu>0$ 使
\[
  \frac{(x_j-x_{j+1})^2}{r_j^2}=\nu\,j(n-j).
\]
路径的 Fiedler 向量严格单调（Fiedler 节点域），取递增取向后边电流 $I_j:=c_j(x_j-x_{j+1})$ 满足
\[
  I_j=-\sqrt{\nu\,j(n-j)}=-\sqrt\nu\,f(j).
\]
Laplacian 方程 $Lx=\lambda x$ 给出 $I_j=\lambda\sum_{i=1}^j x_i$。于是偏和
\[
  S_j=\sum_{i=1}^j x_i=-\frac{\sqrt\nu}{\lambda}f(j),
\]
从而
\[
  x_j=S_j-S_{j-1}=-\frac{\sqrt\nu}{\lambda}\bigl(f(j)-f(j-1)\bigr)
\]
（约定 $f(0)=0$）。再由 $x_{j+1}-x_j=-I_j r_j$ 得
\[
  r_j=\frac1\lambda\Delta_j.
\]
这是（差一个总尺度的）唯一临界点，且自动满足 $r_j=r_{n-j}$。所构造的 $x$ 由 $f$ 的先增后减恰有一次变号，并满足 $\sum x_i=0$，故确为 Fiedler 向量；直接回代可验证 $Lx=\lambda x$ 与电流恒等式一致。代入得乘积 $\lambda_2\cdot Kf=M_n$。

### 3. 与边界值比较：$M_n$ 严格递增

由第 1 步，全局最大等于 $\max_{2\le k\le n}M_k$。只需证 $M_n>M_{n-1}$（$n\ge3$）。展开闭式得
\[
  M_n-M_{n-1}
  =n(n-1)-2\sqrt{2(n-1)(n-2)}-2\sum_{j=1}^{n-3}\delta_j,
\]
其中 $m=n-j-1$ 且
\[
  \delta_j=\sqrt{j(j+1)}\bigl(1+\rho(m)\bigr),\qquad
  \rho(m)=\sqrt{m(m+1)}-\sqrt{m(m-1)}-1
  =\frac{\sqrt2}{\sqrt{1+\sqrt{1-1/m^2}}}-1.
\]
（第二个等号来自 $A=m(m+1)$、$B=m(m-1)$ 的有理化。）于是 $\rho(m)>0$，且
\[
  \sum_{m=2}^{N}\rho(m)=\sqrt{N(N+1)}-N+1-\sqrt2,
  \qquad
  \sum_{m=2}^{\infty}\rho(m)=\frac32-\sqrt2.
\]
因此
\[
  \frac12\bigl(M_n-M_{n-1}\bigr)
  =T_n+\sum_{j=1}^{n-3}\Bigl(j+\tfrac12-\sqrt{j(j+1)}\Bigr)-E_n,
\]
其中
\[
  T_n=\frac{3(n-1)}2-\sqrt{2(n-1)(n-2)},
  \qquad
  E_n=\sum_{m=2}^{n-2}\sqrt{(n-1-m)(n-m)}\,\rho(m).
\]
由 $\sqrt{(n-m-1/2)^2-1/4}<n-m-1/2$ 与 $\sum m\rho(m)>0$ 得
\[
  E_n<(n-\tfrac12)S_n,\qquad
  S_n:=\sum_{m=2}^{n-2}\rho(m)=\sqrt{(n-1)(n-2)}-n+3-\sqrt2.
\]
中间的和式为正，故只需 $T_n-(n-1/2)S_n>0$。直接计算其 $n\to\infty$ 的极限为 $\sqrt2-5/8>0$，且对 $n\ge4$，
\[
  T_n-(n-\tfrac12)S_n-\Bigl(\sqrt2-\frac58\Bigr)
\]
在把 $\sqrt{(n-1)(n-2)}$ 移到一边并平方后，差的分子为 $16n(1+\sqrt2)+8\sqrt2+25>0$，分母为 $16\bigl(4n^2+(8\sqrt2-4)n+(9-4\sqrt2)\bigr)>0$。因而
\[
  T_n-(n-\tfrac12)S_n\ge\sqrt2-\frac58>0,
\]
从而 $M_n-M_{n-1}>2(\sqrt2-5/8)>0$。内部临界值严格大于一切真面子路径的最优值，故为全局最大。

## 与已有结果的关系

| 对象 | 已知 | 本笔记 |
|---|---|---|
| 一般图的自同构不变猜想 | Cruz Ortega–Menéndez-Conde 提出 | 未解决（仅路径） |
| $P_3$、$P_4$ 的最优值 | 同上，已显式给出 | 由通式复现 |
| 一般 $P_n$ | 原文标明未解决 | 闭式 $M_n$ 与最优 $r_j\propto\Delta_j$ |

## 验证

默认解释器运行：
```bash
python3 verify.py
```
检查：$\Delta_j>0$ 且回文；两种 $M_n$ 表达式一致；$n=3,4$ 与文献常数一致；最优射线的乘积达到 $M_n$；随机边权乘积不超过 $M_n$；$M_n$ 严格递增；差分恒等式；$T_n-(n-1/2)S_n\ge\sqrt2-5/8$。

## 诚实边界

- 本笔记只解决路径；一般图上的自同构不变猜想仍开放。
- 最优边权在尺度 $t>0$ 下唯一；定理不给出 $Kf$ 以外约束下的最优权。
- 有限 $n$ 的 $M_n$ 一般不是有理数（$M_4=20-8\sqrt3$ 已由原文指出）。
