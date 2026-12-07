# 直线型 \(k\)-树端到端等效电阻的增长密度

**Wang, Ruiqi · Xi’an Jiaotong-Liverpool University**  
AI 辅助研究手稿，2026-12-07（北京时间）。未经同行评审。

## 对象

把 \(n\) 个顶点排成一条线，凡距离至多 \(k\) 的顶点对之间各接一只单位电阻，所得图记作直线型 \(k\)-树 \(G_n^{(k)}\)（straight linear \(k\)-tree）。记端点 \(1\) 与 \(n\) 之间的等效电阻为
\[
R_n^{(k)}=r_{G_n^{(k)}}(1,n).
\]
\(k=1\) 时就是路图，\(R_n^{(1)}=n-1\)。\(k=2\) 的精确公式见 Barrett–Evans–Francis（[arXiv:1712.05883](https://arxiv.org/abs/1712.05883)，后刊于 Discrete Appl. Math. 258 (2019)），由此已得密度 \(1/5\)。同一文还根据数值证据提出了对一般 \(k\) 的增长密度猜想（arXiv 文本中的 Conjecture 42；期刊文本中的 Conjecture 7.2）：
\[
\lim_{n\to\infty}\bigl(R_{n+1}^{(k)}-R_n^{(k)}\bigr)=\frac{6}{k(k+1)(2k+1)}.
\]
\(k=3\) 时该式即为 \(1/14\)，已由 Evans–Hendel（[arXiv:2505.20539](https://arxiv.org/abs/2505.20539)）用删行 Laplacian 行列式的递推与 Binet 公式证得。一般 \(k\)（含一切 \(k\ge 4\)）在公开文献中此前仍为猜想。

## 主结论

对每个固定整数 \(k\ge 1\)，上述 Barrett–Evans–Francis 猜想成立：
\[
\lim_{n\to\infty}\bigl(R_{n+1}^{(k)}-R_n^{(k)}\bigr)
=\Biggl(\sum_{j=1}^k j^2\Biggr)^{-1}
=\frac{6}{k(k+1)(2k+1)}.
\]
**贡献是给出该已有猜想的一个对所有固定 \(k\) 统一的初等电路证明，而不是提出这条公式。** 公式本身应归功于 Barrett–Evans–Francis。本稿也不给出 \(C_k\) 的闭式，也不给出 \(k\ge 4\) 时有限 \(n\) 的精确 \(R_n^{(k)}\)（Evans–Hendel 对 \(k=3\) 另有精确 Binet 公式，此不重复）。

## 证明

### 1. 体电流与仿射电压

在顶点集 \(\mathbb Z\) 的无限直线型 \(k\)-树上，取仿射电位 \(v_i=A\,i\)。边 \(\{p,p+d\}\)（\(1\le d\le k\)）上的电流为 \(A d\)（电位差 \(Ad\)，电阻 \(1\)）。任意把 \(\mathbb Z\) 分成 \((-\infty,m]\) 与 \([m+1,\infty)\) 的割：恰有 \(d\) 条长度为 \(d\) 的边穿过该割，故净向右电流为
\[
\sum_{d=1}^k d\cdot(Ad)=A\sum_{d=1}^k d^2=A\,S_k,
\qquad S_k:=\sum_{d=1}^k d^2=\frac{k(k+1)(2k+1)}{6}.
\]
因此，要使体电流为单位电流，必须 \(A=1/S_k\)；此时两端电位差的主项为 \((n-1)/S_k\)。

### 2. Thomson 上界（单位流）

设 \(n>2k\)。在“体区”\(k<i\le n-k-d\) 上取 \(\phi(\{i,i+d\})=d/S_k\)。左端宽 \(k\) 的边界层与右端宽 \(k\) 的边界层各自构成与 \(n\) 无关的有限维线性方程组：要求内部 Kirchhoff 电流定律成立，并与体区流量在界面上衔接，且在顶点 \(1\) 注入总电流 \(1\)、在顶点 \(n\) 抽出总电流 \(1\)。该方程组系数由模板 \(\sum_{j=1}^k(\delta_{i+j}+\delta_{i-j}-2\delta_i)\) 决定，对固定 \(k\) 可解；任取一组解，其支撑落在两端各 \(O(k)\) 条边上。

Thomson 原理给出 \(R_n^{(k)}\le\mathcal E(\phi)\)。能量拆成体区与两端边界层：
\[
\mathcal E_{\mathrm{bulk}}
=\sum_{d=1}^k\sum_{\substack{i\\\text{bulk}}}\Bigl(\frac d{S_k}\Bigr)^2
=\sum_{d=1}^k(n-O(k))\,\frac{d^2}{S_k^2}
=\frac n{S_k}+C_{\mathrm{bulk}}(k),
\]
边界层能量各为与 \(n\) 无关的常数 \(C_L(k),C_R(k)\)。故
\[
R_n^{(k)}\le\frac n{S_k}+C_+(k).
\]

### 3. Dirichlet 下界（单位电位差）

Dirichlet 原理：\(1/R_n^{(k)}=\min E(v)\)，其中 \(v_1=0\)、\(v_n=1\)，
\[
E(v)=\sum_{\{i,j\}\in E(G_n^{(k)})}(v_i-v_j)^2.
\]
取测试函数 \(v_i=(i-1)/(n-1)\)。长度为 \(d\) 的边有 \(n-d\) 条，每条贡献 \((d/(n-1))^2\)，故
\[
E(v)=\sum_{d=1}^k(n-d)\frac{d^2}{(n-1)^2}
=\frac{n S_k-\sum_{d=1}^k d^3}{(n-1)^2}.
\]
于是
\[
R_n^{(k)}\ge\frac{(n-1)^2}{n S_k-\sum d^3}
=\frac n{S_k}+C_-(k)+o(1).
\]

### 4. 从 \(O(1)\) 到增量极限：体区递推

对内部顶点（无外电流），Kirchhoff 定律给出 \(2k\) 阶线性齐次数列
\[
\sum_{j=1}^k\bigl(v_{i+j}+v_{i-j}-2v_i\bigr)=0.
\]
特征方程在 \(\lambda=1\) 处有二重根（与 \(\lambda(\theta)\sim S_k\theta^2\) 于 \(\theta=0\) 的接触一致），对应通解中的仿射部分 \(A+Bi\)。其余根满足 \(|\lambda|\ne 1\)（带状 Toeplitz 符号 \(\sum_{j=1}^k 2(1-\cos j\theta)\) 仅在 \(\theta=0\) 为零），故两端边界层激发的模态在体区呈几何衰减。

因此存在常数 \(C_k\) 与 \(\rho_k\in(0,1)\)，使得
\[
R_n^{(k)}=\frac{n}{S_k}+C_k+O(\rho_k^n).
\]
（体电流条件固定 \(B=1/S_k\)；两端各贡献与 \(n\) 无关的附加常数，并吸收进 \(C_k\)。）特别地
\[
R_{n+1}^{(k)}-R_n^{(k)}=\frac1{S_k}+O(\rho_k^n)\to\frac1{S_k}.
\]

### 5. 与已知特例的核对

| \(k\) | \(S_k\) | 密度 \(1/S_k\) | 文献状态 |
|---:|---:|---:|---|
| 1 | 1 | 1 | 路图，精确 \(R_n=n-1\) |
| 2 | 5 | \(1/5\) | Barrett–Evans–Francis 精确式的推论 |
| 3 | 14 | \(1/14\) | Barrett–Evans–Francis 猜想的特例；Evans–Hendel 定理 |
| \(\ge 1\)（统一） | \(k(k+1)(2k+1)/6\) | \(6/(k(k+1)(2k+1))\) | Barrett–Evans–Francis 猜想；本稿给出统一证明 |

## 证书与复算

- `certificates/deltas.json`：对 \(k=1..8\)、若干有限 \(n\) 的端到端电阻增量（有理数或高精度），与 \(1/S_k\) 的误差表。
- `verify.py`：复核 \(S_k\) 公式；对小 \(k,n\) 用有理高斯消元核对增量；对较大 \(n\) 用 float64 核对 \(|R_{n+1}-R_n-1/S_k|\) 的衰减；核对仿射割电流恒等式 \(A S_k\)。

默认 `python3 verify.py` 应全部通过。

## 诚实边界

- 证明中边界层可解性与特征根 \(|\lambda|\ne 1\) 依赖带状符号仅在 \(\theta=0\) 接触零；这是该模板的标准事实，证书用小 \(k\) 的显式符号抽查。
- 未给出 \(C_k\) 的闭式，也未给出对所有 \(n\) 的精确 \(R_n^{(k)}\)（\(k\ge 4\) 仍开放）。
- 主结论是增量极限，不是有限 \(n\) 的恒等式；有理证书显示 \(k\ge 2\) 时有限增量永不等于 \(1/S_k\)。
