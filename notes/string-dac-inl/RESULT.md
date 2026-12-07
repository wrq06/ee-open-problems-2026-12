# 电阻串 DAC 在相对容差下的最坏 INL

**作者：** Wang, Ruiqi · Xi’an Jiaotong-Liverpool University（西交利物浦大学）  
**日期：** 2026-12-07（北京时间）  
**对象：** Kelvin / string DAC（$N$ 只串联单位电阻分压器）在独立相对容差模型下的最坏绝对积分非线性（INL）

## 模型

$N\ge 2$ 只电阻 $R_0,\ldots,R_{N-1}$ 串联在参考电压 $1$ 与地之间。每只电阻独立取值于区间 $[1-\varepsilon,1+\varepsilon]$，其中相对容差 $\varepsilon\in[0,1)$。自顶端起越过前 $k$ 只电阻后的抽头电压为

$$
V_k=\frac{\sum_{i=k}^{N-1}R_i}{\sum_{i=0}^{N-1}R_i},\qquad V_N=0.
$$

理想抽头为 $\mathrm{ideal}_k=(N-k)/N$。**最坏绝对 INL** 定义为

$$
\mathrm{INL}(N,\varepsilon)=\max\bigl|V_k-\mathrm{ideal}_k\bigr|,
$$

最大值取遍所有容许电阻赋值与全部抽头 $k$。半 LSB 为 $1/(2N)$。

本模型是**独立相对容差**的最坏情形分析，不是统计失配，也不覆盖 R–2R 梯形网络（后者见既有 closeout 中的 R–2R 容差结果）。

## 主结论

**定理 1（闭式）。** 对任意 $N\ge 2$、$\varepsilon\in[0,1)$ 与 $k=1,\ldots,N-1$，记

$$
e_k(N,\varepsilon)=\frac{2k(N-k)\,\varepsilon}{N\bigl(N-\varepsilon\,|N-2k|\bigr)}.
$$

则 $\mathrm{INL}(N,\varepsilon)=\max_{1\le k\le N-1}e_k(N,\varepsilon)$。

理由：$V_k$ 只依赖头段和 $H$ 与尾段和 $T$；在矩形约束 $H\in[k(1\pm\varepsilon)]$、$T\in[(N-k)(1\pm\varepsilon)]$ 上，分式 $T/(H+T)$ 的极值在四个角点，其中两角误差为 $0$，另两角给出上式（取使分母更小的符号）。

**定理 2（半 LSB 临界容差）。** 设 $\varepsilon\in[0,1/N]$。则

$$
\mathrm{INL}(N,\varepsilon)\le\frac{\varepsilon}{2},
$$

因而当 $\varepsilon<1/N$ 时 $\mathrm{INL}(N,\varepsilon)<1/(2N)$。另一方面，

$$
\mathrm{INL}\Bigl(N,\tfrac1N\Bigr)=\tfrac1{2N}.
$$

故使最坏 INL **首次达到半 LSB** 的临界相对容差恰为

$$
\varepsilon^\star=\frac1N.
$$

**定理 3（偶数 $N$ 的紧性）。** 若 $N$ 为偶数且 $\varepsilon\in[0,1/N]$，则 $\mathrm{INL}(N,\varepsilon)=\varepsilon/2$。构造：前 $N/2$ 只取 $1-\varepsilon$、后 $N/2$ 只取 $1+\varepsilon$（或对调），中点抽头误差恰为 $\varepsilon/2$。

**定理 4（奇数 $N$ 在临界点的达到）。** 若 $N=2m+1$ 为奇数，则在 $\varepsilon=1/N$ 时，取 $k=m+1$ 的头低尾高角点给出误差 $1/(2N)$，与定理 2 的上界相合。

## 证明要点

**闭式。** 见上；角点公式化简即 $e_k$。

**上界 $\varepsilon\le 1/N\Rightarrow e_k\le\varepsilon/2$。** 等价于 $4k(N-k)\le N\bigl(N-\varepsilon|N-2k|\bigr)$，即 $N\varepsilon|N-2k|\le (N-2k)^2$。

- 若 $N-2k=0$，两边为 $0$。
- 若 $N-2k>0$，则需 $\varepsilon\le (N-2k)/N$。在 $k=1,\ldots,\lfloor N/2\rfloor$ 中，最紧的是奇数 $N$ 且 $k=(N-1)/2$，此时上界恰为 $1/N$；偶数 $N$ 的下一个正间隔给出 $2/N\ge 1/N$。
- 若 $N-2k<0$，令 $d=2k-N>0$，则需 $\varepsilon\le d/N$。最紧的是奇数 $N$ 且 $d=1$（即 $k=\lfloor N/2\rfloor+1$），同样得到 $\varepsilon\le 1/N$。

**临界达到。** 偶数用中点构造；奇数用 $k=\lfloor N/2\rfloor+1$ 代入闭式得 $1/(2N)$。

**说明。** 当 $\varepsilon>1/N$ 时，上界 $\mathrm{INL}\le\varepsilon/2$ **一般不成立**（例如 $N=3,\varepsilon=1/2$ 时 $\mathrm{INL}=4/15>1/4$）。工程上相对容差远小于 $1/N$，定理 2 的区间已覆盖半 LSB 阈值判定。

## 机器证书

`verify.py` 复核：

- 符号恒等式 $N^2-4k(N-k)=(N-2k)^2$；
- $N\le 40$ 上上界不等式的数值抽样；$d^2-d+N$ 非负性；
- $N=2..60$：$\mathrm{INL}(1/N)=1/(2N)$，且 $\varepsilon<1/N$ 时 $\mathrm{INL}\le\varepsilon/2$；
- 偶数 $N$ 在 $\{0,1/(2N),1/N\}$ 上 $\mathrm{INL}=\varepsilon/2$；
- 奇数构造；
- $N\le 12$：闭式与全部 $2^N$ 端点枚举一致（44 组）；
- $N=2..32$ 临界表。

本机运行结果：`OVERALL: PASS`（9 项）。

## 与已有工作的关系

- 既有 closeout 中的 12 位 **R–2R** DAC 容差与三电容 RC 网络是不同拓扑；本稿只讨论 **电阻串 / Kelvin string**。
- 电阻串最坏 INL 的一阶估计 $\mathrm{INL}\approx \varepsilon/2$（中点抽头、参考电压为 1）是常见教材公式，由此可直接得到半 LSB 阈值 $\varepsilon^\star=1/N$。本稿把该估计提升为独立相对容差模型下的精确闭式，并证明 $\mathrm{INL}\le\varepsilon/2$ 在 $\varepsilon\in[0,1/N]$ 上严格成立（偶数 $N$ 全程取等），且该上界在 $\varepsilon>1/N$ 时不必成立。
- 不声称：DNL 的完整刻画、相关/梯度失配、开关电阻、或 $\varepsilon>1/N$ 时的紧上界。

## 如何复核

依赖：Python 3 与 SymPy。在本目录执行：

```bash
python verify.py
```

## 文件

| 文件 | 说明 |
|---|---|
| `RESULT.md` | 本说明 |
| `string_inl.py` | 闭式与穷举实现 |
| `verify.py` | 定理复核 |
| `certs/closed_vs_exhaustive.json` | $N\le 12$ 闭式=穷举 |
| `certs/crit_table.json` | $N\le 32$ 临界表 |
| `logs/verify.log` | `OVERALL: PASS` 记录 |
