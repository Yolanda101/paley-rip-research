# 16 · Paley 矩阵的限制等距猜想

压缩感知与数论　｜　部分定理已证明，完整猜想开放　｜　2026-12-02

## 猜想

对素数 $p\equiv1\pmod4$，令 $\Phi_p$ 为由模 $p$ 平方剩余构成的标准 Paley 等角紧框架，大小为 $(p+1)/2$ 行、$p+1$ 列。是否存在常数 $c_1,c_2>0$ 和 $0<\delta<\sqrt2-1$，使所有充分大的这些素数上，只要 $x\in\mathbb C^{p+1}$ 的非零坐标数不超过 $\lfloor c_1p/(\log p)^{c_2}\rfloor$，就有 $(1-\delta)\|x\|_2^2\le\|\Phi_px\|_2^2\le(1+\delta)\|x\|_2^2$？

## 统计意义与已知进展

目标是用一张确定的测量矩阵同时保留所有稀疏信号的长度。已有带数论假设的进展；其他显式矩阵突破平方根尺度，也不能直接给出指定 Paley 矩阵的这个强界。

[Satake，猜想 4 及矩阵定义](https://arxiv.org/html/2405.08608v2) · [条件性结果](https://doi.org/10.1016/j.laa.2021.08.018)

## 研究结果 · Research results（2026-12-02）

[English working paper](Paley-RIP.pdf) · [LaTeX source](Paley-RIP.tex) · [中文证明全过程](Proof-Notes.md) · [Verification code](check.py) · [Expected output](results.txt)

The unrestricted conjecture remains open. For every fixed $c>0$ and $0<\alpha\le1$, the distortion at $K=\lfloor cp/(\log p)^\alpha\rfloor$ tends to one on an infinite sequence of primes. Thus a valid exponent must exceed one. A converse pair of estimates characterizes distortion on a single interval in terms of short-interval Legendre bias. For supports covered by a fixed number of blocks of length $p^{3/4-\varepsilon}$, and their fractional linear images, distortion tends to zero uniformly for fixed $0<\varepsilon<1/4$.

完整猜想仍开放。英文稿定理 2.2 排除了所有 $0<\alpha\le1$，推论 3.2 刻画了连续列子问题，定理 4.1 给出了结构化支持超过平方根尺度的上界。无限素数列的存在性来自 Graham–Ringrose 定理，有限计算复核了连续列向量的精确失真和投影对称性。

## Reproduction · 复核

From the repository root, use Python 3.11 or newer. Only the standard library is needed. 在仓库根目录中运行以下命令。脚本先做精确整数复核，再检查小素数的傅里叶恒等式。

```sh
python3 check.py | diff -u results.txt -
```

Rebuild the English paper with `latexmk` and a LaTeX installation containing `amsmath`, `amssymb`, `amsthm`, `lmodern`, `geometry` and `hyperref`. 英文 PDF 的重建命令如下。

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build Paley-RIP.tex
```
