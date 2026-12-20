---
numbering:
  enumerator: 2.7.%s
---
(section-linsys-norms)=

# 向量范数与矩阵范数

本章目前对矩阵和向量的运算都是代数运算，与线性代数入门课程中的运算很相似。要进一步分析我们介绍过的算法，就需要一种度量向量和矩阵大小的方法——这里的大小指的是幅度或距离，而不是行数和列数。

## 向量范数

```{index} ! norm; vector
```

对于向量，我们使用**范数** $\| \cdot \|$。范数是从 $\real^n$ 到 $\real$ 的函数，对任意 $n$ 维向量 $\mathbf{x},\mathbf{y}$ 和标量 $\alpha$，它满足以下性质：[^complexnorm]

[^complexnorm]: 对于分量为复数的向量，上述性质同样成立，只需用复数模代替绝对值。
  
```{math}
\begin{align*}
\label{norm-properties}
\norm{\mathbf{x}} &\ge 0, \\
\norm{\mathbf{x}} &=0 \;\Leftrightarrow \; \mathbf{x}=\boldsymbol{0}, \\
\norm{\alpha \mathbf{x}} &= \abs{\alpha}\, \norm{\mathbf{x}}, \\
\norm{\mathbf{x}+\mathbf{y}} & \le \norm{\mathbf{x}} + \norm{\mathbf{y}}.
\end{align*}
```

最后一条性质称为**三角不等式**。我们可以自然地把 $\| \mathbf{x} \|=\| \mathbf{x}-\boldsymbol{0} \|$ 理解为 $\mathbf{x}$ 到原点的距离，把 $\| \mathbf{x}-\mathbf{y} \|$ 理解为 $\mathbf{x}$ 到 $\mathbf{y}$ 的距离。我们只使用最重要的三种向量范数，定义如下。

:::{prf:definition} 常用向量范数
:label: definition-vectornorms
**2-范数：** $\quad \twonorm{\mathbf{x}} = \left( \displaystyle \sum_{i=1}^n |x_i|^2 \right)^{\frac{1}{2}} = \sqrt{\rule[1mm]{0pt}{0.75em}\mathbf{x}^T \mathbf{x}}$

**$\infty$-范数**或**最大范数：** $\quad \infnorm{\mathbf{x}} = \displaystyle \max_{i=1,\dots,n} |x_i|$

**1-范数：** $\quad \onenorm{\mathbf{x}} = \displaystyle \sum_{i=1}^n |x_i|$
:::

2-范数对应于通常的欧几里得距离。

```{index} ! unit vector
```

```{prf:definition} 单位向量
:label: definition-unitvector
若向量 $\mathbf{x}$ 满足 $\| \mathbf{x} \|=1$，则称它为{term}`单位向量`。
```

对于任意非零向量 $\mathbf{v}$，我们都可以将它归一化，得到单位向量 $\mathbf{x}=\mathbf{v}/\|\mathbf{v}\|$。因此，我们可以将

```{math}
:label: magdir
  \mathbf{v} = \| \mathbf{v} \| \,\cdot\, \frac{\mathbf{v}}{\| \mathbf{v} \|}
```

即把非零向量 $\mathbf{v}$ 写成模长—方向的形式。

::::{prf:example} 向量范数
:label: demo-norms-vector
给定向量 $\mathbf{x}= \bigl[ 2 ,\, -3 ,\, 1 ,\, -1 \bigr]^T$，有
\begin{align*}
    \| \mathbf{x} \|_2 &= \sqrt{ 4 + 9 + 1 + 1 } = \sqrt{15}, \\[1ex]
    \| \mathbf{x} \|_\infty &= \max\{ 2,3,1,1 \} = 3,\\[1ex]
    \| \mathbf{x} \|_1 &= 2 + 3 + 1 + 1 = 7.
\end{align*}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-norms-vector-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-norms-vector-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-norms-vector-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_3dsmjlr2&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_6moz6cqm%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
:sync: python
````
`````

::::

:::{note}
通常只写 $\| \mathbf{x} \|$ 时，默认指 2-范数。不过，本节用它表示某个未具体指定的向量范数。
:::

如果向量序列 $\mathbf{x}_1,\mathbf{x}_2,\ldots$ 满足以下条件，我们就称它**收敛**到 $\mathbf{x}$：

```{math}
:label: vectorconverge
  \lim_{k\rightarrow\infty} \norm{\mathbf{x}_k - \mathbf{x}} = 0.
```

根据定义，向量序列在无穷范数下收敛，当且仅当它逐分量收敛。对于_任意_范数下的收敛序列，这一结论同样成立。

```{prf:theorem} 范数等价性
:label: theorem-normequivalence
  在有限维空间中，序列在任意一种范数下收敛，都意味着它在所有范数下收敛。
```

## 矩阵范数

```{index} ! norm; Frobenius
```

虽然我们把矩阵看作二维对象，但也可以把它看作向量：只需将各列依次叠放起来。[^colmajor] 因此，我们可以通过向量 2-范数来定义矩阵范数。

::::{prf:definition} 弗罗贝尼乌斯范数
:label: definition-frobenius
矩阵 $\mathbf{A}$ 的{term}`弗罗贝尼乌斯范数`定义为

```{math}
:label: frobenius
\| \mathbf{A} \|_F = \left( \sum_{i,j} |A_{ij}|^2 \right)^{1/2}.
```

::::

```{index} Julia; norm
```

<!-- 这是 Julia 中 `norm` 函数计算的范数。 -->

[^colmajor]: 列堆叠实际上是 Julia 在内存中存储矩阵的方式，称为**列优先顺序**。MATLAB 和 FORTRAN 也采用列优先顺序；C 和 Python 则采用行优先顺序，即按行堆叠。

不过，通常用不同的方式定义矩阵范数会更实用。

```{index} ! norm; matrix
```

::::{prf:definition} 诱导矩阵范数
:label: definition-inducednorm
给定向量范数 $\| \cdot \|_p$，对任意 $m\times n$ 矩阵 $\mathbf{A}$，定义其{term}`诱导矩阵范数`为

```{math}
:label: matrixnorm
\| \mathbf{A} \|_{p} = \max_{\| \mathbf{x} \|_p=1} \| \mathbf{A}\mathbf{x} \|_p =
\max_{\mathbf{x}\neq \boldsymbol{0}} \frac{\| \mathbf{A}\mathbf{x} \|_p}{\| \mathbf{x} \|_p}.
```

::::

上面的最后一个等号由线性性得出（见 @problem-norms-linearity）。这一范数定义源自将矩阵视为从 $\real^n$ 到 $\real^m$ 的线性算子。因此，例如在 2-范数下，

```{math}
\| \mathbf{A} \|_2 = \max_{\| \mathbf{x} \|_2=1} \| \mathbf{A}\mathbf{x} \|_2.
```

````{prf:example} 单位矩阵的范数
:label: example-norms-identity

在任意诱导矩阵范数下，单位矩阵 $\mathbf{I}$ 的范数都是 $1$。这是因为对所有向量 $\mathbf{x}$，都有 $\| \mathbf{I}\mathbf{x} \| = \| \mathbf{x} \|$，所以在单位向量上取 $\| \mathbf{I}\mathbf{x} \|$ 的最大值为 $1$。
````

可以从几何角度理解诱导范数的定义。将单位“球面”上的每个向量 $\mathbf{x}$（这里的单位球面由所选向量范数定义）映射到其像 $\mathbf{A}\mathbf{x}$；矩阵 $\mathbf{A}$ 的范数，就是包含所有这些像的最小“球”的半径。

诱导矩阵范数的定义看起来或许有些复杂。不过，直接从定义可以得到一些重要性质。

````{prf:theorem} 范数不等式
:label: theorem-norms-inequalities
设 $\| \cdot \|$ 表示一个矩阵范数及其所诱导的向量范数。那么，对所有维数相容的矩阵和向量，

```{math}
:label: normineq1
\| \mathbf{A}\mathbf{x} \| \le \| \mathbf{A} \|\cdot \| \mathbf{x} \|.
```

对于所有尺寸相容的矩阵，

```{math}
:label: normineq2
\| \mathbf{A}\mathbf{B} \| \le \| \mathbf{A} \|\cdot\| \mathbf{B} \|.
```

对于方阵 $\mathbf{A}$，

```{math}
:label: normineq3
\| \mathbf{A}^k \| \le \| \mathbf{A} \|^k \text{ for any integer $k\ge 0$.}
```
````

````{prf:proof}
:enumerated: false

当 $\mathbf{x}=\boldsymbol{0}$ 时，第一个结论显然成立；否则，

```{math}
:enumerated: false
\frac{ \| \mathbf{A}\mathbf{x} \| }{\| \mathbf{x} \|} \le
\max_{\mathbf{x}\neq \boldsymbol{0}}  \frac{\| \mathbf{A}\mathbf{x} \|}{\| \mathbf{x} \|} = \| \mathbf{A} \|.
```

由此可得不等式 {eq}`normineq2`，因为

```{math}
:enumerated: false
\| \mathbf{A}\mathbf{B}\mathbf{x} \| =\| \mathbf{A}(\mathbf{B}\mathbf{x}) \|\le \| \mathbf{A} \|\cdot\| \mathbf{B}\mathbf{x} \| \le
\| \mathbf{A} \|\cdot\| \mathbf{B} \|\cdot\| \mathbf{x} \|,
```

于是

```{math}
:enumerated: false
\| \mathbf{A}\mathbf{B} \| = \max_{\mathbf{x}\neq \boldsymbol{0}} \frac{\| \mathbf{A}\mathbf{B}\mathbf{x} \|}{\| \mathbf{x} \|} \le
\max_{\mathbf{x}\neq \boldsymbol{0}} \| \mathbf{A} \|\cdot\| \mathbf{B} \| = \| \mathbf{A} \|\cdot\| \mathbf{B} \|.
```

最后，反复应用 {eq}`normineq2` 即得 {eq}`normineq3`。
````

我们遇到过的两个向量范数所诱导的矩阵范数，都可以根据矩阵元素轻松计算。

::::{prf:theorem} 矩阵无穷范数与 1-范数

```{math}
:label: mxinfnorm
\| \mathbf{A} \|_\infty = \max_{1\le \,i \,\le m} \sum_{j=1}^n |A_{ij}|,
```

```{math}
:label: mxonenorm
\| \mathbf{A} \|_1 = \max_{1\le \,j\, \le n} \sum_{i=1}^m |A_{ij}|.
```

::::

````{tip}
:open: false
记忆 @mxinfnorm 和 @mxonenorm 的一个窍门是：符号 $\infty$ 横向延伸，而数字 $1$ 纵向延伸，分别表示相应公式中求和的方向。此外，对于 $m\times 1$ 矩阵，这两个公式给出的结果都与向量范数相同。两种情形下，都要先对矩阵元素取绝对值，再求和。
````

````{note}
矩阵 2-范数没有类似 {eq}`mxinfnorm` 或 {eq}`mxonenorm` 那样的一般简单公式。第 7 章将进一步讨论矩阵 2-范数的计算。
````

尽管 2-范数没有简单的计算公式，但在许多应用和定理中，它仍是默认选择。

````{important}
通常默认采用的矩阵范数是诱导 2-范数。
````

::::{prf:example} 矩阵范数
:label: demo-norms-matrix

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-norms-matrix-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-norms-matrix-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-norms-matrix-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_8punhv2l&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_zv331y04%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
:sync: python
````
`````

::::

## 习题

``````{exercise}
:label: problem-norms-taxicab
✍ 为什么向量的 1-范数也称为*出租车范数*？
``````

``````{exercise}
:label: problem-norms-circle

✍ **(a)** 画出无穷范数下的单位“圆”，即所有满足 $\| \mathbf{x} \|_\infty=1$ 的向量 $\mathbf{x}\in\real^2$ 所构成的集合。

**(b)** 画出 1-范数下的单位“圆”。
``````

``````{exercise}
:label: problem-norms-inequalities

✍ 证明对所有向量 $\mathbf{x}\in\real^n$，

**(a)** $\| \mathbf{x} \|_\infty \le \| \mathbf{x} \|_2; \qquad$ 
**(b)** $\| \mathbf{x} \|_2 \le \| \mathbf{x} \|_1$.
``````

``````{exercise}
:label: problem-norms-csinequality
✍ 证明对任意向量 $\mathbf{x}$、$\mathbf{y}\in\real^n$，有 $|\mathbf{x}^T\mathbf{y}| \le \norm{\mathbf{x}}_1\, \norm{\mathbf{y}}_\infty.$
``````

``````{exercise}
:label: problem-norms-linearity
✍ 利用 @definition-inducednorm 证明：对于任意诱导矩阵范数、矩阵 $\mathbf{A}$ 和标量 $c$，都有 $\| c\mathbf{A} \| = |c|\cdot \| \mathbf{A} \|.$
``````

``````{exercise}
:label: problem-norms-extremal

✍ 令 $\mathbf{A} =
\displaystyle \begin{bmatrix}
-1 & 1 \\ 2 & 2
\end{bmatrix}.$

**(a)** 求所有满足 $\|\mathbf{x}\|_\infty=1$ 且 $\| \mathbf{A}\mathbf{x} \|_\infty=\| \mathbf{A} \|_\infty$ 的向量。

**(b)** 求一个满足 $\|\mathbf{x}\|_1=1$ 且 $\| \mathbf{A}\mathbf{x} \|_1=\| \mathbf{A} \|_1$ 的向量。

**(c)** 求一个满足 $\|\mathbf{x}\|_2=1$ 且 $\| \mathbf{A}\mathbf{x} \|_2=\| \mathbf{A} \|_2$ 的向量。（提示：利用 $\|\mathbf{A}\|_2$ 的定义，即在单位向量中取 $\|\mathbf{A}\mathbf{x}\|_2$ 的最大值，并将单位向量参数化为 $(\cos(\theta),\sin(\theta))$。这样，$\twonorm{\mathbf{A}\mathbf{x}}^2$ 就是关于 $\theta$ 的函数，很容易求出它的最大值。）
``````

``````{exercise}
:label: problem-norms-equivalence
✍ 证明 @matrixnorm 中矩阵范数的两个公式等价。
``````

``````{exercise}
:label: problem-norms-inverse
✍ 证明：对于任意诱导矩阵范数和非奇异矩阵 $\mathbf{A},$ 都有 $\| \mathbf{A}^{-1} \| \ge (\| \mathbf{A} \|)^{-1}.$（提示：应用 @theorem-norms-inequalities。）
``````

``````{exercise}
:label: problem-norms-maxelement

✍ **(a)** 证明，对于任意 $\mathbf{v}\in \real^n,$

```{math}
\| \mathbf{v} \|_p \ge \max_{i=1,\ldots,n} |v_i|,
```

其中 $p=1,$ $2,$ 或 $\infty.$

**(b)** 证明，对于任意 $\mathbf{A}\in\real^{n \times n},$

```{math}
\| \mathbf{A} \|_p \ge \max_{i,j=1,\ldots,n} |A_{ij}|,
```

其中 $p=1,$ $2,$ 或 $\infty.$（提示：当 $p=2$ 时，对选取的一个合适的特定 $\mathbf{x}$，将 {eq}`normineq1` 变形。）
``````

``````{exercise}
:label: problem-norms-diagnorm
✍ 利用 @definition-inducednorm 证明：若 $\mathbf{D}$ 是对角矩阵，则 $\|\mathbf{D}\|_2 = \max_{i} |D_{ii}|.$ 可以假设矩阵为实方阵，但这不会对结果或证明产生实质影响。（提示：令 $M=\max_{i} |D_{ii}|.$ 分两步证明，先证明 $\|\mathbf{D}\|_2\ge M$，再单独证明 $\|\mathbf{D}\|_2\le M.$）
``````

``````{exercise}
:label: problem-norms-neumann

✍ 设 $\mathbf{A}$ 为 ${n\times n}$ 矩阵，且在某个诱导矩阵范数下有 $\| \mathbf{A} \|<1$。

**(a)** 证明 $(\mathbf{I}-\mathbf{A})$ 非奇异。（提示：利用诱导矩阵范数的定义证明：如果对所有非零 $\mathbf{x}$ 都有 $(\mathbf{I}-\mathbf{A})\mathbf{x}=\boldsymbol{0}$，那么 $\| \mathbf{A} \|\ge 1$。）

**(b)** 证明 $\displaystyle \lim_{m\rightarrow \infty} \mathbf{A}^m = \boldsymbol{0}$.（与向量的情形一样，对于矩阵，若 $\| \mathbf{B}_m-\mathbf{L} \| \rightarrow 0$，我们就称 $\mathbf{B}_m \rightarrow \mathbf{L}$。）

**(c)** 利用 (a) 和 (b)，证明我们可以得到几何级数

```{math}
(\mathbf{I}-\mathbf{A})^{-1} = \sum_{k=0}^\infty \mathbf{A}^k.
```

（提示：从 $\left(\displaystyle\sum_{k=0}^m \mathbf{A}^k\right)(\mathbf{I}-\mathbf{A})$ 开始，并取极限。）
``````
