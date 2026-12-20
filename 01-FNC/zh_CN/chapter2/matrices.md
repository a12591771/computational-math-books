---
numbering:
  enumerator: 2.2.%s
---
(section-linsys-matrices)=

# 矩阵计算

```{attention}
建议先复习 @section-appendix-linear-algebra 中的线性代数内容，再阅读本节。
```

从简化的角度看，矩阵就是一个遵循特定代数法则的数表。但矩阵在科学计算中无处不在，主要是因为它们能表示向量上的线性运算。此外，向量的用途远不止于你在微积分中学到的三维物理量表示。

## 记号

我们用粗体大写字母表示矩阵，用粗体小写字母表示向量。*本书中所有具名向量都是列向量*。粗体符号 $\boldsymbol{0}$ 根据上下文可以表示全零向量或零矩阵；我们只用 $0$ 表示标量零。

表示矩阵的某个元素时，我们使用矩阵名称的大写字母，但*不加粗*。例如，$A_{24}$ 表示 $\mathbf{A}$ 的第 $(2,4)$ 个元素。[^subscript] 表示向量的元素时，我们只用一个下标，例如 $x_3$。如果你看到一个带有一个或多个下标的粗体字母，就可以知道它表示某个序列或指标集合中的矩阵或向量。

[^subscript]: 这一点与常见记号略有不同。在这种语境下，人们更常写作小写字母 $a_{24}$。我们认为，我们的记号能让混合符号组成的表达式更加一致、清晰，也更接近计算机代码的写法。

我们经常需要把矩阵的各列看作向量。按照我们的约定，用矩阵名称的小写粗体形式加上下标来表示列号。因此，$\mathbf{a}_1,\mathbf{a}_2,\ldots,\mathbf{a}_n$ 是 $m\times n$ 矩阵 $\mathbf{A}$ 的各列。反过来，定义向量序列 $\mathbf{v}_1,\ldots,\mathbf{v}_p$ 时，我们也可以默认把它们看作矩阵 $\mathbf{V}$ 的各列。有时我们会写成 $\mathbf{V}=\bigl[ \mathbf{v}_j \bigr]$，以强调这一联系。

```{index} transpose, adjoint of a matrix, ! symmetric matrix, hermitian matrix
```

矩阵的转置记作 $\mathbf{A}^T$。转置会交换矩阵的行与列。对于复矩阵，转置还涉及复共轭[^conjugate]。

::::{prf:definition} 伴随矩阵
:label: definition-adjoint
矩阵 $\mathbf{A}$ 的{term}`伴随矩阵`（或厄米共轭矩阵）记作 $\mathbf{A}^*$，它是 $\mathbf{A}$ 的转置逐元素取复共轭所得的矩阵。
::::

如果 $\mathbf{A}$ 是实矩阵，那么 $\mathbf{A}^*=\mathbf{A}^T$。

::::{prf:definition} 对称矩阵与厄米矩阵
:label: definition-symmetric-matrix
{term}`对称矩阵`是满足 $\mathbf{A}^T=\mathbf{A}$ 的方阵。{term}`厄米矩阵`（或自伴矩阵）是满足 $\mathbf{A}^*=\mathbf{A}$ 的方阵。
::::

[^conjugate]: 复数的共轭可以通过将其中虚数单位 $i$ 的所有实例替换为 $-i$ 得到。

```{index} ! identity matrix
```

:::{prf:definition} 单位矩阵
:label: definition-identity-matrix
$n$ 阶{term}`单位矩阵`记作 $\mathbf{I}$，有时也记作 $\mathbf{I}_n$。它是一个 $n\times n$ 矩阵，主对角线上的元素全为 $1$，其余元素全为 $0$。它是矩阵乘法的乘法单位元。对于单位矩阵的各列，我们不沿用通常的命名约定，而将它们记作 $\mathbf{e}_j$。
:::

## 分块矩阵表达式

我们常常需要把矩阵拆分成几个分别命名的部分。例如，可以写成

```{math}
  \mathbf{A} =
  \begin{bmatrix}
    \mathbf{A}_{11} & \mathbf{A}_{12} & \mathbf{A}_{13} \\
    \mathbf{A}_{21} & \mathbf{A}_{22} & \mathbf{A}_{23}
  \end{bmatrix}, \qquad
  \mathbf{B} =
  \begin{bmatrix}
    \mathbf{B}_1 \\ \mathbf{B}_2 \\ \mathbf{B}_3
  \end{bmatrix}.
```

通常默认：上下排列的分块列数相同，左右排列的分块行数相同。只要各分块的维数彼此相容，通常就可以像把分块当作标量那样进行矩阵乘法。例如，沿用上面的定义，我们说 $\mathbf{A}$ 是一个分块 $2\times 3$ 矩阵，$\mathbf{B}$ 是一个分块 $3\times 1$ 矩阵，因此可以写成

```{math}
  \mathbf{A} \mathbf{B} =
  \begin{bmatrix}
    \mathbf{A}_{11}\mathbf{B}_1 + \mathbf{A}_{12}\mathbf{B}_2 + \mathbf{A}_{13}\mathbf{B}_3 \\
    \mathbf{A}_{21}\mathbf{B}_1 + \mathbf{A}_{22}\mathbf{B}_2 + \mathbf{A}_{23}\mathbf{B}_3
  \end{bmatrix},
```

前提是各个分块的乘积都有定义。对于转置，例如有

```{math}
  \mathbf{A}^T =
  \begin{bmatrix}
    \mathbf{A}_{11}^T & \mathbf{A}_{21}^T \\[2mm]
    \mathbf{A}_{12}^T & \mathbf{A}_{22}^T \\[2mm]
    \mathbf{A}_{13}^T & \mathbf{A}_{23}^T
  \end{bmatrix}.
```

## 向量与矩阵基础

向量和矩阵是科学计算的重要组成部分。所有现代编程语言都提供了操作向量和矩阵的方法，不必逐个处理其中的元素。

::::{prf:example} 矩阵运算
:label: demo-matrices

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-matrices-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-matrices-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-matrices-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_gso8lihq&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_1kvepxso%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 行与列运算

矩阵乘法中的一个关键恒等式是

```{math}
  \mathbf{A} \mathbf{e}_j = \mathbf{a}_j.
```

```{prf:observation}
在右侧乘以单位矩阵的第 $j$ 列，会得到矩阵的第 $j$ 列。
```

此外，表达式

```{math}
  \mathbf{A}
  \begin{bmatrix}
    \mathbf{e}_1 & \mathbf{e}_3 & \mathbf{e}_5
  \end{bmatrix}
```

给出三列。Julia 中的等价表达式是 `A[:,1:2:5]`。

我们可以利用恒等式 $(\mathbf{R}\mathbf{S})^T=\mathbf{S}^T\mathbf{R}^T$，把同样的思路推广到行。令 $\mathbf{B}=\mathbf{A}^T$，并将其列记为 $\bigl[ \mathbf{b}_j \bigr]$，注意到

```{math}
  (\mathbf{b}_j)^T = (\mathbf{B} \mathbf{e}_j)^T = \mathbf{e}_j^T \mathbf{B}^T = \mathbf{e}_j^T \mathbf{A}.
```

但 $\mathbf{e}_j^T$ 是单位矩阵 $\mathbf{I}$ 的第 $j$ 行，而 $\mathbf{b}_j^T$ 是 $\mathbf{B}$ 的第 $j$ 列的转置；由 $\mathbf{B}=\mathbf{A}^T$ 可知，它就是 $\mathbf{A}$ 的第 $j$ 行。因此，*用单位矩阵的第 $j$ 行从左侧相乘，就能提取第 $j$ 行*。于是，从矩阵中提取单个元素 $(i,j)$，可写为 $\mathbf{e}_i^T \mathbf{A} \mathbf{e}_j$。

能够通过代数运算提取矩阵的特定行和列，就可以轻松进行按行或按列的运算，例如线性组合。

````{prf:example}
设 $\mathbf{A}$ 有五列。将 $\mathbf{A}$ 的第三列的两倍加到第一列，可写为

```{math}
\mathbf{A}(\mathbf{e}_1+2\mathbf{e}_3).
```

假设我们想“原地”完成这个运算，也就是说，用所得结果替换 $\mathbf{A}$ 的第一列，同时保持其余四列不变。我们可以将 $\mathbf{A}$ 替换为

```{math}
  \mathbf{A}
  \begin{bmatrix}
    \mathbf{e}_1+2\mathbf{e}_3 & \mathbf{e}_2 & \mathbf{e}_3 & \mathbf{e}_4 & \mathbf{e}_5
  \end{bmatrix}.
```

:::::{tab-set}
::::{tab-item} Julia
:sync: julia

```{index} ! Julia; +=
```

Julia 中的等价写法是

```julia
A[:, 1] += 2A[:, 3]
```

`+=` 运算符表示将左侧的值递增。`-=` 和 `*=` 也有类似的含义。
::::

:::{tab-item} MATLAB
:sync: matlab
MATLAB 中的等价写法是

```matlab
A(:, 1) = A(:, 1) + 2 * A(:, 3)
```

:::
:::{tab-item} Python
:sync: python
NumPy 中的等价写法是

```python
A[:, 0] += 2 * A[:, 2]
```

`+=` 运算符表示将左侧的值递增。`-=` 和 `*=` 也有类似的含义。
:::
::::
:::::
````

## 练习

``````{exercise}
:label: problem-matrices-blockpower
✍ 假设 

```{math}
:numbered: false
\mathbf{C} =
\begin{bmatrix}
\mathbf{I} & \mathbf{A} \\ -\mathbf{I} & \mathbf{B}
\end{bmatrix}.
```

用分块记号求 $\mathbf{C}^2$ 和 $\mathbf{C}^3$。
``````

``````{exercise}
:label: problem-matrices-products
⌨ 设

```{math}
:numbered: false
\mathbf{A} =
\begin{bmatrix}
2 & 1 & 1 & 0 \\ 0 & -1 & 4 & 1 \\ 2 & 2 & 0 & -2 \\ 1 & 3 & -1
& 5
\end{bmatrix},
\quad
\mathbf{B} =
\begin{bmatrix}
3 & -1 & 0 & 2 \\ 7 & 1 & 0 & 2
\end{bmatrix},
```

```{math}
:numbered: false
\mathbf{u} =
\begin{bmatrix}
2 \\ -1 \\ 3 \\ 1
\end{bmatrix},
\quad
\mathbf{v} =
\begin{bmatrix}
\pi \\ e
\end{bmatrix}.
```

（不要对 $\mathbf{v}$ 中的数值进行舍入——请用计算机的原生命令求出这些数值。）对于下面每个表达式，请用计算机求出结果，或者说明该结果为何不存在。

**(a)** $\mathbf{A} \mathbf{B},\quad$
**(b)** $\mathbf{B} \mathbf{A},\quad$
**(c)** $\mathbf{v}^T \mathbf{B},\quad$
**(d)** $\mathbf{B} \mathbf{u},\quad$
**(e)** $\bigl[ \, \mathbf{u}\:\: \mathbf{A}\mathbf{u} \:\: \mathbf{A}^2 \mathbf{u} \:\: \mathbf{A}^3 \mathbf{u} \bigr]$。
``````

``````{exercise}
:label: problem-matrices-innerouter
⌨ 设

```{math}
:numbered: false
\mathbf{u} =
\begin{bmatrix}
1\\3\\5\\7\\9\\11
\end{bmatrix}, \qquad
\mathbf{v} =
\begin{bmatrix}
-60 \\ -50 \\ -40 \\ -30 \\ -20 \\ -10
\end{bmatrix}.
```

**(a)** 求内积 $\mathbf{u}^T\mathbf{v}$ 和 $\mathbf{v}^T\mathbf{u}$。

**(b)** 求外积 $\mathbf{u}\mathbf{v}^T$ 和 $\mathbf{v}\mathbf{u}^T$。
``````

``````{exercise}
:label: problem-matrices-transpose
⌨ 任意选取一个 $3\times 4$ 矩阵 $\mathbf{A}$ 和一个 $4\times 2$ 矩阵 $\mathbf{B}$，举例说明恒等式 $(\mathbf{A}\mathbf{B})^T=\mathbf{B}^T\mathbf{A}^T$。
``````

``````{exercise}
:label: problem-matrices-inverseprod
✍ 证明：若 $\mathbf{A}$ 和 $\mathbf{B}$ 可逆且大小相同，则 $(\mathbf{A}\mathbf{B})^{-1}=\mathbf{B}^{-1}\mathbf{A}^{-1}$。（构造出该逆矩阵的同时，也就说明了 $\mathbf{A}\mathbf{B}$ 可逆。）
``````

``````{exercise}
:label: problem-matrices-elementary
✍ 设 $\mathbf{B}$ 是任意一个 $4\times 3$ 矩阵。下面每小题都用 $\mathbf{B}$ 描述了一个矩阵 $\mathbf{A}$。请将 $\mathbf{A}$ 表示为 $\mathbf{B}$ 与一个或多个其他矩阵的乘积。

**(a)** $\mathbf{A}\in\real^{4 \times 1}$，其结果是将 $\mathbf{B}$ 的第一列加到其最后一列的 $-2$ 倍上。

**(b)** $\mathbf{A}\in\real^{4 \times 3}$ 的各行依次为 $\mathbf{B}$ 的第 4、3、2、1 行。

**(c)** $\mathbf{A}\in\real^{4 \times 3}$ 的第一列等于 $\mathbf{B}$ 的第一列乘以 $1$，第二列等于 $\mathbf{B}$ 的第二列乘以 $2$，第三列等于 $\mathbf{B}$ 的第三列乘以 $3$。

**(d)** $A$ 是 $\mathbf{B}$ 的所有元素之和（一个标量）。
``````

``````{exercise}
:label: problem-matrices-reverse
 **(a)** ✍ 证明：对于长度相同的实向量 $\mathbf{v}$ 和 $\mathbf{w}$，内积 $\mathbf{v}^T\mathbf{w}$ 与 $\mathbf{w}^T\mathbf{v}$ 相等。

**(b)** ✍ 证明或举出反例：关于外积 $\mathbf{v}\mathbf{w}^T$ 与 $\mathbf{w}\mathbf{v}^T$ 的对应命题是否成立。
``````
