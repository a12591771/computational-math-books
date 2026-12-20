---
numbering:
  enumerator: 2.9.%s
---
(section-linsys-structure)=

# 利用矩阵结构

计算中常会遇到这样一种情况：问题具有某些性质或结构，我们可以利用它们更快或更准确地求解。矩阵的许多性质都会影响 LU 分解。下面介绍一种容易检验的性质。

:::{prf:definition} 对角占优矩阵
:label: definition-diagdom
若 $n \times n$ 矩阵 $\mathbf{A}$ 满足下列条件，则称其为**对角占优矩阵**：

```{math}
:label: diag-dominant
  |A_{ii}| > \sum_{\substack{j=1\\ j \neq i}}^{n} |A_{ij}| \hskip 0.25in \text{for each } i=1,\ldots,n.
```

:::

对角占优有一项对计算很有用的性质。

:::{prf:theorem} 对角占优矩阵
:label: theorem-diagdom
对角占优矩阵可逆，而且为了保证其 LU 分解的稳定性，不需要进行行主元选取。
:::

接下来，我们讨论另外三类矩阵。对于这些矩阵，LU 分解需要采用一些重要的特殊处理。

(section-structure-banded)=

## 带状矩阵

```{index} ! bandwidth of a matrix, ! tridiagonal matrix
```

::::{prf:definition} 带宽
:label: definition-bandwidth
若 $j-i > b_u$ 时 $A_{ij}=0$，则称矩阵 $\mathbf{A}$ 的**上带宽**为 $b_u$；若 $i-j > b_\ell$ 时 $A_{ij}=0$，则称其**下带宽**为 $b_\ell$。总{term}`带宽`定义为 $b_u+b_\ell+1$。当 $b_u=b_\ell=1$ 时，我们得到重要的特殊情形：{term}`三对角矩阵`。
::::

::::{prf:example} 带状矩阵
:label: demo-structure-banded

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-banded-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-banded-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-banded-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_kssim3xb&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_h8j007ry%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

```{index} pivoting
```

如果不采用按行选主元，$\mathbf{L}$ 和 $\mathbf{U}$ 因子会分别保留 $\mathbf{A}$ 的下带宽和上带宽。由于零元素的位置可以预先确定，我们可以跳过与这些元素相关的乘法和加法，因此在因子分解和三角代入中都能节省计算量。

```{prf:observation}
当上带宽为 $b_u$、下带宽为 $b_\ell$ 时，不选主元的 LU 因子分解需要 $O(b_u b_\ell n)$ 次浮点运算。
```

```{index} sparse matrix
```

若要利用稀疏性带来的计算节省，就需要修改 {numref}`Function %s <function-lufact>` 和三角代入程序。另一种做法是将矩阵转换为一种名为**稀疏矩阵**的特殊类型，让 Julia 自动利用其结构。第 7 章和第 8 章会更详细地介绍稀疏矩阵。

## 对称矩阵

```{index} symmetric matrix
```

回顾 @definition-symmetric-matrix 中的定义：对称矩阵是满足 $\mathbf{A}^T = \mathbf{A}$ 的方阵。对称矩阵在应用中十分常见，因为许多相互作用本质上具有对称性，例如引力和社交网络中的互为好友关系。在线性代数中，对称性可以简化许多性质和算法。经验上，如果矩阵具有对称性，就应当加以利用并予以保留。

在分解 $\mathbf{A}=\mathbf{L}\mathbf{U}$ 中，我们任意规定 $\mathbf{L}$ 的对角元素为 1，却没有对 $\mathbf{U}$ 作同样规定。这会破坏对称性，因此我们需要将目标改为

$$
\mathbf{A}=\mathbf{L}\mathbf{D}\mathbf{L}^T,
$$

其中 $\mathbf{L}$ 是单位下三角矩阵，$\mathbf{D}$ 是对角矩阵。为推导这种分解的算法，我们先对 {eq}`matrixouter` 作一点推广，此处不附证明。

::::{prf:theorem} 外积的线性组合
设 $\mathbf{D}$ 是一个 $n\times n$ 对角矩阵，其对角元素为 $d_1,d_2,\ldots,d_n$，并设 $\mathbf{A}$ 和 $\mathbf{B}$ 也是 $n\times n$ 矩阵。将 $\mathbf{A}$ 的列记作 $\mathbf{a}_1,\dots,\mathbf{a}_n$，将 $\mathbf{B}$ 的行记作 $\mathbf{b}_1^T,\dots,\mathbf{b}_n^T$。那么

```{math}
:label: matrixouter3
\mathbf{A}\mathbf{D}\mathbf{B} = \sum_{k=1}^n d_k \mathbf{a}_k \mathbf{b}_k^T.
```

::::

我们用一个简单的例子推导 LDL$^T$ 分解。

::::{prf:example} 对称 LDL$^T$ 分解
:label: demo-structure-symm

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-symm-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-symm-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-symm-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_nht1nazx&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_sjcn4ux7%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

实际上，计算时不必对 $\mathbf{A}$ 的上三角部分做任何运算，因为这些运算总是与下三角部分的运算互为镜像。因此可以证明，LDL$^T$ 分解所需的工作量约为标准 LU 分解的一半。

::::{prf:observation}
对称 $n \times n$ 矩阵的 LDL$^T$ 分解若能成功完成，约需 $\frac{1}{3}n^3$ 次浮点运算。
::::

正如主元选取对于稳定地进行 LU 分解是必要的，不选主元的 LDL$^T$ 分解也可能不稳定，甚至可能不存在。我们不展开讨论这些细节，因为我们关心的是如何将这种分解专门用于还具有另一种重要性质的矩阵。

(sec-SPD)=

## 对称正定矩阵

设 $\mathbf{A}$ 是一个 $n\times n$ 矩阵，且 $\mathbf{x}\in\real^n$。注意，$\mathbf{x}^T\mathbf{A}\mathbf{x}$ 是一个 $1\times n$ 矩阵、一个 $n\times n$ 矩阵和一个 $n\times 1$ 矩阵的乘积，因此它是一个标量，有时称为**二次型**。它可以表示为

```{math}
:label: quadratic-form
  \mathbf{x}^T\mathbf{A}\mathbf{x} = \sum_{i=1}^n \sum_{j=1}^n A_{ij}x_ix_j.
```

```{index} ! symmetric positive definite matrix
```

```{index} see: SPD matrix; symmetric positive definite matrix
```

::::{prf:definition} 对称正定矩阵
:label: definition-SPDmatrix
{term}`对称正定矩阵`（简称 SPD 矩阵）是一个实 $n\times n$ 矩阵 $\mathbf{A}$，它是对称矩阵，并且满足

```{math}
:label: SPD-def
  \mathbf{x}^T \mathbf{A} \mathbf{x} > 0
```

对所有非零 $\mathbf{x}\in\real^n$ 都成立。

::::

通常很难直接根据定义检验正定性。不过，正定性有一些等价条件。例如，一个对称矩阵正定，当且仅当它的所有特征值都是实数且为正。SPD 矩阵具有重要性质，并且在一些正定性可从理论上确定的应用中出现。

我们来看看正定性对 LDL$^T$ 分解意味着什么。计算可得

```{math}
  0 < \mathbf{x}^T\mathbf{A}\mathbf{x} = \mathbf{x}^T \mathbf{L} \mathbf{D} \mathbf{L}^T \mathbf{x} = \mathbf{z}^T \mathbf{D} \mathbf{z},
```

其中 $\mathbf{z}=\mathbf{L}^T \mathbf{x}$。注意，由于 $\mathbf{L}$ 是单位下三角矩阵，因此非奇异，所以 $\mathbf{x}=\mathbf{L}^{-T}\mathbf{z}$。令 $\mathbf{z}=\mathbf{e}_k$，其中 $k=1,\ldots,n$，便可从右向左读出这些等式，并得出 $D_{kk}>0$ 对所有 $k$ 都成立。因此，我们可以写出一种平方根公式：[^sqrt]

[^sqrt]: 除了这里这种对角正定情形，矩阵平方根并不容易定义，所以不要把这里的记号推广到其他情形。

```{math}
:label: diag-sqrt
  \mathbf{D} =
  \begin{bmatrix}
    D_{11} &        &        & \\
           & D_{22} &        & \\
           &        & \ddots & \\
           &        &        & D_{nn}
  \end{bmatrix}
=   \begin{bmatrix}
    \sqrt{D_{11}} &        &        & \\
           & \sqrt{D_{22}} &        & \\
           &        & \ddots & \\
           &        &        & \sqrt{D_{nn}}
  \end{bmatrix}^{\,2}
= \bigl( \mathbf{D}^{1/2} \bigr)^2.
```

现在有 $\mathbf{A}=\mathbf{L}\mathbf{D}^{1/2}\mathbf{D}^{1/2}\mathbf{L}^T= \mathbf{R}^T \mathbf{R}$，其中 $\mathbf{R} =\mathbf{D}^{1/2}\mathbf{L}^T$ 是一个对角元为正的上三角矩阵。

```{index} ! matrix factorization; Cholesky, Cholesky factorization
```

```{index} pivoting
```

::::{prf:theorem} Cholesky 分解
:label: theorem-cholesky-factorization
任意 SPD 矩阵 $\mathbf{A}$ 都可以分解为

$$
\mathbf{A} = \mathbf{R}^T \mathbf{R},
$$

其中，$\mathbf{R}$ 是对角元为正的上三角矩阵。这称为**Cholesky 分解**。
::::

无主元的 LDL$^T$ 分解既不稳定，也并非总是存在；但对于 SPD 矩阵，可以证明，为保证 Cholesky 分解存在且稳定，无须选主元。

::::{prf:observation}
对一个 $n \times n$ 的 SPD 矩阵进行 Cholesky 分解，约需 $\frac{1}{3}n^3$ 次浮点运算。
::::

Cholesky 分解速度快且稳定，因此是求解 SPD 矩阵线性系统的首选方法。此外，Cholesky 算法失败（出现虚数平方根或除以零）当且仅当矩阵 $\mathbf{A}$ 不是正定矩阵。对于一个没有其他已知性质的对称矩阵，这通常是检验其正定性的最佳方法。

::::{prf:example} Cholesky 分解
:label: demo-structure-cholesky

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-cholesky-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-cholesky-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-cholesky-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_vkskhfxz&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_gck9ml7f%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-structure-diagdom
✍ 对每个矩阵，使用 {eq}`diag-dominant` 判断它是否对角占优。

```{math}
:numbered: false
\mathbf{A} =
\begin{bmatrix}
3  & 1  & 0 & 1  \\
0  & -2 & 0 & 1  \\
-1 & 0  & 4 & -1 \\
0  & 0  & 0 & 6
\end{bmatrix},
\quad
\mathbf{B} =
\begin{bmatrix}
1  & 0  & 0  & 0 & 0  \\
0  & 1  & 0  & 0 & 0  \\
0  & 0  & 1  & 0 & 0  \\
0  & 0  & 0  & 1 & 0  \\
0  & 0  & 0  & 0 & 0
\end{bmatrix},
\quad \mathbf{C} =
\begin{bmatrix}
2  & -1 & 0  & 0      \\
-1 & 2  & -1 & 0      \\
0  & -1 & 2  & -1     \\
0  & 0  & -1 & 2
\end{bmatrix}.
```
``````

``````{exercise}
:label: problem-structure-SPD

⌨ 对每个矩阵，通过观察或数值 Cholesky 分解判断它是否为对称正定矩阵（SPD）。

```{math}
:numbered: false
\mathbf{A} =
\begin{bmatrix}
1 & 0 & -1 \\ 0 & 4 & 5 \\ -1 & 5 & 10
\end{bmatrix},
\qquad
\mathbf{B} =
\begin{bmatrix}
1 & 0 & 1 \\ 0 & 4 & 5 \\ -1 & 5 & 10
\end{bmatrix},
\qquad
\mathbf{C} =
\begin{bmatrix}
1 & 0 & 1 \\ 0 & 4 & 5 \\ 1 & 5 & 1
\end{bmatrix}.
```
``````

``````{exercise}
:label: problem-structure-SPDdiag

✍ 证明对称正定矩阵的对角元都是正数。（提示：对 {eq}`SPD-def` 取若干特殊情形。）
``````

``````{exercise}
:label: problem-structure-luband

⌨ 参照 {numref}`函数 {number} <function-lufact>`，编写函数 `luband`。该函数以带状矩阵及其上、下带宽为输入，并返回 LU 分解因子（不进行选主元）。函数应避免对已知为零的位置进行算术运算。（提示：参见 {numref}`section-linsys-efficiency` 中给出的效率更高的 `lufact` 形式。只需限制循环中访问的行和列。）

用一个下带宽为 1、上带宽为 2 的 $7 \times 7$ 矩阵测试你的函数，该矩阵的元素如下：

```{math}
:numbered: false
A_{ij} = \begin{cases} \frac{1}{i+j}, & -1 \le i-j \le 2,\\ 
0 & \text{otherwise.} \end{cases}
```
``````

``````{exercise}
:label: problem-structure-tridiagonal

⌨ *（仅适用于 Julia）* `Tridiagonal` 矩阵类型会调用专门的线性方程组求解算法。

**(a)** 设 `n=2000`、`t=0`。在一个循环中运行 100 次，每次按以下方式生成一个线性方程组：
``` julia
A = triu( tril(rand(n, n),1), -1)
b = ones(n)
x = A \ b
```
使用 `@elapsed` 测量执行 `A\b` 所需的时间，并将该时间累加到 `t`。打印最终的 `t` 值。

**(b)** 重复 (a) 中的实验，但按以下方式生成矩阵：
``` julia
A = Tridiagonal(rand(n,n))
```
(a) 和 (b) 两部分的运行时间之比是多少？

**(c)** 现在对 $n=2000,2400,2800,\ldots,4000$ 重复 (b) 中的实验，并将每个 $n$ 对应的总时间存入一个向量。以双对数坐标绘制运行时间关于 $n$ 的图像。运行时间最接近 $O(n)$、$O(n^2)$ 还是 $O(n^3)$？（如果答案不明显，可将每个 $n$ 对应的求解次数增加 100 次或更多。）
``````

``````{exercise}
:label: problem-structure-ATA
✍ 证明：若 $\mathbf{A}$ 是任意可逆实方阵，则 $\mathbf{A}^T\mathbf{A}$ 是对称正定矩阵（SPD）。（提示：先验证它是对称矩阵，再证明对所有 $\mathbf{x}$ 都有 $\mathbf{x}^T\mathbf{A}^T\mathbf{A}\mathbf{x} \ge 0$。最后说明当 $\mathbf{x}\neq \boldsymbol{0}$ 时，为什么该表达式不可能为零。）

``````
