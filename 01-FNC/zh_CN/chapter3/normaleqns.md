---
numbering:
  enumerator: 3.2.%s
---
(section-leastsq-normaleqns)=

# 正规方程

```{index} linear least-squares problem
```

现在，我们来求解 {numref}`定义 {number} <definition-leastsq>` 中的一般线性最小二乘问题。也就是说，给定 $\mathbf{A}\in\real^{m \times n}$ 和 $\mathbf{b}\in\real^m$，其中 $m>n$，求使 $\| \mathbf{b} - \mathbf{A}\mathbf{x} \|_2$ 最小的 $\mathbf{x}\in\real^n$。

这个问题有一个简洁的显式解。在下面的证明中，我们将用到一个初等代数事实：对于两个向量 $\mathbf{u}$ 和 $\mathbf{v}$，

```{math}
  (\mathbf{u}+\mathbf{v})^T(\mathbf{u}+\mathbf{v}) = \mathbf{u}^T\mathbf{u} + \mathbf{u}^T\mathbf{v} + \mathbf{v}^T\mathbf{u}
  + \mathbf{v}^T\mathbf{v} = \mathbf{u}^T\mathbf{u} + 2\mathbf{v}^T\mathbf{u} + \mathbf{v}^T\mathbf{v}.
```

```{index} ! normal equations
```

````{prf:theorem}
:label: theorem-normaleqns

如果 $\mathbf{x}$ 满足 $\mathbf{A}^T(\mathbf{A}\mathbf{x}-\mathbf{b})=\boldsymbol{0}$，那么 $\mathbf{x}$ 就是线性最小二乘问题的解；也就是说，$\mathbf{x}$ 使 $\| \mathbf{b}-\mathbf{A}\mathbf{x} \|_2$ 最小。
````

````{prf:proof}
:enumerated: false


任取向量 $\mathbf{y}\in \real^n$。那么
  $\mathbf{A}(\mathbf{x}+\mathbf{y})-\mathbf{b}=\mathbf{A}\mathbf{x}-\mathbf{b}+\mathbf{A}\mathbf{y}$，并且
  
```{math}
\begin{split}
    \| \mathbf{A}(\mathbf{x}+\mathbf{y})-\mathbf{b} \|_2^2 &=
    [(\mathbf{A}\mathbf{x}-\mathbf{b})+(\mathbf{A}\mathbf{y})]^T[(\mathbf{A}\mathbf{x}-\mathbf{b})+(\mathbf{A}\mathbf{y})]\\
    &= (\mathbf{A}\mathbf{x}-\mathbf{b})^T(\mathbf{A}\mathbf{x}-\mathbf{b}) + 2(\mathbf{A}\mathbf{y})^T(\mathbf{A}\mathbf{x}-\mathbf{b}) + (\mathbf{A}\mathbf{y})^T(\mathbf{A}\mathbf{y})\\
    &= \| \mathbf{A}\mathbf{x}-\mathbf{b} \|_2^2 + 2\mathbf{y}^T \mathbf{A}^T(\mathbf{A}\mathbf{x}-\mathbf{b}) + \| \mathbf{A}\mathbf{y} \|_2^2 \\
    &= \| \mathbf{A}\mathbf{x}-\mathbf{b} \|_2^2 + \| \mathbf{A}\mathbf{y} \|_2^2 \\
    & \ge \| \mathbf{A}\mathbf{x}-\mathbf{b} \|_2^2.
  \end{split}
```
````
<!-- TODO: 奇异正规方程 -->

::::{prf:definition} 正规方程
:label: definition-normaleqns
给定 $\mathbf{A}\in \real^{m\times n}$ 和 $\mathbf{b}\in \real^{m}$，线性最小二乘问题 $\operatorname{argmin}\| \mathbf{b}- \mathbf{A} \mathbf{x}\|_2$ 的{term}`正规方程`为 $\mathbf{A}^T(\mathbf{A}\mathbf{x}-\mathbf{b})=\boldsymbol{0}$，等价地，

```{math}
:label: normaleqns
\mathbf{A}^T\mathbf{A}\mathbf{x} = \mathbf{A}^T\mathbf{b}.
```

::::

正规方程有几何解释，如 {numref}`fig-normaleqns2d` 所示。值域（列空间）中与 $\mathbf{b}$ 距离最近的向量，使向量差 $\mathbf{A}\mathbf{x}-\mathbf{b}$ 垂直于值域。因此，对于任意 $\mathbf{z}$，必有 $(\mathbf{A} \mathbf{z})^T(\mathbf{A}\mathbf{x}-\mathbf{b})=0$；若 $\mathbf{A}^T(\mathbf{A}\mathbf{x}-\mathbf{b})=\boldsymbol{0}$，这一条件便成立。

```{figure} figures/normaleqns2d.svg
:name: fig-normaleqns2d
正规方程的几何意义。最小残差与矩阵 $\mathbf{A}$ 的值域正交。
```

## 伪逆与正定性

将正规方程的左端写成 $(\mathbf{A}^T\mathbf{A})\,\mathbf{x}$，我们就能看出，式 {eq}`normaleqns` 是一个关于 $\mathbf{x}$ 的 *方形* $n\times n$ 线性方程组。

```{index} ! pseudoinverse
```

::::{prf:definition} 伪逆
:label: definition-pseudoinverse
若 $\mathbf{A}\in\real^{m\times n}$，其中 $m>n$ 且秩为 $n$，则它的{term}`伪逆`是一个 $n\times m$ 矩阵

```{math}
:label: pinv
\mathbf{A}^+ = (\mathbf{A}^T\mathbf{A})^{-1}\mathbf{A}^T.
```

::::

从数学上说，超定最小二乘问题 $\mathbf{A}\mathbf{x}\approx \mathbf{b}$ 的解为 $\mathbf{x}=\mathbf{A}^+\mathbf{b}$。

在计算上，我们可以把第 2 章关于 Julia 的观察推广一下：从数学上说，反斜杠运算等价于在方阵情形下左乘矩阵的逆，在矩形矩阵情形下左乘矩阵的伪逆。也可以直接用 `pinv` 计算伪逆，但和矩阵求逆一样，实际中很少需要这样做。

伪逆中出现的矩阵 $\mathbf{A}^T\mathbf{A}$ 有一些重要性质。

```{index} normal equations
```

::::{prf:theorem}
:label: theorem-ATA

对于任意满足 $m\ge n$ 的实 $m\times n$ 矩阵 $\mathbf{A}$，以下结论成立：

1. $\mathbf{A}^T\mathbf{A}$ 是对称矩阵。
2. $\mathbf{A}^T \mathbf{A}$ 是奇异矩阵，当且仅当 $\mathbf{A}$ 的列线性相关。（等价地，当且仅当 $\mathbf{A}$ 的秩小于 $n$。）
3. 若 $\mathbf{A}^T\mathbf{A}$ 非奇异，则它是正定矩阵。
::::

````{prf:proof}
:enumerated: false

第一部分留作习题 @problem-normaleqns-symmetry。对于第二部分，设 $\mathbf{A}^T\mathbf{A}\mathbf{z}=\boldsymbol{0}$。注意，$\mathbf{A}^T\mathbf{A}$ 是奇异矩阵，当且仅当 $\mathbf{z}$ 可以非零。左乘 $\mathbf{z}^T$，得到
  
```{math}
0 = \mathbf{z}^T\mathbf{A}^T\mathbf{A}\mathbf{z}=(\mathbf{A}\mathbf{z})^T(\mathbf{A}\mathbf{z}) = \| \mathbf{A}\mathbf{z} \|_2^2,
```

这等价于 $\mathbf{A}\mathbf{z}=\boldsymbol{0}$。因此，当且仅当 $\mathbf{A}$ 的列线性相关时，$\mathbf{z}$ 才可能非零。

最后，我们可以重复上面的推导，证明对于任意非零的 $n$ 维向量 $\mathbf{v}$，都有 $\mathbf{v}^T(\mathbf{A}^T\mathbf{A})\mathbf{v}=\| \mathbf{A}\mathbf{v} \|_2^2\ge 0$。根据定理的第二部分，等号不可能成立。
````

## 实现

伪逆的定义需要计算矩阵的逆，因此不建议在计算中使用伪逆。相反，我们根据正规方程的定义建立一个线性方程组，而我们已经知道如何求解这种方程组。求解线性最小二乘问题 $\mathbf{A}\mathbf{x}\approx\mathbf{b}$ 的步骤总结如下：

::::{prf:algorithm} 用正规方程求解线性最小二乘问题
:label: algorithm-normaleqns-solve

1. 计算 $\mathbf{N}=\mathbf{A}^T\mathbf{A}$。
2. 计算 $\mathbf{z} = \mathbf{A}^T\mathbf{b}$。
3. 求解 $n\times n$ 线性方程组 $\mathbf{N}\mathbf{x} = \mathbf{z}$，得到 $\mathbf{x}$。
::::

步骤 1 和步骤 3 的浮点运算次数占主导地位，见 {numref}`算法 {number} <algorithm-normaleqns-solve>`。

在最后一步，我们可以利用 @theorem-ATA 中证明的性质：$\mathbf{N}$ 是对称正定矩阵；因此，可以像 {numref}`section-linsys-structure` 中那样使用 Cholesky 分解。{numref}`函数 {number} <function-lsnormal>` 展示了这一细节。

``````{prf:algorithm} lsnormal
:label: function-lsnormal

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-lsnormal-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-lsnormal-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-lsnormal-python
:::
````
`````
``````

```{prf:theorem}
:label: theorem-normaleqns-flops
用正规方程求解线性最小二乘问题需要约 $mn^2 + \frac{1}{3}n^3$ 次浮点运算。
```

## 条件数与稳定性

我们已经在 Julia 中用 `A\b` 作为求解线性最小二乘问题 $\mathbf{A}\mathbf{x}\approx\mathbf{b}$ 的标准方式。反斜杠运算符采用的算法不会通过正规方程求解，因为这种做法不稳定。

线性最小二乘问题的条件数描述了解对数据 $\mathbf{A}$ 和 $\mathbf{b}$ 的变化有多敏感。这里要完整讨论条件数，内容会过于繁杂；不过，我们可以先了解其中的主要思想。首先，我们把之前对矩阵条件数的定义推广一下。

```{index} condition number; of linear least squares
```

```{index} condition number; of a matrix
```

````{prf:definition} 矩阵条件数（矩形情形）
若 $\mathbf{A}$ 是一个 $m\times n$ 矩阵，且 $m > n$，则定义其条件数为

```{math}
:label: rectcond
\kappa(\mathbf{A}) = \|\mathbf{A}\|_2 \cdot \|\mathbf{A}^{+}\|_2.
```

如果 $ \mathbf{A}$ 的秩小于 $n$（也就是说，它的列线性相关），那么 $\kappa(\mathbf{A})=\infty$。
````

只要最小残差范数 $\|\mathbf{b}-\mathbf{A}\mathbf{x}\|_2$ 相对较小，线性最小二乘问题的条件数就接近 $\kappa(\mathbf{A})$。

正规方程算法首先计算 $n\times n$ 线性系统 $(\mathbf{A}^T\mathbf{A})\mathbf{x} = \mathbf{A}^T \mathbf{b}$ 的数据。求解该系统时，数据中的扰动可能会被放大 $\kappa(\mathbf{A}^T\mathbf{A})$ 倍。

```{index} condition number; of normal equations
```

利用第 7 章的结果可以证明下面的结论。

````{prf:theorem} 正规方程中的条件数
若 $\mathbf{A}$ 是一个 $m\times n$ 矩阵，且 $m > n$，那么

```{math}
:label: condATA
\kappa(\mathbf{A}^T\mathbf{A}) = \kappa(\mathbf{A})^2.
```

````

正规方程中条件数的平方是算法不稳定的根源。如果 $\kappa(\mathbf{A})$ 很大，那么将它平方就可能导致正规方程不稳定：最小二乘问题的解本来就很敏感，而通过正规方程求解会让这种敏感性加倍。

::::{prf:example} 正规方程的不稳定性
:label: demo-normaleqns-instab

`````{tab-set}

````{tab-item} Julia
:sync: julia
:::{embed} #demo-normaleqns-instab-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-normaleqns-instab-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-normaleqns-instab-python
:::
```` 

`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_sr2b4xvc&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_cf8w6xvh%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-normaleqns-small
✍ 求出下列情形下的最小二乘解

```{math}
:numbered: false
\mathbf{A} = \begin{bmatrix}
2 & -1 \\
0 & 1 \\
-2 & 2
\end{bmatrix}, \qquad \mathbf{b} =
\begin{bmatrix}
1\\-5\\6
\end{bmatrix}.
```
``````

``````{exercise}
:label: problem-normaleqns-pinvcompute
✍ 利用 {eq}`pinv` 求矩阵 $\mathbf{A}=\begin{bmatrix}1&-2&3\end{bmatrix}^T$ 的伪逆 $\mathbf{A}^+$。

``````

``````{exercise}
:label: problem-normaleqns-symmetry
✍ 证明 @theorem-ATA 的第一个结论：对于任意满足 $m \ge n$ 的 $m\times n$ 矩阵 $\mathbf{A}$，$\mathbf{A}^T\mathbf{A}$ 都是对称矩阵。

``````

``````{exercise}
:label: problem-normaleqns-pinveqinv
✍ 证明：如果 $\mathbf{A}$ 是可逆方阵，那么 $\mathbf{A}^+=\mathbf{A}^{-1}$。
``````

``````{exercise}
:label: problem-normaleqns-ATAinv
**(a)** ✍ 证明：对于任意满足 $m>n$ 且 $\mathbf{A}^T\mathbf{A}$ 非奇异的 $m\times n$ 矩阵 $\mathbf{A}$，$\mathbf{A}^+\mathbf{A}$ 是 $n\times n$ 单位矩阵。

**(b)** ⌨ 用一个计算机示例说明，$\mathbf{A}\mathbf{A}^+$ 不一定是单位矩阵。（该矩阵的秩至多为 $n$，因此不可能是 $m\times m$ 单位矩阵。）
``````

``````{exercise}
:label: problem-normaleqns-projection
✍ 证明向量 $\mathbf{A}\mathbf{A}^+\mathbf{b}$ 是 $\mathbf{A}$ 的列空间（即值域）中距离 $\mathbf{b}$ 最近的向量，这里的距离按 2-范数衡量。
``````

``````{exercise}
:label: problem-normaleqns-flops
✍ 证明，@function-lsnormal 的浮点运算次数渐近地为 $\sim m n^2 + \tfrac{1}{3}n^3$。（注意，计算 $\mathbf{A}^T \mathbf{A}$ 时可以利用对称性，将计算量降至标准矩阵乘法所需计算量以下。求渐近计算量时，可以忽略总次数小于 3 的项，例如 $m n$。）
``````

``````{exercise}
:label: problem-normaleqns-dependent
⌨ 设 $t_1,\ldots,t_m$ 是区间 $[0,2\pi]$ 上 $m$ 个等距点。本题取 $m=500$。

**(a)** 设 $\mathbf{A}_\epsilon$ 是 {eq}`vandersystemrect` 中对应于用函数 $c_1 + c_2 \sin(t) + c_3 \cos\bigl((1+\epsilon)t\bigr)$ 拟合数据的矩阵。利用恒等式 {eq}`condATA`，列出 $\epsilon = 10^0, 10^{-1}, \ldots, 10^{-8}$ 时 $\mathbf{A}_\epsilon$ 的条件数。

**(b)** 将 (a) 中的拟合函数改为 $c_1 + c_2 \sin^2(t) + c_3 \cos^2\bigl( (1+\epsilon) t\bigr)$，重复 (a)。

**(c)** 为什么 (b) 中当 $\epsilon\to 0$ 时，$\kappa\bigl(\mathbf{A}_\epsilon\bigr)\to \infty$ 是合理的，而 (a) 中却不会出现这种情况？
``````

``````{exercise}
:label: problem-normaleqns-deficient
✍ ⌨  当 $\mathbf{A}$ 是秩小于 $n$ 的 $m\times n$ 矩阵时，伪逆仍有定义，并可用 `pinv` 计算（Julia 中该函数位于 `LinearAlgebra`，Python 中位于 `numpy.linalg`）。不过，这种情况下伪逆的性质并不总是符合直觉。设

```{math}
:numbered: false
\mathbf{A}_s =
\begin{bmatrix}
1 & 1 \\ 0 & 0 \\ 0 & s
\end{bmatrix}.
```

于是，$\mathbf{A}_0$ 的秩为 1。请通过实验验证，$\mathbf{A}_0^+\neq \lim_{s\to 0} \mathbf{A}_s^+$。
``````
