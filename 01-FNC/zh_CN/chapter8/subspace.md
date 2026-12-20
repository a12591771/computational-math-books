---
numbering:
  enumerator: 8.4.%s
---
(section-krylov-subspace)=

# 克雷洛夫子空间

幂迭代和逆迭代有一个一经指出便显而易见的缺陷。给定一个种子向量 $\mathbf{u}$，它们会生成一列向量 $\mathbf{u}_1,\mathbf{u}_2,\ldots$，这些向量分别是 $\mathbf{u},\mathbf{A}\mathbf{u},\mathbf{A}^{2}\mathbf{u},\ldots$ 的数乘，但在估计特征向量时，只使用最新生成的向量。

按理说，如果我们在此前生成的所有向量的线性组合中搜索，结果至少不会更差，或许还会好得多。换句话说，我们要在下列矩阵的值域（列空间）中寻找解：

```{math}
:label: krylovmatrix
\mathbf{K}_m =
\begin{bmatrix}
  \mathbf{u} & \mathbf{A}\mathbf{u} & \mathbf{A}^{2} \mathbf{u} & \cdots & \mathbf{A}^{m-1} \mathbf{u}
\end{bmatrix}.
```

```{index} ! Krylov matrix, ! Krylov subspace
```

::::{prf:definition} 克雷洛夫矩阵与子空间
:label: definition-krylov
给定一个 $n\times n$ 矩阵 $\mathbf{A}$ 和一个 $n$ 维向量 $\mathbf{u}$，第 $m$ 个**克雷洛夫矩阵**是 $n\times m$ 矩阵 {eq}`krylovmatrix`。该矩阵的值域（即列空间）是第 $m$ 个{term}`克雷洛夫子空间` $\mathcal{K}_m$。
::::

一般来说，我们预期克雷洛夫[^kreeluv]子空间 $\mathcal{K}_m$ 的维数（即 $\mathbf{K}_m$ 的秩）等于 $m$，不过它也可能更小。

[^kreeluv]: “Krylov”的正确读音近似于“kree-luv”，但美国英语使用者常常读成“kreye-lahv”。

## 性质

正如我们在幂迭代中所见，克雷洛夫矩阵的一个优点是，只需反复进行矩阵—向量乘法，就能充分利用 $\mathbf{A}$ 的稀疏性来生成它。此外，它还具有一些重要的数学性质。

::::{prf:theorem}
:label: theorem-subspace-krylovmult
设 $\mathbf{A}$ 是一个 $n\times n$ 矩阵，$0<m<n$，并用向量 $\mathbf{u}$ 生成克雷洛夫子空间。若 $\mathbf{x}\in\mathcal{K}_m$，则有以下结论：

1. 存在某个 $\mathbf{z}\in\mathbb{C}^m$，使得 $\mathbf{x} = \mathbf{K}_m \mathbf{z}$。
2. $\mathbf{x} \in \mathcal{K}_{m+1}$。
3. $\mathbf{A}\mathbf{x} \in \mathcal{K}_{m+1}$。
::::

::::{prf:proof}
:enumerated: false

若 $\mathbf{x}\in\mathcal{K}_m$，则存在系数 $c_1,\ldots,c_m$，使得

```{math}
\mathbf{x} = c_1 \mathbf{u} + c_2 \mathbf{A} \mathbf{u} + \cdots + c_m \mathbf{A}^{m-1} \mathbf{u}.
```

因此，令 $\mathbf{z}= \begin{bmatrix} c_1 & \cdots & c_m \end{bmatrix}^T$。此外，$\mathbf{x}\in\mathcal{K}_{m+1}$，因为我们可以在求和中加上零乘以 $\mathbf{A}^{m}\mathbf{u}$。最后，
  
```{math}
\mathbf{A}\mathbf{x} = c_1 \mathbf{A} \mathbf{u} + c_2 \mathbf{A}^{2} \mathbf{u} + \cdots + c_m \mathbf{A}^{m} \mathbf{u} \in \mathcal{K}_{m+1}.
```

::::

## 降维

```{index} dimension reduction
```

问题 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 和 $\mathbf{A}\mathbf{x}=\lambda\mathbf{x}$ 都定义在维数很高的空间 $\real^n$ 或 $\mathbb{C}^n$ 中。一种近似求解方法是用维数低得多的子空间 $\mathcal{K}_m$（其中 $m\ll n$）取代整个 $n$ 维空间。Krylov 子空间方法的核心思想正是如此。

例如，我们可以在线性最小二乘的意义下理解 $\mathbf{A}\mathbf{x}_m\approx \mathbf{b}$——也就是说，利用 @theorem-subspace-krylovmult 令 $\mathbf{x}=\mathbf{K}_m\mathbf{z}$，

```{math}
:label: gmresdef
\min_{\mathbf{x}\in\mathcal{K}_m} \|  \mathbf{A}\mathbf{x}-\mathbf{b} \|
= \min_{\mathbf{z}\in\mathbb{C}^m} \| \mathbf{A}(\mathbf{K}_m\mathbf{z})-\mathbf{b} \|
= \min_{\mathbf{z}\in\mathbb{C}^m} \| (\mathbf{A}\mathbf{K}_m)\mathbf{z}-\mathbf{b} \|.
```

在这种情况下，生成 $\mathcal{K}_m$ 的自然初始向量是 $\mathbf{b}$。下面的例子尝试实现 {eq}`gmresdef`。我们会采取一项预防措施：由于向量 $\mathbf{A}^{k}\mathbf{b}$ 的范数可能变得很大或很小，因此每次乘以 $\mathbf{A}$ 后都进行归一化，就像幂迭代中那样。

::::{prf:example} Krylov 矩阵的条件性
:label: demo-subspace-unstable

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-subspace-unstable-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-subspace-unstable-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-subspace-unstable-python
:::
````
`````

::::

## Arnoldi 迭代

@demo-subspace-unstable 中收敛中断，是我们的方法存在一个关键数值缺陷所致：随着 $m$ 增大，Krylov 矩阵 {eq}`krylovmatrix` 的各列逐渐与主特征向量平行，正如 {eq}`poweriterconverge` 所预示的那样；因此，各列也会逐渐彼此平行。正如我们在 {numref}`section-leastsq-qr` 中看到的，近乎平行的向量可能导致数值消去。随着 $m$ 增大，$\mathbf{K}_m$ 的条件数会变大，这正是上述问题的表现；最终，求解最小二乘方程组时会产生过大的误差。

与 $\mathcal{K}_m$ 的病态基底截然相反的是正交规范基底。假设我们已知 $\mathbf{K}_m$ 的一个薄 QR 分解：

\begin{align*}
  \mathbf{K}_m  = \mathbf{Q}_m \mathbf{R}_m
  & =
  \begin{bmatrix}
    \mathbf{q}_1& \mathbf{q}_2 & \cdots & \mathbf{q}_m
  \end{bmatrix}
  \begin{bmatrix}
    R_{11} & R_{12} & \cdots & R_{1m} \\
    0 & R_{22} & \cdots & R_{2m} \\
    \vdots & & \ddots & \\
    0 & 0 & \cdots & R_{mm}
  \end{bmatrix}.
\end{align*}

那么，向量 $\mathbf{q}_1,\ldots,\mathbf{q}_m$ 就是我们要为 $\mathcal{K}_m$ 找到的正交规范基底。由 @theorem-subspace-krylovmult 可知，$\mathbf{A}\mathbf{q}_m \in \mathcal{K}_{m+1}$，因此

```{math}
:label: arnoldivec
\mathbf{A} \mathbf{q}_m = H_{1m} \, \mathbf{q}_1 + H_{2m} \, \mathbf{q}_2 + \cdots + H_{m+1,m}\, \mathbf{q}_{m+1}
```

对于某些 $H_{ij}$ 的取值，上式成立。注意，利用正交规范性，我们有

```{math}
:label: arnoldiip
\mathbf{q}_i^* (\mathbf{A}\mathbf{q}_m) = H_{im}, \qquad i=1,\ldots, m.
```

我们一开始假设已知 $\mathbf{q}_1,\ldots,\mathbf{q}_m$，所以 {eq}`arnoldivec` 中唯一未知的是 $H_{m+1,m}$ 和 $\mathbf{q}_{m+1}$。不过，它们只以乘积的形式出现；又因为 $\mathbf{q}_{m+1}$ 是一个_单位_向量，所以根据方程中的其他项，它们（除符号外）可以唯一确定。

现在可以逐步迭代。

```{index} ! Arnoldi iteration
```

::::{prf:definition} Arnoldi 迭代
:label: definition-arnoldi-iteration
给定矩阵 $\mathbf{A}$ 和向量 $\mathbf{u}$：

1. 令 $\mathbf{q}_1= \mathbf{u} \,/\, \| \mathbf{u}\|$。
2. 对 $m=1,2,\ldots$，执行以下步骤：

    a. 利用 {eq}`arnoldiip` 求出 $H_{im}$，其中 $i=1,\ldots,m$。

    b. 令

    :::{math}
    :label: arnoldigs
    \mathbf{v} = (\mathbf{A} \mathbf{q}_m) - H_{1m} \, \mathbf{q}_1 - H_{2m}\, \mathbf{q}_2 - \cdots - H_{mm}\, \mathbf{q}_m.
    :::

    c. 令 $H_{m+1,m}=\|\mathbf{v}\|$。

    d. 令 $\mathbf{q}_{m+1}=\mathbf{v}\,/\,H_{m+1,m}$。

返回矩阵 $\mathbf{Q}_{m+1}$（大小为 $n\times (m+1)$，其列为 $\mathbf{q}_1,\dots, \mathbf{q}_{m+1}$）以及矩阵 $\mathbf{H}_m$（大小为 $(m+1)\times m$）。
::::

向量 $\mathbf{q}_1,\dots, \mathbf{q}_m$ 构成空间 $\mathcal{K}_m$ 的一组标准正交基，因此非常适合用于该空间中的数值计算。矩阵 $\mathbf{H}_m$ 也起着重要作用，并且具有一种特殊的“上三角加一行”结构：

```{math}
:label: arnoldiH
\mathbf{H}_m = \begin{bmatrix}
    H_{11} & H_{12} & \cdots & H_{1m} \\
    H_{21} & H_{22} & \cdots & H_{2m} \\
    & H_{32} & \ddots & \vdots \\
    & & \ddots & H_{mm} \\
    & & & H_{m+1,m}
\end{bmatrix}.
```

```{index} ! upper Hessenberg matrix
```

::::{prf:definition} 上 Hessenberg 矩阵
:label: definition-upperhessenberg
若矩阵 $\mathbf{H}$ 满足 $i>j+1$ 时 $H_{ij}=0$，则称 $\mathbf{H}$ 为{term}`上 Hessenberg 矩阵`。
::::

将所有迭代中用到的恒等式 @arnoldivec 汇总，可得一个矩阵方程：

```{math}
:label: arnoldimat
\mathbf{A}\mathbf{Q}_m = \mathbf{Q}_{m+1} \mathbf{H}_m,
```

这是 Krylov 子空间方法中的一个基本恒等式。

## 实现

{numref}`函数 {number} <function-arnoldi>` 给出了 Arnoldi 迭代的一种实现。仔细检查可以发现，内层嵌套循环并未严格按照 {eq}`arnoldiip` 和 {eq}`arnoldigs` 实现。原因在于数值稳定性。虽然所述版本和实现版本在精确算术下数学等价（见 @problem-subspace-modifiedgs），但 {numref}`函数 {number} <function-arnoldi>` 中的方法更加稳定。

``````{prf:algorithm} arnoldi
:label: function-arnoldi

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-arnoldi-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-arnoldi-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-arnoldi-python
:::
````
`````
``````

::::{prf:example} Arnoldi 迭代
:label: demo-subspace-arnoldi

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-subspace-arnoldi-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-subspace-arnoldi-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-subspace-arnoldi-python
:::
````
`````

::::

下一节将重新讨论 @demo-subspace-arnoldi 中提出的想法：在 Krylov 子空间上近似求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$。@problem-subspace-arnoldieig 探讨了一个相关想法，用它近似求解矩阵 $\mathbf{A}$ 的特征值问题；稀疏矩阵的 `eigs` 就基于这种方法。

## 习题

``````{exercise}
:label: problem-subspace-permute
✍ 设 $\mathbf{A}=\displaystyle \begin{bmatrix}
0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \\ 1 & 0 & 0 & 0
\end{bmatrix}.$

**(a)** 求种子向量 $\mathbf{u}=\mathbf{e}_1$ 对应的 Krylov 矩阵 $\mathbf{K}_3$。 

**(b)** 求种子向量 $\mathbf{u}=\begin{bmatrix}1; \: 1;\: 1; \: 1\end{bmatrix}$ 对应的 $\mathbf{K}_3$。  
``````

``````{exercise}
:label: problem-subspace-conditioning
⌨ 对每个矩阵，列出 $m=1,\ldots,10$ 时的 2-范数条件数 $\kappa(\mathbf{K}_m)$。Krylov 种子取全 1 向量。

**(a)** @demo-subspace-unstable 中的矩阵

**(b)** $\begin{bmatrix}
-2 & 1 & & &  \\
1 & -2 & 1 & &  \\
& \ddots & \ddots & \ddots & \\
& & 1 & -2 & 1 \\
& & & 1 & -2
\end{bmatrix} \: (100\times 100)$

**(c)** $\begin{bmatrix}
-2 & 1 & & & 1 \\
1 & -2 & 1 & &  \\
& \ddots & \ddots & \ddots & \\
& & 1 & -2 & 1 \\
1 & & & 1 & -2
\end{bmatrix} \: (200\times 200) $
``````

% must stay as #3

``````{exercise}
:label: problem-subspace-matrixpolykrylov
✍ 证明：若 $\mathbf{x}\in\mathcal{K}_m$，则存在次数至多为 $m-1$ 的多项式 $p$，使得 $\mathbf{x}=p(\mathbf{A})\mathbf{u}$。（关于如何将多项式作用于矩阵，参见 {eq}`matrixpoly`。）
``````

``````{exercise}
:label: problem-subspace-flops
✍ 计算 {numref}`Function {number} <function-arnoldi>` 所需浮点运算次数的渐近表达式。假设由于矩阵具有稀疏性，矩阵-向量乘法 $\mathbf{A}\mathbf{u}$ 只需 $cn$ 次浮点运算，其中 $c$ 为常数，而不是通常所需的 $O(n^2)$ 次。
``````

``````{exercise}
:label: problem-subspace-initial
⌨ 对矩阵 $\mathbf{A}=\displaystyle \begin{bmatrix}  2& 1& 1& 0\\ 1 &3 &1& 0\\ 0& 1& 3& 1\\ 0& 1& 1& 2 \end{bmatrix}$ 生成的 Krylov 子空间进行 Arnoldi 迭代时，结果可能强烈依赖初始向量 $\mathbf{u}$。

**(a)** 使用以下种子向量，执行 {numref}`Function {number} <function-arnoldi>` 进行 3 次迭代，并输出 `Q`（它应为方阵）和 `H`。

*(i)* $\bigl[1,\,0,\,0,\,0\bigr]$ $\qquad$ *(ii)* $\bigl[1,\,1,\,1,\,1\bigr]$ $\qquad$ *(iii)* `rand(4)`

**(b)** 你能解释为什么 (a) 中的情形 (ii) 无法顺利完成吗？（提示：函数中的哪些语句在输入有限值时可能返回 NaN？）
``````

% must stay as #6

``````{exercise}
:label: problem-subspace-modifiedgs
✍ 如正文所述，{numref}`Function {number} <function-arnoldi>` 计算的 $H_{ij}$ 并非 {eq}`arnoldiip` 所定义的量，而是

$$
S_{ij} = \mathbf{q}_i^* ( \mathbf{A}\mathbf{q}_j - S_{1j}\,\mathbf{q}_1 - \cdots -
S_{i-1,j}\,\mathbf{q}_{i-1} )
$$

其中 $i=1,\ldots,j$。证明 $S_{ij}=H_{ij}$。（因此，该函数在数学上等价于我们的 Arnoldi 公式。）
``````

```{index} eigenvalue
```

% must stay as #7

``````{exercise}
:label: problem-subspace-arnoldieig
在低维空间 $\mathcal{K}_m$ 上近似求解特征值问题 $\mathbf{A}\mathbf{x}=\lambda\mathbf{x}$ 的一种方法，是将 $\mathbf{x}$ 限制在低维空间 $\mathcal{K}_m$ 中。

**(a)** ✍ 从 {eq}`arnoldimat` 出发，证明

$$
\mathbf{Q}_m^* \mathbf{A} \mathbf{Q}_m =  \tilde{\mathbf{H}}_m,
$$

其中，$\tilde{\mathbf{H}}_m$ 是删去 $\mathbf{H}_m$ 最后一行后得到的上 Hessenberg 矩阵。这个矩阵的大小是多少？

**(b)** ✍ 证明上述推理导出近似特征值问题 $\tilde{\mathbf{H}}_m\mathbf{z} \approx \lambda\mathbf{z}$。（提示：从 $\mathbf{A}\mathbf{x} \approx \lambda\mathbf{x}$ 出发，在应用 (a) 之前令 $\mathbf{x}=\mathbf{Q}_m\mathbf{z}$。）  

**(c)** ⌨ 对 @demo-subspace-unstable 中的矩阵使用随机种子向量调用 {numref}`函数 {number} <function-arnoldi>`。计算 $m=1,\ldots,40$ 时 $\tilde{\mathbf{H}}_m$ 的特征值，并逐一记录其中模最大的特征值与 $\mathbf{A}$ 的最大特征值之间的误差。绘制误差关于 $m$ 的半对数图。
``````