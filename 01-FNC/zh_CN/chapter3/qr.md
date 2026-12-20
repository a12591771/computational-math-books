---
numbering:
  enumerator: 3.3.%s
---
(section-leastsq-qr)=

# QR 分解

```{index} ! orthogonal vectors, ! orthonormal vectors
```

满足某种性质的向量组在理论和计算中都很有用。

::::{prf:definition} 正交向量
:label: definition-orthogonalvectors
若 $\mathbf{u},\mathbf{v}\in\real^n$ 满足 $\mathbf{u}^T\mathbf{v}=0$，则称这两个向量为{term}`正交向量`。若向量组 $\mathbf{q}_1,\ldots,\mathbf{q}_k$ 满足正交条件，则称它是正交向量组：

```{math}
:label: orthogonality
i \neq j \quad \Rightarrow \quad \mathbf{q}_i^T\mathbf{q}_j = 0.
```

若 {eq}`orthogonality` 成立，且对所有 $i=1,\ldots,k$ 都有 $\mathbf{q}_i^T\mathbf{q}_i=1$，则称这些向量为{term}`标准正交向量`。
::::

```{index} inner product
```

在二维和三维空间中，正交与垂直是同一概念。

正交向量可以简化内积。例如，若 $\mathbf{q}_1$ 和 $\mathbf{q}_2$ 正交，则

```{math}
:label: orthosubtract
\| \mathbf{q}_1 - \mathbf{q}_2 \|_2^2 = (\mathbf{q}_1-\mathbf{q}_2)^T(\mathbf{q}_1-\mathbf{q}_2)
= \mathbf{q}_1^T\mathbf{q}_1 - 2 \mathbf{q}_1^T\mathbf{q}_2 + \mathbf{q}_2^T\mathbf{q}_2
= \|\mathbf{q}_1\|_2^2 + \|\mathbf{q}_2\|_2^2.
```

与本章其余部分一样，我们将只使用 2-范数。

```{index} subtractive cancellation
```

方程 {eq}`orthosubtract` 是正交性在计算上具有吸引力的关键原因。{numref}`fig-nonorthogonal` 展示了非正交向量如何产生多维版本的消去现象：此时 $\|\mathbf{x}-\mathbf{y}\|$ 远小于 $\|\mathbf{x}\|$ 和 $\|\mathbf{y}\|$。如图所示，正交向量不会出现这种现象。根据方程 {eq}`orthosubtract`，向量和或差的模大于原向量的模。

```{figure} figures/nonorthogonal.svg
:name: fig-nonorthogonal
相减时，非正交向量可能发生抵消；而正交向量则不会。
```

```{prf:observation}
向量正交时，它们的加法和减法必定是良态的。
```

## 正交矩阵与列正交归一（ONC）矩阵

关于正交向量的论述，用矩阵形式表达往往更简洁。设 $\mathbf{Q}$ 是一个 $n\times k$ 矩阵，其列向量 $\mathbf{q}_1, \ldots, \mathbf{q}_k$ 两两正交。正交条件 {eq}`orthogonality` 可简洁地写为 $\mathbf{Q}^T\mathbf{Q}$ 是一个对角矩阵，因为

```{math}
\mathbf{Q}^T \mathbf{Q} =
\begin{bmatrix}
\mathbf{q}_1^T \\[1mm] \mathbf{q}_2^T \\ \vdots \\ \mathbf{q}_k^T
\end{bmatrix}
\begin{bmatrix}
\mathbf{q}_1 & \mathbf{q}_2 &  \cdots & \mathbf{q}_k
\end{bmatrix}
=
\begin{bmatrix}
\mathbf{q}_1^T\mathbf{q}_1 & \mathbf{q}_1^T\mathbf{q}_2 & \cdots & \mathbf{q}_1^T\mathbf{q}_k \\[1mm]
\mathbf{q}_2^T\mathbf{q}_1 & \mathbf{q}_2^T\mathbf{q}_2 & \cdots & \mathbf{q}_2^T\mathbf{q}_k \\
\vdots & \vdots & & \vdots \\
\mathbf{q}_k^T\mathbf{q}_1 & \mathbf{q}_k^T\mathbf{q}_2 & \cdots & \mathbf{q}_k^T\mathbf{q}_k
\end{bmatrix}.
```

如果 $\mathbf{Q}$ 的列向量是标准正交的，那么 $\mathbf{Q}^T\mathbf{Q}$ 就是 $k\times k$ 单位矩阵。这一性质十分重要，因此我们在此打破常规，给这类矩阵专门命名。

```{index} ! ONC matrix
```

```{prf:definition} ONC 矩阵
:label: definition-onc
{term}`ONC 矩阵`是指列向量构成标准正交向量组的矩阵。
```

````{prf:theorem} ONC 矩阵
:label: theorem-qr-ONC

设 $\mathbf{Q}$ 是实 $n\times k$ ONC 矩阵（即列向量标准正交的矩阵）。那么：

1. $\mathbf{Q}^T\mathbf{Q} = \mathbf{I}$（$k\times k$ 单位矩阵）。
2. 对所有 $k$ 维向量 $\mathbf{x}$，都有 $\| \mathbf{Q}\mathbf{x} \|_2 = \| \mathbf{x} \|_2$。
3. $\| \mathbf{Q} \|_2=1$。
````

````{prf:proof}
:enumerated: false

第一条已在上文推导。第二条遵循一个我们已经十分熟悉的推导模式：

```{math}
\| \mathbf{Q}\mathbf{x} \|_2^2 = (\mathbf{Q}\mathbf{x})^T(\mathbf{Q}\mathbf{x}) = \mathbf{x}^T \mathbf{Q}^T \mathbf{Q} \mathbf{x} = \mathbf{x}^T \mathbf{I} \mathbf{x} = \| \mathbf{x} \|_2^2.
```

定理的最后一条留作习题。
````

```{index} ! orthogonal matrix
```

特别值得关注的是*方阵* ONC 矩阵。[^ortho]

```{prf:definition} 正交矩阵
:label: definition-orthogonalmatrix
{term}`正交矩阵`是列向量标准正交的方阵。
```

正交矩阵还具有 @theorem-qr-ONC 中未提及的性质。

[^ortho]: 容易混淆的是，列向量相互正交的方阵未必是正交矩阵；列向量还必须是标准正交的，这一条件更严格。

````{prf:theorem} 正交矩阵
:label: theorem-qr-orthogmatrix

设 $\mathbf{Q}$ 是实 $n\times n$ 正交矩阵。那么：
1. $\mathbf{Q}^T = \mathbf{Q}^{-1}$。
2. $\mathbf{Q}^T$ 也是正交矩阵。
3. 在 2-范数下，$\kappa(\mathbf{Q})=1$。
4. 对任意其他 $n\times n$ 矩阵 $\mathbf{A}$，都有 $\| \mathbf{A}\mathbf{Q} \|_2=\| \mathbf{A} \|_2$。
5. 若 $\mathbf{U}$ 是另一个 $n\times n$ 正交矩阵，则 $\mathbf{Q}\mathbf{U}$ 也是正交矩阵。
````

::::{prf:proof}
:enumerated: false
由于 $\mathbf{Q}$ 是列向量正交归一的矩阵，$\mathbf{Q}^T\mathbf{Q}=\mathbf{I}$。这三个矩阵都是 $n\times n$ 矩阵，因此 $\mathbf{Q}^{-1}=\mathbf{Q}^T$。其余命题的证明留作习题。
::::

## 正交分解

现在我们来介绍另一种重要的矩阵分解：**QR 分解**。如下文所示，QR 分解在线性最小二乘问题中的作用，类似于 LU 分解在线性方程组中的作用。

```{index} ! matrix factorization; QR
```

````{prf:theorem} QR 分解
:label: theorem-qr-QR
每个实 $m\times n$ 矩阵 $\mathbf{A}$（$m\ge n$）都可以写成 $\mathbf{A}=\mathbf{Q}\mathbf{R}$，其中 $\mathbf{Q}$ 是 $m\times m$ 正交矩阵，$\mathbf{R}$ 是 $m\times n$ 上三角矩阵。
````

大多数线性代数入门教材都通过一种称为**格拉姆–施密特正交化**的过程推导 QR 分解。不过，格拉姆–施密特过程虽然是理论研究中的重要工具，但在数值计算中并不稳定。我们将在 {numref}`section-leastsq-house` 中介绍另一种构造方法。

当 $m$ 远大于 $n$ 时（这种情况很常见），可以采用一种更高效的压缩形式。考察乘积

```{math}
\mathbf{A} =
\begin{bmatrix}
\mathbf{q}_1 & \mathbf{q}_2 & \cdots & \mathbf{q}_m
\end{bmatrix}
\begin{bmatrix}
r_{11} & r_{12} & \cdots & r_{1n} \\
0 & r_{22} & \cdots &  r_{2n} \\
\vdots & & \ddots & \vdots\\
0 & 0 & \cdots & r_{nn} \\
0 & 0 & \cdots & 0 \\
\vdots & \vdots &  & \vdots \\
0 & 0 & \cdots & 0
\end{bmatrix},
```

向量 $\mathbf{q}_{n+1},\ldots,\mathbf{q}_m$ 总是与零相乘。删去这些向量不会丢失 $\mathbf{A}$ 的任何信息，因此可以将分解改写为等价形式

```{math}
:label: economyqr
\mathbf{A} =
\begin{bmatrix}
\mathbf{q}_1 & \mathbf{q}_2 & \cdots & \mathbf{q}_n
\end{bmatrix}
\begin{bmatrix}
r_{11} & r_{12} & \cdots & r_{1n} \\
0 & r_{22} & \cdots &  r_{2n} \\
\vdots & & \ddots & \vdots\\
0 & 0 & \cdots & r_{nn}
\end{bmatrix} = \hat{\mathbf{Q}} \hat{\mathbf{R}}.
```

::::{prf:definition} 薄 QR 分解
:label: definition-thinqr
薄 QR 分解为 $\mathbf{A} = \hat{\mathbf{Q}} \hat{\mathbf{R}}$，其中 $\hat{\mathbf{Q}}$ 是 $m\times n$ 列向量正交归一矩阵，$\hat{\mathbf{R}}$ 是 $n\times n$ 上三角矩阵。
::::

::::{prf:example} QR 分解
:label: demo-qr-qrfact

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-qr-qrfact-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-qr-qrfact-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-qr-qrfact-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_hau7xjmx&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_8szjsmc2%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 最小二乘与 QR 分解

```{index} linear least-squares problem
```

```{index} normal equations
```

将薄 QR 分解 {eq}`economyqr` 代入正规方程 {eq}`normaleqns`，可以大大简化表达式。

```{math}
\begin{split}
  \mathbf{A}^T\mathbf{A} \mathbf{x} &= \mathbf{A}^T \mathbf{b}, \\
  \hat{\mathbf{R}}^T \hat{\mathbf{Q}}^T \hat{\mathbf{Q}} \hat{\mathbf{R}} \mathbf{x} &= \hat{\mathbf{R}}^T \hat{\mathbf{Q}}^T \mathbf{b}, \\
  \hat{\mathbf{R}}^T \hat{\mathbf{R}} \mathbf{x}& = \hat{\mathbf{R}}^T \hat{\mathbf{Q}}^T \mathbf{b}.
\end{split}
```

要使正规方程适定，我们要求 $\mathbf{A}$ 不秩亏（参见 @theorem-ATA 中的证明）。这足以保证 $\hat{\mathbf{R}}$ 非奇异（见 @problem-qr-nonsingR）。因此，它的转置也非奇异，于是得到

```{math}
:label: lsqr
\hat{\mathbf{R}} \mathbf{x}=\hat{\mathbf{Q}}^T \mathbf{b}.
```

::::{prf:algorithm} 用薄 QR 分解求解线性最小二乘问题
:label: algorithm-qr-solve

1. 计算薄 QR 分解 $\hat{\mathbf{Q}}\hat{\mathbf{R}}=\mathbf{A}$。
1. 计算 $\mathbf{z} = \hat{\mathbf{Q}}^T\mathbf{b}$。
1. 求解 $n\times n$ 线性方程组 $\hat{\mathbf{R}}\mathbf{x} = \mathbf{z}$，得到 $\mathbf{x}$。
::::

该算法在 {numref}`函数 {number} <function-lsqrfact>` 中实现。它本质上就是 Julia 在调用 `A\b` 时内部使用的算法。运行时间主要花在分解上；最常用的分解方法见 {numref}`section-leastsq-house`。

``````{prf:algorithm} lsqrfact
:label: function-lsqrfact

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-lsqrfact-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-lsqrfact-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-lsqrfact-python
:::
````
`````
``````

通过 QR 分解求解最小二乘问题，比直接构造并求解正规方程更稳定。

::::{prf:example} 用 QR 分解求解最小二乘问题的稳定性
:label: demo-qr-stable

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-qr-stable-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-qr-stable-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-qr-stable-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_p9kgvi6t&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_jlw1tj3j%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-qr-onc
✍ 证明 @theorem-qr-ONC 的第 3 部分。
``````

``````{exercise}
:label: problem-qr-orthogonal
✍ 证明 @theorem-qr-orthogmatrix。对于第 3 部分，先使用 2-范数作为诱导矩阵范数的定义，再根据需要应用我们得到的其他结论。
``````

``````{exercise}
:label: problem-qr-legendre
⌨ 设 $t_0,\ldots,t_m$ 是区间 $[-1,1]$ 上 $m+1$ 个等距点。令 $\mathbf{A}$ 为 $m=400$ 且用次数小于 5 的多项式进行拟合时，{eq}`vandersystemrect` 中的矩阵。求 $\mathbf{A}$ 的薄 QR 分解，并在同一张图上绘出 $\hat{\mathbf{Q}}$ 的每一列关于向量 $t$ 的函数图像。
``````

``````{exercise}
:label: problem-qr-nonsingR
✍ 证明：如果 $m\times n$ 矩阵 $\mathbf{A}$（$m\ge n$）列满秩，那么薄 QR 分解中的因子 $\hat{\mathbf{R}}$ 可逆。（提示：反设 $\hat{\mathbf{R}}$ 奇异。利用 $\mathbf{A}$ 的分解形式，证明这将推出 $\mathbf{A}$ 列秩不足。）
``````

``````{exercise}
:label: problem-qr-pinvfull
✍ 设 $\mathbf{A}$ 是一个 $m\times n$ 矩阵，且 $m>n$。证明：如果 $\mathbf{A}=\mathbf{Q}\mathbf{R}$ 是 QR 分解，且 $\mathbf{R}$ 的秩为 $n$，那么 $\mathbf{A}^+=\mathbf{R}^+\mathbf{Q}^T$。
``````

``````{exercise}
:label: problem-qr-pinvthin
✍ 设 $\mathbf{A}$ 是一个 $m\times n$ 矩阵，且 $m>n$。证明：如果 $\mathbf{A}=\hat{\mathbf{Q}}\hat{\mathbf{R}}$ 是薄 QR 分解，且 $\hat{\mathbf{R}}$ 可逆，那么 $\mathbf{A}^+=\hat{\mathbf{R}}^{-1}\hat{\mathbf{Q}}^T$。
``````

``````{exercise}
:label: problem-qr-census
⌨ 重做 @problem-fitting-census，但求解最小二乘问题时使用薄 QR 分解，而不是反斜杠运算符。
``````

``````{exercise}
:label: problem-qr-projector
✍ 由薄 QR 分解得到的矩阵 $\mathbf{P}=\hat{\mathbf{Q}} \hat{\mathbf{Q}}^T$ 具有一些有趣且重要的性质。

**(a)** 证明 $\mathbf{P}=\mathbf{A}\mathbf{A}^+$。

**(b)** 证明 $\mathbf{P}^2=\mathbf{P}$。（这一性质定义了*投影矩阵*。）

**(c)** 任意向量 $\mathbf{x}$ 都可以直接写成 $\mathbf{x}=\mathbf{u}+\mathbf{v}$，其中 $\mathbf{u}=\mathbf{P}\mathbf{x}$，$\mathbf{v}=(\mathbf{I}-\mathbf{P})\mathbf{x}$。证明 $\mathbf{u}$ 与 $\mathbf{v}$ 正交。（结合 (b)，这说明 $\mathbf{P}$ 是*正交投影算子*。）
``````