---
numbering:
  enumerator: 2.4.%s
---
(section-linsys-lu)=

# LU 分解

数值线性代数中的一个重要工具，是将给定矩阵分解为若干个分别比原矩阵更容易处理的因子。本节将推导一种用三角因子表示方阵的方法；借助这种表示，我们可以通过前代和回代求解线性方程组。

## 外积

```{index} outer product
```

推导这种分解时，我们要把矩阵乘积表示成向量外积之和。若 $\mathbf{u}\in\real^m$ 且 $\mathbf{v}\in\real^n$，则这两个向量的**外积**是一个 $m\times n$ 矩阵

```{math}
:label: outerproduct
\mathbf{u} \mathbf{v}^T =
\begin{bmatrix}
u_1 v_1 & u_1 v_2 & \cdots & u_1 v_n \\u_2 v_1 & u_2 v_2 & \cdots & u_2 v_n \\ \vdots & \vdots & & \vdots \\ u_m v_1 & u_m v_2 & \cdots & u_m v_n
\end{bmatrix}.
```

下面用一个简单的例子说明外积与矩阵乘法之间的联系。

::::{prf:example}
:label: example-lu-outer
按照矩阵乘法的通常定义，

\begin{align*}
    \small
    \begin{bmatrix}
        4 & -1  \\ -3 & 5 \\ -2 &  6
    \end{bmatrix}
    \begin{bmatrix}
        2 & -7 \\ -3 & 5
    \end{bmatrix}
    & =
    \small
    \begin{bmatrix}
        (4)(2) + (-1)(-3)  &  (4)(-7) + (-1)(5)   \\
        (-3)(2) + (5)(-3)  &  (-3)(-7) + (5)(5)  \\
        (-2)(2) + (6)(-3)  &  (-2)(-7) + (6)(5)  
    \end{bmatrix}.  
\end{align*}

不过，如果把它拆成两个矩阵的和，那么这两个矩阵各自都是一个外积。

\begin{align*}
    & =
    \small
    \begin{bmatrix}
        (4)(2)   &  (4)(-7)    \\
        (-3)(2)   &  (-3)(-7)    \\
        (-2)(2) &  (-2)(-7)
    \end{bmatrix} +
    \begin{bmatrix}
        (-1)(-3)  &  (-1)(5)  \\
        (5)(-3)  &  (5)(5)  \\
        (6)(-3)  &  (6)(5)
    \end{bmatrix}\\[2mm]
    & =
    \small
    \begin{bmatrix}
        4 \\ -3 \\ -2
    \end{bmatrix}
    \begin{bmatrix}
        2 & -7
    \end{bmatrix} \: + \:
    \begin{bmatrix}
        -1 \\ 5 \\ 6
    \end{bmatrix}
    \begin{bmatrix}
        -3 & 5
    \end{bmatrix}.
\end{align*}

注意，这里的向量分别是左侧矩阵的列和右侧矩阵的行。只有两者的个数相等时，矩阵乘积才有定义。
::::

不难将 {numref}`例 {number} <example-lu-outer>` 推广到任意矩阵乘积，得到下面的结论。

::::{prf:theorem} 矩阵乘法的外积表示
设 $\mathbf{A}$ 的列为 $\mathbf{a}_1,\dots,\mathbf{a}_n$，$\mathbf{B}$ 的行为 $\mathbf{b}_1^T,\dots,\mathbf{b}_n^T$。那么

```{math}
:label: matrixouter
\mathbf{A}\mathbf{B} = \sum_{k=1}^n \mathbf{a}_k \mathbf{b}_k^T.
```

::::

## 三角矩阵乘积

对于乘积 $\mathbf{L}\mathbf{U}$，式 {eq}`matrixouter` 具有一些有趣的结构。其中，$\mathbf{L}$ 是 $n\times n$ **下三角矩阵**（即主对角线上方元素全为零），$\mathbf{U}$ 是 $n\times n$ **上三角矩阵**（即主对角线下方元素全为零）。

::::{prf:example} 三角矩阵的外积表示
:label: demo-lu-outertri

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-lu-outertri-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-lu-outertri-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-lu-outertri-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_a6y1j6xa&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_nuebdmd1%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

设 $\mathbf{L}$ 的列记为 $\boldsymbol{\ell}_k$，$\mathbf{U}$ 的行记为 $\mathbf{u}_k^T$。那么，$\mathbf{L}\mathbf{U}$ 的第一行是

```{math}
:label: outer-row1
\mathbf{e}_1^T \sum_{k=1}^n  \boldsymbol{ℓ}_k \mathbf{u}_k^T = \sum_{k=1}^n (\mathbf{e}_1^T \boldsymbol{\ell}_k) \mathbf{u}_k^T = L_{11} \mathbf{u}_1^T.
```

同理，$\mathbf{L}\mathbf{U}$ 的第一列是

```{math}
:label: outer-col1
\left( \sum_{k=1}^n \mathbf{ℓ}_k \mathbf{u}_k^T\right) \mathbf{e}_1 = \sum_{k=1}^n \mathbf{\ell}_k (\mathbf{u}_k^T \mathbf{e}_1) = U_{11}\boldsymbol{\ell}_1.
```

这两步计算足以推导出科学计算中最重要的算法之一。

## 三角分解

```{index} ! unit lower triangular matrix
```

我们的目标是将给定的 $n\times n$ 矩阵 $\mathbf{A}$ 分解为三角矩阵的乘积 $\mathbf{A}=\mathbf{L}\mathbf{U}$。两个三角矩阵中共有 $n^2+n$ 个非零未知数，因此我们任意指定其中 $n$ 个，如下所示。

```{prf:definition} 单位三角矩阵
:label: definition-unittriangular
一个 $n\times n$ 的{term}`单位三角矩阵` $\mathbf{T}$ 是三角矩阵，并满足 $T_{11}=\cdots = T_{nn}=1$。
```

我们规定 $\mathbf{L}$ 是单位下三角矩阵。

::::{prf:example} LU 分解
:label: demo-lu-derive

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-lu-derive-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-lu-derive-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-lu-derive-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_8bvfm90o&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_buhuavfi%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_8bvfm90o&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_buhuavfi%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} Python
:sync: python
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_8bvfm90o&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_buhuavfi%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````
`````

::::

我们已经来到求解线性方程组的关键环节。

```{index} ! matrix factorization; LU, ! LU factorization
```

::::{prf:definition} LU 分解
:label: definition-lu
给定一个 $n\times n$ 矩阵 $\mathbf{A}$，其 **LU 分解** 是

```{math}
:label: eq-lu
\mathbf{A} = \mathbf{L}\mathbf{U},
```

其中，$\mathbf{L}$ 是单位下三角矩阵，$\mathbf{U}$ 是上三角矩阵。
::::

@demo-lu-derive 中介绍的 LU 分解外积算法，编写成了 {numref}`函数 {number} <function-lufact>`。

``````{prf:algorithm} lufact
:label: function-lufact

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-lufact-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-lufact-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-lufact-python
:::
````
`````
``````

(section-lu-gausselim)=

## 高斯消去法与线性方程组

```{index} Gaussian elimination
```

在第一门矩阵代数课程中，你可能学过一种称为**高斯消去法**或行消去法的三角化技术，用来求解线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$。大多数教材会先构造增广矩阵 $[\mathbf{A}\;\mathbf{b}]$，再通过行变换将方程组化为上三角形式，最后进行回代。LU 分解等价于不交换行的高斯消去法；如果适当地记录行消去时使用的乘数，消去过程就会给出 LU 分解的因子。

和高斯消去法一样，LU 分解的主要用途是求解线性方程组。它将一个线性方程组化为两个三角方程组。利用结合律，可以立即得到求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的方法：

$$
\mathbf{b} = \mathbf{A} \mathbf{x} = (\mathbf{L} \mathbf{U}) \mathbf{x} = \mathbf{L} (\mathbf{U} \mathbf{x}).
$$

令 $\mathbf{z} = \mathbf{U} \mathbf{x}$，便得到如下算法。

::::{prf:algorithm} 用 LU 分解求解线性方程组（不稳定）
:label: algorithm-lu-solve

1. 分解 $\mathbf{L}\mathbf{U}=\mathbf{A}$。
2. 用前代法求解 $\mathbf{L}\mathbf{z}=\mathbf{b}$，得到 $\mathbf{z}$。
3. 用回代法求解 $\mathbf{U}\mathbf{x}=\mathbf{z}$，得到 $\mathbf{x}$。
::::

从分解的角度求解有一个关键优势：分解只取决于矩阵 $\mathbf{A}$。如果要对同一个 $\mathbf{A}$ 求解多个右端项 $\mathbf{b}$，那么分解方法会更高效；我们将在 {numref}`section-linsys-efficiency` 中看到这一点。

::::{prf:example} 用 LU 因子求解线性系统
:label: demo-lu-solve

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-lu-solve-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-lu-solve-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-lu-solve-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_7gwyvkz4&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_0damacjy%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

正如 {numref}`Function {number} <function-lufact>` 和 {numref}`Algorithm {number} <algorithm-lu-solve>` 的说明所指出的，我们目前介绍的 LU 分解并不对所有矩阵都稳定。事实上，它甚至不一定存在。缺少的关键步骤是高斯消去法中允许进行的行交换。我们将在 {numref}`section-linsys-pivoting` 中讨论这些问题。

## 习题

``````{exercise}
:label: problem-lu-byhand
✍ 对下列每个矩阵，手工求出一个 LU 分解。 

**(a)** $\quad \displaystyle \begin{bmatrix}
2 & 3 & 4 \\
4 & 5 & 10 \\
4 & 8 & 2
\end{bmatrix}\qquad$
**(b)** $\quad \displaystyle \begin{bmatrix}
6 & -2 & -4 & 4\\
3 & -3 & -6 & 1 \\
-12 & 8 & 21 & -8 \\
-6 & 0 & -10 & 7
\end{bmatrix}$
``````

``````{exercise}
:label: problem-lu-geometry
⌨ 矩阵

```{math}
:numbered: false
\mathbf{T}(x,y) = \begin{bmatrix}
1 & 0 & 0 \\ 0 & 1 & 0 \\ x & y & 1
\end{bmatrix},\qquad
\mathbf{R}(\theta) = \begin{bmatrix}
\cos\theta & \sin \theta & 0 \\ -\sin\theta & \cos \theta & 0 \\ 0 & 0 & 1
\end{bmatrix}
```

用于表示计算机图形学中平面点的平移和旋转。对于下面的问题，设

```{math}
:numbered: false
\mathbf{A} = \mathbf{T}(3,-1) \mathbf{R}(\pi/5) \mathbf{T}(-3,1), \qquad 
\mathbf{z} = \begin{bmatrix} 2 \\ 2 \\ 1 \end{bmatrix}.
```

**(a)** 求 $\mathbf{b} = \mathbf{A}\mathbf{z}$。

**(b)** 使用 {numref}`函数 {number} <function-lufact>` 求 $\mathbf{A}$ 的 LU 分解。

**(c)** 利用这些因子，通过三角代入法求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$，并求出 $\mathbf{x}-\mathbf{z}$。

``````

``````{exercise}
:label: problem-lu-bigcorner
⌨ 定义

```{math}
:numbered: false
\mathbf{A}= \begin{bmatrix}
1 & 0 & 0 & 0 & 10^{12} \\
1 & 1 & 0 & 0 & 0 \\
0 & 1 & 1 & 0 & 0 \\
0 & 0 & 1 & 1 & 0 \\
0 & 0 & 0 & 1 & 0
\end{bmatrix},
\quad \hat{\mathbf{x}} = \begin{bmatrix}
0 \\ 1/3 \\ 2/3 \\ 1 \\ 4/3
\end{bmatrix},
\quad \mathbf{b} = \mathbf{A}\hat{\mathbf{x}}.
```

**(a)** 使用 {numref}`函数 {number}<function-lufact>` 和三角代入法求解线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$，并写出 $\mathbf{x}$ 的结果。向下取整后，结果的第 3 个分量有多少位准确数字？（这个数字远小于双精度的完整 16 位。）

**(b)** 将矩阵右上角的元素改为 $10^{20}$，重复 (a)。（结果的准确性会更低。我们将在 @section-linsys-condition-number 一节研究准确性如此低的原因。）
``````

``````{exercise}
:label: problem-lu-integer
⌨ 设

```{math}
:numbered: false
\mathbf{A} = 
\begin{bmatrix}
1 & 1 & 0 & 1 & 0 & 0 \\
0 & 1 & 1 & 0 & 1 & 0 \\
0 & 0 & 1 & 1 & 0 & 1 \\
1 & 0 & 0 & 1 & 1 & 0 \\
1 & 1 & 0 & 0 & 1 & 1 \\
0 & 1 & 1 & 0 & 0 & 1
\end{bmatrix}.
```

通过计算验证：若 $\mathbf{A}=\mathbf{L}\mathbf{U}$ 是 LU 分解，则 $\mathbf{L}$、$\mathbf{U}$、$\mathbf{L}^{-1}$ 和 $\mathbf{U}^{-1}$ 的元素全都是整数。**不要**只凭目测判断这些数；请做更确切的检验。
``````

``````{exercise}
:label: problem-lu-unitupper
⌨ {numref}`函数 {number}<function-lufact>` 对 $\mathbf{A}=\mathbf{L}\mathbf{U}$ 作分解时，令 $\mathbf{L}$ 为单位下三角矩阵，也就是说，对角线元素全为 1。也可以定义另一种分解，使 $\mathbf{U}$ 成为单位上三角矩阵。编写函数 `lufact2`，在不作任何修改的情况下调用 {numref}`函数 {number}<function-lufact>`，以得到这种形式的分解。（提示：从 $\mathbf{A}^T$ 的标准 LU 分解入手。）用一个非平凡的 $4\times 4$ 例子演示。
``````

``````{exercise}
:label: problem-lu-determinant
手算矩阵的行列式时，常见的做法是按余子式展开，并递归地应用定义。但随着矩阵阶数增大，这种方法的效率会变得极低。

**(a)** ✍ 利用行列式的性质说明：如果 $\mathbf{A}=\mathbf{L}\mathbf{U}$ 是一个 LU 分解，那么

```{math}
:numbered: false
\det(\mathbf{A}) = U_{11}U_{22}\cdots U_{nn}=\prod_{i=1}^n U_{ii}.
```

**(b)** ⌨ 利用 (a) 的结果，编写函数 `determinant(A)`，用 {numref}`Function {number}<function-lufact>` 计算行列式。至少选取两个非三角形的 $5\times 5$ 矩阵测试该函数，并将计算结果与标准的 `det` 函数进行比较（Julia 中可在 `LinearAlgebra` 中找到该函数，Python 中则可在 `numpy.linalg` 中找到）。请记得检查相对误差，而非绝对误差，因为行列式的值可能非常大，也可能非常小。
``````
