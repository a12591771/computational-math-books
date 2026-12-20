---
numbering:
  enumerator: 10.3.%s
---
(section-bvp-diffmats)=

# 微分矩阵

```{index} finite differences; matrix
```

在 {numref}`section-localapprox-finitediffs` 中，我们用有限差分将一组离散的函数值转化为函数在某一点处导数的估计。正如初等微积分中的求导一样，我们可以把一点处的差分推广为一种运算，将离散函数映射为离散导数。

```{index} ! differentiation matrix
```

:::{prf:definition} 微分矩阵
:label: definition-diffmat
{term}`微分矩阵`是一个方阵，其对应的线性变换将节点处的函数值向量映射为同一组节点处的近似导数值向量。
:::

函数的导数是唯一确定的结果，但对导数作有限维近似时，结果却未必唯一。

:::{important}
近似微分算子的方法有很多，其中一种是构造微分矩阵。
:::

## 有限差分矩阵

:::{note}
在[第 5 章](#chapter-localapprox)和[第 9 章](#chapter-globalapprox)中，我们用 $t_k$ 表示节点，以便将节点与连续变量 $x$ 清楚地区分开来。不过，我们很快就会遇到同时离散化 $x$ 和 $t$ 变量的问题，因此现在改用与连续变量相同的字母表示节点。
:::

我们先将区间 $x\in[a,b]$ 等分为长度为 $h=(b-a)/n$ 的小段，从而得到节点

```{math}
:label: bvp-fdnodes
x_i=a + i h, \quad  i=0,\ldots,n, \qquad h=\frac{b-a}{n}.
```

再次注意，节点的编号从零开始。我们的目标是求一个向量 $\mathbf{g}$，使得对 $i=0,\ldots,n$，有 $g_i \approx f'(x_i)$。我们首先尝试使用前向差分公式 {eq}`forwardFD11`，

$$
g_i = \frac{f_{i+1}-f_i}{h}, \qquad i=0,\ldots,n-1.
$$

不过，这样会导致 $g_n$ 未定义，因为该公式需要用到无法取得的值 $f_{n+1}$。对于 $g_n$，我们可以改用后向差分

$$
g_n = \frac{f_{n}-f_{n-1}}{h}.
$$

我们可以通过定义


$$
\mathbf{f} =
\begin{bmatrix}
f(x_0) \\[1mm] f(x_1) \\[1mm] \vdots \\[1mm] f(x_{n-1}) \\[1mm] f(x_n)
\end{bmatrix}, \quad
$$

进而写出向量方程


```{math}
:label: diffmat11
\begin{bmatrix}
f'(x_0) \\[1mm] f'(x_1) \\[1mm] \vdots \\[1mm] f'(x_{n-1}) \\[1mm] f'(x_n)
\end{bmatrix}
\approx
\mathbf{D}_x \mathbf{f}, \qquad
\mathbf{D}_x
= \frac{1}{h}
\begin{bmatrix}
-1 & 1 & & & \\[1mm]
& -1 & 1 & & \\[1mm]
& & \ddots & \ddots & \\[1mm]
& & & -1 & 1 \\[1mm]
& & & -1 & 1
\end{bmatrix}.
```

@diffmat11 中的矩阵 $\mathbf{D}_x$ 是一个有限差分微分矩阵。与其他地方一样，$\mathbf{D}_x$ 中未显示的元素均为零。$\mathbf{D}_x$ 的每一行给出了在某个节点处所用有限差分公式的权重。

```{index} order of accuracy; of a finite-difference formula
```

{eq}`diffmat11` 中的微分矩阵 $\mathbf{D}_x$ 并非唯一选择。事实上，正如 {numref}`section-localapprox-fd-converge` 中所解释的，它的精度几乎是可能达到的最低水平。理论上，我们可以在每一行使用任意有限差分公式，例如 @table-fdcenter 和 @table-fdforward 中的公式，不过让各行尽可能相似是合理的。例如，在可行处使用二阶精度的中心差分，并在边界点使用二阶精度的单边公式，可得


```{index} finite-difference formula; first derivative
```

```{index} differentiation matrix
```

```{prf:definition} 一阶导数的有限差分微分矩阵
:label: definition-diffmatfd1

使用有限差分构造的一阶导数二阶精度微分矩阵为

```{math}
:label: diffmat12b
\mathbf{D}_x = \frac{1}{h}
\begin{bmatrix}
-\frac{3}{2} & 2    & -\frac{1}{2}   &        &        &  \\[1mm]
-\frac{1}{2} & 0    & \frac{1}{2}    &        &        &  \\[1mm]
& -\frac{1}{2} & 0      & \frac{1}{2}    &        &  \\
&      & \ddots & \ddots & \ddots &  \\
&      &        & -\frac{1}{2}   & 0      & \frac{1}{2} \\[1mm]
&      &        & \frac{1}{2}    & -2     & \frac{3}{2}
\end{bmatrix},
```

作用于节点 @bvp-fdnodes 处的函数值向量。

```{index} banded matrix, sparse matrix
```

:::{note}
微分矩阵 @diffmat12b 是稀疏带状矩阵，也就是说，所有非零元素都位于主对角线附近的若干条对角线上。
:::

::::{prf:example} 有限差分微分矩阵
:label: example-diffmatfd1

我们用 @diffmat12b 计算 $f(x) = \sin(\pi x)$ 在区间 $[-1, 0]$ 上的导数，取 $n=4$。于是 $h = 1 / 4$，节点为 $x_i = -1 + i/4$，其中 $i=0,\ldots,4$。矩阵 $\mathbf{D}_x$ 为

```{math}
\mathbf{D}_x = 4
\begin{bmatrix}
-3/2 & 2    & -1/2   &        &    \\  
-1/2 & 0    & 1/2    &        &   \\ 
 & -1/2 & 0      & 1/2    &      \\
 & & -1/2 & 0      & 1/2      \\
& & 1/2 & -2    & 3/2  
\end{bmatrix}.
```

对 $f'(x) = \pi \cos(\pi x)$ 的离散近似为

```{math}
& 
\begin{bmatrix}
-6 & 8    & -2   &        &   \\  
-2 & 0    & 2    &        &    \\
 & -2 & 0      & 2    &      \\
 & & -2 & 0      & 2      \\
& & 2 & -8    & 6  
\end{bmatrix}
\begin{bmatrix}
\sin(-\pi) \\[1mm] \sin(-3\pi/4) \\[1mm] \sin(-\pi/2) \\[1mm] \sin(-\pi/4) \\[1mm] \sin(0)
\end{bmatrix} \\ 
& =
\begin{bmatrix}
-6 & 8    & -2   &        &   \\   
-2 & 0    & 2    &        &  \\  
 & -2 & 0      & 2    &      \\
 & & -2 & 0      & 2      \\
& & 2 & -8  & 6  
\end{bmatrix}
\begin{bmatrix}
0 \\ -1/\sqrt{2} \\ -1 \\ -1/\sqrt{2} \\ 0
\end{bmatrix} \\ 
& =
\begin{bmatrix}
2 - 8\sqrt{2} + 2\\ -2 \\ 0 \\ 2 \\ -2 + 8/\sqrt{2}
\end{bmatrix} \\ 
& \approx 
\begin{bmatrix}
-3.657 \\ -2 \\ 0 \\ 2 \\ 3.657
\end{bmatrix}.
```

这个结果与节点处 $f'$ 的精确值 $\bigl[ -3.142, -2.221, 0, 2.221, 3.142 \bigr]$ 相差不小，不过对于这么小的 $n$，我们本来也不该指望近似得很准确。
::::

## 二阶导数

在两点边值问题（TPBVP）中，我们需要求未知解的二阶导数。一种做法是连续应用两次一阶导数，也就是将数值向量 $\mathbf{f}$ 左乘 $\mathbf{D}_x^2$。不过，这通常不是最佳选择（见 {numref}`section-localapprox-finitediffs`）。通常，下面的方法更合适：

```{index} finite-difference formula; second derivative
```

```{index} differentiation matrix
```

````{prf:definition} 二阶导数的有限差分微分矩阵
:label: definition-diffmatfd2

精度为二阶时，

$$
\begin{bmatrix}
f''(x_0) \\[1mm] f''(x_1) \\[1mm] f''(x_2) \\[1mm] \vdots \\[1mm] f''(x_{n-1}) \\[1mm] f''(x_n)
\end{bmatrix}
\approx \mathbf{D}_{xx} \begin{bmatrix}
f(x_0) \\[1mm] f(x_1) \\[1mm] f(x_2) \\[1mm] \vdots \\[1mm] f(x_{n-1}) \\[1mm] f(x_n)
\end{bmatrix}, 
$$

其中

```{math}
:label: diffmat22
\mathbf{D}_{xx} = 
\frac{1}{h^2}
\begin{bmatrix}
2 & -5 & 4      & -1     &        &     \\[1mm]
1 & -2 & 1      &        &        &    \\[1mm]
& 1  & -2     & 1      &        &    \\[1mm]
&    & \ddots & \ddots & \ddots &    \\[1mm]
&        &        & 1      & -2 & 1 \\[1mm]
&        &     -1  & 4      & -5 & 2
\end{bmatrix},
```

节点由 @bvp-fdnodes 给出。
````

## 实现

矩阵 {eq}`diffmat12b` 和 {eq}`diffmat22` 合在一起，可在所有节点处分别给出一阶导数和二阶导数的二阶精度近似。{numref}`函数 {number} <function-diffmat2>` 返回这两个矩阵以及节点 $x_0,\ldots,x_n$。

``````{prf:algorithm} diffmat2
:label: function-diffmat2
`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-diffmat2-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-diffmat2-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-diffmat2-python
:::
````
`````
``````

::::{prf:example} 微分矩阵
:label: demo-diffmats-2nd

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-diffmats-2nd-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-diffmats-2nd-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-diffmats-2nd-python
:::
````
`````

::::

## 谱微分

回顾一下，有限差分公式分三步推导：

1. 在节点 $i$ 附近选取一个节点索引集 $S$。
2. 用 $S$ 中的节点构造插值多项式。
3. 对插值函数求导，并在节点 $i$ 处取值。

```{index} Chebyshev points; second kind
```

我们可以仿照[第 9 章](../globalapprox/overview)，改用全局插值函数（多项式或三角多项式）来调整这一过程。我们不再为每个节点分别选取索引集，而是每次都使用所有节点。

在非周期情形下，为了保证稳定性，我们使用第二类切比雪夫点：

```{math}
:label: bvp-chebnodes
x_k = -\cos\left(\frac{k \pi}{n}\right), \qquad k=0,\ldots,n.
```

```{index} differentiation matrix
```

````{prf:definition} 切比雪夫微分矩阵
:label: definition-diffmatcheb

给定切比雪夫节点 @bvp-chebnodes 上的函数值向量 $\mathbf{f}$，向量 $\mathbf{D}_x \mathbf{f}$ 的各分量近似表示这些节点处的一阶导数值。其中，$\mathbf{D}_x$ 的元素定义如下：

```{math}
:label: chebdiffmat
  \begin{gathered}
    D_{00} = \dfrac{2n^2+1}{6}, \qquad D_{n n} = -\dfrac{2n^2+1}{6}, \\
    D_{ij} =
    \begin{cases}
      -\dfrac{x_i}{2(1-x_i^2)}, & i=j, \\[4mm]
      \dfrac{c_i}{c_j}\, \dfrac{(-1)^{i+j}}{x_i-x_j}, & i\neq j,
    \end{cases}
  \end{gathered}
```

其中，$c_0=c_n=2$，且当 $i=1,\ldots,n-1$ 时，$c_i=1$。

对于二阶导数，$\mathbf{D}_{xx} = \mathbf{D}_x^2$。
````

:::{note}
切比雪夫微分矩阵不是稀疏矩阵。关于 $\mathbf{D}_{xx}$ 的矩阵元，其他地方给出了紧凑公式（{cite}`trefethenSpectralMethods2000`）。
:::

{numref}`函数 {number} <function-diffcheb>` 返回 @definition-diffmatcheb 中的矩阵。该函数通过变量替换，将适用于切比雪夫节点标准区间 $[-1,1]$ 的公式推广到任意区间 $[a,b]$。此外，它计算 $\mathbf{D}_x$ 对角元素的方法也不同于 {eq}`chebdiffmat` 中的公式（见 @problem-diffmats-negsumtrick）。

``````{prf:algorithm} diffcheb
:label: function-diffcheb

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-diffcheb-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-diffcheb-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-diffcheb-python
:::
````
`````
``````

::::{prf:example} Chebyshev 微分矩阵
:label: demo-diffmats-cheb

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-diffmats-cheb-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-diffmats-cheb-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-diffmats-cheb-python
:::
````
`````

::::

根据 @theorem-spectral，如果 $f$ 在区间上解析（至少具有无穷多阶导数），那么使用 Chebyshev 节点进行多项式插值时，插值函数会谱收敛到 $f$。对 $f$ 的导数也能达到谱精度。

## 习题

``````{exercise}
:label: problem-diffmats-square
**(a)** ✍ 使用 {eq}`diffmat11` 定义 $\mathbf{D}_x$，计算一般情形下的 $\mathbf{D}_x^2$。

**(b)** ⌨ 重复 @demo-diffmats-2nd 第二部分中的收敛实验，但用这个版本的 $\mathbf{D}_x^2$ 代替 $\mathbf{D}_{xx}$ 来估计 $f''$。为什么当 $n\to \infty$ 时它不收敛？
``````

``````{exercise}
:label: problem-diffmats-jump
**(a)** ✍ 求区间 $[-1,1]$ 上 $f(x) =\operatorname{sign}(x)x^2$ 的导数。（如果遇到困难，可以把 $f$ 改写成等价的分段函数。）这个函数在 $x=0$ 处有什么特殊之处？

**(b)** ⌨ 改写 @demo-diffmats-2nd，使其作用于 (a) 中的函数，并只计算一阶导数。观察到的精度阶数是多少？

**(c)** ✍ 证明：当 $n$ 为偶数时，在 (b) 中计算 $f'$ 的误差仅在一个节点处非零。
``````

``````{exercise}
:label: problem-diffmats-4thorder
⌨ 要构造四阶精度的 $\mathbf{D}_x$，每行需要五个点，并且每个边界处都需要两行特殊行。要构造四阶精度的 $\mathbf{D}_{xx}$，内部各行需要五个对称点，而边界附近的各行需要六个点。

**(a)** 修改 {numref}`函数 {number} <function-diffmat2>`，编写函数 `diffmat4`，使其输出四阶精度的微分矩阵。你可能会用到 {numref}`函数 {number} <function-fdweights>`。

**(b)** 重复 @function-diffmat2 中的实验，并将观测到的误差与四阶精度作比较。
``````

``````{exercise}
:label: problem-diffmats-interval
✍ 详细解释 {numref}`函数 {number} <function-diffcheb>` 第 23–24 行如何将区间从 $[-1,1]$ 正确变换到 $[a,b]$。
``````

``````{exercise}
:label: problem-diffmats-negsumtrick

**(a)** ✍ 常函数的导数是什么？

**(b)** ✍ 解释为什么对任何合理的微分矩阵 $\mathbf{D}$，都应有 $\displaystyle \sum_{j=0}^nD_{ij}=0$ 对所有 $i$ 成立。

**(c)** ✍ 这与 {numref}`函数 {number} <function-diffcheb>` 有什么关系？请在回答中指出该函数中的具体行。
``````

``````{exercise}
:label: problem-diffmats-integration

定义 $(n+1)\times (n+1)$ 矩阵 $\mathbf{T} = \displaystyle \begin{bmatrix}
1 & & & \\ 1 & 1 & & \\ \vdots & & \ddots & \\ 1 & 1 & \cdots & 1
\end{bmatrix}$。

**(a)** ✍ 对一般向量 $\mathbf{u}$ 写出 $\mathbf{T}\mathbf{u}$（从零开始编号）。这与积分有何相似之处？

**(b)** ✍ 对任意 $n$ 求出 $\mathbf{T}$ 的逆矩阵。（你可以用计算机寻找规律，但要证明所得结果对一般情形成立。）这与积分运算的逆运算有何关系？
``````