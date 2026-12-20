---
numbering:
  enumerator: 8.7.%s
---
(section-krylov-matrixfree)=

# 无矩阵迭代

在第 4 章中，我们求解非线性求根问题 $\mathbf{f}(\mathbf{x})=\boldsymbol{0}$ 时，使用的方法只要求能够在任意已知的 $\mathbf{x}$ 处计算 $\mathbf{f}$。这些算法在精心选取的点上反复计算 $\mathbf{f}$，从而得到 $\mathbf{f}^{-1}(\boldsymbol{0})$ 的一个估计。

我们可以在线性代数的背景下探究同一个想法，只需把视角从矩阵转向*线性变换*。若定义 $\mathbf{f}(\mathbf{x})=\mathbf{A}\mathbf{x}$，那么对任意向量 $\mathbf{x}$、$\mathbf{y}$ 和标量 $\alpha$，

```{math}
:label: lintrans
\begin{split}
\mathbf{f}(\mathbf{x} + \mathbf{y} ) &= \mathbf{f}(\mathbf{x}) + \mathbf{f}(\mathbf{y} ), \\
\mathbf{f}(\alpha \mathbf{x} ) & = \alpha\, \mathbf{f}(\mathbf{x}).
\end{split}
```

这些性质定义了一个线性变换。此外，有限维向量空间之间的*每一个*线性变换都可以表示为矩阵与向量的乘法。

仔细考察可以发现，在幂迭代法和 Krylov 子空间方法中，矩阵 $\mathbf{A}$ 唯一的作用就是将它作用于一个已知向量，也就是计算线性变换 $\mathbf{f}(\mathbf{x})=\mathbf{A}\mathbf{x}$。如果我们能调用 $\mathbf{f}$，就完全不需要矩阵！也就是说，只要提供该变换的代码，即使不知道其对应矩阵的显式形式，也可以用 Krylov 子空间方法求这个线性变换的逆。这听起来或许有些奇怪，但这种情况并不少见。

## 图像模糊

```{index} image (as a matrix)
```

在 {numref}`section-matrixanaly-insight` 中，我们看到灰度图像可以表示为一个 $m\times n$ 矩阵 $\mathbf{X}$，其中的元素是像素强度值。现在考虑一个简单的图像模糊模型。定义 $\mathbf{B}$ 为以下 $m\times m$ 三对角矩阵

```{math}
:label: blurmatrix
B_{ij} =
\begin{cases}
\tfrac{1}{2} & \text{if $i=j$},\\
\tfrac{1}{4} & \text{if $|i-j|=1$},\\
0 & \text{otherwise.}
\end{cases}
```

乘积 $\mathbf{B}\mathbf{X}$ 表示将 $\mathbf{B}$ 作用于 $\mathbf{X}$ 的每一列。对每一列，$\mathbf{B}$ 都会对每个像素及其两个相邻像素的值作加权平均，从而使图像在竖直方向上变模糊。反复应用 $\mathbf{B}$，可以增强模糊效果。

为了在水平方向进行模糊处理，我们可以先转置图像，再用同样的方法进行模糊处理。我们需要一个按 {eq}`blurmatrix` 定义、但大小为 $n\times n$ 的模糊矩阵，记作 $\mathbf{C}$。总的来说，水平方向的模糊处理分为三步：先转置图像，应用 $\mathbf{C}$，再转置回原来的方向。也就是说，

```{math}
\bigl(\mathbf{C} \mathbf{X}^T\bigr)^T = \mathbf{X}\mathbf{C}^T = \mathbf{X}\mathbf{C},
```

利用 $\mathbf{C}$ 的对称性。因此，我们可以用以下函数描述两个方向上的模糊处理：

```{math}
:label: blurfunction
\operatorname{blur}(\mathbf{X}) = \mathbf{B}^k \mathbf{X} \mathbf{C}^k
```

其中 $k$ 为正整数。

::::{prf:example} 图像模糊
:label: demo-matrixfree-blur

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-matrixfree-blur-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-matrixfree-blur-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-matrixfree-blur-python
:::
```` 
`````

::::

## 去模糊

一个更有意思的操作是*去模糊*：给定一幅因对焦不准而模糊的图像，我们能否重建出真实图像？从概念上说，我们要对函数 $\operatorname{blur}(\mathbf{X})$ 求逆。

从 {eq}`blurfunction` 很容易看出，模糊操作是图像矩阵上的线性变换。但一个 $m\times n$ 的图像矩阵等价于一个长度为 $mn$ 的向量——这只是对同一组数据采用了不同的形状表示。令 $\operatorname{vec}(\mathbf{X})=\mathbf{x}$ 和 $\operatorname{unvec}(\mathbf{x})=\mathbf{X}$，分别表示这样的重塑操作。现在设 $\mathbf{X}$ 是原始图像，$\mathbf{Z}=\operatorname{blur}(\mathbf{X})$ 是模糊后的图像。由线性性可知，存在某个矩阵 $\mathbf{A}$，使得

```{math}
\mathbf{A} \operatorname{vec}(\mathbf{X}) = \operatorname{vec}(\mathbf{Z}),
```

或者写成 $\mathbf{A}\mathbf{x}=\mathbf{z}$。

矩阵 $\mathbf{A}$ 的大小为 $mn\times mn$；对于一幅 1200 万像素的图像，它将包含 $1.4\times 10^{14}$ 个元素！诚然，这个矩阵极其稀疏，但关键在于我们根本不需要构造它。

实际上，给定任意向量 $\mathbf{u}$，我们可以通过以下步骤计算 $\mathbf{v}=\mathbf{A}\mathbf{u}$：

\begin{align*}
  \mathbf{U} &= \operatorname{unvec}(\mathbf{u}), \\
  \mathbf{V} &= \operatorname{blur}(\mathbf{U}), \\
  \mathbf{v} &= \operatorname{vec}(\mathbf{V}).
\end{align*}

下面的例子展示如何用 MINRES 将这些想法付诸实践。

::::{prf:example} 图像去模糊
:label: demo-matrixfree-deblur

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-matrixfree-deblur-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-matrixfree-deblur-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-matrixfree-deblur-python
:::
```` 
`````

::::

## 习题

``````{exercise}
:label: problem-matrixfree-blur
✍ 利用 {eq}`lintrans` 和 {eq}`blurfunction` 证明模糊操作是一个线性变换。 
``````

``````{exercise}
:label: problem-matrixfree-linearity
✍ 对每种情形，说明给定的 $n$ 维向量变换是否为线性变换，并给出理由。 

**(a)** $\,\mathbf{f}(\mathbf{x}) = \begin{bmatrix} x_2\\x_3 \\\vdots\\ x_n \\ x_1 \end{bmatrix}\qquad$
**(b)** $\,\mathbf{f}(\mathbf{x}) = \begin{bmatrix} x_1\\x_1+x_2\\x_1+x_2+x_3\\\vdots\\x_1+\cdots+x_n \end{bmatrix} \qquad$
**(c)** $\,\mathbf{f}(\mathbf{x}) = \begin{bmatrix} x_1 + 1 \\x_2 + 2 \\ x_3 + 3 \\\vdots \\ x_n+n \end{bmatrix} \qquad$
**(d)** $\,\mathbf{f}(\mathbf{x}) = \|\mathbf{x}\|_\infty\, \mathbf{e}_1$
``````

``````{exercise}
:label: problem-matrixfree-reconstruct
✍ 假设已知某个线性变换 $\mathbf{f}(\mathbf{x})=\mathbf{A}\mathbf{x}$ 的代码，但矩阵 $\mathbf{A}$ 未知。请仔细说明如何构造 $\mathbf{A}$。
``````

``````{exercise}
:label: problem-matrixfree-cg
⌨ 模糊变换的矩阵恰好是对称正定的。用 CG 进行去模糊，重做 @demo-matrixfree-deblur。
``````

``````{exercise}
:label: problem-matrixfree-cond
模糊变换矩阵的条件数与 {eq}`blurfunction` 中各个单维矩阵 $\mathbf{B}^k$ 和 $\mathbf{C}^k$ 的条件数有关。

**(a)** ⌨  取 $m=50$。证明 $\mathbf{B}$ 存在 Cholesky 分解，因而是 SPD 矩阵。求 $\kappa(\mathbf{B})$。（注意：`cond` 要求输入为稠密的非奇异矩阵，不能是稀疏矩阵。）

**(b)** ✍ 解释为什么由 (a) 可得 $\kappa( \mathbf{B}^k ) = \kappa(\mathbf{B})^k$。

**(c)** ✍ 解释当 $k\to \infty$ 时，对使用 Krylov 方法进行去模糊会产生的两个重要影响。 
``````

``````{exercise}
:label: problem-matrixfree-cumsum
累积求和函数 `cumsum` 定义如下：

$$
\mathbf{f}(\mathbf{x}) = \begin{bmatrix} x_1 \\ x_1+x_2 \\ \vdots \\ x_1 + x_2 + \cdots + x_n \end{bmatrix}.
$$

**(a)** ✍ 证明 $\mathbf{f}$ 是线性变换。

**(b)** ⌨ 定义向量 $\mathbf{b}$，令 $b_i = (i/100)^2$，其中 $i=1,\ldots,100$。然后使用 `gmres` 求解 $\mathbf{x}=\mathbf{f}^{-1}(\mathbf{b})$。 

**(c)** ⌨ 绘制 $\mathbf{x}$，并解释结果为何呈现出这样的形状。
``````
