---
numbering:
  enumerator: 13.1.%s
---
(section-twodim-tensorprod)=

# 张量积离散化

正如你在向量微积分中学习二重积分时所了解的那样，把区间推广到二维，最简单的方式是取一个矩形。我们将用一种特定的记号表示矩形。

```{index} ! tensor-product domain
```

```{prf:definition} 张量积区域
:label: definition-tensordomain
二维的{term}`张量积区域`是矩形

```{math}
:label: rectangleTP
  [a,b] \times [c,d] = \bigl\{ (x,y)\in\real^2 : a\le x \le b,\; c\le y \le d \bigr\}.
```

```{note}
@rectangleTP 中的 $\times$ 记号称为**张量积**。
```

张量积的思想是，每个变量都独立地在一个固定集合中取值。若每个维度上的区间相同，我们可以写作 $[a,b]^2$。

二维张量积区域的离散化很直接。

````{prf:definition} 张量积网格
:label: definition-tensorgrid
给定两个区间的离散化，

```{math}
:label: twointervals
a= x_0< x_1 < \cdots < x_m = b,  \qquad c = y_0 < y_1 < \cdots < y_n = d,
```

那么 $[a,b]\times[c,d]$ 上的**张量积网格**就是集合

```{math}
:label: rectangledisc
  \bigl\{ (x_i, y_j): i=0,\ldots,m,\; j=0,\ldots,n \bigr\}.
```
````

@fig-tensor-grid 展示了矩形上的一个张量积网格。该网格由 $x$ 的离散化（$m=3$）和 $y$ 的离散化（$n=5$）构造而成。每个网格点 $(x_i, y_j)$ 都位于经过 $x_i$ 的竖线与经过 $y_j$ 的横线的交点处。

```{figure} ../_static/tensor-grid.svg
:label: fig-tensor-grid
:alt: 张量积网格
:align: center
由 $x$ 的离散化（$m=3$，蓝色）和 $y$ 的离散化（$n=5$，红色）构造的矩形上的张量积网格（深灰色）。
```

```{index} ! tensor-product grid
```

## 网格上的函数

网格集合 {eq}`rectangledisc` 的双重索引让人很自然地联想到矩阵。对矩形上定义的任意函数 $f(x,y)$，都可以通过收集 $f$ 在网格各点处的值，得到一个对应的 $(m+1)\times(n+1)$ 矩阵 $\mathbf{F}$。函数到矩阵的这种变换非常重要，因此我们为它起了一个正式名称

````{prf:definition} 函数到矩阵的映射
:label: definition-mtx
映射 mtx 将函数 $f(x,y)$ 映射为一个 $(m+1)\times (n+1)$ 矩阵 $\mathbf{F}$，定义如下：

```{math}
:label: fun2mtx
\mathbf{F} = \mtx(f) = \Bigl[f(x_i,y_j)\Bigr]_{\substack{i=0,\ldots,m\\j=0,\ldots,n}},
```

其中各函数值取自网格 {eq}`rectangledisc`。
````

```{warning}
按照传统约定，矩阵的第一维沿_竖直_方向变化，而空间坐标中的第一个坐标 $x$ 沿_水平方向_变化。编写代码时，这种冲突长期以来一直令人困惑；不同编程语言或软件包对此各有约定。本书始终规定，矩阵的第一维对应函数的第一个坐标。有时，为了绘图，我们不得不使用转置。
```

::::{prf:example}
:label: example-tensorprod-smallgrid
将区间 $[0,2]$ 等分为 $m=4$ 段，并将区间 $[1,3]$ 等分为 $n=2$ 段。于是，矩形 $[0,2]\times[1,3]$ 上的网格由所有形如 $(i/2,1+j)$ 的点组成，其中 $i=0,1,2,3,4$，$j=0,1,2$。若 $f(x,y)=\sin(\pi xy)$，则

\begin{equation*}
  \mtx(f) =
    \begin{bmatrix}
    \sin(\pi\cdot 0\cdot 1) & \sin(\pi\cdot0\cdot 2) & \sin(\pi\cdot0\cdot 3) \\[1mm]
    \sin\left(\pi\cdot\tfrac{1}{2} \cdot 1 \right) & \sin\left(\pi\cdot\tfrac{1}{2} \cdot 2 \right) & \sin\left(\pi\cdot\tfrac{1}{2} \cdot 3 \right) \\[1mm]
    \sin\left(\pi \cdot 1 \cdot 1 \right) & \sin\left(\pi \cdot 1 \cdot 2 \right) & \sin\left(\pi \cdot 1 \cdot 3 \right) \\[1mm]
    \sin\left(\pi\cdot \tfrac{3}{2} \cdot 1 \right) & \sin\left(\pi\cdot\tfrac{3}{2} \cdot 2 \right) & \sin\left(\pi\cdot\tfrac{3}{2} \cdot 3 \right) \\[1mm]
    \sin\left(\pi \cdot 2 \cdot 1 \right) & \sin\left(\pi \cdot 2 \cdot 2 \right) & \sin\left(\pi \cdot 2 \cdot 3 \right)
    \end{bmatrix}
    = \begin{bmatrix}
    0 & 0 & 0 \\ 1 & 0 & -1 \\ 0 & 0 & 0 \\ -1 & 0 & 1 \\ 0 & 0 & 0
    \end{bmatrix}.
\end{equation*}

::::

::::{prf:example} 二维网格上的函数
:label: demo-tensorprod-gridfun

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-tensorprod-gridfun-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-tensorprod-gridfun-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-tensorprod-gridfun-python
:::
````
`````

::::

## 参数化曲面

张量积的应用并不限于矩形。许多区域和曲面都可以用 $x(u,v)$、$y(u,v)$ 和 $z(u,v)$ 参数化，其中 $u$ 和 $v$ 取值于一个矩形。这样的“逻辑矩形”曲面包括单位圆盘，

```{math}
:label: unitdiskparam
\left\{
\begin{aligned}
x &= u \cos v, \\
y &= u \sin v, \\
\end{aligned}
\right.
\qquad \qquad
\left.
\begin{aligned}
0 & \le u < 1, \\
0 & \le v \le 2\pi,
\end{aligned}
\right.
```

以及单位球面，

```{math}
:label: spheredomain
\left\{
\begin{aligned}
x &= \cos u \sin v,\\
y &= \sin u \sin v,\\
z &= \cos v,
\end{aligned}
\right.
\qquad \qquad
  \left.
\begin{aligned}
0 & \le u < 2\pi, \\
0 &\le v \le \pi.
\end{aligned}
\right.
```

::::{prf:example} 参数化曲面上的函数
:label: demo-tensorprod-disksphere

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-tensorprod-disksphere-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-tensorprod-disksphere-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-tensorprod-disksphere-python
:::
````
`````

::::

## 偏导数

在一维配点法中求解边值问题时，我们用未知函数 $u(x)$ 在选定节点处的函数值组成的向量来表示它，并用微分矩阵离散方程中的导数。二维情形也采用同样的思路：用函数在网格上的函数值表示该函数，再通过微分矩阵的乘法构造偏导数 $\frac{\partial u}{\partial x}$ 和 $\frac{\partial u}{\partial y}$ 的离散对应量。

```{index} differentiation matrix
```

先考虑 $\frac{\partial u}{\partial x}$。根据偏导数的定义，计算这个偏导数时，自变量 $y$ 保持不变。注意，$\mathbf{U} = \mtx(u)$ 的每一列中，$y$ 都是常数。因此，我们可以把单独一列 $\mathbf{u}_j$ 看作 $x$ 的离散函数，并像往常一样用微分矩阵（例如 {eq}`diffmat12b`）从左侧乘它。我们需要对 $\mathbf{U}$ 的每一列都用微分矩阵 $\mathbf{D}_x$ 进行这样的运算，这可以通过计算 $\mathbf{D}_x \mathbf{U}$ 来实现。综上，

```{math}
:label: partfpartx
\mtx\left( \frac{\partial u}{\partial x} \right) \approx \mathbf{D}_x \, \mtx(u).
```

这个关系并不等同，因为左端是精确偏导数的离散化，右端则是有限差分近似。不过，当我们已知的不是 $u(x,y)$，而只有网格值矩阵 $\mathbf{U}$ 时，这确实是偏微分的自然类比。

现在来处理 $\frac{\partial u}{\partial y}$。此时，在 $\mathbf{U}$ 的每一*行*中，不变的坐标 $x$ 保持固定。不过，如果将 $\mathbf{U}$ 转置，行和列的作用就会互换，此时 $y$ 会沿每一列独立变化。这与对 $x$ 求导时的情形类似，因此我们先左乘有限差分矩阵 $\mathbf{D}_y$，再将整个结果转置，以恢复网格中 $x$ 和 $y$ 的对应关系。幸运的是，利用线性代数，我们可以更简洁地表示“转置—左乘—转置”这一系列操作：

```{math}
:label: partfparty
\mtx\left( \frac{\partial u}{\partial y} \right) \approx \Bigl(\mathbf{D}_y \mathbf{U}^T\Bigr)^T = \mtx(u)\, \mathbf{D}_y^T.
```

请记住，微分矩阵 $\mathbf{D}_x$ 基于离散点 $x_0,\ldots,x_m$ 构造，因此其尺寸必须为 $(m+1)\times (m+1)$。另一方面，$\mathbf{D}_y$ 基于 $y_0,\ldots,y_n$ 构造，尺寸为 $(n+1)\times (n+1)$。从维数上看，这正好保证了 {eq}`partfpartx` 和 {eq}`partfparty` 中的矩阵乘积有意义。更细微的一点是，如果两个变量的微分都基于等距网格，那么在 {eq}`centerFD12` 这类公式中，$\mathbf{D}_x$ 和 $\mathbf{D}_y$ 所用的 $h$ 值可能不同。

::::{prf:example} 数值偏导数
:label: demo-tensorprod-diff

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-tensorprod-diff-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-tensorprod-diff-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-tensorprod-diff-python
:::
````
`````

::::

## 练习

``````{exercise}
:label: problem-tensorprod-surfcontourplot
⌨ 对每一小题，在给定区域上分别绘制所给函数的曲面图和等高线图，并排放置。

**(a)** $f(x,y) = 2y + e^{x-y}$, $\quad[0,2]\times[-1,1]$

**(b)** $f(x,y) = \tanh[5(x+xy-y^3)]$, $\quad[-2,2]\times[-1,1]$

**(c)** $f(x,y) = \exp \bigl[-6(x^2+y^2-1)^2 \bigr]$, $\quad[-2,2]\times[-2,2]$

``````

``````{exercise}
:label: problem-tensorprod-derivatives

⌨ 对 @problem-tensorprod-surfcontourplot 中的每个函数，使用切比雪夫谱微分法计算 $f_x$ 和 $f_y$，并将二者的曲面图并排绘制。
``````

``````{exercise}
:label: problem-tensorprod-mixed

⌨ 对 @problem-tensorprod-surfcontourplot 中的每个函数，使用切比雪夫谱微分法计算混合偏导数 $f_{xy}$，并绘制其等高线图。
``````

``````{exercise}
:label: problem-tensorprod-polar

⌨ 对每种情形，在单位圆盘上绘制以极坐标或笛卡尔坐标给出的函数图像。

**(a)** $f(r,\theta) = r^2 - 2r\cos \theta$

**(b)** $f(r,\theta) = e^{-10r^2}$

**(c)** $f(x,y) = xy - 2 \sin (x)$
``````

``````{exercise}
:label: problem-tensorprod-sphere

⌨ 绘制函数 $f(x,y,z)=x y - x z - y z$ 在单位球面上的图像。
%(在绘图调用中使用 `aspect_ratio=1`，可使各坐标轴的纵横比相同。)
``````

``````{exercise}
:label: problem-tensorprod-cylinder

⌨ 绘制函数 $f(x,y,z)=x y - x z - y z$ 在柱面 $r=1$、$-1\le z \le 2$ 上的图像。
%(在绘图调用中使用 `aspect_ratio=1`，可使各坐标轴的纵横比相同。)
``````