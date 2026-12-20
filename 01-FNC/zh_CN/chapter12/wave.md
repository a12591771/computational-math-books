---
numbering:
  enumerator: 12.4.%s
---
(section-advection-wave)=
# 波动方程

平流方程有一个近亲，叫作{term}`波动方程`，

```{index} ! wave equation
```

````{prf:definition} 波动方程
```{math}
:label: wavepde
    u_{tt} - c^2 u_{xx} = 0.
```
````

波动方程描述波的传播，例如声波或光波。这是我们遇到的第一个含时间二阶导数的偏微分方程。因此，我们应当预期需要两个初始条件：

```{math}
:label: waveIC
\begin{split}
u(x,0) &= f(x),  \\
u_t(x,0) &= g(x).
\end{split}
```

方程还含有两个空间导数，因此如果存在边界，就需要两个边界条件。

在没有边界的情况下，$u(x,t)=\phi(x-ct)$ 是{eq}`wavepde`的一个解，平流方程也有这样的解。不过，对于任意二阶可微函数 $\phi$，$u(x,t)=\phi(x+c t)$ 也是一个解（参见@problem-wave-twodir）。

```{note}
一维波动方程可以同时支持两个方向的平流。
```

<!-- 我们将取定义域 $x \in [0,1]$。  -->

## 一阶系统

为了使用我们已经见过的标准初值问题求解器进行半离散化，必须把{eq}`wavepde`改写成关于时间的一阶系统。按照通常的做法，令 $y=u_t$，可推得

```{math}
:label: wavefirst1
\begin{split}
  u_t &= y, \\
  y_t &= c^2 u_{xx}.
\end{split}
```

这种做法是可行的。不过，波动方程还有另一种不那么显然的改写方式，可以将它变成一阶系统：

```{math}
:label: wavefirst2
\begin{split}
    u_t &= z_x, \\
    z_t &= c^2 u_{x}.
\end{split}
```

```{index} Maxwell's equations
```

第二种形式很有吸引力，部分原因是它等价于描述电磁现象的[麦克斯韦方程组](wiki:Maxwell%27s_equations)。采用这种形式时，我们通常将{eq}`waveIC`中的速度初始条件替换为关于 $z$ 的条件：

```{math}
:label: waveIC2
\begin{split}
u(x,0) &= f(x),  \\
z(x,0) &= g(x).
\end{split}
```

在许多电磁学应用中，这种替代{eq}`waveIC`的做法很有用，此时 $u$ 和 $z$ 分别表示电场和磁场。

## 半离散化

由于波会向两个方向传播，因此不存在优先的迎风方向。这使得在空间上采用中心有限差分很合适。施加边界条件之前，对{eq}`wavefirst2`进行半离散化可得

```{math}
:label: waveMOL
  \begin{bmatrix}
    \mathbf{u}'(t) \\[2mm]  \mathbf{z}'(t)
  \end{bmatrix}
  =
  \begin{bmatrix}
    \boldsymbol{0} & \mathbf{D}_x \\[2mm] c^2 \mathbf{D}_x & \boldsymbol{0}
  \end{bmatrix}
  \begin{bmatrix}
    \mathbf{u}(t) \\[2mm] \mathbf{z}(t)
  \end{bmatrix}.
```

现在假设区域为 $[0,1]$，并施加狄利克雷条件  

```{math}
:label: waveBC
u(0,t) = u(1,t) = 0, \qquad t \ge 0.
```

边界条件 {eq}`waveBC` 表明，离散化时应去掉 $\mathbf{u}$ 的两个端点值，但保留所有 $\mathbf{z}$ 的值。用 $\mathbf{w}(t)$ 表示半离散化中所有未知量组成的向量。若节点编号为 $x_0,\ldots,x_m$，则有

```{math}
:label: wavew
\mathbf{w}(t) =  \begin{bmatrix}
  u_1(t) \\ \vdots \\ u_{m-1}(t) \\ z_0(t) \\ \vdots \\ z_m(t)
\end{bmatrix} =  \begin{bmatrix}
  \mathbf{v}(t) \\[1mm] \mathbf{z}(t) 
\end{bmatrix} \in \real^{2m}.
```

计算 $\mathbf{w}'(t)$ 时，我们提取 $\mathbf{v}$ 和 $\mathbf{z}$ 分量，并定义两个辅助函数：`extend` 在 $\mathbf{v}$ 分量两端补上零值，`chop` 则从 $\mathbf{u}$ 中删除这两个端点值，得到 $\mathbf{v}$。

<!-- FIXME: 接下来的两个例子应取 x in [0,1]，而不是 [-1,1]，并将间断点移到 x=0.5 -->

::::{prf:example} 带边界的波动方程
:label: demo-wave-boundaries

我们求解 $x \in [-1,1]$ 上、波速为 $c=2$ 的波动方程 {eq}`wavefirst2`，并施加条件 {eq}`waveBC` 和初始条件 {eq}`waveIC2`。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-wave-boundaries-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-wave-boundaries-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-wave-boundaries-python
:::
````
`````

::::

## 变波速

一种有趣的情形是，@wavepde 中的波速 $c$ 发生间断变化，例如光从一种材料进入另一种材料时。此时，我们必须将 {eq}`waveMOL` 中的 $c^2$ 项替换为矩阵 $\operatorname{diag}\bigl(c^2(x_0),\ldots,c^2(x_m)\bigr)$。

::::{prf:example} 变波速波动方程
:label: demo-wave-speed

我们重复 @demo-wave-boundaries 中的计算，但令波速在 $x=0$ 处发生间断：左侧 $c=1$，右侧 $c=2$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-wave-speed-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-wave-speed-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-wave-speed-python
:::
````
`````

::::

## 习题

``````{exercise}
:label: problem-wave-maxwell
✍ 考虑具有光滑解 $u(x,t)$ 和 $z(x,t)$ 的 Maxwell 方程 {eq}`wavefirst2`。

**(a)** 证明 $u_{tt} = c^2 u_{xx}$。

**(b)** 证明 $z_{tt} = c^2 z_{xx}$。
``````

``````{exercise}
:label: problem-wave-twodir
✍ 设 $\phi(s)$ 是任意二阶可微函数。

**(a)** 证明 $u(x,t) = \phi(x-c t)$ 是方程 $u_{tt}=c^2u_{xx}$ 的解。（与平流方程中的情形一样，这是一个速度为 $c$ 的行波。）

**(b)** 证明 $u(x,t) = \phi(x+c t)$ 也是方程 $u_{tt}=c^2u_{xx}$ 的解。（这是一个速度为 $-c$ 的行波。）
``````

```{index} D'Alembert's solution
```

``````{exercise}
:label: problem-wave-dalembert
✍ 证明下式是满足初始条件 {eq}`waveIC` 的波动方程 $u_{tt}=c^2u_{xx}$ 的一个解：

$$
u(x,t) = \frac{1}{2} \left[ f(x-ct)+f(x+ct)\right] + \frac{1}{2c} \int_{x-ct}^{x+ct} g(\xi) \, d\xi
$$

这称为 [达朗贝尔公式](wiki:D%27Alembert%27s_formula)。
``````

``````{exercise}
:label: problem-wave-neumann
⌨ 假设波动方程在两端边界处对 $u$ 满足齐次 Neumann 条件，而不是 Dirichlet 条件。根据 Maxwell 形式 {eq}`wavefirst2`，有 $z_t=c^2u_x$，因此 $z$ 在每个边界处都不随时间变化。于是，可以从初始条件中取出 $\mathbf{z}$ 的端点值，并将它们从常微分方程中移除；此时整个 $\mathbf{u}$ 向量都属于常微分方程。 

修改 @demo-wave-boundaries，用 Neumann 条件而不是 Dirichlet 条件求解其中的偏微分方程，并制作解的动画或时空图像。它与 Dirichlet 情形相比，最显著的不同是什么？
``````

```{index} sine–Gordon equation
```

``````{exercise}
:label: problem-wave-sinegordon
非线性[sine–Gordon 方程](wiki:Sine-Gordon_equation) $u_{tt}-u_{xx}= - \sin u$ 是一个模型，用来描述悬挂在同一根绳子上的多个摆。它有一些有趣的解。

**(a)** ✍ 将方程写成关于变量 $u$ 和 $y=u_t$ 的一阶方程组。

**(b)** ⌨ 假设区间 $[-10,10]$ 上满足周期端点条件，并在 $m=200$ 个点上离散。令 

$$
u(x,0) = 4\operatorname{arctan}\left( \frac{1}{\cosh(x/\sqrt{2})} \right) 
$$ 

且 $u_t(x,0) = 0$。用非刚性求解器求解该方程组，其中 $t \in [0,50]$，并制作解 $u(x,t)$ 的动画。（这类解称为[呼吸子](wiki:Breather)。）
``````

```{index} beam equation
```

``````{exercise}
:label: problem-wave-beam

刚性梁（例如尺子）的振动由偏微分方程 $u_{tt}=-u_{xxxx}$ 描述，其中 $u(x,t)$ 表示梁在位置 $x$、时刻 $t$ 的挠度。这个方程称为[动态梁方程](Euler–Bernoulli_beam_theory)。

**(a)** ✍ 证明一阶方程组

\begin{align*}
u_t &= v_{xx}, \\
v_t &= -u_{xx}.
\end{align*}

的解也满足动态梁方程。

**(b)** ⌨ 假设区间 $[-1,1]$ 上满足周期端点条件，取 $m=100$，令 $u(x,0) =\exp(-24x^2)$、$v(x,0) = 0$，并用 {numref}`函数 {number} <function-am2>`（时间步数 $n=100$）模拟梁方程在 $0\le t \le 1$ 上的解。绘制解的图像或制作动画。
``````
