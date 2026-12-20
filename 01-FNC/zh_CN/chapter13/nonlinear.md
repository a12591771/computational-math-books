---
numbering:
  enumerator: 13.4.%s
---
(section-twodim-nonlinear)=

# 非线性椭圆型偏微分方程

许多非线性椭圆型偏微分方程都涉及拉普拉斯算子。

::::{prf:example}
:label: example-mems2dmodel
回想一下在圆盘上建模的微机械偏转器 {eq}`mems`。与之完全对应的二维模型为（见 {cite}`peleskoEffectSmallaspectratio2006`）

```{math}
:label: mems2d
\Delta u - \frac{\lambda}{(u+1)^2} = 0.
```

这个问题可以定义在任意区域上，并在整个边界上规定 $u=0$。
::::

更一般地，我们要解非线性偏微分方程

```{math}
:label: nonlinpdepde
\phi(x,y,u,u_x,u_y,u_{xx},u_{yy}) = 0
```

在矩形 $R$ 的内部，并满足狄利克雷条件

```{math}
:label: nonlinpdebc
u(x,y) = g(x,y)
```

在 $R$ 的边界上。

## 实现

```{index} quasi-Newton method
```

为了尽量减少未知数，我们对区域采用切比雪夫离散。核心思路是在网格点上，根据 {eq}`nonlinpdepde` 和 {eq}`nonlinpdebc` 的离散近似建立配点方程。如果偏微分方程是非线性的，这些方程也会是非线性的，需要用拟牛顿迭代求解。@function-elliptic 给出了我们的实现。

``````{prf:algorithm} 椭圆型方程
:label: function-elliptic

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-elliptic-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-elliptic-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-elliptic-python
:::
````
`````
``````

```{index} Julia; indexing arrays
```

```{note}
请花些时间仔细阅读 @function-elliptic。几乎每一行都涉及本书中的某个主题，而你当初需要花些时间才能掌握这些主题。科学计算中的大多数大型问题都是这样求解的：不断分解问题，直到每一步都成为你熟悉的标准问题。
```

@function-elliptic 首先定义离散化，然后计算边界节点上 $g$ 的所有取值。它使用 @function-levenberg 作为非线性求解器，并在表示未知量的向量和网格形状之间来回转换。将离散偏微分方程配点到网格点后，再用边界残差替换边界项。

第 38–41 行生成了 @function-elliptic 的返回值：它提供一个函数，可在区域内任意位置求数值解，具体说明见下文。

## 网格外求值

切比雪夫网格在区域边界附近分布得较密。因此，像绘图程序那样用简单的分片插值在网格外求值，可能会导致结果过于不光滑且不够准确。我们应该改用全局多项式插值；它是切比雪夫谱方法的基础。

设 $\mathbf{U}$ 是切比雪夫网格上的解值矩阵，它定义了函数 $u(x,y)$；设 $(\xi,\eta)$ 是我们要计算 $u(x,y)$ 的点。网格矩阵的第 $j$ 列 $\mathbf{u}_j$ 表示 $y$ 固定为 $y_j$ 时，函数在所有 $x_i$ 处的取值。因此，我们可以根据 $\mathbf{u}_j$ 中的值定义插值多项式 $p_j(x)$。

现在令 $v_j = p_j(\xi)$，其中 $j=0,\ldots,n$。向量 $\mathbf{v}$ 表示函数 $u(\xi,y)$ 在 $y$ 方向切比雪夫节点上的离散值。由此可定义插值多项式 $q(y)$，最终得到 $u(\xi,\eta)=q(\eta)$。可以把整个过程理解为：每次将多项式插值函数在一点处求值，从而逐步消去一个维度。

@function-elliptic 返回的函数按上述方法进行插值，调用辅助函数 `chebinterp`（未展示）。该辅助函数在一个变量上计算多项式插值函数的值；它采用了 {numref}`Function {number} <function-polyinterp>` 中实现的一个变体，并利用了 {eq}`weightcheb` 给出的切比雪夫节点重心权重。[^grideval]

[^grideval]: 当需要在更细的网格上计算 $u$（例如绘图时），{numref}`Function {number} <function-elliptic>` 中的插值算法效率不高。更仔细的实现可以重复利用同一组值 $v_j = p_j(\xi)$，用于多个不同的 $\eta$。

::::{prf:example} 二维 MEMS 模型
:label: demo-nonlinear2d-mems

我们求解偏微分方程

$$
\Delta u - \frac{\lambda}{(u+1)^2} = 0
$$

区域为矩形 $[0,2.5] \times [0,1]$，边界上满足零 Dirichlet 条件。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nonlinear2d-mems-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nonlinear2d-mems-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-nonlinear2d-mems-python
:::
````
`````

::::

```{index} advection-diffusion equation
```

::::{prf:example} 二维稳态对流扩散
:label: demo-nonlinear-advdiff

对流扩散方程的稳态极限为

$$
1 - u_x - 2u_y + \epsilon \, \Delta u = 0.
$$

这里我们求解该方程，并在正方形 $[-1,1]^2$ 上施加齐次 Dirichlet 条件。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nonlinear-advdiff-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nonlinear-advdiff-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-nonlinear-advdiff-python
:::
````
`````

::::

```{index} Allen–Cahn equation
```

::::{prf:example} 二维稳态 Allen–Cahn 方程
:label: demo-nonlinear2d-allencahn

二维稳态 Allen–Cahn 方程为

$$
u(1-u^2)+\epsilon \, \Delta u = 0.
$$

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nonlinear2d-allencahn-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nonlinear2d-allencahn-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-nonlinear2d-allencahn-python
:::
````
`````

::::

## 习题

``````{exercise}
:label: problem-nonlinear2d-steady
⌨ **(a)** 求下列方程的稳态解：

$$
u_t = - u_y - x - 2 + \epsilon ( u_{xx} + u_{yy} )
$$

取 $\epsilon=1$，求解区域为 $[-1,1]\times[-1,1]$，并施加齐次 Dirichlet 边界条件。使用 $m=n=30$ 个网格点，并绘制解的图像。

**(b)** 对 $\epsilon=0.1$ 重复 (a)，此时扩散相对于平流的影响减弱。
``````

```{index} soap film
```

``````{exercise}
:label: problem-nonlinear2d-soapfilm
⌨ 拉伸在 $xy$ 平面上方线框上的[肥皂膜](wiki:Soap_film)，会形成面积最小的曲面 $u(x,y)$，其形状由下式决定：

\begin{align*}
\operatorname{div} \, \left( \frac{\operatorname{grad} u}{\sqrt{1 + u_x^2 + u_y^2}} \right) &= 0 \text{ in region $R$},\\
u(x,y) &= g(x,y) \text{ on the boundary of $R$}.
\end{align*}

在 $[-1,1]^2$ 上求解该方程，边界值取为 $u(x,y)=\tanh(y-2x)$，并绘制结果的曲面图。（提示：不要尝试改写偏微分方程。请修改 @function-elliptic，使其以 `(U,Dx,Dy)` 为参数调用 `ϕ`，并按给出的形式计算偏微分方程。另外，这个问题很难收敛，因此请使用整个区域上的边界数据作为 @function-levenberg 的初始值。）
``````

``````{exercise}
:label: problem-nonlinear2d-mixedbc

⌨ 修改 @function-elliptic，使其能够在 $[a,b] \times [c,d]$ 上求解 {eq}`nonlinpdepde`，并满足混合边界条件

$$
u = 0, \text{ if } x=a \text{ or } y = d, \qquad  \frac{\partial u}{\partial n} = 0, \text{ if } x=b \text{ or } y = c,
$$

其中 $\frac{\partial}{\partial n}$ 表示沿外法线方向的导数。在角点处可以采用任一条件。（提示：为边界正方形的每一条边定义索引向量。）用你的求解器求解区域 $[0,1]^2$ 上的偏微分方程 $\Delta u + \sin(3\pi x) = 0$，并绘制解的等高线图。为什么等高线只在与其中两条边相交时呈直角？
``````