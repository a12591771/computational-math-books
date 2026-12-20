---
numbering:
    enumerator: 13.2.%s
---
(section-twodim-diffadv)=

# 二维扩散与平流

接下来，我们说明如何将线法应用于下列形式的偏微分方程：

```{math}
:label: pde2d
  u_t = \phi(u,u_x,u_y,u_{xx},u_{xy},u_{yy}), \quad (x,y)\in [a,b]\times [c,d].
```

该偏微分方程可能是抛物型，也可能是双曲型，二者的主要区别在于时间步长可能受到不同限制。为使说明和实现相对简单，我们只考虑周期边界条件或狄利克雷边界条件。

如 {numref}`section-twodim-tensorprod` 所述，矩形区域由网格 $(x_i,y_j)$ 离散化，其中 $i=0,\ldots,m$、$j=0,\ldots,n$。将解半离散化为矩阵 $\mathbf{U}(t)$，其中 $U_{ij}$ 是 $(x_i,y_j,t)$ 处解的近似值。空间导数项可以直接替换为相应的离散形式，如 @tab-2d-derivatives 所示。

```{table} 二维导数的离散替换
:label: tab-2d-derivatives

| 项 | 离散替换 |
|:---|:---|
| $u$ | $\mathbf{U}$ |
| $u_x$ | $\mathbf{D}_x\mathbf{U}$ |
| $u_y$ | $\mathbf{U}\mathbf{D}_y^T$ |
| $u_{xx}$ | $\mathbf{D}_{xx}\mathbf{U}$ |
| $u_{yy}$ | $\mathbf{U}\mathbf{D}_{yy}^T$ |
```

## 矩阵与向量的形状

```{index} ! vec,! Julia; vec operation, ! unvec, Julia; reshape
```

我们的目标是得到一个初值问题（IVP），并用龙格–库塔法或多步法求解。这些求解器面向向量问题，但未知量自然具有矩阵形状；对于微分公式 {eq}`partfpartx` 和 {eq}`partfparty`，矩阵形式最为方便。好在矩阵与等价向量之间很容易相互转换。

::::{prf:definition} vec 和 unvec 运算
:label: definition-diffadv-vec
设 $\mathbf{A}$ 为一个 $m\times n$ 矩阵。定义 **vec** 函数：将 $\mathbf{A}$ 的各列依次堆叠成一个向量，即

```{math}
:label: vecdef
\operatorname{vec}(\mathbf{A}) =
\begin{bmatrix}
A_{11} \\ \vdots \\ A_{m1}  \\ \vdots  \\ A_{1n} \\ \vdots \\ A_{m n}
\end{bmatrix}.
```

设 $\mathbf{z}$ 为长度为 $m n$ 的向量。定义 **unvec** 函数为 vec 的逆运算：

```{math}
:label: unvecdef
\operatorname{unvec}(\mathbf{z}) = \begin{bmatrix}
  z_1 & z_{m+1} & \cdots & z_{m(n-1)+1} \\
  z_2 & z_{m+2} & \cdots & z_{m(n-1)+2} \\
  \vdots & \vdots & & \vdots \\
  z_m & z_{2m} & \cdots & z_{m n} \\
\end{bmatrix}.
```

::::

设 $\mathbf{U} = \operatorname{mtx}(u)$ 为未知量矩阵。@tab-vec-unvec 展示了如何在 $\mathbf{U}$ 与 $\mathbf{u} = \operatorname{vec}(\mathbf{U})$ 之间转换。

``````{table} vec 和 unvec 操作
:label: tab-vec-unvec

`````{tab-set}
````{tab-item} Julia
:sync: julia

|vec | unvec |
|:---|:---|
| `u = vec(U)` | `U = reshape(u, m+1, n+1)` |

````

````{tab-item} MATLAB
:sync: matlab

|vec | unvec |
|:---|:---|
| `u = U(:)` | `U = reshape(u, m+1, n+1)` |

````

````{tab-item} Python
:sync: python

|vec | unvec |
|:---|:---|
| `u = U.T.flatten()` | `U = np.reshape(u, (n+1, m+1)).T` |


```{dropdown} 关于代码
这里使用转置，是因为 NumPy 采用行优先顺序，而 MATLAB 和 Julia 采用列优先顺序。如果性能是一个问题，我们会反过来约定，以避免转置。我们还使用 `flatten` 而不是 `ravel`，以确保创建数据副本而非视图，从而避免不易察觉的错误。
```

`````

``````

::::{prf:example} 网格函数的重塑
:label: demo-diffadv-vec

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-diffadv-vec-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-diffadv-vec-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-diffadv-vec-python
:::
````
`````

::::

为了使代码模块化，我们使用 @function-tensorgrid 定义与张量积网格相关的函数和值。它的最终输出将在 @section-twodim-laplace 中讨论和使用。

``````{prf:algorithm} tensorgrid
:label: function-tensorgrid

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-tensorgrid-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-tensorgrid-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-tensorgrid-python
:::
````
`````
``````

## 周期端点条件

如果边界条件是周期性的，那么直线法中的未知量就是矩阵 $\mathbf{U}(t)$ 的各个元素，该矩阵表示数值解在网格点上的取值。对于初值问题的求解，这个矩阵等价于向量 $\mathbf{u}(t)$，其定义为 $\mathbf{u}=\operatorname{vec}(\mathbf{U})$。

```{index} heat equation
```

::::{prf:example} 二维热方程
:label: demo-diffadv-heat
我们求解定义在正方形 $[-1,1]\times[-1,1]$ 上的二维热方程 $u_t = 0.1(u_{xx} + u_{yy})$，并令两个方向上都满足周期条件。初始条件为

```{math}
:label: twodim-heatinit
u(x,y,0) = \sin(4\pi x) \exp[\cos(\pi y)], 
```

该初始条件在这个矩形区域上也是周期性的。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-diffadv-heat-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-diffadv-heat-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-diffadv-heat-python
:::
````
`````

::::

## 狄利克雷条件

```{index} boundary conditions; numerical implementation of
```

在{numref}`section-diffusion-boundaries`中，我们通过从半离散常微分方程的待求解未知量向量中去除边界值来处理边界条件。每次计算时间导数时，我们都要先扩展这些值以包含边界点，再应用空间微分矩阵，然后从时间导数向量中去掉边界点的值。

这里我们采用类似的方法，定义 `chop` 和 `extend` 函数，在完整网格与由内部点取值组成的内网格之间转换。从数学上说，裁剪操作定义为

```{math}
:label: tensorprod-chop
\operatorname{chop}(\mathbf{U}) = \mathbf{E}_x \mathbf{U} \mathbf{E}_y^T,
```

其中

$$
\mathbf{E}_x = \begin{bmatrix}
  0 & 1 & 0 & \cdots & 0 & 0 \\
  0 & 0 & 1 & \cdots & 0 & 0 \\
   &  &  & \ddots &  & \\
  0 & 0 & 0 & \cdots & 1 & 0
\end{bmatrix}
$$

其大小为 $(m-1)\times (m+1)$，而 $\mathbf{E}_y$ 与之类似，大小为 $(n-1)\times (n+1)$。在 @tensorprod-chop 中，左乘会删除 $\mathbf{U}$ 的第一行和最后一行，右乘会删除其第一列和最后一列。

扩展算子的写法稍微复杂一些。首先，在仅包含内部值的矩阵 $\mathbf{W}$ 周围添加全零的行和列：

```{math}
:label: tensorprod-extend
\tilde{\mathbf{U}} = \mathbf{E}_x^T \mathbf{W} \mathbf{E}_y
```

然后，我们可以根据边界条件修改新添加的零值：

```{math}
:label: tensorprod-extend2
\mathbf{U} = \operatorname{extend}(\mathbf{W}) = \tilde{\mathbf{U}} + \mathbf{G},
```

最后，我们还要在扩展和裁剪操作中加入向量与矩阵之间的重塑。函数

$$
\operatorname{unpack}(\mathbf{w}) = \operatorname{extend}(\operatorname{unvec}(\mathbf{w}))
$$

将未知量向量（即内部值）转换为包含边界值的网格值矩阵。函数

$$
\operatorname{pack}(\mathbf{U}) = \operatorname{vec}(\operatorname{chop}(\mathbf{U}))
$$

则执行逆变换；在完整网格上计算出时间导数后，需要进行这一操作。

```{warning}
在此处，`vec` 和 `unvec` 重塑操作针对的是_内部_网格，而不是完整网格。
```

```{index} ! pack, Julia; pack operation, ! unpack, Julia; unpack operation
```
<!-- [^jacobian]: 你可能会想，为什么我们要用线性代数来定义边界值的扩展和删除，而不直接访问网格函数中的行索引和列索引。代数表达式更便于表示非线性问题的雅可比矩阵。线性代数方法还能让 `DifferentialEquations` 使用*自动微分*工具，快速计算隐式初值问题求解器的雅可比矩阵，从而大幅加快求解过程。由于表达式中的矩阵都是稀疏矩阵，对它们进行乘法运算几乎不会影响运行时间。 -->

```{index} advection-diffusion equation
```

::::{prf:example} 二维对流扩散方程
:label: demo-diffadv-advdiff

我们求解如下对流扩散问题：在正方形 $[-1,1]^2$ 上，$u_t + u_x = 1 + \epsilon(u_{xx} + u_{yy})$，且边界上满足 $u=0$。我们的方法概要基于 {numref}`Function {number} <function-parabolic>` 中求解一维空间抛物型偏微分方程的方法。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-diffadv-advdiff-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-diffadv-advdiff-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-diffadv-advdiff-python
:::
````
`````

::::

## 波动方程

```{index} wave equation
```

波动方程会带来一些额外的复杂性。首先，我们将二维波动方程 $u_{tt}=c^2(u_{xx}+u_{yy})$ 写成一阶形式：

```{math}
:label: wave2dfirst
\begin{split}
    u_t &= v, \\
    v_t &= c^2(u_{xx}+u_{yy}).
\end{split}
```

典型的边界条件是在边界上给定 $u$，而不指定 $v$。

现在，网格函数是一对矩阵 $\mathbf{U}(t)$ 和 $\mathbf{V}(t)$。我们需要将 $\mathbf{U}$ 截取为内部矩阵 $\mathbf{W}$，再利用边界数据将其扩展回去。注意，初值问题中的未知量 $\mathbf{W}$ 和 $\mathbf{V}$ 尺寸不同，因此需要分别进行两种重排操作。我们编写的 `pack` 和 `unpack` 函数会处理所有这些细节。

::::{prf:example} 二维波动方程
:label: demo-diffadv-wave

我们在正方形区域 $[-2,2]\times[-2,2]$ 上求解波速 $c=1$ 的波动方程，并令边界上的 $u=0$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-diffadv-wave-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-diffadv-wave-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-diffadv-wave-python
:::
````
`````

::::

## 练习

``````{exercise}
:label: problem-diffadv-derivatives
⌨  对给定的 $u(x,y)$，使用适当的微分矩阵，在正方形区域 $[-2,2]^2$ 上绘制给定量的图像。

**(a)** $u(x,y) = \exp(x-y^2)$；绘制 $u_{xx}+u_{yy}$ 的图像

**(b)** $u(x,y) =\cos (\pi x)+\sin (\pi y)$；绘制 $u_x+u_y$

**(c)** $u(x,y) =\exp(-x^2-4y^2)$；绘制 $x u_y$
``````

``````{exercise}
:label: problem-diffadv-allencahn
⌨ 以 @demo-diffadv-heat 为范例，求解方形区域 $[-1,1]^2$ 上的 [Allen–Cahn 方程](wiki:Allen–Cahn_equation) $u_t=u(1-u^2)+0.001(u_{xx}+u_{yy})$，并施加周期条件，取 $u(x,y,0)=\sin(\pi x)\cos(2\pi y)$。令 $m=n=60$，求解至 $t=4$，并制作结果动画。
``````

``````{exercise}
:label: problem-diffadv-advdiff2d

⌨ 以 @demo-diffadv-advdiff 为范例，求解方形区域 $[-1,1]^2$ 上的方程 $u_t=y u_x-u_y+0.03(u_{xx}+u_{yy})$，取 $u(x,y,0)=(1-x^2)(1-y^2)$，并施加齐次 Dirichlet 边界条件。令 $m=n=40$，求解至 $t=2$，并制作结果动画。
``````

``````{exercise}
:label: problem-diffadv-wave2d
⌨ 以 @demo-diffadv-wave 为范例，求解方形区域 $[-1,1]^2$ 上的方程 $u_{tt}=u_{xx}+u_{yy}+\cos(7t)$，取 $u(x,y,0)=x(1-x^6)(1-y^2)$、$u_t(x,y,0)=0$，并施加齐次 Dirichlet 边界条件。令 $m=n=60$，求解 $t=0$ 至 $t=12$ 之间的解，并制作结果动画。
``````

``````{exercise}
:label: problem-diffadv-maxwell
从麦克斯韦方程组出发，可以将波动方程改写成一阶形式。与 {eq}`wave2dfirst` 不同，这种形式在空间变量上只含一阶导数：

```{math}
:label: wave2dTM
\begin{split}
u_t &= c^2(v_y - w_x),\\
v_t &= u_y, \\
w_t &= -u_x,
\end{split}
```

并在边界上满足 $u=0$。

**(a)** ✍ 证明 {eq}`wave2dTM` 的解满足 $u_t=c^2(u_{xx}+u_{yy})$。

**(b)** ⌨ 在矩形区域 $x\in[-3,3]$、$y\in[-1,1]$ 上求解 {eq}`wave2dTM`，取 $c=2$、$u(x,y,0) = \exp(x-x^2)(9-x^2)(1-y^2)$，且 $t=0$ 时 $v=w=0$。对 $x$ 方向取 $m=50$，对 $y$ 方向取 $n=25$，求解 $0\le t \le 6$ 的解，并制作解的动画。
``````