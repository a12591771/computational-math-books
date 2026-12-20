---
numbering:
  enumerator: 12.2.%s
---
(section-advection-upwind)=

# 迎风格式与稳定性

对流现象的特点是信息以有限速度传输。这意味着，在给定的时空点处，解只会受到空间中某个有限区域内初始数据的影响。目前，我们仍暂不考虑边界的影响。

```{index} ! domain of dependence
```

::::{prf:definition} 依赖域
:label: definition-domaindependence
设 $u(x,t)$ 是某个演化型偏微分方程的解，其初始条件为 $u_0(x)$。解在 $(x,t)$ 处的**依赖域**，是所有可能影响 $u(x,t)$ 的 $u_0(s)$ 所对应的点 $s$ 的集合。
::::

```{index} advection equation
```

````{prf:example} 依赖域
线性对流方程 $u_t+cu_x = 0$ 的解为 $u(x,t) = u_0(x-ct)$，其中 $u_0(x)$ 是初始条件。因此，$(x,t)$ 处的解只依赖于点 $x-ct$ 处的初始数据。其依赖域为 $\{x-ct\}$。
````

````{prf:example}
热方程 $u_t = u_{xx}$ 的解在任意正时间 $t$ 都依赖于全部初始数据。也就是说，任意位置处的依赖域都是整条实数轴。
````

```{index} ! numerical domain of dependence
```

我们选择的任何数值方法，在这方面都有类似的性质。

::::{prf:definition} 数值依赖域
:label: definition-domaindependencenum
设用某个数值方法在网格上求解演化型偏微分方程，$U_{i,j}$ 表示 $x=x_i$、$t=t_j$ 处的近似解。该方法在 $(x_i,t_j)$ 处的**数值依赖域**，是所有可能影响 $U_{i,j}$ 的初始数据 $U_{k,0}$ 所对应的点 $x_k$ 的集合。
::::

::::{prf:example}
:label: example-upwind-centered
考虑方程 $u_t+cu_x=0$，假设我们用中心差分近似 $u_x$：

```{math}
:label: cflcentral
  u_x(x_i,t_j) \approx \frac{U_{i+1,j}-U_{i-1,j}}{2h}.
```

若采用步长为 $\tau$ 的欧拉时间离散，则

```{math}
:label: cflcenteuler
  U_{i,j+1} = U_{i,j} - \frac{c\tau}{2h} (U_{i+1,j}-U_{i-1,j}).
```

从 $j=0$ 开始，可以看出 $U_{i,1}$ 取决于 $U_{i-1,0}$、$U_{i,0}$ 和 $U_{i+1,0}$。因此，$(x_i,t_1)$ 处的数值依赖域为 $\{x_{i-1},x_i,x_{i+1}\}$。

现在令 $j=1$。由 @cflcenteuler 可知，$U_{i,2}$ 取决于 $U_{i-1,1}$、$U_{i,1}$ 和 $U_{i+1,1}$。而这三个时刻 $t_1$ 的值又分别取决于时刻 $t_0$ 的三个值：

$$
U_{i-1,1} &\;\text{ uses }\; U_{i-2,0},\, U_{i-1,0},\, U_{i,0}, \\
U_{i,1} &\;\text{ uses }\; U_{i-1,0},\, U_{i,0},\, U_{i+1,0}, \\
U_{i+1,1} &\;\text{ uses }\; U_{i,0},\, U_{i+1,0},\, U_{i+2,0}.
$$

只保留互不相同的值，$(x_i,t_2)$ 处的数值依赖域为 $\{x_{i-2},x_{i-1},x_i,x_{i+1},x_{i+2}\}$。从任意 $U_{i,j}$ 开始，继续按这种方式向后追溯，可以发现 $(x_i,t_j)$ 处的数值依赖域为 $\{x_{i-j},\ldots,x_{i+j}\}$。
::::

## CFL 条件

下面陈述一个关于依赖域之间必要关系的重要原理。

```{index} ! CFL condition
```

::::{prf:theorem} Courant–Friedrichs–Lewy（CFL）条件
:label: theorem-upwind-cfl
要使演化方程的数值方法收敛到正确解，当 $h \to 0,$ $\tau\to 0$ 时，数值依赖域必须包含精确依赖域。
::::

虽然我们不证明这个定理，但其结论不难说明。如果 CFL 条件不成立，那么初始数据的某种变化可能会影响 $(x,t)$ 处的精确解，却完全不影响数值解。因此，该方法不可能对所有问题都给出正确解。由反证法可知，CFL 条件是收敛的必要条件。

:::{caution}
CFL 条件是收敛的*必要*条件，但不是*充分*条件。例如，我们可以把 $U_{i,j}$ 定义为所有 $U_{i,0}$ 值的某个加权收敛和。这样一来，数值依赖域就会是整个实数轴，但这种方法根本不能正确求解偏微分方程！
:::

::::{prf:example}
:label: example-upwind-centeredcfl
在 @example-upwind-centered 中，我们得出结论：对流方程的中心欧拉离散在 $(x_i,t_j)$ 处的数值依赖域为 $\{x_{i-j},\ldots,x_{i+j}\}$。@figure-cflpicture 展示了当 $h$ 和 $\tau$ 趋于零、同时保持比值 $h/\tau$ 不变时的情形。

```{figure} figures/cflpicture.svg
:name: figure-cflpicture
:width: 450px
{numref}`例 {number} <example-upwind-centered>` 中显式时间推进格式的数值依赖域。当 $\tau$ 和 $h$ 趋于零时，阴影区域逐渐填满。
```

为了在固定位置 $(x,t)$ 同时考察精确依赖域和数值依赖域，必须满足 $x=ih$ 且 $t=j\tau$。数值依赖域逐渐填满区间 $[x_{i-j},x_{i+j}]$，也就是 $[x-jh,x+jh]$，即

$$
[x - \frac{h}{\tau} t, x + \frac{h}{\tau} t].
$$

只有满足以下条件时，这个区间才包含精确依赖域 $\{x-ct\}$：

```{math}
:label: cfl-speed
  |c| \le \frac{h}{\tau}.
```

::::

方程 {eq}`cfl-speed` 给出了所述离散格式下 CFL 条件的推论。注意，$h/\tau$ 是数值方法中信息传播的速度，因此可以将 CFL 条件改述如下。

:::{prf:observation}
CFL 条件要求数值方法中的最大传播速度至少与原偏微分方程问题中的最大速度一样大。
:::

重新整理 {eq}`cfl-speed`，可得必要的时间步长限制 $\tau \le h/|c|$。对于对流问题，这一限制远没有我们在 {numref}`section-diffusion-stiffness` 中为热方程的欧拉法推导出的 $\tau = O(h^2)$ 限制严格。这是我们首次清楚地看到：对流问题的刚性弱于扩散问题。

::::{prf:example} CFL 条件的实际应用
:label: demo-upwind-cfl

我们用速度 $c=2$ 求解线性平流方程，并施加周期边界条件。初始条件在数值上是周期的，但在数学上并非周期函数。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-upwind-cfl-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-upwind-cfl-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-upwind-cfl-python
:::
````
`````

::::

## 迎风格式

平流方程中的信息只能沿一个方向传播。这种不对称性可能带来重要影响。

```{index} ! upwind direction
```

````{prf:definition} 迎风方向
:label: definition-upwind
如果点 $(x,t)$ 的依赖域始终位于 $x$ 的一侧，就称这一侧为偏微分方程的**迎风方向**，另一侧为**顺风方向**。
````

数值方法也可能具有方向偏好。

::::{prf:example}
:label: example-upwind-onesided
假设在方程 $u_t+cu_x=0$ 中使用向后差分

```{math}
:label: cflbackward 
  u_x(x_i,t_j)  \approx \frac{U_{i,j}-U_{i-1,j}}{h}  
```

并在时间方向采用欧拉格式。显然，$U_{i,j}$ 只依赖于 $x_i$ 左侧的点，也就是说，该数值方法的迎风方向朝左。但若 $c<0$，偏微分方程的迎风方向则朝右。因此，在这些选择下，不可能满足 CFL 条件。

类似地，向前差分

```{math}
:label: cflforward
  u_x(x_i,t_j)  \approx \frac{U_{i+1,j}-U_{i,j}}{h}
```

配合显式时间推进，会得出相反的结论：它的迎风方向朝右，因此当 $c>0$ 时必定失效。
::::

@example-upwind-onesided 中的推理很容易推广：如果数值方法有迎风方向，那么 CFL 条件要求它必须与偏微分方程的迎风方向一致。

:::{prf:observation} 迎风方向
如果偏微分方程与数值方法的迎风方向不同，该方法就不可能收敛到精确解。
:::

```{note}
你也许会觉得，既然迎风方向不是问题，那就应该始终采用中心差分格式。然而，在激波前沿处，这样做就必须跨越解的跳跃进行差分，从而带来一系列自身的问题。
```

## 入流边界条件

```{index} ! boundary conditions; inflow
```

现在假设线性平流方程定义在有限区域 $x \in [a,b]$ 上。
由于偏微分方程在 $x$ 方向只有一阶导数，我们应该只需要一个边界条件。但这个条件应该施加在左端还是右端？

迎风方向的考虑给出了答案。如果我们在区域的下风侧施加条件，随着时间推进，这些边界信息就无法传播到区域内部。反过来，在靠近迎风边界的点，依赖域很快就会试图越过边界；这不可能发生，因此必须在该处提供信息。

```{important}
对于具有迎风方向的偏微分方程，必须在区域的流入端（即迎风端）施加边界条件。
```

对于平流方程，当 $c>0$ 时，流入端在左侧；当 $c<0$ 时，流入端在右侧。

::::{prf:example} 迎风与下风
:label: demo-upwind-direction

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-upwind-direction-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-upwind-direction-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-upwind-direction-python
:::
````
`````

::::

## 习题

``````{exercise}
:label: problem-upwind-weather
✍ 假设你想用显式方法和二阶中心空间离散来模拟天气，其中风速最高可达 $200$ km/hr。如果你能采用的最短时间步长是 4 hr，那么模型空间分辨率的 CFL 限制是多少？这是下界还是上界？
``````

``````{exercise}
:label: problem-upwind-freeway
✍ 假设你要用显式方法和二阶中心空间离散来模拟高速公路上的交通流。请仔细说明所作假设，并推导允许时间步长的 CFL 条件。
``````

``````{exercise}
:label: problem-upwind-limit
✍ 对于热方程，任意 $t>0$ 时，点 $(x,t)$ 的依赖域包含所有 $x \in (-\infty,\infty)$。证明，当 $h\to 0$ 时，CFL 条件要求 $\tau/h\to 0$，才能保证收敛。
``````

``````{exercise}
:label: problem-upwind-inflow
✍ 假设你要在 $x\in[-1,1]$ 上求解 $u_t = u u_x$。

**(a)** 若 $u(x,0) = -2+\sin(\pi x)$，计算区域的哪一端是流入边界？

**(b)** 若 $u(x,0) = 1 + e^{-16x^2}$，(a) 问的答案会改变吗？
``````
