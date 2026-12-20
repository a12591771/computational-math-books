---
numbering:
  enumerator: 12.1.%s
---
(section-advection-traffic)=

# 交通流

你是否曾在高速公路上开车，突然遇到交通堵塞？也许你不得不比自己愿意承认的更用力地踩下刹车，经历了一段车挨车、缓慢前行的路程；而从拥堵中驶出时，过程又比驶入拥堵时平缓得多。这种现象背后的数学原理已经相当清楚。

考虑一条沿 $x$ 方向延伸的一维道路。我们用连续密度函数 $\rho(x)$ 表示车辆分布。车辆流量，也称车辆[通量](wiki:Flux)，表示单位时间内通过道路上某个固定点的汽车数量，记为 $q$。我们假设通量取决于车辆的局部密度。合理的假设是：当 $\rho=0$（没有车辆）时，通量为零；当 $\rho=\rho_m$ 时，通量达到最大值 $q_m$；当密度趋近于临界密度 $\rho_c$ 时，通量再次趋近于零。以下模型满足这些条件：

```{math}
:label: trafficQ
Q_0(\rho) = \frac{4 q_m \rho_m \rho (\rho-\rho_c) (\rho_m-\rho_c)}{[\rho (\rho_c-2 \rho_m)+\rho_c \rho_m]^2}.
```

观测结果（{cite}`whithamLinearNonlinear1974`，第 3 章）表明，对于三车道高速公路，取 $\rho_c = 1080$ 辆/千米、$\rho_m=380$ 辆/千米、$q_m=4500$ 辆/小时是合适的。此外，我们还要考虑到，驾驶员察觉到密度变化时，会预先减速或加速，因此使用

$$
q=Q_0(\rho)-\epsilon \rho_x
$$

其中 $\epsilon > 0$ 很小。

## 守恒律

```{index} ! conservation law
```

*守恒律*在科学与工程中占有重要地位。守恒律通常表述物质、能量、动量或其他有意义的量不能凭空产生或消失。在一维情形下，守恒律写成

```{math}
:label: conservation
u_t + q_x = 0,
```

其中，$u$ 表示某种守恒量的密度，例如质量；$q$ 表示 $u$ 的通量（流率）。通常，通量是 $u$ 的函数，即 $q=Q(u)$。根据链式法则，

```{math}
:label: conservation-velocity
u_t + Q'(u) u_x = 0.
```

对于交通流的特定通量函数 $Q_0(\rho)$，我们得到演化型偏微分方程

```{math}
:label: trafficpde
  \rho_t + Q_0'(\rho) \rho_x = \epsilon \rho_{xx}.
```

注意，$Q_0'$ 的量纲是（辆/时间）除以（辆/长度），即长度/时间。我们知道，第一项和最后一项体现的是扩散，而中间项的作用则不同。Black–Scholes 方程中也出现了类似的项。

## 平流方程

我们暂且考虑一个更简单、更基本的偏微分方程。

```{index} ! advection equation, ! hyperbolic PDE
```

::::{prf:definition} 平流方程
:label: definition-advectionequation
一维**平流方程**为

```{math}
:label: advectpde
  u_t + c u_x = 0,
```

其中 $c$ 为常数。
::::

平流方程是**双曲型偏微分方程**的典型代表，它与抛物型偏微分方程属于不同的类别。

求出 {eq}`advectpde` 的一个解出奇地容易。令 $u(x, t)=\psi(x-c t)$，其中 $\psi$ 是任意一个可微函数。根据链式法则，

$$
u_t + cu_x = \psi'(x-c t)\cdot(-c)  + c [\psi'(x-c t)] = 0,
$$

于是该偏微分方程成立。此外，$u(x,0) = \psi(x)$，因此 $u$ 的初值决定了 $\psi$。由此得到以下结论。

::::{prf:theorem} 平流方程
如果 $u_0(x)$ 是连续可微函数，那么满足 $u(x,0)=u_0(x)$ 的平流方程 {eq}`advectpde` 的解为

```{math}
:label: eq-advectsol
u(x,t) = u_0(x-c t),
```

前提是不施加边界条件。
::::

@eq-advectsol 的形式表明，只要沿着满足 $x-c t$ 为常数的路径，也就是 $x=a + c t$（其中 $a$ 为常数），$u$ 就保持不变。因此，若 $c>0$，$u$ 的任一固定值都以 $|c|$ 的速度向右移动；若 $c<0$，则以 $|c|$ 的速度向左移动。  

::::{prf:observation}
平流方程的解以恒定速度传播，并保持形状不变。
::::

```{note}
请记住，$c$ 表示速度而非速率：若 $c>0$，解向右传播；若 $c<0$，解向左传播。
```

我们可以像[第 11 章](../diffusion/overview)那样，用线法求解 {eq}`advectpde`。我们需要满足周期端点条件的二阶精度一阶导数矩阵，

```{math}
:label: trafficdiffmat
  \mathbf{D}_x =
 \frac{1}{2h}
    \begin{bmatrix}
      0 & 1 & & & -1 \\
      -1 & 0 & 1 & & \\
      & \ddots & \ddots & \ddots & \\
      & & -1 & 0 & 1 \\
      1 & & & -1 & 0
    \end{bmatrix}.
```

该矩阵由 {numref}`函数 {number} <function-diffper>` 返回。

``````{prf:example} 平流方程
:label: demo-traffic-advection

我们用线法求解区间 $[-4,4]$ 上的平流方程，并采用周期端点条件。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-traffic-advection-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-traffic-advection-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-traffic-advection-python
:::
````

`````

``````

仔细查看 @demo-traffic-advection，会发现我们使用了时间积分器 `RK4`，这是一种非刚性方法。正如本章后面将看到的，纯平流方程本身并不刚性。

## 交通流的解

```{index} advection-diffusion equation
```

回到交通流偏微分方程 {eq}`trafficpde`，我们可以把这个守恒律理解为以速度 $Q_0'(\rho)$ 进行的平流。速度对解的依赖方式不同于线性偏微分方程 {eq}`advectpde`，这正是交通拥堵呈现奇特行为的关键。具体来说，密度高时速度低，密度低时速度高。{eq}`trafficpde` 右端的项提供了一些扩散，而参数 $\epsilon$ 决定了这两种效应之间的平衡：当 $\epsilon$ 较小时，平流效应占主导。

与标准平流方程相比，{eq}`trafficpde` 的精确解要难得多，但线法仍然有效。

::::{prf:example} 交通流模型
:label: demo-traffic-solve

我们采用周期边界条件求解交通流问题。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-traffic-solve-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-traffic-solve-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-traffic-solve-python
:::
````
`````

::::

```{index} shock wave
```

@demo-traffic-solve 的第二幅图展示的现象称为*激波*。其背后的数学原理与超音速飞机机翼产生的激波（表现为音爆），或海洋在某些条件下形成的涌浪，并没有太大区别。没有扩散时（$\epsilon=0$），激波会变成解中的跳跃间断，从而导致有限差分方法和原偏微分方程都失效，必须采用其他方法。对于许多应用，加入少量扩散既合适又简单。不过，我们先来尝试理解线性问题中的纯平流。

## 习题

``````{exercise}
:label: problem-traffic-backward
✍ 类比 {eq}`trafficpde` 和 {eq}`advectpde`，利用 {eq}`trafficQ` 验证：当 $\rho_m<\rho<\rho_c$ 时，恒定的交通密度会向后（从右向左）移动，这与 @demo-traffic-solve 中观察到的现象一致。（注意，示例代码中给出了 $Q_0$ 的导数。）
``````

``````{练习}
:label: problem-traffic-shockspeed

⌨ **(a)** 尽可能采用较大的离散规模和较小的耗散参数 $\epsilon$，通过实验估计 @demo-traffic-solve 中激波在 $t=0.11$ 到 $t=0.15$ 之间的速度。（提示：可以用 `argmax` 找出某一时刻解向量的峰值位置。）

**(b)** 理论预言，激波的速度等于 $Q_0'$ 在激波顶部和底部的 $\rho$ 值处的平均值。请计算这个平均值，并与 (a) 部分的结果比较。
``````

```{index} Burgers equation
```

``````{练习}
:label: problem-traffic-burgers

⌨ 同时包含扩散和非线性对流的最简单模型是*黏性 Burgers 方程*，$u_t+u u_x=\epsilon u_{xx}$。设区间 $-4\le x < 4$ 上满足周期边界条件，取 $\epsilon=0.04$，并设 $u(x,0)=e^{-2x^2}$。取 $m=200$，对该问题进行数值求解，并在同一张图上绘出 $t=0,0.5,1,\ldots,3$ 时的解。（你应该会看到，随着波峰向右移动，它逐渐衰减，但也变得越来越陡。）
``````

```{index} Kuramoto–Sivashinsky equation
```

``````{exercise}
:label: problem-traffic-ks

⌨ *Kuramoto–Sivashinsky 方程* $u_t+u u_x=-u_{xx}-\epsilon u_{xxxx}$ 的解呈现出被认为是混沌的行为。设满足周期边界条件，$\epsilon=0.05$，初始条件为 $u(x,0)=1+e^{-2x^2}$。使用直线法，在 $-4\le x \le 4$、$0\le t \le 20$ 上取 $m=200$，对该问题进行数值求解。（应将四阶导数离散为连续应用两次二阶导数。）请制作解的动画（优先），或绘制解关于 $x$ 和 $t$ 的曲面图。 
``````

``````{exercise}
:label: problem-traffic-period

⌨ （改编自 {cite}`trefethenSpectralMethods2000`。）考虑问题 $u_t + c(x) u_x =0$，其中 $0 \le x \le 2\pi$，满足周期边界条件，且变速函数 $c(x) = 0.2 + \sin^2(x-1)$。该问题的解关于时间以 $T$ 为周期，其中 $T\approx 13$。

**(a)** 由 $\frac{dx}{dt}=c(x)$ 将积分 $T
= \int_0^T \,dt$ 化为关于 $x$ 的积分，再应用数值积分，精确计算 $T$ 至 10 位有效数字。

**(b)** 取 $u(x,0) =e^{\sin x}$，并使用 (a) 中求得的 $T$，对 $0\le t \le T$ 上的偏微分方程进行数值求解。请制作解的动画，或绘制解关于 $x$ 和 $t$ 的曲面图。

**(c)** 调整时间和空间上的精度，直至验证 $\|u(x,T)-u(x,0)\|_\infty < 0.03$。

``````
