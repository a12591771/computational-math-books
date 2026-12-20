---
numbering:
  enumerator: 11.5.%s
---
(section-diffusion-boundaries)=

# 边界

```{index} method of lines
```

到目前为止，我们讨论的直线法都用于具有周期端点条件的问题；这类问题就像根本没有边界一样。如何将边界条件纳入这种方法？

设给定一个如下形式的非线性偏微分方程：

```{math}
:label: parabolicPDE
  u_t = \phi(t,x,u,u_x,u_{xx}), \quad  a \le x \le b.
```

这类偏微分方程并非全都是抛物型的（本质上包含扩散项），但我们假设这里的方程是抛物型的。此外，假设解满足以下边界条件：

```{math}
:label: parabolicBC
\begin{split}
  g_1\left( u(a,t), \frac{\partial u}{\partial x}(a,t) \right) &= 0, \\
  g_2\left( u(b,t), \frac{\partial u}{\partial x}(b,t) \right) &= 0. \\ 
\end{split}
```

这些条件包括狄利克雷条件、诺伊曼条件和罗宾条件，它们是 {eq}`parabolicBC` 的线性情形。

## 消去边界变量

```{index} boundary conditions; numerical implementation of
```

照例，我们用半离散向量 $\mathbf{u}(t)$ 替换 $u(x,t)$，其中 $u_i(t)\approx \hat{u}(x_i,t)$，$i=0,\ldots,m$。要求区间端点包含在离散网格中，也就是说，$x_0=a$ 且 $x_m=b$。这样，半离散未知量 $\mathbf{u}(t)$ 就分为内部节点和边界节点两部分：

```{math}
:label: mol-divide
  \mathbf{u} =
  \begin{bmatrix}
    u_0 \\ \mathbf{v} \\ u_m
  \end{bmatrix},
```

其中 $\mathbf{v}$ 表示区间内部的解值。我们的基本思路是：让内部未知量 $\mathbf{v}$ 满足偏微分方程的离散形式，同时选取端点处的值使其满足边界条件。因此，我们将只针对内部未知量建立一个初值问题：

```{math}
:label: mol-interior
  \frac{d \mathbf{v}}{d t} = \mathbf{f}(t,\mathbf{v}).
```

边界条件只用于定义 $\mathbf{f}$。与 {numref}`section-bvp-nonlinear` 中一样，定义

$$
\mathbf{u}' = \mathbf{D}_x \mathbf{u}.
$$

于是，方程 {eq}`parabolicBC` 可写成

```{index} rootfinding problem
```

```{math}
:label: mol-bcsystem
\begin{split}
  g_1( u_0, u'_0 ) &= 0, \\
  g_2( u_m, u'_m ) &= 0.
\end{split}
```

给定内部节点上的 $\mathbf{v}$ 后，可以把方程 {eq}`mol-bcsystem` 看作关于两个未知边界值 $u_0$ 和 $u_m$ 的方程组。对于狄利克雷条件、诺伊曼条件和罗宾条件，这个方程组是线性的。

::::{prf:example}
:label: example-boundaries-bs1
回顾 Black–Scholes 偏微分方程 {eq}`bspdefor-t`，
  
$$
u_t = \frac{1}{2} \sigma^2 x^2 u_{xx} + rx u_x - ru,
$$

满足 $u(0)=0$ 和 $u_x(S_\text{max})=1$。由此可得 $u_0=0$，并且

$$
\frac{ \tfrac{1}{2} u_{m-2} -2u_{m-1} + \tfrac{3}{2} u_{m}}{h} = 1.
$$

因此

$$
\begin{bmatrix}
    1 & 0 \\ 0 & \frac{3}{2}
\end{bmatrix}  \begin{bmatrix}
  u_0 \\ u_m
\end{bmatrix} =
\begin{bmatrix}
  0 \\ h
\end{bmatrix} -
\begin{bmatrix}
  0 & \cdots & 0 & 0 \\
  0 & \cdots & -\frac{1}{2} & 2
\end{bmatrix}
\mathbf{v}.
$$
::::

::::{prf:example}
:label: example-boundaries-bs2
回到{numref}`例 {number} <example-boundaries-bs1>`，假设我们在{eq}`mol-bcsystem`中用全局切比雪夫微分矩阵作为 $\mathbf{D}_x$。那么 $u_0=0$，并且

$$
D_{m0} u_0 + D_{m1}u_1 + \cdots + D_{mm}u_m = 1.
$$

因此

$$
  \begin{bmatrix}
    1 & 0 \\ D_{m0} & D_{mm}
  \end{bmatrix}  \begin{bmatrix}
  u_0 \\ u_m
\end{bmatrix} =
\begin{bmatrix}
  0 \\ 1
\end{bmatrix} -
\begin{bmatrix}
  0 & \cdots & 0 & 0 \\
  D_{m1} & \cdots & D_{m,m-2}& D_{m,m-1}
\end{bmatrix}
\mathbf{v}.
$$
::::

## 实现

现在，计算{eq}`mol-interior`中的 $\mathbf{f}$ 可按以下步骤进行。

::::{prf:algorithm} 抛物型偏微分方程的时间导数
:label: algorithm-boundaries-timeder
给定 $t$ 和 $\mathbf{v}$ 的值，

1. 用{eq}`mol-bcsystem`求解 $u_0$ 和 $u_m$。
2. 根据{eq}`mol-divide`组装完整向量 $\mathbf{u}$。
3. 用空间半离散化计算所有节点处的 $\phi$。
4. 去掉边界节点，得到{eq}`mol-interior`中 $\mathbf{f}(t,\mathbf{v})$ 的值。
::::

{eq}`parabolicPDE`--{eq}`parabolicBC`的整条线法实现见{numref}`函数 {number} <function-parabolic>`。该实现调用{numref}`函数 {number} <function-diffcheb>`（`diffcheb`）来建立切比雪夫离散化。嵌套函数 `extend` 调用{numref}`函数 {number} <function-levenberg>`（`levenberg`）求解{eq}`mol-bcsystem`中的潜在非线性方程组，从而完成{numref}`算法 {number} <algorithm-boundaries-timeder>`的第 1--2 步。接着，它建立并求解一个初值问题；`ode!` 函数中包含了该算法的第 3--4 步。最后，函数返回节点向量 `x`，以及一个关于 `t` 的函数；后者将 `extend` 应用于 $\mathbf{v}(t)$，以计算 $\mathbf{u}(t)$。

``````{prf:algorithm} 抛物型方程
:label: function-parabolic

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-parabolic-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-parabolic-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-parabolic-python
:::
````
`````
``````

```{index} Dirichlet boundary conditions
```

在许多具体问题中，`extend` 做的工作往往超过实际所需。例如，狄利克雷边界条件直接给出 $u_0$ 和 $u_m$，因此无需求解非线性方程组。@problem-boundaries-dirichlet 要求你修改代码，利用这一特殊情形。在 {numref}`函数 {number} <function-parabolic>` 中求解更一般的问题，代价是这些特殊情形下的部分运行速度。[^multidisp]

[^multidisp]: Julia 的一项重要高级特性是*多重分派*（multiple dispatch），它允许针对不同的输入参数序列和类型，为同一个函数定义多个版本。因此，除了原来的 {numref}`函数 {number} <function-parabolic>`，我们还可以定义一个修改版，在狄利克雷情形下令 `g₁` 和 `g₂` 为数值类型。程序会根据调用者提供边界条件的方式，选择（分派到）正确的版本；这样在适用时可以提高速度，同时保留通用版本作为后备。

::::{prf:example} 狄利克雷边界条件下的热方程
:label: demo-boundaries-heat

我们来求解区间 $[-1,1]$ 上的热方程 $u_t=u_{xx}$，并满足狄利克雷边界条件 $u(-1,t)=0$、$u(1,t)=2$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-boundaries-heat-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-boundaries-heat-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-boundaries-heat-python
:::
````
`````

::::

::::{prf:example} 带非线性源项的热方程
:label: demo-boundaries-bratu

我们求解带有非线性源项的热方程，

$$
u_t = u^2 + u_{xx}.
$$

对这个偏微分方程的一种解释是：它描述了一种放热化学反应，反应速率会随温度升高而增大。我们在 $x \in [0,1]$ 上求解，并施加两种不同类型的齐次条件。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-boundaries-bratu-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-boundaries-bratu-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-boundaries-bratu-python
:::
````
`````

::::

最后，我们回到 {numref}`section-diffusion-blackscholes` 中的 Black–Scholes 方程例子。

::::{prf:example} 带混合边界条件的 Black–Scholes 方程
:label: demo-boundaries-bs

我们求解 Black–Scholes 偏微分方程 @bspde，初始条件为 $u(x,0) = \max\{0,x-K\}$，边界条件为 $u(0,t)=0$ 和 $u_x(S_\text{max},t)=1$。取 $S_\text{max}=8$、$r=0.08$、$\sigma=0.06$ 和 $K=3$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-boundaries-bs-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-boundaries-bs-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-boundaries-bs-python
:::
````
`````

::::

## 习题

``````{exercise}
:label: problem-boundaries-small
✍ 假设用 $m=3$ 的二阶有限差分离散化定义在 $x \in [0,2]$ 上的热方程，边界条件为 $u_x(0,t)=0$ 和 $u_x(2,t)=1$。若在某个时刻 $t$，$u_1=1$ 且 $u_2=2$，请列出并求解方程组 {eq}`mol-bcsystem`，求出 $u_0$ 和 $u_m$。
``````

``````{exercise}
:label: problem-boundaries-middle
⌨ 使用 {numref}`函数 {number} <function-parabolic>` 求解 $0\le x \le 5$ 上的热方程，初始条件为 $u(x,0)=x(5-x)$，边界条件为 $u(0,t)=0$ 和 $u(5,t)-u_x(5,t)=5$。逐步增大 $m$，直到你确信 $u(2.5,1)$ 四舍五入到百分位（即小数点后两位）时的结果正确，并输出该值。绘出 $t=1$ 时的解。
``````

``````{exercise}
:label: problem-boundaries-bratu
考虑 @demo-boundaries-bratu，其中扩散与非线性源项相结合。

**(a)** ✍ 假设忽略扩散。用分离变量法（或计算机代数）求解初值问题 $u_t=u^2$，$u(0) = A>0$。当 $t$ 从下方趋近于 $1/A$ 时，会发生什么？

**(b)** ⌨ 尝试在演示中将解延拓到 $t=0.5$（初值问题求解器可能会发出警告）。绘制 $t=0.15$、$t=0.2$ 和 $t=0.25$ 时的解。

**(c)** ⌨ 设初始条件为 $u(x,0) = C x^4(1-x)^2$；演示和上面的 (b) 使用 $C=400$。将临界值 $C_0$ 精确到最接近的 10，满足当 $C < C_0$ 时解渐近趋于零，而当 $C > C_0$ 时解趋于无穷大。（用 $t=5$ 时的解确定临界值。）
``````

```{index} Allen–Cahn equation
```

``````{exercise}
:label: problem-boundaries-allencahn

⌨ [艾伦–卡恩方程](wiki:Allen–Cahn_equation) 用于模拟倾向于处于两种稳定状态之一的系统。控制方程为

```{math}
u_t = u(1-u^2) + \epsilon u_{xx}.
```

在本题中，设 $\epsilon=10^{-3}$，$-1\le x \le 1$，边界条件为 $u(\pm 1,t) = -1$，初始条件为

```{math}
u(x,0) = -1 + \beta (1-x^2) e^{-20x^2},
```

其中 $\beta$ 是一个参数。使用 {numref}`函数 {number} <function-parabolic>`，取 $m=199$。

**(a)** 取 $\beta=1.1$，求解至 $t=8$，并绘制 6 个等间隔时刻的解。（你应该能看到解逐渐衰减到常数值 $-1$。）

**(b)** 再取 $\beta = 1.6$ 求解。（这一次，凸起部分会增长到几乎达到 $u=1$，并保持在那里。）
``````

```{index} Fisher equation
```

``````{exercise}
:label: problem-boundaries-fisher
⌨ [Fisher 方程](wiki:KPP-Fisher_equation)为 $u_t=u_{xx} + u - u^2$。设 $0\le x \le 6$，边界条件为 $u_x(0,t)=u(6,t)=0$。

**(a)** 对于初始条件 $u(x,0) = \frac{1}{2}[1+\cos(\pi x/2)]$，使用 {numref}`函数 {number} <function-parabolic>`，取 $m=80$，求解 Fisher 方程，并绘制 $t=0,0.5,\ldots,3$ 时的解。$u(0,3)$ 是多少？

**(b)** 重复 (a)，但不断增大终止时间，直到解看起来达到稳态（即不再随时间变化）。求出 $t \to \infty$ 时 $u(0,t)$ 的精确值。

**(c)** 若在稳态下令 Fisher 方程中的 $u_t=0$，就得到关于 $u(x)$ 的两点边值问题（TPBVP）。使用 {numref}`函数 {number} <function-bvp>`，取 $m=300$ 求解此边值问题，并确认 $x=0$ 处的函数值与 (b) 的结果至少有四位数字一致。
``````

``````{exercise}
:label: problem-boundaries-dirichlet
⌨ 针对 Dirichlet 边界条件这一特殊情形修改 {numref}`函数 {number} <function-parabolic>`；此时 {eq}`parabolicBC` 简化为

$$
u(a,t) = \alpha,\; u(b,t)=\beta.
$$

你的函数应将数值 $\alpha$ 和 $\beta$ 作为输入参数，以取代 $g_1$ 和 $g_2$。用 @demo-boundaries-heat 中的问题测试你的函数。
``````

``````{exercise}
:label: problem-boundaries-neumann
⌨ 针对齐次 Neumann 边界条件这一特殊情形修改 {numref}`函数 {number} <function-parabolic>`。此时不再需要输入参数 $g_1$ 和 $g_2$。你的实现应在嵌套函数 `extend` 中求解一个 $2\times 2$ 线性方程组，以确定边界处的函数值。用区间 $x \in [0,4]$、$t\in [0,1]$ 上的热方程测试你的函数，初始条件为 $u(x,0)=x^2(4-x)^4.$ 
``````
