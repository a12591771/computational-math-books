---
numbering:
  enumerator: 11.4.%s
---
(section-diffusion-stiffness)=

# 刚性

在 {numref}`section-diffusion-absstab` 中，我们根据稳定域和矩阵的特征值 $\lambda_j$，分析了半离散热方程 $\mathbf{u}'=\mathbf{D}_{xx}\mathbf{u}$ 的时间步长限制。所有特征值都是负实数，其中离原点最远的特征值约为 $-4/h^2$，它决定了具体的时间步长限制。对于显式方法，或者稳定域与负实轴的交集有界的方法，结论是 $\tau=O(h^2)$。

对于 Euler 法和后向 Euler 法，稳定性并非导致时间步长受到严格限制的唯一因素。这两种方法都是一阶精度，截断误差为 $O(\tau)$。我们选用的空间离散是二阶精度，因此，为了保证精度，我们也应取 $\tau=O(h^2)$；稳定性同样要求这样选取。

对于二阶精度的初值问题（IVP）求解方法，情况则有所不同。当时间和空间都采用二阶精度离散时，总截断误差为 $O(h^2+\tau^2)$，因此，仅从精度考虑，取 $\tau=O(h)$ 是合理的。相比之下，稳定性要求 $\tau=O(h^2)$，严格得多。

```{index} ! stiff differential equation
```

如果时间步长由稳定性而非精度决定，这类问题就称为**刚性问题**。刚性并非非此即彼，而是有程度之分。非线性问题可能具有刚性，与扩散无关的问题也可能具有刚性。除非刚性很轻微，否则采用隐式时间步进方法最为合适。

## 线性化

为什么绝对稳定性模型方程 $y'=\lambda y$ 具有如此广泛的适用性？通过对角化，我们很容易将它推广到常系数矩阵方程 $\mathbf{u}'=\mathbf{A} \mathbf{u}$。不过，这仍然只是问题类型中相当有限的一类。

考虑一般的向量非线性系统

```{math}
:label: stiffsystem
\mathbf{u}'=\mathbf{f}(t,\mathbf{u}).
```

要将这一讨论与绝对稳定性联系起来，关键在于考察精确解的*扰动*，而不是精确解本身。实际数值解中总会出现这类扰动，例如舍入误差造成的扰动。如果假设扰动很小，就可以用线性近似来描述它们的演化。若根据这种近似得出结论：扰动可能无限增长，那么我们就必须认真质疑数值解是否有用。

下面把讨论说得更精确一些。假设 $\hat{\mathbf{u}}(t)$ 是我们希望跟踪的精确解，而某个扰动使解曲线偏移到邻近的曲线 $\hat{\mathbf{u}}(t) + \mathbf{v}(t)$。将这个解代入控制方程，并利用多元泰勒级数，得到

```{math}
\begin{split}
[\hat{\mathbf{u}}(t) + \mathbf{v}(t)]' &= \mathbf{f}\bigl(t,\hat{\mathbf{u}}(t) + \mathbf{v}(t)\bigr), \\
\hat{\mathbf{u}}'(t) + \mathbf{v}'(t) &= \mathbf{f}\left(t, \hat{\mathbf{u}}(t)\right) + \mathbf{J}(t) \mathbf{v}(t) + O\bigl( \|\mathbf{v}(t)\|^2 \bigr).
\end{split}
```

```{index} Jacobian matrix
```

我们引入雅可比矩阵 $\mathbf{J}$，其元素为

```{math}
:label: ODEjacobian
J_{ij} = \frac{\partial f_i}{\partial u_j}(t,\hat{\mathbf{u}}(t)).
```

略去高阶项（至少在初始阶段，这些项可以忽略），便可得到一个描述扰动演化的线性常微分方程。

```{index} ! linearization of an ODE
```

::::{prf:definition} 常微分方程的线性化
:label: definition-odelinearization
在精确解 $\hat{\mathbf{u}}(t)$ 处，对系统 {eq}`stiffsystem` 作**线性化**，得到

```{math}
:label: ODElinearization
\mathbf{v}'(t) = \mathbf{J}(t) \mathbf{v}(t),
```

其中，$\mathbf{v}(t)$ 是精确解的扰动，$\mathbf{J}$ 是雅可比矩阵 {eq}`ODEjacobian`。
::::

```{index} Oregonator
```

::::{prf:example}
:label: example-stiffness-oregon
**俄勒冈振荡器**是一个著名的化学振荡器模型，其常微分方程组为
  
```{math}
:label: oregonator
\begin{split}
u_1'  & = s[u_2(1-u_1) + u_1(1-q u_1)], \\
u_2'  & = s^{-1}(u_3-u_2-u_1u_2),      \\
u_3'  & = w(u_1-u_3),
\end{split}
```

其中，$s$、$q$ 和 $w$ 是常数。在精确解（尽管我们并不知道这个解）$\hat{\mathbf{u}}(t)$ 附近作线性化，得到雅可比矩阵

```{math}
:label: oregonator-jac
\mathbf{J} (t) =
\begin{bmatrix}
  s(1 -\hat{u}_2 - 2q\hat{u}_1) & s(1-\hat{u}_1)  & 0             \\
  -\hat{u}_2/s          & -(1+\hat{u}_1)/s & 1/s           \\
  w                  & 0             & -w
\end{bmatrix}.
```

::::

## 冻结时间

虽然 {eq}`ODElinearization` 是线性的，但其中的雅可比矩阵依赖于时间，这给分析带来了困难。如果在时刻 $t=t_\star$ 引入扰动，我们就在该时刻冻结雅可比矩阵，并考虑

```{math}
\mathbf{v}'=\mathbf{A}\mathbf{v}, \quad \mathbf{A}=\mathbf{J}(t_\star).
```

这个方程属于我们在 {numref}`section-diffusion-absstab` 中讨论初值问题求解器绝对稳定性时用过的类型。这提示我们可以作出如下判断。

:::{prf:observation} 绝对稳定性的经验法则
将精确解附近线性化所得雅可比矩阵的特征值乘以时间步长 $\tau$ 后，必须落在初值问题求解器的稳定域内。
:::

这里我们没有给出定理，因为推导过程中作了若干近似和假设，而要定量刻画这些近似和假设并非易事。不过，如果违反这条经验法则，我们就应当预期精确解受到的扰动会随时间显著增长，最终使数值解失去用处。注意，舍入误差会不断引入扰动，因此这条经验法则适用于数值解的整个演化轨迹。

::::{prf:example} Oregonator 方程的求解
:label: demo-stiffness-oregon

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stiffness-oregon-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stiffness-oregon-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stiffness-oregon-python
:::
````
`````

::::

## 多重时间尺度

方程 $y' = \lambda y$、初值条件 $y(0)=1$ 的解为 $\exp(\lambda t)$。若 $\lambda$ 为实数，那么当 $t=1/|\lambda|$ 时，解会增长或衰减一个 $e$ 倍。若 $\lambda = i\omega$ 为纯虚数，那么解中包含频率为 $\omega$ 的正弦和余弦函数。复数 $\lambda$ 则兼有这两种效应。

::::{prf:observation}
我们可以把 $|\lambda|^{-1}$ 看作由特征值 $\lambda$ 所决定的动力学特征时间尺度；它的单位是时间。
::::

因此，雅可比矩阵的特征值若相差多个数量级，就意味着存在多个时间尺度，初值问题求解器必须应对这些时间尺度。假设 $|\lambda_1|\gg |\lambda_2|$。任何显式积分器的稳定域都有界，因此会施加一个与 $|\lambda_1|^{-1}$ 成比例的时间步长限制。任何良好的自适应积分器都会自然遵守这一限制，以控制误差。但是，为了观察解的“慢”变化部分，模拟必须持续约 $|\lambda_2|^{-1}$ 的时间，而这个时间要长得多。

例如，在 @demo-stiffness-oregon 中，可以看到快速变化与缓慢演化并存。

::::{prf:example} Oregonator 的刚性求解器
:label: demo-stiffness-explicit

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stiffness-explicit-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stiffness-explicit-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stiffness-explicit-python
:::
````
`````

::::

## A-稳定性

一般来说，稳定区域越大，稳定性对时间步长的限制就越宽松。具体到热方程的半离散化，我们观察到，雅可比矩阵的特征值沿负实轴延伸至距离为 $O(h^{-2})$ 处。因此，任何在负实轴方向上有界的稳定区域都会要求 $\tau=O(h^2)$；不同的只是比例常数。

因此，对于刚性问题，尤其是扩散问题，我们希望稳定区域至少在负实轴方向上无界。

```{index} ! A-stability and A(α)-stability
```

::::{prf:definition} A($\alpha$)-稳定性与 A-稳定性
:label: definition-Astability
若一个稳定区域包含以负实轴为中心、两侧夹角均为 $\alpha$ 的扇形，则称该稳定区域为 **A($\alpha$)-稳定**。若某时间步进方法的稳定区域包含整个左半平面，则称该方法为 **A-稳定**。
::::

对于热方程，任意 $\alpha>0$ 的 A($\alpha$)-稳定性都足以保证无条件稳定。

A-稳定方法的稳定区域包含所有实部非正的特征值。换句话说，所有本应随时间保持有界的扰动，实际上也都会保持有界。使用 A-稳定方法时，时间步长只需根据精度要求来选取。

```{index} trapezoid formula; for an IVP
```

参见 {numref}`figure-stabreg_ab_am` 和 {numref}`figure-stabreg_bd_rk`。我们遇到过的 A-稳定方法只有后向欧拉公式（AM1）和梯形公式（AM2）。事实上，要找到精度更高的 A-稳定方法并不容易。

```{index} Dahlquist theorems
```

::::{prf:theorem} Dahlquist 第二稳定性障碍
A-稳定的线性多步法必须是隐式方法，且其精度阶不超过 2。
::::

因此，在 A-稳定线性多步法这一类方法中，梯形公式的精度已经达到了我们所能期望的最高水平。Runge–Kutta 方法的情况略有不同，但也好不了多少；这里不展开细节。

## 习题

``````{exercise}
:label: problem-stiffness-oscillator

✍ 将机械振子方程 $x''+cx'+kx=0$ 写成一阶线性系统 $\mathbf{u}'=\mathbf{A}\mathbf{u}$。证明，当 $c=k+1$ 时，$k\to\infty$ 会使该系统变得刚性。
``````

``````{exercise}
:label: problem-stiffness-scalar
本题讨论初值问题 $u'=\cos(t) - 200(u-\sin(t))$，$u(0)=0$。

**(a)** ✍ 证明 $u(t) = \sin(t)$ 是精确解，并求该解附近的线性化。

**(b)** ✍ 求雅可比矩阵的唯一特征值。解中还涉及哪个时间尺度？

**(c)** ⌨ 使用 {numref}`函数 {number} <function-ab4>`（`ab4`），对 $t\in[0,\pi/2]$ 上的初值问题进行求解，取步数 $n=800,850,900,\ldots,1200$。将数值解与精确解比较，证明该方法要么没有一位有效数字，要么至少有 11 位有效数字。
``````

``````{exercise}
:label: problem-stiffness-pendulums

在 @example-systems-coupledpendula 中，我们推导了下面这个描述两个摆锤悬挂在一根杆上的系统：

\begin{align*}
u_1' &= u_3, \\
u_2' &= u_4, \\
u_3' &= -\gamma u_3 - \frac{g}{L}\sin u_1 + k(u_2-u_1), \\
u_4' &= -\gamma u_4 - \frac{g}{L}\sin u_2 + k(u_1-u_2).
\end{align*}

**(a)** ✍ 使用近似式 $\sin(x) \approx x$ 将问题写成线性系统。

**(b)** ⌨ 对 $\gamma=0.1$、$g/L=1$ 和 $k=10^d$（$d=0,1,\ldots,5$），计算该线性系统的特征值。最大与最小特征值（按模计算）之比随 $k$ 增长的速度有多快？
``````

``````{exercise}
:label: problem-stiffness-combustion
方程 $u'=u^2-u^3$ 是一个简单模型，用来描述微重力环境下火焰球的燃烧。（本题改编自 {cite}`molerNumericalComputing2010` 的第 7.9 节。）“点燃”之后，精确解会迅速趋近于 1。

**(a)** ⌨ 对初始条件 $u(0) =0.001$，在 $0\le t \le 2000$ 上使用 {numref}`Function {number} <function-rk4>`，取 $n=2000$ 步求解该问题，并绘制解的图像。

**(b)** ✍ 求该系统的 $1\times 1$ 雅可比矩阵，并结合 {numref}`figure-stabreg_bd_rk`，推导当 $u=1$ 时 RK4 步长的上界。

**(c)** ⌨ 对 $n=200,300,\ldots,1000$ 重复 (a)，并列表给出终止时刻的误差，假设精确解为 1。结果与 (b) 有何关系？ 

``````

```{index} van der Pol equation
```

``````{exercise}
:label: problem-stiffness-vanderpol
[范德波尔方程](wiki:Van_der_Pol_oscillator)是一种研究广泛的非线性振子，其形式为

```{math}
:label: vanderpol
y'' - \mu(1-y^2)y' + y = 0,
```

其中 $\mu\ge 1$ 为常数。

**(a)** ✍ 将该方程写成一阶系统，并求其雅可比矩阵。

**(b)** ✍ 当 $y=\pm 2$ 且 $y'=0$ 时，求雅可比矩阵的特征值。

**(c)** ⌨ 对 $\mu=500$、$y(0) = y'(0) = 1$，在 $0\le t \le 2000$ 上求解问题 `solve`。绘制 $y(t)$ 随 $t$ 变化的图像。

**(d)** ⌨ 将 $M(t)$ 定义为：使用时刻 $t$ 的计算解得到的雅可比矩阵特征值中，实部最小（即最负）的值。对每个 $t=0,2,4,6,\ldots,2000$ 计算 $M$，并绘制 $M(t)$ 的图像。说明该图与 (b) 和 (c) 有何关系。
``````
