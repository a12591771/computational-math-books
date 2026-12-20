---
numbering:
  enumerator: 11.2.%s
---
(section-diffusion-methodlines)=

# 线法

在 {numref}`section-diffusion-blackscholes` 中，我们的策略是用有限差分离散时间和空间导数，然后重新整理方程，以便逐步向前推进时间。这个方法在一定程度上有效，但正如 @demo-blackscholes-unstable 所示，它并非总能奏效。我们将在下一节开始探究其中的原因。

```{index} ! boundary conditions; periodic
```

不过，我们首先要看看一种更广义的离散化方法。为了引入相关思想，我们以较简单的热方程 $u_t = u_{xx}$ 为例。边界条件总会让问题变得复杂，因此我们先从最接近没有边界的情形入手：**周期端点条件**。具体来说，我们将在 $0\le x < 1$ 上求解偏微分方程，并要求任意时刻都满足

$$
u(x+1,t)=u(x,t) \quad \text{for all $x$}.
$$

这与单纯要求 $u(1,t)=u(0,t)$ 略有不同，如 {numref}`figure-periodicfun` 所示。

:::{figure} figures/periodicfun.svg
:label: figure-periodicfun
:alt: 周期函数示意图
:align: center

左图：一个函数在区间两端的取值相同，并不意味着它能延拓为光滑的周期函数。右图：对于真正的周期函数，一个周期两端的函数值及其所有阶导数都相同。
:::

(section-methodlines-semidiscretization)=

## 半离散化

提醒一下，我们用 $\hat{u}$ 专指偏微分方程的精确解。为避免携带关于函数的冗余信息，我们只对 $i=0,\ldots,m-1$ 定义 $x_i = ih$，其中 $h=1/m$；如果提到 $x_m$，默认将其替换为 $x_0$。更一般地，对于任意 $i$，精确解 $\hat{u}$ 都满足恒等式

```{math}
:label: periodicmod
  \hat{u}(x_i,t) = \hat{u}\bigl(x_{(i \bmod{m})},t \bigr)
```

。

```{index} ! semidiscretization; see method of lines
```

```{index} finite differences; for parabolic PDE, differentiation matrix
```

接下来，我们定义向量 $\mathbf{u}$：

$$
\mathbf{u}(t) = \begin{bmatrix} u_0(t) \\ u_1(t) \\ \vdots \\ u_{m-1}(t) \end{bmatrix}.
$$

这一步称为**半离散化**，因为只对空间离散化，而时间仍未离散化。与[第 10 章](../bvp/overview.md)一样，我们将用微分矩阵 $\mathbf{D}_{xx}$ 乘以 $\mathbf{u}$，来替代 $u_{xx}$。标准选择是三点有限差分公式 {eq}`centerFD22`；结合周期性条件 {eq}`periodicmod`，得到

```{math}
:label: heatFD22
\mathbf{D}_{xx} = \frac{1}{h^2}
  \begin{bmatrix}
  -2 & 1 & & & 1 \\
  1 & -2 & 1 & & \\
  & \ddots & \ddots & \ddots & \\
  & & 1 & -2 & 1 \\
  1 &  & & 1 & -2
  \end{bmatrix}.
```

注意，首行和末行中的元素会根据周期性条件，从定义域的一端“绕到”另一端。由于我们会频繁使用这个矩阵，因此编写了 {numref}`函数 {number} <function-diffper>` 来计算它，以及对应的、满足周期端点条件的二阶精度一阶导数矩阵 $\mathbf{D}_x$。

``````{prf:algorithm} diffper
:label: function-diffper

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-diffper-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-diffper-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-diffper-python
:::
````
`````
``````

现在，用半离散问题来近似 PDE $u_t=u_{xx}$：

```{math}
:label: heatMOL
  \frac{d \mathbf{u}(t)}{d t} = \mathbf{D}_{xx} \mathbf{u}(t),
```

这只是一个线性常系数的*常微分方程*组。给定由 $u(x_i,0)$ 得到的初值 $\mathbf{u}(0)$，我们便得到一个已经知道如何求解的初值问题！

```{index} ! method of lines
```

半离散化通常称为**线法**。尽管名称中有“法”，它并非一个完整的单一方法，因为要得到具体算法，还必须分别指定空间离散化和时间离散化。关键在于将这两种离散化分开；从这个意义上说，它与热方程解析方法中的分离变量法有关。

::::{prf:example}
:label: example-methodlines-heatFE
假设我们用 {numref}`section-ivp-euler` 中的 Euler 初值问题积分器 {eq}`euler1`（以及 {numref}`section-ivp-multistep` 中的 AB1）求解 {eq}`heatMOL`。选取时间步长 $\tau$，并令离散时刻为 $t_j=j\tau$，其中 $j=0,1,\ldots,n$。我们也可以对向量 $\mathbf{u}$ 作时间离散，得到随 $j$ 变化的序列 $\mathbf{u}_j \approx \mathbf{u}(t_j)$。（注意符号的区别：$\mathbf{u}_j$ 是一个向量，而 $u_j$ 是向量中的一个分量。）

因此，热方程的一个全离散方法为

```{math}
:label: Eulerxx
\mathbf{u}_{j+1} = \mathbf{u}_j + \tau ( \mathbf{D}_{xx} \mathbf{u}_j) = (\mathbf{I} + \tau \mathbf{D}_{xx} ) \mathbf{u}_j.
```

::::

::::{prf:example} 热方程的前向欧拉法
:label: demo-methodlines-heatFE

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-methodlines-heatFE-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-methodlines-heatFE-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-methodlines-heatFE-python
:::
````
`````

::::

{numref}`例 {number} <example-methodlines-heatFE>` 和 @demo-methodlines-heatFE 中的方法，本质上与我们在 {numref}`section-diffusion-blackscholes` 中用于 Black–Scholes 方程的方法相同。更换时间积分方法，可以得到好得多的结果。

::::{prf:example}
:label: example-methodlines-heatBE
对 {eq}`heatMOL`，另一种时间离散方法是采用后向欧拉法（AM1），得到

```{math}
:label: BExx
\begin{split}
    \mathbf{u}_{j+1} &= \mathbf{u}_j + \tau (\mathbf{D}_{xx} \mathbf{u}_{j+1})\\
    (\mathbf{I} - \tau \mathbf{D}_{xx}) \mathbf{u}_{j+1} &= \mathbf{u}_j.
\end{split}
```

由于后向欧拉法是隐式方法，因此每个时间步都必须求解一个关于 $\mathbf{u}_{j+1}$ 的线性方程组。
::::

::::{prf:example} 热方程的后向欧拉法
:label: demo-methodlines-heatBE

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-methodlines-heatBE-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-methodlines-heatBE-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-methodlines-heatBE-python
:::
````
`````

::::

@demo-methodlines-heatBE 表明，隐式时间步进方法在扩散问题中发挥着重要作用。接下来的几节将分析其中的原因。

## 黑箱初值问题求解器

我们不必直接编写 Runge–Kutta 公式或多步公式来求解线法得到的结果，也可以使用第 6 章中的任意初值问题求解器，或者 `DifferentialEquations` 包中的求解器，来求解常微分方程初值问题 {eq}`heatMOL`。

::::{prf:example} 热方程的自适应时间步进
:label: demo-methodlines-auto

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-methodlines-auto-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-methodlines-auto-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-methodlines-auto-python
:::
````
`````

::::

这些自适应时间积分器都能给出解。但是，正如 @demo-methodlines-auto 所示，它们在一些重要方面并不等价。无论我们选择直接用固定步长实现某种方法，还是采用自适应方式自动实现，都有一点至关重要：我们必须理解半离散问题 {eq}`heatMOL`。接下来的两节将重点讨论这一问题。

## 习题

``````{exercise}
:label: problem-methodlines-heatstability
⌨ 重温 @demo-methodlines-heatFE。对每个空间网格点数 $m=20,30,\dots,120$，依次取 $n=20,30,40,\dots$，直到找到最小的 $n$，使数值解在所有时刻都不超过 2；将这个值记为 $N(m)$。以 $m$ 为自变量，绘制 $N(m)$ 的双对数图。假设 $N=O(m^p)$，且 $p$ 是一个简单的有理数，那么对 $p$ 作出什么合理猜测？
``````

``````{exercise}
:label: problem-methodlines-average
在 @demo-methodlines-auto 中，当 $t\to \infty$ 时，解 $u(x,t)$ 趋近于一个与空间和时间都无关的常数。

**(a)** ⌨ 令 $m=400$，使用 @demo-methodlines-auto 中展示的原生初值问题求解器，将这个常数计算到至少八位有效数字。

**(b)** ✍ 证明 $Q = \int_0^1 u(x,t) \,dx$ 不随时间变化。（提示：若其导数为零，则它为常数。对积分关于 $t$ 求导，再利用偏微分方程和周期端点条件。）

**(c)** ⌨ 使用 {numref}`函数 {number} <function-trapezoid>` 求出 $t=0$ 时的 $Q$，并将所得数值与 (a) 部分的结果比较。
``````

```{index} Crank–Nicolson method
```

``````{exercise}
:label: problem-methodlines-cranknicolson
✍ 将梯形 IVP 公式（@table-adams 中的 AM2）应用于半离散化 {eq}`heatMOL`，推导出称为 *Crank–Nicolson* 方法的格式：

```{math}
:label: CNxx
(\mathbf{I} - \tfrac{1}{2}\tau \mathbf{D}_{xx}) \mathbf{u}_{j+1} =  (\mathbf{I} + \tfrac{1}{2}\tau
\mathbf{D}_{xx}) \mathbf{u}_{j}.
```

注意，该方法的等式两边分别在不同的时间层上计算。
``````

``````{exercise}
:label: problem-methodlines-cnstable
⌨ 用 Crank–Nicolson 方法 {eq}`CNxx` 重做 @demo-methodlines-heatBE。然后也尝试 $n=240$ 的情形，此时的时间步长是之前的十倍。解是否仍然稳定？ 
``````

``````{exercise}
:label: problem-methodlines-reactdiff
PDE $u_t = 2u + u_{xx}$ 将增长与扩散结合在一起。

**(a)** ✍ 推导一个类似于 {eq}`BExx` 的方程，将空间上的二阶半离散化与时间上的后向 Euler 求解器结合起来。

**(b)** ⌨ 将 (a) 部分得到的公式应用于这个 PDE，在周期边界条件下求解；初始条件与 @demo-methodlines-heatBE 中相同。空间取 $m=200$ 个点，时间取 $n=1000$ 个层。将 $t=0,0.04,0.08,\ldots,0.2$ 时的解绘制在同一张图上，或为 $0\le t \le 0.2$ 上的解制作动画。
``````

``````{exercise}
:label: problem-methodlines-eulerxx
✍ 在本题中，分析由 {eq}`Eulerxx` 给出的显式方法的收敛性。回忆一下，离散近似 $u_{i,j}$ 近似表示解在 $x_i$ 和 $t_j$ 处的取值。

**(a)** 将该方法写成标量形式：

$$
u_{i,j+1} = (1-2\lambda) u_{i,j} + \lambda u_{i+1,j} + \lambda u_{i-1,j},
$$

其中 $\lambda = \tau/h^2>0$。

**(b)** 精确解 $\hat{u}$ 的泰勒级数表明：

\begin{align*}
\hat{u}_{i,j+1} &= \hat{u}_{i,j} + \frac{\partial \hat{u}}{\partial t} (x_i,t_j) \tau + O(\tau^2),\\
% \frac{\partial^2 u}{\partial t^2} (x_i,\bar{t}) \frac{\tau^2}{2}
\hat{u}_{i\pm1,j} &= \hat{u}_{i,j} \pm \frac{\partial \hat{u}}{\partial x} (x_i,t_j) h + \frac{\partial^2 \hat{u}}{\partial x^2} (x_i,t_j)
\frac{h^2}{2} \pm \frac{\partial^3 \hat{u}}{\partial x^3} (x_i,t_j)
\frac{h^3}{6}+  O(h^4).
%\frac{\partial^4 u}{\partial x^4} (\bar{x}_\pm,t_j) \frac{h^4}{24}.
\end{align*}

利用这些展开式证明

\begin{align*}
\hat{u}_{i,j+1} & = \left[ (1-2\lambda) \hat{u}_{i,j} + \lambda \hat{u}_{i+1,j} + \lambda \hat{u}_{i-1,j}\right]
+  O\Bigl(\tau^2+h^2 \Bigr)\\
&= F\left( \lambda,\hat{u}_{i,j}, \hat{u}_{i+1,j} , \hat{u}_{i-1,j}\right) + O\Bigl(\tau^2+h^2\Bigr).
\end{align*}

（最后一行应视为函数 $F$ 的定义。）

**(c)** 数值解满足

$$
u_{i,j+1}=F\bigl( \lambda,u_{i,j}, u_{i+1,j} , u_{i-1,j}\bigr) 
$$ 

这个等式。利用这一事实，从 (b) 部分最后一行的两边减去 $u_{i,j+1}$，证明

$$
e_{i,j+1} = F\left( \lambda,e_{i,j}, e_{i+1,j} ,e_{i-1,j}\right)  + O\Bigl(\tau^2+h^2\Bigr),
$$

其中，对于所有 $i$ 和 $j$，$e_{i,j}=\hat{u}_{i,j}-u_{i,j}$ 表示数值解的误差。

**(d)** 将 $E_j$ 定义为 $|e_{i,j}|$ 对所有 $i$ 取最大值。利用 (c) 部分的结果证明：若在 $h$ 和 $\tau$ 趋于零时保持 $\lambda<1/2$ 不变，则当 $\tau$ 和 $h$ 充分小时，

$$
E_{j+1}  = E_{j} + O\Bigl(\tau^2+h^2\Bigr) \le E_{j} + K_j\bigl(\tau^2+h^2\bigr)
$$

其中正数 $K_j$ 与 $\tau$ 和 $h$ 无关。

**(e)** 如果初始条件是精确的，那么 $E_0=0$。利用这一点，最后证明：若 $K_j$ 有统一上界且保持 $\lambda<1/2$ 不变，则当 $\tau\to 0$ 时，$E_n = O(\tau)$。
``````