---
numbering:
  enumerator: 11.1.%s
---
(section-diffusion-blackscholes)=

# Black–Scholes 方程

假设你在 $t=0$ 时买入一只股票，其股价为 $S(t)$。过一段时间，如果 $S(t)>S(0)$，你就可以卖出股票获利；但如果 $S(t)<S(0)$，你就会亏损，甚至可能损失全部投资。你或许希望降低这种风险。

一种办法是买入*看涨期权*，而不是直接买入股票。看涨期权是一种合约，约定了固定的*行权时间* $T$ 和*行权价格* $K$，持有人有权在时间 $T$ 按价格 $K$ 向合约发行方购买股票。[^european]

[^european]: 我们只讨论所谓的欧式期权；美式期权在计算上更为复杂。

假设 $S(T)>K$。这时，你可以按价格 $K$ 买入股票，再立即按价格 $S(T)$ 卖出，从而获利 $S(T)-K$。反之，如果 $S(T)\le K$，行使期权就没有好处，因为股票的价值低于有保证的买入价格。不过，你的损失也仅限于购买期权所支付的费用。这些观察可归纳为*收益函数*

```{math}
:label: bspayoff
  H(S) = \max\{ S-K, 0 \} = (S-K)_+.
```

```{index} Black–Scholes equation
```

期权合约的公平市场价值是多少？著名的**布莱克–斯科尔斯方程**可以近似回答这个问题：

```{math}
:label: bspde
  \frac{\partial v}{\partial t} + \frac{1}{2} \sigma^2 S^2 \frac{\partial^2 v}{\partial S^2}
  + rS \frac{\partial v}{\partial S} - r v = 0,
```

其中，$r$ 是*无风险利率*（也就是通过非常安全的投资可以获得的收益率），$\sigma$ 是股票的*波动率*（本质上是股票收益率的标准差）。在布莱克–斯科尔斯模型中，$r$ 和 $\sigma$ 都假定为已知常数。

```{index} evolutionary PDE
```

期权的价值 $v(S,t)$ 取决于时间 $t$ 和股票价格 $S$，二者可以独立变化。在行权时刻，施加收益条件 $v(S,T)=H(S)$，目标是沿时间反向求解方程，求出 $v(S,0)$。方程 {eq}`bspde` 是我们第一次遇到偏微分方程（PDE）。

::::{prf:definition} 演化型偏微分方程
:label: definition-evolutionarypde
**演化型偏微分方程**（*随时间变化的偏微分方程*）是指因变量依赖于时间以及一个或多个其他变量的偏微分方程。
::::

## 初始条件与边界条件

方程 {eq}`bspde` 的自变量为 $t$ 和 $S$。由于方程含有关于时间的一阶导数，我们需要给定因变量的初始值。

为了遵循时间向前流动（而非向后流动）的通常约定，我们定义新变量 $\eta=T-t$。此时，{eq}`bspde` 可写为

```{math}
:label: bspdefor
-v_\eta + \frac{1}{2} \sigma^2 S^2 v_{SS} + rS v_S - r v  = 0,
```

现在定义在 $0\le \eta \le T$ 上。这里我们采用常见记号，用下标表示偏导数。换用新的时间变量后，**初始条件**为

```{math}
:label: bspdeIC
  v(S,0) = H(S),
```

我们的目标是求出 $\eta>0$ 时的 $v(S,\eta)$。从现在起，我们仍将变量 $\eta$ 简记为 $t$，但要记住，在这个应用中，$t$ 的变化方向与实际时间相反。

我们还没有指定自变量 $S$ 的定义域。股票价格不能为负，因此 $S=0$ 是定义域的左端点。原则上，$S$ 没有上界。计算时可以用不同方法处理这一事实；这里我们选择将定义域截断在某个正值 $S_\text{max}$ 处。

由于方程 {eq}`bspde` 含有关于 $S$ 的二阶导数，我们还需要在定义域的两端各给定一个条件。在 $S=0$ 处，股票和期权都一文不值，因此令 $v=0$。根据收益函数 $H$，初始时 $v$ 在 $S=S_\text{max}$ 处的斜率为 1；我们选择在所有时刻都施加这一条件。**边界条件**概括如下：

```{math}
:label: bspdeBC
\begin{split}
  v(0,t) &= 0, \\
  \frac{\partial v}{\partial S}(S_\text{max},t) &= 1.
\end{split}
```

```{index} Dirichlet boundary condition, Neumann boundary condition
```

```{index} ! initial-boundary-value problem, homogeneous boundary condition
```

左端是**齐次狄利克雷条件**，右端是非齐次**诺伊曼条件**。

完整的问题由 {eq}`bspdefor`、{eq}`bspdeIC` 和 {eq}`bspdeBC` 组成。
演化型偏微分方程既有初始条件，也有边界条件，因此有时称为**初边值问题**（initial-boundary-value problem，简称 IBVP）。要数值求解这类问题，需要结合初值问题和边值问题的求解方法。

## 热方程

通过变量代换，可以将 Black–Scholes 方程变换为一个更简单的标准型偏微分方程。[ ^notsame]

```{index} see: diffusion equation; heat equation
```

```{index} ! heat equation, ! parabolic PDE
```

::::{prf:definition} 热方程
:label: definition-heatequation
一维的{term}`热方程`或*扩散方程*为

```{math}
:label: heat
u_t = k u_{xx},
```

其中，$k$ 是常数，称为*扩散系数*。
::::

[^notsame]: 热方程中的变量 $t$ 与 {eq}`bspde` 中的后向时间或前向时间都不同。

热方程是**抛物型偏微分方程**这一类方程的典型代表。扩散过程是指速度与解的梯度成正比的过程。因此，解中的剧烈变化会很快变得平缓。

::::{prf:observation}
热方程的解会迅速变得平滑，并在边界条件允许的范围内趋于平坦。
::::

::::{prf:example}
:label: example-heateqnsolnexam
考虑下面的扩散问题：

```{math}
:numbered: false
\begin{split}
  \text{PDE:} \quad &  u_t = u_{xx}, \quad 0 < x < 1, \; t > 0, \\[1mm]
  \text{BC:} \quad &  u(0,t) = u(1,t) = 0,\quad t \ge 0, \\[1mm]
  \text{IC:} \quad &  u(x,0) = \sin (\pi x), \quad  0 \le x \le 1.
\end{split}
```

我们可以通过检验其是否满足偏微分方程、初始条件和边界条件，证明解为 $\hat{u}(x,t) = e^{- \pi^2 t} \sin (\pi x)$。先计算偏导数：

```{math}
:numbered: false
\begin{split}
  \frac{\partial \hat{u}}{\partial t} & = \left(- \pi^2 e^{- \pi^2 t} \right)\sin (\pi x), \\[1mm]
  \frac{\partial^2 \hat{u}}{\partial x^2} & = e^{- \pi^2 t} \left[ - \pi^2 \sin (\pi x)\right].
\end{split}
```

显然，两者相等，因此偏微分方程成立。  

代入 $x=0$ 或 $x=1$，都得到 $\hat{u}=0$，所以边界条件成立。最后，将 $t=0$ 代入 $u$，确实得到初始条件 $\hat{u}(x,0) = \sin (\pi x)$。
::::

在某些情况下，{eq}`heat` 因而也包括 {eq}`bspde` 的解可以用显式公式表示。这些公式能提供许多有益的见解，也可能导出实用的解法。不过，精确解有一个局限：模型稍有变化，就可能变得不实用，甚至不再适用。相比之下，数值方法通常能更好地适应这类变化。

## 一种朴素的数值求解方法

我们回到布莱克–斯科尔斯方程 {eq}`bspdefor`，将它重写如下：

```{math}
:label: bspdefor-t
  v_t = \frac{1}{2} \sigma^2 S^2 v_{SS} + rS v_S - r v,
```

方程满足初始条件 {eq}`bspdeIC` 和边界条件 {eq}`bspdeBC`。现在，我们不采用任何变换技巧，也不借助其他洞见，尝试对它进行数值求解。定义

```{math}
:label: bsgrid
\begin{split}
  x_i &= ih, \quad h=\frac{S_\text{max}}{m}, \qquad i = 0,\ldots,m,  \\
  t_j &= j \tau, \quad \tau = \frac{T}{n}, \qquad j = 0,\ldots,n.
\end{split}
```

注意，我们用更常见的 $x$ 和 $t$ 替代了 $S$ 和 $\eta$。这样得到一个网格函数 $\mathbf{V}$，其分量满足 $V_{ij} \approx v(x_i,t_j)$。根据初始条件 {eq}`bspdeIC`，对所有 $i$，令 $V_{i,0} = H(x_i)$。

```{index} finite differences; for parabolic PDE
```

暂且假设 $i$ 在正、负两个方向上都没有界限。用一些简单的有限差分公式替换 {eq}`bspdefor-t` 中的导数，得到

```{math}
:label: bspdeFD1
  \frac{V_{i,j+1} - V_{i,j}}{\tau} = 
  + \frac{\sigma^2 x_i^2}{2} \frac{V_{i+1,j}-2V_{i,j}+V_{i-1,j}}{h^2}
  + r x_i \frac{V_{i+1,j}- V_{i-1,j}}{2h}  - rV_{i,j}.
```

我们可以将 {eq}`bspdeFD1` 改写为

```{math}
:label: bspdeFD2
  V_{i,j+1} = V_{i,j} + \frac{\lambda \sigma^2 x_i^2}{2} (V_{i+1,j}-2V_{i,j}+V_{i-1,j})
   + \frac{r x_i \mu}{2}  (V_{i+1,j}- V_{i-1,j})  - r \tau V_{i,j},
```

其中

$$
\lambda = \frac{\tau}{h^2}, \qquad \mu = \frac{\tau}{h}.
$$

在 {eq}`bspdeFD2` 中令 $j=0$，则右端对每个 $i$ 都已知，因此可以求出 $V_{i,1}$。接着令 $j=1$，便可求出所有的 $V_{i,2}$，依此类推。

```{index} boundary conditions; numerical implementation of
```

现在考虑 $x$ 方向上的边界。由于 $V_{0,j+1}$ 为零，我们甚至不必在 $i=0$ 处使用 {eq}`bspdeFD2` 来计算解。在 $i=m$ 处，也就是 $x_i=S_\text{max}$ 处，情况就棘手一些。我们不知道 $V_{m,j+1}$ 的具体值，本想求出它；然而，当 $i=m$ 时，公式 {eq}`bspdeFD2` 会用到虚构的值 $V_{m+1,j}$。此时就必须施加诺伊曼条件。若 $V_{m+1,j}$ 确实存在，我们便可将该条件离散化为

```{math}
:label: bsneumann
  \frac{V_{m+1,j}-V_{m-1,j}}{2h} = 1.
```

因此，我们可以用 {eq}`bsneumann` 求出虚构的 $V_{m+1,j}$，并在 {eq}`bspdeFD2` 的右端需要它时将其代入。

::::{prf:example} 布莱克–斯科尔斯方程的有限差分解
:label: demo-blackscholes-solve

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-blackscholes-solve-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-blackscholes-solve-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-blackscholes-solve-python
:::
````
`````

::::

@demo-blackscholes-solve 中的一切似乎都进展顺利。然而，麻烦转眼就会找上门来。

::::{prf:example} 有限差分解遇到麻烦
:label: demo-blackscholes-unstable

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-blackscholes-unstable-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-blackscholes-unstable-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-blackscholes-unstable-python
:::
````
`````

::::

@demo-blackscholes-unstable 中误差的爆炸式增长表明，计算过程中出现了不稳定性。本章稍后会分析这种不稳定性的根源。不过，我们先来考虑一种求解演化型偏微分方程的通用且稳健的策略。

## 习题

``````{exercise}
:label: problem-blackscholes-verify

✍ 证明 $u(x,t) = e^{-4 \pi^2 t} \cos (2 \pi x) $ 是下列初边值问题的解：

\begin{align*}
\text{PDE:} \quad & \frac{\partial u}{\partial t} = \frac{\partial^2 u}{\partial x^2},\quad 0<x<1,\; t > 0, \\
\text{BC:} \quad &  \frac{\partial u}{\partial x}(0,t) = \frac{\partial u}{\partial x}(1,t) = 0,\quad t > 0, \\
\text{IC:} \quad & u(x,0) = \cos (2 \pi x),\quad 0 \le x \le 1.
\end{align*}
``````

``````{exercise}
:label: problem-blackscholes-verifyheat

✍ 证明 $u(x,t) = t^{-1/2} \exp(-x^2/4t)$ 对任意 $t>0$ 都满足热方程 {eq}`heat`。
``````

``````{exercise}
:label: problem-blackscholes-backward
✍ 方程 {eq}`bspdeFD1` 是对 {eq}`bspdefor-t` 中的导数采用有限差分离散得到的，其中对 $v_t$ 项使用了向前差分。 

**(a)** 如果对 $v_t$ 使用后向差分，写出由此得到的方法。

**(b)** 解释为什么要修改 @demo-blackscholes-solve 中的代码来实现这个公式，就必须使用矩阵代数。
``````

``````{exercise}
:label: problem-blackscholes-stability
⌨ 本题要求你重新考察 @demo-blackscholes-solve，更仔细地研究不稳定现象。

**(a)** 其他参数保持不变，令 $m=100$。将结果取整到最接近的十位数，求使解稳定（即不发生指数增长）的最小 $n$。

**(b)** 对 $m=120,140,\ldots,200$ 重复 (a)。列出每个 $m$ 对应的最小稳定 $n$。两者的关系是 $n=O(m)$，还是别的形式？
``````