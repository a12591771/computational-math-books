---
numbering:
  enumerator: 10.1.%s
---
(section-bvp-tpbvp)=

# 两点边值问题

[第 6 章](@chapter-ivp)讨论的初值问题由一个常微分方程和自变量（通常是时间）在某个取值处的解状态值来刻画。

在{term}`边值问题`中，任意一点处的状态都没有完全给定；相反，自变量在多个取值处分别给出了部分信息。我们将重点讨论最常见的一类。

## 定义

::::{prf:definition} 两点边值问题：TPBVP
:label: definition-tpbvp

```{math}
:label: tpbvp
\begin{split}
u''(x) &= \phi(x,u,u'), \qquad a \le x \le b,\\
g_1(u(a),u'(a)) &= 0,\\
g_2(u(b),u'(b)) &= 0.
\end{split}
```

函数 $g_1$ 和 $g_2$ 称为**边界条件**。

如果 $\phi$、$g_1$ 和 $g_2$ 对解 $u(x)$ 的依赖是线性的，就称这个 TPBVP 是**线性的**。具体来说，这意味着

```{math}
\phi(x, u, u') = p(x)u' + q(x)u + r(x)
```

存在系数函数 $p$、$q$ 和 $r$，使得

```{math}
g_i(u, u') = \alpha_i u + \beta_i u' - \gamma_i, \quad i=1,2,
```

并且存在常数 $\alpha_i$、$\beta_i$ 和 $\gamma_i$，使得。
::::

:::{note}
通常，{eq}`tpbvp` 中 $x$ 的定义域不会明确写出，而是由 $g_1$ 和 $g_2$ 中出现的 $a$ 和 $b$ 隐含给出。
:::

对于 {eq}`tpbvp` 中同一个常微分方程，初值问题（IVP）会给出 $u(a)$ 和 $u'(a)$ 的值。两者的差别看起来或许很小，但初值问题与边值问题（BVP）的性质截然不同。典型的初值问题中，自变量通常是时间，初值决定了解此后的全部变化过程。然而，在两点边值问题（TPBVP）中，定义域内没有任何一点给出完整信息，而且满足边界条件的解可能不止一种，也可能不存在。

边界条件的某些特殊情形有专门的名称。

```{index} ! Dirichlet boundary condition, ! Neumann boundary condition, ! Robin boundary condition, homogeneous boundary condition
```

:::{prf:definition} 狄利克雷、诺伊曼和罗宾条件
:label: definition-bctypes
设 $g_i$ 是 {eq}`tpbvp` 中的一个边界条件，$\alpha$、$\beta$ 是常数。  

{term}`狄利克雷条件`：$g_i(u,u') = u - \gamma$

{term}`诺伊曼条件`：$g_i(u,u') = u' - \gamma$

**罗宾条件**：$g_i(u,u') = u + \beta u' - \gamma$

当上式中的 $\gamma=0$ 时，这就是一个{term}`齐次边界条件`。
:::

::::{prf:example} 边值问题中的多个解
:label: example-tpbvp-pendulum
理想摆长为 $L$，满足常微分方程 $\theta'' + \frac{g}{L}\sin \theta = 0$。其中，$\theta(t)$ 表示摆杆与竖直向下方向的夹角，$g$ 是重力加速度。

如果把摆锤拉开 1 弧度后由静止释放，那么得到一个初值问题，其初始条件为 $\theta(0)=1$、$\theta'(0)=0$。摆的未来轨迹完全由这个初始条件决定。但如果我们想知道，最初应把摆锤拉开多大角度，才能让它在 2 秒后处于竖直向下的位置，那么问题就变成了一个边值问题，其中包含诺伊曼边界条件 $\theta'(0)=0$ 和狄利克雷边界条件 $\theta(2)=0$。

显然，一个解是 $\theta(0)=0$，此时摆始终静止！但也存在某个初始偏角，使摆在第一次向下摆动结束时恰好经过竖直向下的位置，即 $\theta(2)=0$。还可能有更多解：摆先完成一个或多个半周期，然后又在恰当时刻经过竖直向下的位置。
::::

在 TPBVP 中，时间可以作为自变量，如 {numref}`例 {number} <example-tpbvp-pendulum>` 所示；但自变量通常是空间，而空间本身没有固有的信息流动方向。

::::{prf:example} MEMS 执行器
:label: example-tpbvp-mems
微机电系统（MEMS）的执行器可以由两个平行的扁平圆盘状表面组成，分别位于 $z=0$ 和 $z=1$。$z=0$ 处的表面是一块刚性金属板，$z=1$ 处的表面是一张仅在边界处固定的弹性膜。当两个表面的电势不同时，弹性膜会在感应电场的作用下发生挠曲，而电场也取决于挠曲位置。假设具有圆对称性，可以推导出常微分方程 {cite}`peleskoEffectSmallaspectratio2006`

```{math}
:label: mems
\frac{d^2w}{d r^2} + \frac{1}{r}\, \frac{d w}{d r} = \frac{\lambda}{w^2},
```

其中，$w(r)$ 表示半径为 $r$ 处膜的竖直位置，$\lambda$ 与施加的电势成正比。我们取 $0\le r\le 1$。此外，还需满足以下物理条件

```{math}
:label: memsbc
w'(0)=0, \qquad w(1)=1,
```

它们分别由圆对称性和膜边缘固定的条件导出。这是一个非线性边值问题。要使解具有物理意义，必须满足 $0<w(r)\le 1$。
::::

## 数值求解

按照 @transformation-of-high-order-systems 中介绍的方法，我们可以把问题改写为一阶系统，从而求解 TPBVP {eq}`tpbvp`。

::::{prf:example} TPBVP 的数值求解
:label: demo-tpbvp-mems
将 {numref}`例 {number} <example-tpbvp-mems>` 中的 MEMS 问题写成系统，取 $y_1=w$、$y_2=w'$，得到

```{math}
:label: memssys
\begin{split}
y_1' &= y_2, \\
y_2' &= \frac{\lambda}{y_1^2} - \frac{y_2}{r}.
\end{split}
```

该系统的形式为 $\mathbf{y}' = \mathbf{f}(r,\mathbf{y})$。用原变量表示时，边界条件为 $w'(0)=0$ 和 $w(1)=1$。改用新变量后，必须将它们写成 $y_2(0)=0$ 和 $y_1(1)-1 = 0$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-tpbvp-mems-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-tpbvp-mems-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-tpbvp-mems-python
:::
````
`````

::::

从理论上刻画 TPBVP 的条件性很困难。有些数值工具称为*敏感性分析*，但相关细节太多，这里不作探讨。

## 练习

```{index} Bessel equation, Carrier equation
```

``````{exercise}
:label: problem-tpbvp-classify
✍ 对以下各题，说明 TPBVP 是线性的还是非线性的。  

**(a)** $x^2 u'' +xu' + (x^2 - 1) u = 0, \quad u(0) =1,\; u(4) =0 \qquad$ [贝塞尔方程](wiki:Bessel_function)

**(b)** $u'' - u u' = 1, \quad u(0) = u'(1) = 1$

**(c)** $u'' + u = 1, \quad u(0) = u(1) u'(1) = 1$

**(d)** $\epsilon u'' +2(1-x^2) u +u^2  = 1, \quad u(-1) = u(1) = 0 \qquad$ *（载体方程 {cite}`carrierSingularPerturbation1970`）*

**(e)** $u u'' = 3(u')^2, \quad u(-1) = 1, \; u(2) = \frac{1}{2}$
``````

```{index} Hermite equation, Laguerre equation, Chebyshev equation, Legendre equation
```

``````{exercise}
:label: problem-tpbvp-verify
✍ 对每个边值问题，验证给出的解是否成立，即检查它是否满足微分方程和边界条件。

**(a)** $u'' - 2xu' + 8 u = 0, \quad u(0) = 1, \; u(1) = -\frac{5}{3}\qquad$ [厄米特方程](wiki:Hermite_polynomials) 

解：$u(x) = \frac{4}{3}x^4-4x^2+1$

**(b)** $xu'' + (1-x) u' + 3 u = 0, \quad u(0) =1, \; u'(1) =-\frac{1}{2} \qquad$ [拉盖尔方程](wiki:Laguerre_polynomials)

解：$u(x) = \frac{1}{6}(6-18x+9x^2-x^3)$

**(c)** $(1-x^2)u'' - xu' + 25u = 0, \quad u'(0) = 5, \; u\left(\frac{1}{2}\right) = \frac{1}{2} \qquad$ [切比雪夫方程](wiki:Chebyshev_polynomials)

解：$u(x) = T_5(x) = 16x^5-20x^3+5x$ 

**(d)** $(1-x^2) u'' -2xu' + 12 u = 0, \quad u(0)+2u'(0) = -3, \; u(1) = 1 \qquad$ [勒让德方程](wiki:Legendre_polynomials)

解：$u(x) = P_3(x) = \frac{1}{2}(5x^3-3x)$ 

**(e)** $u u'' = 3(u')^2, \quad u(-1) = 1, \; u(2) = \frac{1}{2}$ 

解：$u(x) =  ( x+2 )^{-1/2}$
``````

``````{exercise}
:label: problem-tpbvp-usage
⌨ 对 @problem-tpbvp-verify 中的每个两点边值问题，按照 @demo-tpbvp-mems 中的方法，使用 `solve`/`bvp4c`/`solve_bvp` 求解。绘制解的图像，并单独绘制误差关于 $x$ 的函数图像。（注意：有些情况下需要稍微截短定义域，以避免除以零。）
``````

``````{exercise}
:label: problem-tpbvp-pendulum
⌨ 考虑 {numref}`例 {number} <example-tpbvp-pendulum>` 中的摆，取 $g=L=1$。假设我们希望摆从静止状态释放，并满足 $\theta(5)=\pi/2$。求一个经过 $\theta=0$ 的解，再求一个不经过 $\theta=0$ 的解。将两种情形下的 $\theta(t)$ 绘制在同一张图上。（提示：改变解的初始估计。）
``````

```{index} Allen–Cahn equation
```

``````{exercise}
:label: problem-tpbvp-allencahn
⌨ 定常 [艾伦–卡恩方程](wiki:Allen-Cahn_equation) 是描述相变的模型，例如液体变为固体。在一维空间中，它可以写成

$$
\epsilon u'' = u^3-u, \qquad 0 \le x \le 1, \qquad u(0)=-1, \quad u(1)=1.
$$

当 $\epsilon\rightarrow 0$ 时，解趋于一个从 $-1$ 过渡到 $1$ 的阶跃函数。由对称性，$u'(x)=-u'(1-x)$。

**(a)** 使用 {numref}`函数 {number} <function-shoot>`，以 $(u=-1,u'=0)$ 为初始解估计，求解 $\epsilon=0.2$ 时的方程，并绘制解的图像。

**(b)** 对 $\epsilon=0.02$ 重复 (a) 小题。

**(c)** 对 $\epsilon=0.002$ 重复 (a) 小题。（默认方法很难求解这个问题。）试着为 $u$ 选取几种不同的初值，并绘出所有结果。其中是否有看起来是边值问题有效解的结果？
``````
