---
numbering:
  enumerator: 6.3.%s
---
(section-ivp-systems)=

# 初值问题组

很少有应用只涉及一个因变量的初值问题。通常，问题中有多个未知函数，需要用一个方程组来确定它们。  

````{prf:example}
:label: example-systems-predprey
生态学中常见以下模型的各种变体：

```{math}
:label: predprey
  \begin{split}
    \frac{d y}{d t} &= y(1-\alpha y) - \frac{yz}{1+\beta y}, \\
    \frac{d z}{d t} &= -z + \frac{yz}{1+\beta y},
  \end{split}
```

```{index} predator–prey model
```

其中，$\alpha$ 和 $\beta$ 是正数。该模型是由两个微分方程组成的方程组，未知函数为 $y(t)$ 和 $z(t)$。它们可以分别表示猎物种群或易感宿主，以及捕食者种群或感染者数量。我们称之为**捕食者—猎物模型**。两个方程都涉及这两个未知函数，没有明显的方法可以将它们分离。

我们可以把两个因变量 $y$ 和 $z$ 合并为一个关于时间的向量值函数 $\mathbf{u}(t)$，写作

```{math}
\begin{split}
  u_1'(t) &= f_1(t,\mathbf{u}) =  u_1(1 - \alpha u_1) - \frac{u_1 u_2}{1+ \beta u_1},\\
  u_2'(t) &= f_2(t,\mathbf{u}) = -u_2 + \frac{u_1 u_2}{1 + \beta u_1},
\end{split}
```

并令 $u_1=y$、$u_2=z$。
````

现在，我们将初值问题（IVP）的定义推广到向量值情形，见 {numref}`Definition {number} <definition-scalarivp>`。

::::{prf:definition} 向量值初值问题／初值问题组
:label: definition-vectorivp
一阶向量值**初值问题**（IVP）是
  
```{math}
:label: IVPsys
  \mathbf{u}'(t) = \mathbf{f}\bigl(t,\mathbf{u}(t)\bigr), \qquad a \le t \le b, \qquad
  \mathbf{u}(a)=\mathbf{u}_0,
```

其中 $\mathbf{u}(t)$ 是 $m$ 维向量。如果 $\mathbf{f}(t,\mathbf{u})=\mathbf{A}(t)\mathbf{u}(t)+ \mathbf{g}(t)$，那么该微分方程是**线性**的；否则就是**非线性**的。
::::

我们交替使用“初值问题组”和“向量值初值问题”这两个术语。通过适当定义 $\mathbf{u}$ 和 $\mathbf{f}$，标量初值问题组可以写成 {eq}`IVPsys` 的形式，{numref}`Example {number} <example-systems-predprey>` 就是一个例子。

## 数值解

```{index} Euler's method
```

将任意标量初值问题求解器推广到系统情形都很直接。以欧拉法为例，其系统形式为

```{math}
:label: eulersys
  \begin{split}
    \mathbf{u}_{i+1} &= \mathbf{u}_i + h\,\mathbf{f}(t_i,\mathbf{u}_i), \qquad i=0,\ldots,n-1.
  \end{split}
```

向量差分方程 {eq}`eulersys` 只是将欧拉公式同时应用于常微分方程组的每个分量。加法、乘法等运算很容易从标量推广到向量，因此，我们为标量初值问题编写的 {numref}`Function {number} <function-euler>` 同样适用于系统。实际编程时，只需将初始条件和常微分方程函数改为使用向量即可。

::::{prf:example} 捕食者—猎物模型
:label: demo-systems-predator

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-systems-predator-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-systems-predator-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-systems-predator-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_tquc3lzk&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_jtto2bf6%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
:sync: python
````
`````

::::

本章余下部分介绍的方法都以标量方程为例，但我们默认这些方法也适用于方程组。误差分析的推广可能更复杂，不过关于精度阶和其他性质的论述，对方程组和标量方程同样成立。所有代码都可以处理方程组。

## 高阶方程组的转换

幸运的是，能够求解一阶常微分方程组，也就能够求解高阶微分方程组。原因在于，我们可以通过一种系统的方法，把高阶问题转化为维数更高的一阶问题。

(example-nlosc3)=

````{prf:example}
考虑非线性初值问题
  
```{math}
  y''+(1+y')^3 y = 0, \qquad y(0)= y_0, \quad y'(0) = 0.
```

为了把这个问题写成一阶方程组，我们定义两个标量未知函数 $u_1 = y$ 和 $u_2 = y'$。根据这些定义，可以得到下面两个微分方程

```{math}
\begin{split}
  u_1' &= u_2, \\
  u_2' &= -(1+u_2)^3 u_1,
\end{split}
```

这是一个二维一阶方程组。该方程组的初始条件为

```{math}
  u_1(0) = y_0, \quad u_2(0) = 0.
```
````

````{prf:example}
:label: example-systems-coupledpendula
两根相同的摆悬挂在同一根杆上，并在平行平面内摆动。这个系统可以用以下二阶方程组建模：

```{math}
\begin{split}
  \theta_1''(t) +\gamma \theta_1' + \frac{g}{L} \sin \theta_1 +
  k(\theta_1-\theta_2) &= 0,\\
  \theta_2''(t) +\gamma \theta_2' + \frac{g}{L} \sin \theta_2 +
  k(\theta_2-\theta_1) &= 0,
\end{split}
```

其中，$\theta_1$ 和 $\theta_2$ 分别是两个摆的摆角，$L$ 是每个摆的长度，$\gamma$ 是摩擦参数，$k$ 是描述杆扭转时产生的力矩的参数。令

```{math}
  u_1 = \theta_1, \quad u_2 = \theta_2, \quad u_3 = \theta_1', \quad
  u_4 = \theta_2'.
```

根据这些定义，方程组可写成

```{math}
\begin{split}
  u_1' &= u_3, \\
  u_2' &= u_4, \\
  u_3' &= -\gamma u_3 - \frac{g}{L}\sin u_1 + k(u_2-u_1), \\
  u_4' &= -\gamma u_4 - \frac{g}{L}\sin u_2 + k(u_1-u_2),
\end{split}
```

这是一个四维一阶系统。要完整描述这个问题，还需要给出 $\theta_1(0)$、$\theta_1'(0)$、$\theta_2(0)$ 和 $\theta_2'(0)$ 的值。
````

前面几个例子展示的技巧总是可用的。设 $y$ 是系统中的一个标量因变量。对于 $y$，应将 $y$、$y'$ 等依次设为 $\mathbf{u}$ 的分量，直到但不包括在任何地方出现的最高阶导数。原系统中的每个标量变量都要这样处理。给定的每个标量初始条件都应对应 $\mathbf{u}$ 的一个分量。于是，一阶系统中的许多方程都来自各阶低阶导数之间显然成立的关系；其余方程则来自原来的高阶方程。最终，标量分量方程的个数必须与一阶未知变量的个数相同。

::::{prf:example} 耦合摆
:label: demo-systems-coupledpendula

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-systems-coupledpendula-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-systems-coupledpendula-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-systems-coupledpendula-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_vv5fu5t8&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_ikw5o3m7%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
:sync: python
````
`````

::::

## 习题

``````{exercise}
:label: problem-systems-rewrite
✍ 将给定的高阶问题改写为一阶方程组。

**(a)** $y'''-3y''+3 y' -y = t, \: y(0) = 1, \: y'(0) = 2, \: y''(0) = 3$

**(b)** $y'' + 4 (x^2-1)y' + y = 0, \: y(0) = 2, \: y'(0) = -1$

**(c)** 给定常数 $a$，

```{math}
:numbered: false
\begin{split}
x'' + \frac{a x}{(x^2+y^2)^{3/2}} &= 0,\\
y'' + \frac{a y}{(x^2+y^2)^{3/2}} &= 0,
\end{split}
```

且初值为 $x(0) = 1$、$x'(0)=y(0) = 0$、$y'(0)=3$

**(d)** $y^{(4)} -y = e^{-t}, \: y(0) = 0, \: y'(0) = 0, \: y''(0) = 1,\: y'''(0) = 0$

**(e)** $y'''-y''+y'-y = t, \: y(0) = 1, \: y'(0) = 2, \: y''(0) = 3$
``````

``````{exercise}
:label: problem-systems-byhand
✍ 将给定的初值问题写成方程组。然后用手算（也可以使用计算器）按指定步长 $h$ 做两步欧拉法。利用给出的精确解，计算第二步后的误差。

**(a)** $y''+ 4y = 4t, \: y(0) = 1,\: y'(0) = 1; \: \hat{y}(t) = t+\cos (2t),\: h=0.1$

**(b)** $y''- 4y = 4t, \: y(0) = 2,\: y'(0) = -1; \: \hat{y}(t) = e^{2t} + e^{-2t}-t,\: h=0.1$

**(c)** $2 x^2 y'' +3xy' - y = 0, \: y(2) = 1, \: y'(2) = -1/2,  \: \hat{y}(x) = 2/x, h = 1/8$

**(d)** $2 x^2 y'' +3xy' - y = 0,\: y(1) = 4, \: y'(1) = -1, \: \hat{y}(x) = 2(x^{1/2} + x^{-1}), h=1/4$
``````

``````{exercise}
:label: problem-systems-euler
⌨ 使用 {numref}`函数 {number} <function-euler>`，取 $n=1000$ 步，求解下列初值问题。将解和它的一阶导数绘制在同一张图上，再在另一张图上绘制各分量的误差随时间的变化。

**(a)** $y''+ 4y = 4t, \: 0< t< 2\pi, \: y(0) = 1,\: y'(0) = 1; \: \hat{y}(t) = t+\cos (2t)$

**(b)** $y''+ 9y = \sin(2t), \: 0< t< 2\pi, \: y(0) = 2,\: y'(0) = 1$; $\quad \hat{y}(t) = (1/5) \sin(3t) + 2 \cos (3t)+  (1/5) \sin (2t)$

**(c)** $y''- 4y = 4t \: 0< t< 1.5, \: y(0) = 2,\: y'(0) = -1; \: \hat{y}(t) = e^{2t} + e^{-2t}-t$

**(d)** $y''+ 4y'+ 4y = t, \: 0< t< 4, \: y(0) = 1,\: y'(0) = 3/4; \: \hat{y}(t) = (3t+5/4)e^{-2t} + (t-1)/4$

**(e)** $x^2 y'' +5xy' + 4y = 0,\: 1<x<e^2, \: y(1) = 0, \: y'(1) = 2, \: \hat{y}(x) = (2/x^2) \ln x$

**(f)** $x^2 y'' +5xy' + 4y = 0,\: 1<x<e^2, \: y(1) = 1, \: y'(1) = -1, \: \hat{y}(x) = x^{-2}( 1 + \ln x)$

**(g)** $2 x^2 y'' +3xy' - y = 0,\: 2<x<20, \: y(2) = 1, \: y'(2) = -1/2, \: \hat{y}(x) = 2/x$

**(h)** $2 x^2 y'' +3xy' - y = 0,\: 1<x<16, \: y(1) = 4, \: y'(1) = -1, \: \hat{y}(x) = 2(x^{1/2} + x^{-1})$

**(i)** $x^2 y'' -xy' + 2y = 0,\: 1<x<e^{\pi}, \: y(1) = 3, \: y'(1) = 4$; $\quad \hat{y}(x) = x \left[ 3 \cos \left( \ln x \right)+\sin \left( \ln x \right) \right]$

``````

``````{exercise}
:label: problem-systems-SIR
⌨ 对于一种在人群中地方性流行的疾病，可以通过跟踪易感人群所占比例 $v(t)$ 和感染者所占比例 $w(t)$ 来建立模型。（其余人群视为已康复并具有免疫力。）一种典型模型是 *SIR 模型*（参见 {cite}`brittonEssentialMathematical2003`）

```{math}
:numbered: false
\frac{dv}{dt} = 0.2(1-v) - 3vw, \qquad \frac{dw}{dt} = (3v-1)w.
```

从 $v(0) = 0.95$ 和 $w(0) = 0.05$ 出发，仿照 @demo-systems-coupledpendula 的方法，求出 $v(t)$ 和 $w(t)$ 的长期稳态值。绘制两个解分量随时间变化的曲线。
``````

``````{exercise}
:label: problem-systems-phaseplane
⌨ 对下面的每种情形，仿照 @demo-systems-coupledpendula 的方法，在给定初始条件下求解所给常微分方程，取 $0\le t \le 10$。将结果画在同一张相平面图中（即以 $x$ 和 $y$ 为坐标轴）。

**(a)** 

```{math}
:numbered: false
\begin{split}
x'(t) & = - 4y + x(1-x^2-y^2),\\
y'(t) & = 4x + y(1-x^2-y^2),
\end{split}
```

初始条件为 $[x(0),y(0)]=[0.1,0]$ 和 $[x(0),y(0)]=[0,1.9]$。

**(b)** 

```{math}
:numbered: false
\begin{split}
x'(t) & = - 4y - \tfrac{1}{4}x(1-x^2-y^2)(4-x^2-y^2),\\
y'(t) & = 4x - \tfrac{1}{4}y(1-x^2-y^2)(4-x^2-y^2),
\end{split}
```

初始条件为 $[x(0),y(0)]=[0.95,0]$、$[0,1.05]$ 和 $[-2.5,0]$。

``````

``````{exercise}
:label: problem-systems-fitznag
⌨ [FitzHugh–Nagumo 方程](wiki:FitzHugh–Nagumo_model)是描述神经元重复放电的简单模型。方程如下：

```{math}
:numbered: false
\begin{split}
\frac{d v_1}{dt} &= - v_1(v_1-1)(v_1-a) - v_2 + I, \\
\frac{d v_2}{dt} &= \epsilon ( v_1 - \gamma v_2).
\end{split}
```

设 $v_1(0) = 0.5$、$v_2(0) = 0.1$、$a = 0.1$、$\epsilon = 0.008$、$\gamma = 1$。对下面给出的每个 $I$ 值，仿照 @demo-systems-coupledpendula 的方法，求解并绘制 $0\le t \le 600$ 上的解。解对 $I$ 的取值非常敏感，因此需要把要求的绝对误差容限和相对误差容限都改为 $10^{-9}$。在每种情形下，解都会很快趋近于周期振荡。

**(a)** $I = 0.05527,\quad$
**(b)** $I = 0.05683,\quad$
**(c)** $I = 0.0568385,\quad$
**(d)** $I = 0.05740$。

Baer 和 Erneux {cite}`baerSingularHopf1986` 对这一现象进行了研究。
``````
