---
numbering:
  enumerator: 6.1.%s
---
(section-ivp-basics)=

# 初值问题基础

```{index} ! initial-value problem
```

::::{prf:definition} 初值问题：标量
:label: definition-scalarivp
标量一阶{term}`初值问题`（IVP）是
  
```{math}
:label: IVP
\begin{split}
   u'(t) &= f(t,u(t)), \qquad a \le t \le b,  \\
  u(a) &=u_0.
\end{split}
```

我们称 $t$ 为**自变量**，称 $u$ 为**因变量**。如果 $u'=f(t,u)=g(t)+u h(t)$，则该微分方程是**线性的**；否则，它是**非线性的**。

初值问题的**解**是函数 $u(t)$，它使 $u'(t)=f\bigl(t,u(t)\bigr)$ 和 $u(a)=u_0$ 同时成立。
::::

当 $t$ 表示时间时，我们有时用 $\dot{u}$（读作“u 点”）代替 $u'$。

::::{prf:example}
  设 $u(t)$ 表示时刻 $t$ 的种群数量。我们作理想化处理，允许 $u$ 取任意实数值（而不只是整数）。假设单位种群数量、单位时间内的出生率为常数，则
  
```{math}
\frac{d u}{d t} = k u, \qquad u(0)=u_0
```

其中 $k>0$。这个线性方程的解为 $u(t)=e^{kt}u_0$，表示种群呈指数增长。

更现实的模型会考虑有限资源对种群增长的限制。假设死亡率与种群数量成正比，这反映了种群内部的竞争。于是

```{index} ! logistic equation
```

```{math}
:label: logistic
  \frac{d u}{d t} = ku - ru^2, \qquad u(0)=u_0.
```

这就是**逻辑斯蒂方程**。尽管模型较为粗略，它在种群模型中仍然很有用。与种群模型相关的解具有如下形式：
  
```{math}
  u(t) = \frac{k/r}{ 1 + \left( \frac{k}{r u_0} - 1 \right) e^{-k t} }.
```

当 $k,r,u_0>0$ 时，解从初始种群数量 $u_0$ 平滑地趋向一个有限值 $k/r$，竞争将种群数量限制在这一水平。
::::

线性问题可以用积分表示求解。定义*积分因子* $\rho(t) = \exp\bigl[\int -h(t)\, dt \bigr]$，便可由下式推导出解：

```{math}
  \rho(t) u(t) = u_0 + \int_a^t \rho(s) g(s) \, ds.
```

不过，许多情况下所需的积分无法用闭式表达。某些非线性常微分方程（例如可分离变量方程）也可能有简短的求解公式，但其中的积分或许很难计算。更常见的情况是，解没有解析公式。

未知解可以含有高阶导数。例如，**二阶常微分方程**常写成 $u''(t)=f\bigl(t,u,u'\bigr)$。要完全确定一个二阶初值问题（IVP）的解，需要在初始时刻给出两个条件。正如我们将在 {numref}`section-ivp-systems` 中看到的，我们总能把高阶初值问题改写成一阶形式，因此这里只讨论一阶问题。

## 数值解

::::{prf:example} 求解初值问题
:label: demo-basics-first

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-basics-first-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-basics-first-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-basics-first-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_kt0yiaoe&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_gxdc1eq8%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 存在唯一性

有些简单的初值问题并非在所有时刻都有解。

::::{prf:example} 有限时奇点
:label: demo-basics-sing

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-basics-sing-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-basics-sing-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-basics-sing-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_2wys0ix8&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_b52ezgpt%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

我们还可以构造一个有多个解的初值问题。

````{prf:example}
  函数 $u(t)=t^2$ 和 $u(t)\equiv 0$ 都满足微分方程 $u'=2\sqrt{u}$ 以及初始条件 $u(0)=0$。因此，相应的初值问题有多个解。
````

下面这个标准定理给出了一个容易检验的条件，满足该条件就能保证解存在且唯一。不过，这并不是最一般的此类条件，因此有些解唯一的问题无法用它来识别。下面只陈述定理，不给出证明。

````{prf:theorem} 存在唯一性
:label: theorem-existunique

若导数 $\frac{\partial f}{\partial u}$ 存在，且对所有 $a\le t \le b$ 和所有 $u$，$\left|\frac{\partial f}{\partial u}\right|$ 都有一个常数上界 $L$，则初值问题 {eq}`IVP` 在 $t\in [a,b]$ 上有唯一解。
````

## 一阶初值问题的条件性

```{index} condition number; of initial-value problems
```

在数值计算中，我们必须关注初值问题的条件性。对于式 {eq}`IVP` 中的初值常微分方程问题，有两个关键量可以看作问题数据：函数 $f(t,u)$ 和初值 $u_0$。讨论数值的扰动比讨论函数的扰动容易，因此我们将重点考察 $u_0$ 对解的影响，并引用下面这个定理（不提供证明）。值得庆幸的是，该定理的条件与 @theorem-existunique 完全相同。

````{prf:theorem} 对初值的依赖
:label: theorem-depIC
若导数 $\frac{\partial f}{\partial u}$ 存在，且对所有 $a\le t \le b$ 和所有 $u$，$\left|\frac{\partial f}{\partial u}\right|$ 都有一个常数上界 $L$，则满足初始条件 $u(a)=u_0+\delta$ 的方程 $u'=f(t,u)$ 的解 $u(t;u_0+\delta)$ 满足
  
```{math}
:label: depIC
\left\|u(t;u_0+\delta)-u(t;u_0)\right\|_\infty \le |\delta| e^{L(b-a)}
```

对所有充分小的 $|\delta|$，上述结论成立。
````

初值问题的数值解会有误差，而这些误差可以看作对精确解的扰动。@theorem-depIC 给出了初始时刻扰动下解的无穷范数（即逐点）绝对条件数的上界 $e^{L(b-a)}$。不过，对于某个具体问题，这个上界可能会严重高估实际敏感度。

::::{prf:example} 初值问题的条件性
:label: demo-basics-cond

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-basics-cond-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-basics-cond-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-basics-cond-python
:::
```` 
`````

::::

一般来说，受到扰动后，解可能偏离原轨迹、趋近原轨迹，也可能在原轨迹附近振荡。我们暂且不深入讨论这些行为及其对数值方法的影响，留待后面的章节再谈。

## 习题

``````{exercise}
:label: problem-basics-lipschitz
✍ 对每个初值问题，判断它是否满足 @theorem-depIC 的条件。若满足，求 $L$ 的最小可能值。

**(a)** $f(t,u) = 3 u,\; 0 \le t \le 1$

**(b)** $f(t,u) = -t \sin(u),\; 0 \le t \le 5$

**(c)** $f(t,u) = -(1+t^2) u^2,\; 1 \le t \le 3$

**(d)** $f(t,u) = \sqrt{u},\; 0 \le t \le 1$
``````

``````{exercise}
:label: problem-basics-usage
⌨ 对上一题中的每个常微分方程，假设在给定区间上 $u$ 的初值为 $1$。按照 @demo-basics-first 求解相应的初值问题，并绘制解的图像。
``````

``````{exercise}
:label: problem-basics-intfactor
✍ 使用积分因子，以解析形式求解每个问题。

**(a)** $u' = -t u,\ 0 \le t \le 5,\ u(0) = 2$

**(b)** $u' - 3 u = e^{-2t},\ 0 \le t \le 1,\  u(0) = 5$
``````

``````{exercise}
:label: problem-basics-existence
✍ 考虑初值问题 $u'=u^2$、$u(0)=\alpha$。

**(a)** @theorem-existunique 是否适用于这个问题？

**(b)** 证明 $u(t) = \dfrac{\alpha}{1-\alpha t}$ 是该初值问题的一个解。

**(c)** 这个解一定在所有 $t\in[0,1]$ 上存在吗？

``````

```{index} logistic equation
```

``````{exercise}
:label: problem-basics-logistic
⌨ 使用 @demo-basics-first 中的方法，计算带收获项的 [logistic 方程](wiki:Logistic_function#Logistic_differential_equation) 的解 $x(t)$，

```{math}
:numbered: false
x' = k (S-x)(x-M), \qquad 0\le t \le 10,
```

其中 $k=S=1$、$M=0.25$，初始条件为 $x(0)=0.9M$、$1.1M$、$1.5M$、$0.9S$、$1.1S$、$3S$。将所有解画在同一张图上，并取 $0\le x \le 3$。（注意：其中一个解会触发警告，无法计算到 $t=10$，但仍可将它画出来。）
``````

``````{exercise}
:label: problem-basics-attractors
⌨ **(a)** 使用 @demo-basics-first 中的方法，求解初值问题 $u'=u\cos(u) + \cos(4t)$、$0\le t \le 10$、$u(0) = u_0$，其中 $u_0 = -2,-1.5,-1,\ldots,1.5,2$。将所有解画在同一张图上。 

**(b)** (a) 中的所有解最终都会趋于两种周期振荡之一。将精度取到两位有效数字，求出区间 $(-1,1)$ 内使选定的长期解发生变化的 $u_0$ 值。（这需要反复试算，每次都缩小 $u_0$ 的取值范围。）

``````

``````{exercise}
:label: problem-basics-caffeine
⌨ 实验表明（见 {cite}`newtonPlasmaSalivary1981`），口服 300 mg 咖啡因——比如一大杯滴滤咖啡所含的剂量——会使血浆中的咖啡因浓度升至约 8 $\mu{\rm g}$/mL。此后，咖啡因按一级动力学代谢，半衰期约为 6 小时（不过这个速率因人而异，差别可能很大）。我们可以用下式描述在半小时内饮用一杯饮料所造成的咖啡因浓度变化

```{math}
:numbered: false
x'(t) = -kx + C(t),\quad x(0)=0,
```

其中 $k=\log(2)/6$，并且

```{math}
:numbered: false
C(t) =
\begin{cases}
16, & 0\le t \le 0.5, \\
0, & t > 0.5.
\end{cases}
```

求解这个初值问题，并绘制 12 小时内的咖啡因浓度曲线。然后令 $k=\log(2)/8$（半衰期为 8 小时），再绘制一次解。
``````

``````{exercise}
:label: problem-basics-skydiver
⌨ 跳伞者速度 $v(t)$ 的一个合理模型为

```{math}
:numbered: false
\frac{dv}{dt} = -g + \frac{k(t)}{m}v^2,  \quad v(0)=0,
```

其中 $g=9.8 \text{ m/sec}^2$ 是重力加速度，$m$ 是跳伞者连同降落伞的质量，$k$ 则量化空气阻力的影响。在美国空军学院，训练跳伞从约 1200 m 的高度开始；当 $t<13$ 时，$k=0.4875$，当 $t\ge 13$ 时，$k=29.16$。（这只是一个过度简化的模型；参见 {cite}`meadeDifferentialEquations1999`。） 

**(a)** 求解 80 kg 学员在 $t\in [0,200]$ 上的速度初值问题，并绘制解的曲线。

**(b)** 截至时刻 $t$ 的总下落距离为 $\displaystyle\int_0^t v(s)\, ds$。使用 {numref}`函数 {number} <function-intadapt>` 计算并绘制学员高度随时间的变化曲线。

**(c)** 在 (b) 中，你应该已经发现高度会变成负值。使用 {numref}`函数 {number} <function-secant>` 准确确定学员何时到达地面。
``````
