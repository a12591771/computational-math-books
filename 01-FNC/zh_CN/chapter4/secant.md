---
numbering:
  enumerator: 4.4.%s
---
(section-nonlineqn-secant)=

# 基于插值的方法

从实际应用的角度看，牛顿法的一大缺点是需要在 {numref}`函数 {number} <function-newton>` 中提供 $f'$。这不仅给编程带来不便，还需要额外的计算时间。不过，我们可以不使用 $f'$，只需注意一个简单却容易被忽略的事实：

```{prf:observation}
 如果某一步的结果本来就是近似值，那么这一步也完全可以近似完成。
```

我们把这称为*近似中的近似原则*。

在牛顿法的语境下，近似中的近似原则始于这样一个观察：使用 $f'$ 是为了构造与切线相对应的线性近似 $q(x)$，再用 $q(x)$ 的根定义序列中的下一次迭代。我们可以改用另一种线性近似，从而避免计算 $f'$ 的值。

::::{prf:example} 割线法的图像解释
:label: demo-secant-line

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-secant-line-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-secant-line-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-secant-line-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ojtahqms&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_aepcyxih%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

@demo-secant-line 中的例子展示了{term}`割线法`。割线法通过最近两次根的估计值构造线性近似，并求出该近似的根。也就是说，给定先前的近似值 $x_1,\ldots,x_k$，将经过 $\bigl(x_{k-1},f(x_{k-1})\bigr)$ 和 $\bigl(x_k,f(x_k)\bigr)$ 的直线定义为线性模型函数：

```{math}
:label: secantmodel
q(x) = f(x_k) + \frac{f(x_k)-f(x_{k-1})}{x_k-x_{k-1}}(x-x_k).
```

令 $q(x_{k+1})=0$，解出 $x_{k+1}$，即可得到下面的迭代公式。

```{index} ! secant method
```

:::{prf:definition} 割线法
:label: definition-secant
给定函数 $f$ 和两个初始值 $x_1$、$x_2$，定义

```{math}
:label: secant
x_{k+1} = x_k - \frac{f(x_k)(x_k-x_{k-1})}{f(x_k)-f(x_{k-1})}, \quad k=2,3,\ldots.
```

返回序列 $\{x_k\}$。
:::

割线法的实现见 {numref}`函数 {number} <function-secant>`。

``````{prf:algorithm} 割线法
:label: function-secant

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-secant-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-secant-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-secant-python
:::
````
`````
``````

## 收敛性

从图形上看，割线通常不如切线那样能准确地逼近 $f$。这会怎样影响收敛性？

和之前一样，令 $\epsilon_k = x_k-r$ 表示连续各次根近似的误差，并假设 $r$ 是单根。如果初始误差很小，那么经过冗长但直接的泰勒展开可知，最低阶项为

```{math}
:label: secanterr
\epsilon_{k+1} \approx \frac{1}{2}\frac{f''(r)}{f'(r)} \epsilon_k \epsilon_{k-1}.
```

我们可以有根据地猜测

```{math}
\epsilon_{k+1} = c (\epsilon_k)^\alpha, \quad \epsilon_k = c (\epsilon_{k-1})^\alpha, \ldots, \qquad \alpha>0,
```

那么，{eq}`secanterr` 就变为

```{math}
:label: secantexponents
\left[ \epsilon_{k-1}^{\alpha} \right]^{\,\alpha} \approx C \epsilon_{k-1}^{\alpha+1}
```

其中 $C$ 是未知常数。把近似关系当作等式处理，只有当指数相等时才能求解，即 $\alpha^2 = \alpha+1$。这个方程唯一的正根是黄金分割比，

```{math}
  \alpha = \frac{1+\sqrt{5}}{2} \approx 1.618.
```

```{index} ! superlinear convergence
```

```{index} ! convergence rate; superlinear
```

因此，割线法中的误差按 $\epsilon_{k+1} = c (\epsilon_k)^\alpha$ 收敛，其中 $1<\alpha<2$。

::::{prf:definition} 超线性收敛
:label: definition-superlinearconvergence
设数列 $x_k$ 收敛到极限 $x^*$。如果误差数列 $\epsilon_k=x_k - x^*$ 满足

```{math}
:label: superlinear-convergence
  \lim_{k\to\infty} \frac{|\epsilon_{k+1}|}{|\epsilon_k|^\alpha} = L
```

其中常数 $\alpha >1$、$L>0$，那么该数列以速率 $\alpha$ {term}`超线性收敛`。
::::

二次收敛是超线性收敛的一种特殊情形。粗略地说，我们预期

```{math}
\begin{align*}
\label{superlinear-rate}
\log |\epsilon_{k+1}| & \approx \alpha (\log |\epsilon_k|) + \log L, \\
\frac{\log |\epsilon_{k+1}|}{\log |\epsilon_k|} & \approx \alpha + \frac{\log L}{\log |\epsilon_k|} \to \alpha,
\end{align*}
```

当 $k\to\infty$ 时成立。

::::{prf:example} 割线法的收敛性
:label: demo-secant-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-secant-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-secant-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-secant-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ibdtwmgt&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_6phma84d%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

从误差随迭代次数 $k$ 的变化来看，割线法的收敛速率严格介于线性收敛与二次收敛之间，因此慢于牛顿法。不过，按迭代次数比较误差，未必是最好的比较方式。

我们分析求根方法时，常假设大部分计算时间都花在计算用户定义的函数 $f$ 和 $f'$ 上。（我们的简单例子和练习大多不符合这一假设，但许多实际应用确实如此。）从这个角度看，牛顿法每次迭代都需要计算两次函数值：$f(x_k)$ 和 $f'(x_k)$。相比之下，割线法每次迭代虽然 *使用* 两个函数值 $f(x_k)$ 和 $f(x_{k-1})$，但只需要 *计算* 一个新的函数值。注意，{numref}`函数 {number} <function-secant>` 会保留一个先前计算的函数值，而不是重新计算它。

现在设 $|\epsilon_k|=\delta$。粗略地说，牛顿法每进行两次工作（即两次函数求值），误差就降到 $\delta^2$。如果把误差的改善平均分摊到这两步中，使用

```{math}
\delta^2 = \bigl( \delta^{\sqrt{2}} \bigr)^{\!\sqrt{2}},
```

那么，按每次函数求值来衡量，牛顿法的收敛速率似乎应为 $\sqrt{2}\approx 1.41$。这实际上低于割线法相应的约 $1.62$。

```{prf:observation}
如果用函数求值次数衡量计算工作量，那么割线迭代比牛顿法收敛得更快。
```

割线法在实践中不仅比牛顿法更容易使用，而且效率也更高——这可真是难得的双赢！

## 反插值

```{index} interpolation; by polynomials
```

割线法在每次迭代中都会构造一个线性模型函数，使它插值于 $f$ 的图像上最近得到的两个点。两点确定一条直线，所以这看起来是合理的选择。但随着迭代推进，为什么只用最近的*两个*点？多用几个点又意味着什么？

如果用一个多项式插值三个点，就会得到唯一的二次函数。遗憾的是，抛物线与 $x$ 轴可能有零个、一个或两个交点，因此下一次根的估计值该如何定义，可能会有些棘手。另一方面，如果把抛物线侧过来，它的图像与 $x$ 轴恰好只有一个交点，这正好可以用来定义下一次根的估计值。

由此可以想到，令 $q(y)$ 为通过点 $(y_{k-2},x_{k-2})$、$(y_{k-1},x_{k-1})$ 和 $(y_k,x_k)$ 的二次插值函数，其中所有 $i$ 都满足 $y_i=f(x_i)$，并令 $x_{k+1}=q(0)$。按这种方式定义的过程（给定三个初始估计值）称为**反二次插值**。这里不推导冗长的公式，而是演示如何用 `fit` 完成插值步骤，从而进行反二次插值。

::::{prf:example} 逆二次插值
:label: demo-secant-iqi

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-secant-iqi-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-secant-iqi-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-secant-iqi-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_wcptepw5&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_1606z3oz%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 区间夹逼

与牛顿法类似，割线法和逆二次插值法都不能保证收敛。要构造一种（几乎）万无一失的算法，还需要一个新的关键思路。

如果 $f$ 在区间 $[a,b]$ 上连续，且 $f(a)f(b)<0$——也就是说，$f$ 在该区间上变号——那么根据微积分中的介值定理，$f$ 在区间内至少有一个根。如果我们得到一个新的根的估计 $c\in(a,b)$，那么无论 $f(c)$ 是正还是负，它的符号都与某个端点处函数值的符号不同。（当然，如果 $f(c)$ 等于零，问题就解决了！）因此，$[a,c]$ 或 $[c,b]$ 中必有一个区间也包含根。这样，我们不仅能保留一个个根的估计，还能始终维护一个包含根的区间。

最好的算法会把快速收敛的方法与区间夹逼所提供的保证结合起来。例如，假设某次迭代从一个夹逼区间开始。依次列出逆二次插值估计、割线估计和当前区间的中点，然后选取列表中第一个落在当前区间内的点。用能夹住根的子区间替换当前区间，再开始新一轮迭代。这就是 **Brent 法**的基本思路。它是一种非常成功的求根算法。

## 习题

习题 1–3 均完成以下步骤。
  
**(a)** ✍ 将方程改写为求根的标准形式 $f(x) = 0$。

**(b)** ⌨ 绘制 $f$ 在给定区间上的图像，并确定区间内有几个根。

**(c)** ⌨ 为每个根找一个参考值。

**(d)** ⌨ 为每个根确定一个根的包围区间。然后以包围区间的端点为初值，使用 {numref}`函数 {number} <function-secant>` 求出每个根。

**(e)** ⌨ 对其中一个根，利用所得数列中的误差，数值判断其收敛速度是否看起来介于线性收敛与二次收敛之间。

``````{exercise}
:label: problem-secant-basic1
$x^2=e^{-x}$，区间为 $[-2,2]$
``````

``````{exercise}
:label: problem-secant-basic2
$2x = \tan x$，区间为 $[-0.2,1.4]$
``````

``````{exercise}
:label: problem-secant-basic3
$\sin(\pi x) = 2x$，区间为 $[0.1, 2]$
``````

---

``````{exercise}
:label: problem-secant-initial
⌨ 利用图像近似找出函数 $f(x)=x^{-2}-\sin(x)$ 在区间 $[0.5,10]$ 内的所有根。然后为每个根找一对初始点，使得 {numref}`函数 {number} <function-secant>` 收敛到该根。
``````

``````{exercise}
:label: problem-secant-linear
✍ 用解析方法证明：对于线性函数，无论如何选取初值，割线法都能一步收敛。
``````

``````{exercise}
:label: problem-secant-stuck
✍ 一般来说，当 $x_{k}=x_{k-1}$ 时，割线法公式 {eq}`secant` 无法使用。不过，如果 $f$ 是二次多项式，即 $f(x)=ax^2+bx+c$，就会出现一种特殊情况。
``````

**(a)** 证明在这种情况下，割线法的更新公式可以化简为一个在 $x_{k}=x_{k-1}$ 时也有定义的公式。 

**(b)** 证明 (a) 中得到的 $x_{k+1}$ 与对 $f$ 在 $x_k$ 处应用牛顿法一步所得的结果相同。
``````

``````{exercise}
:label: problem-secant-fibonacci
✍ 令 $f(x)=x^2$。证明：如果 $1/x_1$ 和 $1/x_2$ 都是正整数，并且采用割线迭代，那么数列 $1/x_1,1/x_2,1/x_3,\ldots$ 是斐波那契数列，也就是说，它们满足 $x_{k+1}=x_k+x_{k-1}$。
``````

``````{exercise}
:label: problem-secant-derivation
✍ 详细推导如何由 {eq}`secant` 得到 {eq}`secanterr`。
``````

``````{exercise}
:label: problem-secant-iqi
⌨ 编写函数 `iqi(f, x1, x2, x3)`，给定三个初始估计值，通过逆二次插值求 $f$ 的一个根。用方程 $x^2=e^{-x}$ 测试该函数，求区间 $[0,2]$ 内的一个根。
``````