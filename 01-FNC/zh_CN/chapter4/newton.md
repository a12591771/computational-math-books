---
numbering:
  enumerator: 4.3.%s
---
(section-nonlineqn-newton)=

# 牛顿法

牛顿法是求根问题的基石。我们通过 @demo-newton-line 中的例子介绍这一关键思想。

::::{prf:example} 牛顿法的几何解释
:label: demo-newton-line

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-newton-line-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-newton-line-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-newton-line-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_5xhf9fli&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_10eya0sd%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

用一般记号表示，给定根的近似值 $x_k$，我们可以用可微函数切线的经典公式构造 $f(x)$ 的一个**线性模型**，

```{math}
:label: tangentline
  q(x) = f(x_k) + f'(x_k)(x-x_k).
```

求 $q(x)=0$ 的根很简单。我们令下一个近似值满足条件 $q(x_{k+1})=0$，由此得到如下方法。

```{index} ! Newton's method
```

::::{prf:definition} 牛顿法
:label: definition-newtonsmethod
给定函数 $f$、它的导数 $f'$ 和初值 $x_1$，迭代定义

```{math}
:label: newton
  x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}, \qquad k=1,2,\ldots.
```

返回序列 $\{x_k\}$。
::::

## 收敛

@demo-newton-line 中的图像说明了牛顿迭代为何可能收敛到一个根：只要不断放大切点附近的图像，任意可微函数看起来都会越来越像它的切线。然而，牛顿迭代是否一定收敛，以及收敛速度如何，都远没有那么显然。要确定收敛速度，倒是相当直接。定义误差序列

```{math}
:label: errorseq
\epsilon_k = x_k - r , \quad k=1,2,\ldots,
```

其中，$r$ 是该序列的极限，且 $f(r)=0$。在 {eq}`newton` 中用 $\epsilon$ 值替换 $x$ 值，得到

```{math}
  \epsilon_{k+1}+r = \epsilon_k + r - \frac{f(r+\epsilon_k)}{f'(r+\epsilon_k)}.
```

假设 $|\epsilon_k|\to 0$；也就是说，误差最终会一直保持得任意小。于是，将 $f$ 在 $x=r$ 处作泰勒展开，得到

```{math}
  \epsilon_{k+1} = \epsilon_k - \frac{ f(r) + \epsilon_kf'(r) + \frac{1}{2}\epsilon_k^2f''(r) +
    O(\epsilon_k^3)}{ f'(r) + \epsilon_kf''(r) + O(\epsilon_k^2)}.
```

我们利用 $f(r)=0$ 这一事实，并进一步假设 $r$ 是单根，即 $f'(r)\neq 0$。于是

```{math}
\epsilon_{k+1} = \epsilon_k - \epsilon_k \left[ 1 + \dfrac{1}{2}\dfrac{f''(r)}{f'(r)} \epsilon_k
+ O(\epsilon_k^2)\right] \, \left[ 1 + \dfrac{f''(r)}{f'(r)}\epsilon_k + O(\epsilon_k^2)\right]^{-1}.
```

分母中的级数具有 $1/(1+z)$ 的形式。当 $|z|<1$ 时，它等于几何级数 $1-z+z^2-z^3 + \cdots$ 的极限。只保留最低阶项，得到

```{math}
\begin{align*}
\label{newtonerr}
\epsilon_{k+1} &= \epsilon_k - \epsilon_k \left[ 1 + \dfrac{1}{2}\dfrac{f''(r)}{f'(r)} \epsilon_k + O(\epsilon_k^2) \right] \, \left[ 1 - \dfrac{f''(r)}{f'(r)}
\epsilon_k + O(\epsilon_k^2) \right]\\
&= \frac{1}{2}\, \frac{f''(r)}{f'(r)} \epsilon_k^2 + O(\epsilon_k^3).
\end{align*}
```

::::{prf:observation}
渐近地看，牛顿法的每次迭代都会使误差大致平方。
::::

```{index} ! quadratic convergence
```

```{index} ! convergence rate; quadratic
```

::::{prf:definition} 二次收敛
:label: definition-quadraticconvergence
设序列 $x_k$ 收敛到极限 $x^*$。若误差序列 $\epsilon_k=x_k - x^*$ 满足

```{math}
:label: quadratic-convergence
  \lim_{k\to\infty} \frac{|\epsilon_{k+1}|}{|\epsilon_k|^2} = L
```

其中 $L$ 是正数，那么该序列就以**二次收敛**的方式收敛到这个极限。
::::

回想一下，若误差的对数—线性图趋向一条直线，就可以判断序列是线性收敛的。二次收敛时则不会出现这样的直线——收敛曲线会变得越来越陡。作为一个数值检验，注意到 $|\epsilon_{k+1}|\approx K |\epsilon_{k}|^2$ 意味着，当 $k\to\infty$ 时，

```{math}
:label: quadratictest
\begin{split}
  \log |\epsilon_{k+1}| & \approx 2 \log |\epsilon_{k}| + \log K,\\
    \frac{\log |\epsilon_{k+1}|}{\log |\epsilon_{k}|} &\approx 2 + \frac{\log K}{\log |\epsilon_{k}|} \to 2. 
\end{split}
```

::::{prf:example} 牛顿法的收敛性
:label: demo-newton-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-newton-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-newton-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-newton-converge-python
:::
```` 
`````

::::

```{index} roots; multiplicity of
```

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_tryyvehy&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_g7xtvr29%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

下面总结推导 {eq}`newtonerr` 中二次收敛时所作的假设：

1. 残差函数 $f$ 必须有足够多的连续导数，才能保证泰勒级数展开成立。通常会说 $f$ 具有足够的*光滑性*。这通常不是问题，但请参见 @problem-newton-alternate。
2. 我们要求 $f'(r)\neq 0$，也就是说，$r$ 必须是单根。请参见 @problem-newton-multiple，考察多重根的情形。
3. 我们假设迭代序列收敛，但在具体问题中，这一点并不容易保证。事实上，在求根问题中，找到一个能使牛顿迭代收敛的初值，往往是最具挑战性的一步。我们将在 {numref}`section-nonlineqn-quasinewton` 中尝试处理这个问题。

## 实现

牛顿迭代的实现见 {numref}`Function {number} <function-newton>`。它接受用于计算 $f$ 和 $f'$ 的函数，以及初值 $x_1$ 作为输入参数。初学编程的人常常想把 $f$ 和 $f'$ 直接写进代码，但有两个充分的理由不这样做。首先，每遇到一个新的求根问题，就得为它另写一份代码，造成大量重复。其次，你可能想对某个问题尝试多种求根算法；将问题的定义与求解算法分开，会让这项工作容易得多。

```{index} ! Julia; keyword function arguments
```

```{index} ! Julia; break
```

``````{prf:algorithm} newton
:label: function-newton

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-newton-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-newton-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-newton-python
:::
````
`````
``````

```{index} backward error, residual
```

{numref}`函数 {number} <function-newton>` 还处理了一个棘手的实际问题：何时停止迭代。它采用由三部分组成的判据。首先，它监测相邻两次根估计之差 $|x_k-x_{k-1}|$，并用这个量代替未知的误差 $|x_k-r|$。此外，它还监测残差 $|f(x_k)|$；残差等价于后向误差，在病态问题中也更容易控制（见 {numref}`section-nonlineqn-rootproblem`）。只要其中任一量足够小，迭代就会结束。最后，我们还需要防止迭代不收敛，因此，如果迭代次数超过上限，程序就会终止并发出警告。

::::{prf:example} 使用牛顿法
:label: demo-newton-usage

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-newton-usage-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-newton-usage-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-newton-usage-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_dm2gbvhf&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_ns3acbyk%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 练习

对练习 1–3，完成以下步骤。
  
**(a)** ✍ 将方程改写为求根的标准形式 $f(x) = 0$，并计算 $f'(x)$。

**(b)** ⌨ 绘制 $f$ 在给定区间上的图像，并确定该区间内有多少个根。

**(c)** ⌨ 像 @demo-newton-converge 中那样，使用原生求解器为每个根求一个参考值。

**(d)** ⌨ 使用 {numref}`函数 {number} <function-newton>` 求出每个根。

**(e)** ⌨ 对其中一个根，利用牛顿迭代序列中的误差，通过数值计算判断收敛是否大致为二次收敛。

``````{exercise}
:label: problem-newton-basic1
$x^2=e^{-x}$，区间为 $[-2,2]$
``````

``````{exercise}
:label: problem-newton-basic2
$2x = \tan x$, over $[-0.2,1.4]$
``````

``````{exercise}
:label: problem-newton-basic3
在区间 $[0.1, 2]$ 上求解 $\sin(\pi x) = 2x$
``````

---

``````{exercise}
:label: problem-newton-starting
⌨  在区间 $x \in [0.5,10]$ 上绘制函数 $f(x)=x^{-2} - \sin x$ 的图像。对每个初始值 $x_1=1,\, x_1=2,\,\ldots,\, x_1=7$，对 $f$ 应用 {numref}`函数 {number} <function-newton>`，并列表记录 $x_1$ 以及该方法求得的根。在哪种情况下，迭代收敛到的根不是离初始值最近的根？结合图像解释原因。
``````

``````{exercise}
:label: problem-newton-inverse
✍ 证明：若 $f(x)=x^{-1}-b$，其中 $b\ne 0$，则牛顿迭代收敛到根 $r=1/b$ 时，可以在不进行任何除法运算的情况下实现。
``````

``````{exercise}
:label: problem-newton-alternate
✍ 讨论：从 $x_1\ne 0$ 出发，用牛顿法求 $f(x) = \operatorname{sign}(x) \sqrt{|x|}$ 的根时会发生什么？（提示：将 $f(x)$ 和 $f'(x)$ 分别写成分段函数。）

``````

``````{exercise}
:label: problem-newton-multiple
对于重根，即 $f(r)=f'(r)=0$ 的情形，推导二次误差收敛并得到 {eq}`newtonerr` 的过程并不成立。

**(a)** ✍ 重新推导，证明在这种情况下且 $f''(r)\neq 0$ 时，误差一般只能线性收敛。 

**(b)** ⌨  使用 {numref}`函数 {number} <function-newton>`，从 $x_1=0,$ 开始求 $f(x) = e^{x+1} - 2 - x$ 的一个根，并绘制误差图，显示其线性收敛。
``````

``````{exercise}
:label: problem-newton-stopping
✍ 在 {numref}`函数 {number} <function-newton>` 以及其他地方，我们无法得到实际误差，因此用 $|x_k-x_{k-1}|$ 作为误差的近似指标，来判断何时停止迭代。请找出一个会让这个指标失效的例子；也就是说，找出一个序列 $\{x_k\}$，使得

```{math}
:numbered: false
\lim_{k\rightarrow \infty} (x_k-x_{k-1}) = 0,
```

但 $\{x_k\}$ 发散。（提示：你在微积分中见过这样的序列。）你不必证明这个序列是某个特定 $f$ 的牛顿法迭代序列，但这个例子确实说明了在代码中使用残差容差和安全阀的合理性。
``````