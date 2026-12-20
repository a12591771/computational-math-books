---
numbering:
  enumerator: 4.2.%s
---
(section-nonlineqn-fixed-point)=

# 不动点迭代

本节介绍求根问题的一种等价形式，称为*不动点问题*。

```{index} ! fixed-point problem
```

```{prf:definition} 不动点问题
:label: definition-fpproblem
给定函数 $g$，**不动点问题**是求一个值 $p$，称为**不动点**，使得 $g(p)=p$。
```

给定求根问题中的函数 $f$，我们可以定义 $g(x)=x-f(x)$。这样，$f(r)=0$ 蕴含 $g(r)=r$，反之亦然。实现这种变换的方法有无穷多种，例如对任意常数 $c$，取 $g(x)=x+cf(x)$。这个过程也可以反过来：给定 $g(x)$，我们可以定义 $f(x)=x-g(x)$。这样，$g(p)=p$ 蕴含 $f(p)=0$。

有一种极其简单的方法，可以尝试求任意给定函数 $g(x)$ 的不动点。

```{index} ! fixed-point iteration
```

````{prf:definition} 不动点迭代
:label: definition-fpiteration
给定函数 $g$ 和初值 $x_1$，定义

```{math}
:label: fixedpointiter
  x_{k+1} = g(x_k), \qquad k=1,2,\ldots.
```

如果数列 $x_1,x_2,\ldots$ 收敛，那么它收敛到 $g$ 的一个不动点。

````

这是我们遇到的第一个迭代算法例子：即使使用精确数值，它也永远无法真正得到答案。算法的思路是生成一个数列，并希望它收敛到正确结果；当我们确信数列已足够接近极限时，就停止迭代。

::::{prf:example} 不动点迭代
:label: demo-fp-spiral

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fp-spiral-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fp-spiral-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fp-spiral-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_991myqrx&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_m0x0jgjv%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 级数分析

在 @demo-fp-spiral 中，两次计算得到的迭代序列只有初值 $x_1$ 不同。显然，第一种情形生成的序列收敛到了某个不动点；而第二种情形生成的序列却发散了。[^finsample] 要揭示这两种情形的本质区别，最简单的方法是使用泰勒级数展开。

[^finsample]: 对一个无限序列，我们终究只能生成有限多个样本；原则上，这对该序列是否有极限或是否发散，完全不能保证什么。不过，在实际计算中，人们通常会假设序列中已确立的趋势会继续，并在可能的情况下，用严密的理论补充观测所得的经验。

假设不动点 $p$ 是迭代序列 $x_1,x_2,\ldots$ 的期望极限。用误差序列 $\epsilon_1,\epsilon_2,\ldots,$ 表示相关量往往更方便，其中 $\epsilon_k=x_k-p$。由 {eq}`fixedpointiter` 可得

```{math}
\begin{split}
  \epsilon_{k+1}+p = g( \epsilon_{k}+p ) = g(p) + g'(p) \epsilon_k + \frac{1}{2}g''(p) \epsilon_k^2 + \cdots,
\end{split}
```

假设 $g$ 至少有两个连续导数。但根据定义，$g(p)=p$，因此

```{math}
:label: fpconverge
  \epsilon_{k+1} = g'(p) \epsilon_k + O(\epsilon_k^2).
```

若迭代要收敛到 $p$，误差就必须趋于零。在这种情况下，我们可以忽略二阶项，并得出结论：$\epsilon_{k+1} \approx g'(p) \epsilon_k$。当 $|g'(p)|<1$ 时，这与收敛相符。然而，若 $|g'(p)| >1$，则可得出结论：误差必定增大而非趋于零，即使初始误差很小也一样。

```{prf:observation}
若 $g(x)$ 可微，且初始误差足够小、$|g'(p)|< 1$，则不动点迭代收敛到不动点 $p$。若 $|g'(p)| > 1$，则无论初值如何，迭代都会发散。
```

````{prf:example}
:label: example-fprate
在 @demo-fp-spiral 中，$g'(p)$ 的作用十分明显。这里 $g(x) = -x^2+5x-3.5$，$g'(x)=-2x+5$。第一个不动点约为 $2.71$，此处 $g'(p)\approx-0.42$，表明迭代收敛。第二个不动点约为 $1.29$，此处 $g'(p)\approx 2.42$，这与观察到的发散现象一致。
````

## 线性收敛

在计算中，我们通常不仅想知道迭代是否收敛，还想知道收敛速度，也就是误差趋于零的快慢。在其他条件相同的情况下，收敛越快越好，因为通常这样能缩短计算时间，更快达到所需的精度。

上面的级数分析预言：如果不动点迭代收敛，那么误差近似满足 $|\epsilon_{k+1}| = \sigma|\epsilon_k|$，其中 $\sigma = |g'(p)| < 1$。这是一种众所周知的收敛类型。

```{index} ! convergence rate; linear, ! linear convergence
```

````{prf:definition} 线性收敛
:label: definition-linearconvergence
设数列 $x_k$ 收敛到极限 $x^*$。如果误差数列 $\epsilon_k=x_k - x^*$ 满足

```{math}
:label: linearconvergence
  \lim_{k\to\infty} \frac{|\epsilon_{k+1}|}{|\epsilon_k|} = \sigma < 1,
```

那么该数列呈现{term}`线性收敛`。数 $\sigma$ 称为**收敛率**。
````

如果假设 {eq}`linearconvergence` 中的比值都等于 $\sigma$（即达到理想的线性收敛），那么 $|\epsilon_k| = C \sigma^k$。两边取对数，得到

```{math}
  \log |\epsilon_k| = k(\log \sigma) + (\log C).
```

这具有 $\log |\epsilon_k| = \alpha k + \beta$ 的形式，是一个线性关系。

```{prf:observation} 实际中的线性收敛
线性收敛的表现是：每次迭代都会使误差近似缩小一个固定因子，即收敛率 $\sigma$。在对数—线性坐标图上，误差点落在一条直线上，其斜率为收敛率的对数。这两种现象在迭代后期最为明显。
```

::::{prf:example} 不动点迭代的收敛性
:label: demo-fp-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fp-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fp-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fp-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_97dkntzb&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_kecwi01j%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 压缩映射

通过级数展开得到的收敛条件 $\sigma=|g'(p)|<1$，是一个更一般条件的特例。

```{index} ! Lipschitz condition
```

````{prf:definition}
:label: definition-lipschitz
如果函数 $g$ 在区间 $S\subset\real$ 上满足**利普希茨条件**，且常数为 $L$，那么对所有 $s,t\in S$，都有
  
```{math}
:label: lipschitz
    \bigl| g(s)-g(t) \bigr| \le L \bigl| s-t \bigr|.
```

如果 @lipschitz 中的条件成立，且 $L<1$，我们就称 $g$ 是 $S$ 上的**压缩映射**。
````

```{index} ! contraction mapping
```

可以证明，满足 {eq}`lipschitz` 的函数在 $S$ 上连续。压缩映射的基本思想是：经过 $g$ 的作用后，任意两点之间的距离都会缩小。由此可以得到一个关于不动点的重要结论。

````{prf:theorem} 压缩映射
:label: theorem-contraction
设函数 $g$ 在区间 $S$ 上满足 {eq}`lipschitz`，且 $L<1$；并且只要 $x\in S$，就有 $g(x) \in S$。那么，$S$ 中恰有一个 $g$ 的不动点 $p$。若 $x_1,x_2,\ldots$ 由不动点迭代 {eq}`fixedpointiter` 生成，且 $x_1 \in S$，则对所有 $k\ge1$，都有 $|x_k-p|\le L^{k-1} |x_1-p|$。
````

````{prf:proof}
:enumerated: false

（证明的一部分）首先证明，$S$ 中至多有一个不动点。设 $g(t)=t$ 且 $g(s)=s$，其中 $s,t\in S$。由 {eq}`lipschitz` 可得，$|s-t|=|g(s)-g(t)|\le L|s-t|$。当 $L<1$ 时，这只有在 $|s-t|=0$ 时才可能成立，因此 $s=t$。

现在设某个 $p\in S$ 满足 $g(p)=p$。根据不动点迭代的定义和 Lipschitz 条件，
  
```{math}
|x_{k+1} - p | = |g(x_k) - g(p)| \le L |x_k-p|,
```

这说明当 $k\to \infty$ 时，$x_k\to p$。要证明 $p$ 必定存在并完成证明，需要应用数列收敛的柯西理论，这超出了本书的范围。
````

由微积分基本定理可知，$g(s)-g(t)=\int_s^t g'(x)\, dx$。因此很容易得出：若对所有 $x$ 都有 $|g'(x)|\le L$，则 {eq}`lipschitz` 成立。于是：

::::{prf:corollary}
若对区间 $S$ 中的所有 $x$ 都有 $|g'(x)|\le L < 1$，则 @theorem-contraction 中的结论成立。
::::

@theorem-contraction 还有更强、更一般的结论。例如，可以证明，所有充分接近不动点的初值 $x_1$ 都会使迭代收敛。从算法角度看，不动点迭代的主要优点是极其容易应用。不过，我们马上就会发现，它远不是最快的方法。

## 练习

``````{exercise}
:label: problem-fixedpoint-simple
✍ 对下列各项，证明给定的 $g(x)$ 在给定的 $p$ 处有不动点，并利用 {eq}`fpconverge` 证明不动点迭代可以收敛到该不动点。

**(a)** $g(x) = 1 + x - \frac{1}{9}x^2$，$p=3$

**(b)** $g(x) = \pi + \frac{1}{4}\sin(x)$，$p=\pi$

**(c)** $g(x) = x+1-\tan(x/4)$，$p=\pi$
``````

``````{exercise}
:label: problem-fixedpoint-compute
⌨ 对上一题的每一项，从 $x_1=1$ 开始进行 25 次不动点迭代。绘制误差的对数—线性图，以验证线性收敛。然后利用误差的数值，确定 {eq}`linearconvergence` 中 $\sigma$ 的近似值。
``````

``````{exercise}
:label: problem-fixedpoint-stability
✍  对每种情形，证明给定的 $g(x)$ 在给定的 $p$ 处有一个不动点。然后用解析方法判断：如果初值足够接近该点，不动点迭代是否可能收敛到该点。

**(a)** $g(x) = 3+x-x^2$, $p=\sqrt{3}$

**(b)** $g(x) = \sqrt{1+x}$, $p=(1+\sqrt{5})/2$

**(c)** $g(x) = -\sqrt{1+x}$, $p=(1-\sqrt{5})/2$

**(d)** $g(x) = x+1-\tan(\pi x)$, $p=1/4$
``````

``````{exercise}
:label: problem-fixedpoint-spiral
在 @demo-fp-spiral 中，我们定义了 $g(x)=x-f(x)$，用来求多项式 $f(x)=x^2 - 4x + 3.5$ 的一个不动点。

**(a)** ✍ 为什么迭代会螺旋式地趋近不动点，而不是单调地趋近？（请参考级数分析。）

**(b)** ✍ 证明：如果 $\hat{g}(x) = (x^2+3.5)/4$，那么 $\hat{g}$ 的任一不动点都是 $f$ 的根。

**(c)** ⌨ 对 $\hat{g}$ 使用不动点迭代，尝试求出 $f$ 的两个根，并指出其中哪些情形（如果有）能够收敛。

**(d)** ✍ 对每个不动点，使用 {eq}`fpconverge` 解释 (c) 小题中的成功或失败。
``````

``````{exercise}
:label: problem-fixedpoint-root
✍ 正实数 $a$ 的 $m$ 次方根是下列函数的一个不动点：

```{math}
:numbered: false
g(x) = \frac{a}{x^{m-1}}.
```

对于哪些整数 $m>1$，$g$ 的不动点迭代会收敛（只要初值足够接近）？
``````

``````{exercise}
:label: problem-fixedpoint-degenerate
**(a)** ✍ 证明 $p=1/3$ 是 $g(x) = 2x-3x^2$ 的一个不动点。

**(b)** ✍ 求 $g'(1/3)$。这对 {eq}`fpconverge` 有什么影响？

**(c)** ⌨ 对 $g$ 使用不动点迭代，尝试收敛到 $p=1/3$。在对数—线性图上，收敛过程是否呈直线？
``````

``````{exercise}
:label: problem-fixedpoint-quasinewton
✍ 考虑以下迭代：

```{math}
:numbered: false
x_{k+1} = x_k - \frac{f(x_k)}{c}, \qquad k=0,1,\ldots.
```

假设 $f(p)=0$，且 $f'(p)>0$ 存在。求出使该迭代收敛到 $p$ 的一个或多个关于 $c$ 的条件。
``````
