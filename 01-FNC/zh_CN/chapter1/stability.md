---
numbering:
  enumerator: 1.4.%s
---
(section-intro-stability)=

# 稳定性

```{index} ! stability
```

如果我们用计算机算法求解一个问题，却发现结果误差很大，可能会怀疑原数学问题的条件性较差。但算法本身也可能带来误差。如果算法结果中的误差超过了条件数所能解释的程度，我们就称该算法**不稳定**。

## 案例分析

在 {numref}`例 %s <example-quad-root-cond>` 中，我们说明了：当且仅当二次多项式 $ax^2 + b x+c$ 的两个根相对于其大小彼此接近时，求这两个根才是病态问题。因此，对于多项式

```{math}
:label: quadunstable
p(x) = (x-10^6)(x-10^{-6}) = x^2 - (10^6+10^{-6})x + 1,
```

求根是一个条件良好的问题。求这些根的一种显而易见的算法，是直接使用熟悉的求根公式：

```{math}
:label: quadform
x_1 = \frac{-b + \sqrt{b^2-4ac}}{2a}, \qquad
x_2 = \frac{-b - \sqrt{b^2-4ac}}{2a}.
```

``````{prf:example} 求根公式的不稳定性
:label: demo-stability-quadbad

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-quadbad-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-quadbad-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-quadbad-python
:::
```` 
`````
``````

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_4ug49ukm&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_y3pcfiws%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

```{index} subtractive cancellation
```

@demo-stability-quadbad 表明，历史悠久的求根公式在有限精度下是一种*不稳定*的求根方法。根本身对数据或算术运算并不敏感；导致误差大幅增长的是我们选择的特定计算路径。

我们可以找出另一种避免相消误差的计算路径，来验证这一结论。利用 {eq}`quadform` 做一点代数运算，就能得到另一个公式 $x_1x_2=c/a$。因此，已知一个根 $r$ 后，我们用 $c/ar$ 计算另一个根；这一步只涉及乘法和除法，不会造成数值问题。

``````{prf:example} 二次公式的稳定替代算法
:label: demo-stability-quadgood

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-quadgood-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-quadgood-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-quadgood-python
:::
```` 
`````
``````

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_bnng2ukz&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_fgo2o818%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

使用实数和精确运算时，@demo-stability-quadbad 与 @demo-stability-quadgood 中的算法是等价的。然而，如果每一步的结果都受到机器表示误差的扰动，那么误差的影响可能会因具体的运算顺序而大不相同；这可由链式法则 {eq}`condition-chain` 解释。

::::{prf:observation}
问题 $f(x)$ 的敏感性只由 $\kappa_f$ 决定，而算法的敏感性则取决于各个步骤的条件数。
::::

这种情况看起来似乎复杂得令人无从下手。不过，我们习以为常的基本运算——例如 {numref}`table-condition-functions` 中列出的运算——在大多数情形下都是良态的。例外通常出现在 $|f(x)|$ 远小于 $|x|$ 时，但并非所有这类情形都会带来麻烦。最常见的罪魁祸首是简单的相消误差。

判断算法不稳定的一种实用方法是：结果的精度远低于问题条件性所能解释的程度。通常，应当用答案已知的测试问题，或已知其他程序能够很好求解的问题，来检验算法，从而发现可能的不稳定性。本书后续将介绍不同类型的问题中不稳定性的若干具体表现。

## 后向误差

如果问题 $f(x)$ 的条件性较差，那么仅仅把数据舍入为浮点数，就可能导致结果发生很大变化。因此，期望任何算法 $\tilde{f}$ 都满足 $\tilde{f}(x)\approx f(x)$、从而具有较小误差，并不现实。不过，我们还可以用另一种方式刻画误差，将它作为一种有用的替代度量。我们不问“答案是否足够接近正确答案？”，而是问“所回答的问题是否足够接近正确的问题？”

```{index} ! backward error
```

:::{prf:definition} 后向误差
:label: definition-backward-error
设 $\tilde{f}$ 是问题 $f$ 的一个算法。令 $y=f(x)$ 为精确结果，$\tilde{y}=\tilde{f}(x)$ 为算法给出的近似结果。如果存在一个值 $\tilde{x}$，使得 $f(\tilde{x}) = \tilde{y}$，那么 $\tilde{y}$ 的相对**后向误差**为

```{math}
:label: backwarderror
\frac{ |\tilde{x}-x| } { |x| }. 
```

绝对后向误差为 $|\tilde{x}-x|$。
:::

后向误差衡量的是原始数据需要改变多少，才能使算法得到的结果恰好由这些改变后的数据产生。{numref}`fig-backwarderror` 展示了这种情形。

```{figure} figures/backwarderror.svg
:name: fig-backwarderror
后向误差是原始数据与恰好产生计算结果的数据之间的差。
```

``````{prf:example} 后向误差
:label: demo-stability-roots

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-roots-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-roots-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-roots-python
:::
```` 
`````
``````

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_y6dxnlam&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_2xcm0icy%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

对于病态问题，小后向误差是我们所能期望的最好结果。不必深究形式化细节，只需知道：如果一种算法总能产生小后向误差，那么它就是稳定的。但反过来并不总成立：有些稳定算法也可能产生较大的后向误差。

::::{prf:example}
:label: example-stability-notbs
一种稳定但非后向稳定的算法，是用浮点数计算我们熟悉的函数 $f(x)=x+1$。如果 $|x|<\macheps/2$，那么计算结果为 $\tilde{f}(x)=1$，因为 $1$ 与 $1+\macheps$ 之间没有浮点数。因此，满足 {eq}`backwarderror` 的实数 $\tilde{x}$ 只有一个可能的取值：$\tilde{x}=0$。但此时 $|\tilde{x}-x|/|x|=1$，这表明后向误差高达 100%！
::::

## 练习

``````{exercise}
:label: problem-stability-trig

这两个公式

```{math}
:numbered: false
f(x)=\frac{1-\cos(x)}{\sin(x)}, \quad g(x) = \frac{2\sin^2(x/2)}{\sin(x)},
```
在数学上等价，但它们对应的计算算法在浮点运算中的表现可能大不相同。

**(a)** ✍ 利用 {eq}`conditionderiv` 求 $f$ 的相对条件数。（由于 $f$ 与 $g$ 等价，$g$ 的条件数也相同。）证明当 $x\to 0$ 时，该条件数趋近于 1。（因此，应该能够在零点附近准确地计算这个函数。）

**(b)** ⌨ 用四次基本运算计算 $f(10^{-6})$。利用 {numref}`Table {number} <table-condition-functions>`，制作一张类似 @demo-stability-quadbad 中的表格，列出每一步基本运算的结果以及该步的条件数值。

**(c)** ⌨ 对 $g(10^{-6})$ 重复 (b) 的步骤。计算 $g(10^{-6})$ 需要六个基本运算。

**(d)** ✍ 根据 (b) 和 (c)，$f(10^{-6})$ 的数值更准确，还是 $g(10^{-6})$ 的数值更准确？
``````

``````{exercise}
:label: problem-stability-expm1

令 $f(x) = \frac{e^x-1}{x}$.

**(a)** ✍ 求条件数 $\kappa_f(x)$。在 $-1\le x \le 1$ 上，$\kappa_f(x)$ 的最大值是多少？

**(b)** ⌨ 使用“显然”的算法

``` julia
(exp(x) - 1) / x
```

计算 $x=10^{-2},10^{-3},10^{-4},\ldots,10^{-11}$ 时的 $f(x)$。

**(c)** ⌨ 根据麦克劳林级数的前 8 项构造第二种算法，即

```{math}
:numbered: false
f(x) \approx p(x) = 1 + \frac{1}{2!}x + \frac{1}{3!}x^2 + \cdots + \frac{1}{8!}x^7.
```

在与 (b) 相同的 $x$ 值处计算该算法。

**(d)** ⌨ 制作一张表，列出两个算法的相对差随 $x$ 的变化。哪种算法更准确？为什么？
``````

``````{exercise}
:label: problem-stability-acosh

⌨ 函数

```{math}
:numbered: false
x = \cosh(y) = \frac{e^y + e^{-y}}{2}
```

可以求逆，从而得到 $\operatorname{acosh}(x)$ 的公式：

```{math}
:label: acosh
y = \operatorname{acosh}(x) = -\log\bigl(x-\sqrt{x^2-1}\bigr).
```

对于以下步骤，定义 $y_i=4i$，并令 $x_i=\cosh(y_i)$，其中 $i=1,\dots,4$。因此，$y_i=\operatorname{acosh}(x_i)$。

**(a)** 求计算 $f(x) = \operatorname{acosh}(x)$ 的相对条件数。（可以使用 {eq}`acosh`，也可以查阅微积分教材中的 $f'$ 公式。）计算所有 $x_i$ 处的 $\kappa_f$。（你会发现，这些输入处的 $\kappa$ 都小于 20，因此条件良好。）

**(b)** 对所有 $i$，用 {eq}`acosh` 计算 $f(x_i)$ 的近似值，并计算结果的相对精度。为什么有些结果如此不准确？

**(c)** 另一种公式是

```{math}
:label: acosh2
y = 2\log\left(\sqrt{\frac{x+1}{2}} + \sqrt{\frac{x-1}{2}}\right).
```

对所有 $i$，再次应用 {eq}`acosh2` 计算 $f(x_i)$ 的近似值，并计算结果的相对精度。
``````

``````{exercise}
:label: problem-stability-samplevar

⌨（接续 @problem-algorithms-samplevar。改编自 {cite}`highamAccuracyStability2002`。）样本方差公式 {eq}`samplevar` 的一个缺点是：计算 $s^2$ 之前，必须先求出 $\overline{x}$，这意味着要对数据遍历两次。有些统计学教材给出一个只需遍历一次的公式：

```{math}
:numbered: false
\begin{split}
s^2 &= \frac{1}{n-1} \left( u - \tfrac{1}{n}v^2 \right),\\
u & = \sum_{i=1}^n x_i^2, \\
v &= \sum_{i=1}^n x_i.
\end{split}
```

将这个公式分别用于以下三个数据集，并将每个数据集作为 `x` 输入。它们的方差都恰好等于 1：

```{math}
:numbered: false
\{ 10^6, 1 + 10^6, 2 + 10^6 \}, \quad \{ 10^7, 1 + 10^7, 2 + 10^7 \}, \quad \{ 10^8, 1 + 10^8, 2 + 10^8 \}.
```

解释计算结果。（记得在代码中使用科学记数法，例如用 `1e6` 表示 $10^6$。）
``````
