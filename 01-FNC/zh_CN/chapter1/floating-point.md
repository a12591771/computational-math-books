---
numbering:
  enumerator: 1.1.%s
---
(section-intro-floating-point)=

# 浮点数

实数集 $\real$ 在两种意义下都是无限的：它无界，而且连续。在大多数实际计算中，后一种无限性比前一种影响大得多，因此我们先来关注这一点。

```{index} ! floating-point numbers
```

::::{prf:definition} 浮点数
:label: definition-float
**浮点数**集 $\float$ 由零以及所有下列形式的数构成：

```{math}
:label: floatpoint
  \pm (1 + f) \times 2^n,
```

```{index} see: mantissa; significand
```

```{index} ! significand
```

其中，$n$ 是称为**指数**的整数，$1+f$ 是**有效数**，且

```{math}
:label: mantissa
  f = \sum_{i=1}^d b_i \, 2^{-i}, \qquad b_i\in\{0,1\},
```

这里 $d$ 是固定的整数，称为二进制**精度**。
::::

式 {eq}`mantissa` 用二进制形式将有效数表示为 $[1,2)$ 中的一个数。等价地，

```{math}
:label: fp-integer
f = 2^{-d}\, \sum_{i=1}^{d} b_{i} \, 2^{d-i} = 2^{-d} z
```

其中 $z$ 是集合 $\{0,1,\ldots,2^d-1\}$ 中的整数。因此，从 $2^n$ 起到 $2^{n+1}$ 之前，恰有 $2^d$ 个属于 $\float$ 的等距数。

````{prf:example}
:label: example-float-2bits
设 $d=2$。在 {eq}`floatpoint` 中取 $n=0$，得到

$$
1 + \frac{0}{4}, \: 1 + \frac{1}{4}, \: 1 + \frac{2}{4}, \: 1 + \frac{3}{4}.
$$

这些是 $\float$ 在半开区间 $[1,2)$ 中仅有的元素，相邻元素的间距为 $\tfrac{1}{4}$。 

取 $n=1$，上面列表中的每个数都扩大一倍；取 $n=-1$，则每个数都缩小为一半。这样分别得到 $[2,4)$ 和 $[1/2,1)$ 中的浮点数。相邻数之间的间距也分别扩大一倍和缩小为一半。
````

注意，$\float$ 中大于 1 的最小元素是 $1+2^{-d}$，我们将它与 1 的差称为*机器 epsilon*。[^macheps]

[^macheps]: 不同参考资料对机器 epsilon、机器精度和单位舍入误差这几个术语的用法并不一致，但这些差异对我们的讨论没有实质影响。

```{index} ! machine epsilon, unit roundoff
```

::::{prf:definition} 机器 epsilon
:label: definition-macheps
对于二进制精度为 $d$ 位的浮点数集，**机器 epsilon**（或*机器精度*）为 $\macheps = 2^{-d}$。
::::

我们把舍入函数 $\fl(x)$ 定义为：将实数 $x$ 映射到 $\float$ 中与它最近的数。在区间 $[2^n,2^{n+1})$ 内，相邻浮点数之间的距离为 $2^n\macheps=2^{n-d}$。因此，每个实数 $x \in [2^n,2^{n+1})$ 到某个 $\float$ 中的数的距离都不超过 $2^{n-d-1}$。于是，$|\fl(x)-x| \le \tfrac{1}{2}(2^{n-d})$，从而得到以下界

```{math}
:label: fpbound
\frac{|\fl(x)-x|}{|x|} \le \frac{2^{n-d-1}}{2^n} =  \tfrac{1}{2}\macheps.
```

换句话说，每个实数都能以一致有界的相对精度表示。对于负数 $x$，不等式 {eq}`fpbound` 同样成立。在练习 @problem-fp-fprelative 中，你需要证明，与此等价的表述是

```{math}
:label: fpboundalt
  \fl(x)=x(1+\epsilon) \quad \text{for some $|\epsilon|\le \tfrac{1}{2}\macheps$.}
```

$\epsilon$ 的值取决于 $x$，但通常不显式写出这种依赖关系。

## 精度与准确度

```{index} significant digits
```

把 {eq}`floatpoint` 和 {eq}`mantissa` 改写成十进制形式，或许会更容易理解：

$$
\pm \left(b_0 + \sum_{i=1}^d b_i \, 10^{-i} \right) \times 10^n = \pm (b_0.b_1b_2\cdots b_d) \times 10^n,
$$

其中每个 $b_i$ 都属于 $\{0,1,\ldots,9\}$，且 $b_0\neq 0$。这不过是用 $d+1$ 位有效数字表示的科学计数法。例如，普朗克常数取七位有效数字时为 $6.626068\times 10^{-34}$ m${}^2\cdot$kg/sec。若只把末位数字从 $8$ 改为 $9$，相对变化为

$$
\frac{0.000001\times 10^{-34}}{6.626068\times 10^{-34}} \approx 1.51\times 10^{-7}.
$$

因此，我们说这个常数给出了 7 位十进制精度。要把它与“精确到小数点后 40 位”区分开来。浮点数的一大优点是，相对精度不受物理单位选择的影响。例如，用 eV$\cdot$sec 表示时，普朗克常数为 $4.135668\times 10^{-15}$，仍有 7 位有效数字，但小数点后只有 21 位。

浮点数精度的原理相同，只不过计算机更偏好二进制而非十进制。浮点数的**精度**始终为 $d$ 位二进制数字，这意味着实数的分辨率由 {eq}`fpbound` 给出。

```{index} ! accuracy (relative vs. absolute)
```

很容易把精度和**准确度**混淆，尤其是在查看计算机上的计算结果时。每个结果都用 $d$ 个二进制位计算并表示，但这些位未必都能准确表示我们想要的值。设 $x$ 是我们关心的数，$\tilde{x}$ 是它的近似值。$\tilde{x}$ 的**绝对准确度**为

```{math}
|\tilde{x} - x|,
```

而**相对准确度**为

```{math}
\frac{|\tilde{x} - x|}{|x|}.
```

绝对准确度的单位与 $x$ 相同，相对准确度则无量纲。我们还可以用**准确位数**来表示相对准确度，以 10 为底计算：

```{math}
:label: sigdig
-\log_{10} \left| \frac{\tilde{x}-x}{x} \right|.
```

我们通常将这个值向下取整为整数，不过，说“将近七位”或“十位半”也有意义。

(demo-float-accuracy)=

::::{prf:example} 绝对准确度与相对准确度

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-float-accuracy-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-float-accuracy-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-float-accuracy-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_kc227kat&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_bdf3koc0%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D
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

## 双精度

```{index} machine epsilon; in double precision, IEEE 754
```

如今，大多数数值计算都遵循 **IEEE 754** 标准。该标准定义了**单精度**格式，其中小数部分 $f$ 有 $d=23$ 个二进制位；还定义了更常用的{term}`双精度`格式，其中 $d=52$。在双精度格式中，

```{math}
:label: doubleprec
\macheps = 2^{-52} \approx 2.2\times 10^{-16}.
```

我们常说双精度浮点数约有 16 位十进制数字。52 位有效数与 1 位符号位和 11 位二进制位组合，用来表示 {eq}`floatpoint` 中的指数 $n$；因此，每个浮点数总共占 64 位二进制位。

::::{prf:example} 浮点数表示
:label: demo-float-double

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-float-double-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-float-double-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-float-double-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_i43ihhvy&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_18rbflyi%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D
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

我们对 $\float$ 的理论描述没有限制指数的范围，但在双精度下，指数范围为 $-1022\le n \le 1023$。因此，最大数略小于 $2^{1024}\approx 2\times 10^{308}$，这对大多数应用已经足够。理论上应当更大的结果称为*上溢*，实际计算会得到 `Inf`。类似地，最小正数为 $2^{-1022}\approx 2\times 10^{-308}$；比它更小的数称为*下溢*，其结果为零。[^denormalized]

[^denormalized]: 实际上，还有一些更小的*非规格化数*，但它们的精度较低；我们不讨论这些细节。

请注意，$\macheps=2^{-52}$ 与 $2^{-1022}$ 有本质区别：前者是 1 与紧邻其上的双精度数之间的距离，后者则是最小正双精度数。前者关乎相对精度，后者关乎绝对精度。接近零时，我们总得转而考虑绝对精度，因为相对于零，任何有限误差都是无穷大的。

```{index} NaN
```

还有一个双精度数值得一提：**NaN**，意为**非数**（Not a Number）。它是 $0/0$ 这类未定义算术运算的结果。

## 浮点运算

```{index} floating-point numbers
```

计算机使用浮点数进行算术运算，并返回浮点数结果。我们假设，对于 $+$、$-$、$\times$、$/$、$\sqrt{\quad}$ 等实函数，都存在相应的机器运算。这里不讨论具体细节，只假设每次基本机器运算产生的浮点结果，其相对误差都不超过 $\macheps$。例如，若 $x$ 和 $y$ 属于 $\float$，那么对机器加法 $\oplus$，有如下误差界

```{math}
\frac{ |(x \oplus y)-(x+y)| }{ |x+y| } \le \macheps.
```

因此，算术运算中的相对误差与浮点数表示本身的相对误差基本相同。不过，按这些规则运算，有时会得到令人不安的结果。

::::{prf:example} 浮点运算中的怪现象
:label: demo-float-arithmetic

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-float-arithmetic-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-float-arithmetic-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-float-arithmetic-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_v4qqt6ue&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_0tp9riwg%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D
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

看待 @demo-float-arithmetic 有两种方式。一方面，两种算法得到的结果相差不到 $1.2\times 10^{-16}$，这个差值非常小——不仅按日常标准来看很小，相对于各个绝对值都接近 1 的运算数而言也很小。另一方面，这个差值竟与精确结果本身一样大！下一节将把这一观察形式化并推广。在此之前，请记住：浮点计算的结果未必精确。

::::{prf:observation}
用浮点数计算时，不应指望两个数学上等价的结果完全相等；我们只能期待它们彼此相对接近。
::::

## 习题

```{important}
标有 ✍ 的习题旨在手算或借助简单计算器完成。标有 ⌨ 的习题旨在使用计算机求解。
```

``````{exercise}
:label: problem-float-d4
✍ 考虑由 {eq}`floatpoint` 和 {eq}`mantissa` 定义的浮点数集合 $\float$，其中 $d=4$。

**(a)** 实数区间 $[1/2,4]$（包括端点）中有多少个 $\float$ 的元素？

**(b)** 距实数 $1/10$ 最近的 $\float$ 中的元素是什么？（提示：先找出包含 $1/10$ 的区间 $[2^n,2^{n+1})$，再列出 $\float$ 中所有可能的候选值。）

**(c)** 不属于 $\float$ 的最小正整数是什么？（提示：指数取何值时，浮点数之间的间距会大于 1？）
``````

``````{exercise}
:label: problem-fp-fprelative
✍ 证明 {eq}`fpbound` 与 {eq}`fpboundalt` 等价。也就是说，先证明 {eq}`fpbound` 推出 {eq}`fpboundalt`，再单独证明 {eq}`fpboundalt` 推出 {eq}`fpbound`。
``````

``````{exercise}
:label: problem-fp-pi

⌨ 比 @demo-float-accuracy 中使用的 22/7 好得多的 $\pi$ 的有理数近似有很多。对下面的每个近似，求其绝对精度和相对精度，并求准确数字的位数（向下取整）。 

**(a)** 355/113

**(b)** 103638/32989
``````

```{index} IEEE 754
```

``````{exercise}
:label: problem-fp-ieee

✍ IEEE 754 **单精度**规定，在 {eq}`mantissa` 的有效数 $1+f$ 中，$f$ 使用 23 个二进制位表示。单精度数占用的存储空间较少，运算速度也比双精度数快，因此适用于对精度要求较低的应用。（Julia 以类型 `Float32` 支持单精度数。）

**(a)** 用十进制表示时，这个系统中大于 $1$ 的最小单精度数是多少？

**(b)** 不是单精度数的最小正整数是多少？（参见 @problem-float-d4 的提示。）
``````

``````{exercise}
:label: problem-fp-nextfloat

⌨ *(Julia 专用)* Julia 定义了函数 `nextfloat`，用于给出给定数的下一个更大的浮点数。`floatmax()` 后面的下一个浮点数是什么？`-Inf` 后面的下一个浮点数是什么？
``````