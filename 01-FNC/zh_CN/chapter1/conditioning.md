---
numbering:
  enumerator: 1.2.%s
---
(section-intro-conditioning)=

# 问题与条件数

不妨想一想，你最近遇到过的最简单的数学问题是什么：给一个数加 1。形式上，我们把这个问题描述为函数 $f(x)=x+1$，其中 $x$ 是任意实数。

在计算机上，$x$ 将由它的浮点数对应值 $\fl(x)$ 表示。根据 {eq}`fpboundalt`，有 $\fl(x)=x(1+\epsilon)$，其中 $\epsilon$ 满足 $|\epsilon| < \macheps/2$。表示数值 1 时不会产生误差。

假设我们很幸运，加法运算恰好精确完成，没有产生额外误差。那么机器计算结果就是

```{math}
:label: plus1fp
  {y} = x(1+\epsilon)+1.
```

我们可以推导出这个结果的相对误差：

```{math}
:label: plus1relerr
  \frac{ |{y}-f(x)| }{ |f(x)| } = \frac{ |(x+\epsilon x+1) - (x+1)| }{ |x+1| }
  = \frac{ |\epsilon x| }{ |x+1| } .
```

如果分母很小，这个误差可能会相当大。事实上，只要让 $x$ 足够接近 $-1$，相对误差就可以任意大。这与 @demo-float-arithmetic 中发生的情况本质上相同。

```{index} ! subtractive cancellation
```

你可能在用有效数字进行科学计算时见过这种情况。假设所有结果都舍入到五位小数，然后将 $-1.0012$ 与 $1.0000$ 相加。结果是 $-0.0012$，用科学计数法表示为 $-1.2\times 10^{-3}$。注意，尽管两个操作数都精确到五位，但答案写出两位以上的数字毫无意义，因为题目提供的信息精度仅到小数点后四位。

这种现象称为**相消**，也称为有效数字损失。我们可以说，在从 $-1.0012$ 到 $-0.0012$ 的映射中，“丢失”了三位数字。一旦我们决定将所有数都舍入到固定的位数，就无法避免这种损失，*无论采用什么算法*。

:::{prf:observation} 相消
相消是指两个数相加或相减，所得结果的绝对值远小于这两个数的绝对值时发生的精度损失。它是浮点计算中导致误差急剧增大的最常见机制之一。
:::

在双精度下，所有数值都以约 16 位十进制有效数字表示；不过我们知道，减法消去可能会让其中一些数字变得毫无意义。

## 条件数

现在我们更一般地考察问题。和上面一样，我们用函数 $f$ 表示一个问题，它把实数数据 $x$ 映射为实数结果 $f(x)$。我们用 $f:\real \to \real$ 表示这种情形，其中 $\real$ 表示实数集。

在计算机上用浮点数近似求解问题 $f$ 时，数据 $x$ 会表示为浮点数值 $\tilde{x}=\fl(x)$。忽略其他所有误差来源，我们定义如下定量指标

```{math}
:label: condition1
   \frac{ \vphantom{\dfrac{\bigl|}{\bigl|}}\dfrac{|f(x)-f(\tilde{x})|}{|f(x)|} }{%
     \vphantom{\dfrac{\bigl|}{\bigl|}}\dfrac{|x-\tilde{x}|}{|x|} },
```

它是结果与数据的相对变化之比。回想一下，浮点运算给出 $\tilde{x}=x(1+\epsilon)$，其中 $|\epsilon|\le \macheps/2$，于是可以将这个表达式改写得更方便：

```{math}
:label: condition2
   \dfrac{\left|f(x)-f(x+\epsilon x)\right| } {|\epsilon f(x)|}.
```

最后，我们令 $\macheps\to 0$ 取极限，以理想化地描述完美计算机上的情形。

```{index} ! condition number; of a scalar function
```

::::{prf:definition} 条件数：标量函数
:label: definition-condition-number
标量函数 $f(x)$ 的相对{term}`条件数`为

```{math}
:label: condition
   \kappa_f(x) = \lim_{\epsilon\to 0} \dfrac{ |f(x)-f(x(1+\epsilon))| }{ |\epsilon f(x)| }.
```

::::

条件数是输出相对误差与输入相对误差之比。它只取决于问题和数据，与计算机或算法无关。

假设 $f$ 至少有一个连续导数，我们可以通过一些直接的变形来简化表达式 {eq}`condition`：

```{math}
:label: conditionderiv
\begin{split}
   \kappa_f(x) &= \lim_{\epsilon\to 0} \left| \dfrac{ f(x+\epsilon x) - f(x) }{ \epsilon f(x)}
   \right| \\
  &= \lim_{\epsilon\to 0}  \left| \dfrac{ f(x+\epsilon x) - f(x) }{ \epsilon x} \cdot  \frac{x}{f(x)}  \right| \\
   &= \left| \dfrac{ x f'(x)} {f(x)}  \right|.
\end{split}
```

现在回想起来，$x$ 的微小变化引起的 $f(x)$ 取值变化会涉及导数，这本来就不足为奇。事实上，如果我们衡量的是绝对变化而非相对变化，那么条件数就只是 $|f'(x)|$。

````{prf:example}
回到“加 1”问题，并稍作推广，令 $f(x)=x-c$，其中 $c$ 为常数。利用 {eq}`conditionderiv`，可得

```{math}
:label: condadd
\kappa_f(x)=\left| \frac{(x)(1)}{x-c} \right| = \left| \frac{x}{x-c}\right|.
```

```{index} subtractive cancellation
```

结果是相对变化 {eq}`plus1relerr` 除以扰动大小 $\epsilon$。当 $|x|\gg |x-c|$ 时，条件数很大。考虑到 $c$ 也可以为负数，这个结果既适用于加法，也适用于减法。此外，$x$ 和 $c$ 的作用是对称的；也就是说，如果扰动的是 $c$ 而不是 $x$，结果便是 $|c|/|x-c|$。
````

````{prf:example}
另一个基本运算是乘以常数：令 $f(x)=cx$，其中 $c\ne 0$。计算可得
  
```{math}
:label: condmult
\kappa_f(x) = \left| \dfrac{ x f'(x)} {f(x)}  \right| = \left| \frac{(x)(c)}{cx} \right| = 1.
```

由此可知，乘以实数后，结果的相对误差与数据的相对误差相同。换句话说，乘法不会像加法那样可能产生消去误差。
````

```{index} condition number; of elementary functions
```

主要初等函数的条件数见 {numref}`表 {number} <table-condition-functions>`。

```{list-table} 初等函数的相对条件数
:name: table-condition-functions
:header-rows: 1

* - 函数 
  - 条件数
* - $f(x) = x + c$ 
  - $\kappa_f(x) = \dfrac{\lvert x \rvert}{\lvert x+c\rvert}$ 
* - $f(x) = cx$
  - $\kappa_f(x) = 1$ 
* - $f(x) = x^p$ 
  - $\kappa_f(x) = \lvert p \rvert$
* - $f(x) = e^x$
  - $\kappa_f(x) = \lvert x \rvert$
* - $f(x) = \sin(x)$ 
  - $\kappa_f(x) = \lvert x\cot(x) \rvert$ 
* - $f(x) = \cos(x)$
  - $\kappa_f(x) = \lvert x\tan(x) \rvert$
* - $f(x) = \log(x)$
  - $\kappa_f(x) = \dfrac{1}{\lvert \log(x) \rvert}$
```

正如练习 @problem-conditioning-chain 要求你证明的那样，当两个函数 $f$ 和 $g$ 复合为 $h(x)=f(g(x))$ 时，复合函数的条件数为

```{math}
:label: condition-chain
\kappa_h(x) = \kappa_f(g(x)) \cdot \kappa_g(x).
```

(section-conditioning-errors)=

## 误差估计

回顾 {eq}`condition` 中将 $\kappa_f$ 定义为极限的方式。粗略地说，如果 $|\epsilon|$ 很小，我们预计

```{math}
\left| \dfrac{ f(x+\epsilon x) - f(x) }{ f(x)}  \right| \approx \kappa_f(x)\, |\epsilon|.
```

也就是说，只要数据 $x$ 受到微小扰动，结果中的相对扰动预计会被放大 $\kappa_f(x)$ 倍。

::::{prf:observation}
如果 $\kappa_f \approx 10^d$，那么由 $x$ 计算 $f(x)$ 时，预计最多会损失 $d$ 位十进制有效数字。
::::

条件数很大，说明误差可能无法与舍入误差保持相近的大小。当 $\kappa_f(x)$ 很大时，我们称这个问题条件较差，或称其为 {term}`ill-conditioned`（病态）；不过，这个术语并没有固定的阈值。

如果 $\kappa_f \approx 1/\macheps$，那么仅仅因为用有限精度表示数据 $x$，就可能导致结果的相对误差高达 100%。在当前机器精度下，这样的函数实际上无法计算。

````{prf:example}
考虑问题 $f(x)= \cos(x)$。根据上表，$\kappa_f(x) = |x \tan x|$。条件数 $\kappa$ 可能因两种不同的原因而变大：

- 如果 $|x|$ 很大，那么相对于 $x$ 很小的扰动，与 $1$ 相比仍可能很大。由于对所有 $x$ 都有 $|f(x)|\le 1$，这种扰动相对于结果也会很大。
- 当 $x$ 接近 $\pi/2$ 的奇数倍时，条件数会无界增长；此时 $f(x)=0$。在这种情况下，相对于非零的 $x$ 很小的扰动，相对于 $f(x)$ 却未必小。
````

你可能已经注意到，有些函数（例如平方根函数）的条件数可以小于 $1$。这意味着从输入到输出的过程中，相对变化会*变小*。不过，浮点运算中的每个结果仍会受到相对量级为 $\macheps$ 的舍入误差影响。实际上，$\kappa_f<1$ 与 $\kappa_f=1$ 并无区别。

## 多项式的根

大多数问题都有多个输入值和输出值，这会给条件数的形式化定义带来复杂性。这里不必纠结这些细节；我们仍然可以一次只考察一个数据值变化时某个输出值的变化。

````{prf:example}
:label: example-quad-root-cond
考虑求二次多项式的根这一问题，也就是求满足 $at^2+bt+c=0$ 的 $t$ 值。这里的数据是定义该多项式的系数 $a$、$b$ 和 $c$，问题的解则是两个根 $r_1$ 和 $r_2$（它们可能是复数）。用向量记号，我们可以形式化地写成 $f([a,b,c])=[r_1,r_2]$。

选取一个根 $r_1$，考察只改变首项系数 $a$ 时它会如何变化。这就得到一个标量函数 $f(a)=r_1$。从 $ar_1^2 + br_1 + c = 0$ 出发，在保持 $b$ 和 $c$ 不变的条件下，对 $a$ 作隐式微分：  

```{math}
r_1^2 + 2a r_1 \left(\frac{dr_1}{da}\right) + b \,\frac{dr_1}{da} = 0.
```

解出导数，得到
  
```{math}
:label: rootderiv1
\frac{dr_1}{da} = \frac{-r_1^2}{2a r_1 + b}. 
```

因此，问题 $f(a)=r_1$ 的条件数为

```{math}
:label: rootcond1
\kappa_f(a)  = \left|\frac{a}{r_1} \cdot \frac{dr_1}{da} \right| = \left| \frac{a r_1}{ 2a r_1 + b} \right|
= \left| \frac{r_1}{ r_1-r_2} \right|,
```

最后一步用到了求根公式： 

```{math}
|2ar_1 + b | = \left| \sqrt{b^2-4ac} \, \right| = |a(r_1 - r_2)|.
```

根据 {eq}`rootcond1`，根求解问题病态，当且仅当 $|r_1| \gg |r_1-r_2|$。对于 $r_2$，以及系数 $b$ 和 $c$ 的变化，也可以得到类似结论。
````

{numref}`例 %s <example-quad-root-cond>` 中的计算可以推广到更高次多项式。

:::{prf:observation}
当多项式的根彼此之间的距离远小于它们到原点的距离时，这些根相对于多项式系数的变化是病态的。
:::

根的条件数可以任意大。在极端情况下，如果根是重根，条件数在形式上为无穷大；这意味着根的变化量与系数的变化量之比无法得到有界估计。

::::{prf:example} 多项式根的条件性
:label: demo-condition-roots

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-condition-roots-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-condition-roots-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-condition-roots-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_yksu52q8&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_o9kdxmp3%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-conditioning-table

✍ 使用 {eq}`conditionderiv` 推导 {numref}`table-condition-functions` 中下列函数的相对条件数。

**(a)** $f(x) = x^p,\quad$
**(b)** $f(x) = \log(x),\quad$
**(c)** $f(x) = \cos(x),\quad$
**(d)** $f(x) = e^x$.
``````

``````{exercise}
:label: problem-conditioning-functions

✍ 使用链式法则 {eq}`condition-chain` 求给定函数的相对条件数。然后直接应用 {eq}`conditionderiv` 检查结果。

**(a)** $f(x) = \sqrt{x+5},\quad$
**(b)** $f(x) = \cos(2\pi x),\quad$
**(c)** $f(x) = e^{-x^2}.$
``````

``````{exercise}
:label: problem-conditioning-large

✍ 计算各函数的相对条件数，并找出所有满足 $\kappa_{f}(x)\to\infty$ 的 $x$ 值（包括 $x\to\pm\infty$ 时的极限）。

**(a)** $f(x) = \tanh(x),\quad$
**(b)** $f(x) = \dfrac{e^x-1}{x},\quad$
**(c)** $f(x) = \dfrac{1-\cos(x)}{x}.$
``````

``````{exercise}
:label: problem-conditioning-chain
✍ 设 $f$ 和 $g$ 是实值函数，其相对条件数分别为 $\kappa_f$ 和 $\kappa_g$。定义新函数 $h(x)=f\bigl(g(x)\bigr)$。证明：对于 $h$ 的定义域中的 $x$，$h$ 的相对条件数满足 {eq}`condition-chain`。
``````

``````{exercise}
:label: problem-conditioning-inverse

✍ 设函数 $f$ 的相对条件数为 $\kappa_f$，且 $f^{-1}$ 是它的反函数。证明：$f^{-1}$ 的相对条件数满足

```{math}
\kappa_{f^{-1}}(x) = \frac{1}{\kappa_f\Bigl( f^{-1}(x) \Bigr)},
```

前提是分母非零。
``````

``````{exercise}
:label: problem-quadrootcond
✍ 参照 {eq}`rootcond1` 的推导，导出二次方程 $ax^2+bx+c=0$ 的根在仅对 $b$ 作扰动时的相对条件数表达式。
``````

``````{exercise}
:label: problem-conditioning-doubleroot

设 $r_1(\epsilon)$ 和 $r_2(\epsilon)$ 分别是扰动后多项式 $x^2-(2+\epsilon)x+1$ 的较小根和较大根。当 $\epsilon\to 0$ 时，这两个根都趋于 $1$，也就是 $x^2-2x+1$ 的二重根。

**(a)** ✍/⌨ 使用计算机或计算器，制作一个表格：行对应 $\epsilon = 10^{-2}$、$10^{-4}$、$10^{-6}$、$\ldots$、$10^{-12}$，列依次为 $\epsilon$、$r_1(\epsilon)$、$r_2(\epsilon)$、$|r_1(\epsilon)-1|$ 和 $|r_2(\epsilon)-1|$。

**(b)** ✍ 证明 (a) 部分的观察结果满足

```{math}
:numbered: false
|r_k(\epsilon)-1| \approx C \epsilon^q, \quad k=1,2,
```

其中某个 $q$ 满足 $0<q<1$。（这表明，对扰动 $\epsilon$ 作分母的二重根相对条件数没有上界。）

``````

``````{exercise}
:label: problem-conditioning-root

✍ 将 {eq}`rootcond1` 推广到求 $n$ 次多项式 $p(x) = a_nx^n + \cdots + a_1 x + a_0$ 的根，并证明：若只扰动系数 $a_k$，根 $r$ 的相对条件数为

```{math}
:numbered: false
\kappa_r(a_k) = \left| \frac{a_k r^{k-1}}{p'(r)} \right|.
```
``````
