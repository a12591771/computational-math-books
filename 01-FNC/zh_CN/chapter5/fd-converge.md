---
numbering:
  enumerator: 5.5.%s
  heading_1: true
---
(section-localapprox-fd-converge)=

# 有限差分的收敛性

```{index} finite differences
```

上一节中，所有基于等距节点的有限差分公式都会随着节点间距 $h$ 趋于零而收敛。不过要注意，在区间 $[a,b]$ 上离散化一个函数时，我们取 $h=(b-a)/n$，因此 $n=(b-a)/h=O(h^{-1})$。当 $h\to 0$ 时，所需节点总数会无限增长。所以，我们希望在仍能达到可接受精度的前提下，尽可能增大 $h$。

```{index} ! truncation error; of a finite-difference formula
```

::::{prf:definition} 有限差分公式的截断误差
:label: definition-truncationfd
对于权重为 $a_{-p},\ldots,a_{q}$ 的有限差分方法 {eq}`fdformula`，**截断误差**为

```{math}
:label: truncFD
\tau_f(h) = f'(0) - \frac{1}{h} \sum_{k=-p}^{q} a_k f(kh).
```

若 $\tau_f(h)\to 0$（当 $h\to 0$ 时），则称该方法**收敛**。
::::

虽然这里仅在 $x=0$ 处度量截断误差，也可以在其他 $x$ 处定义截断误差。对于求二阶导数的差分公式，只需相应地将定义中的 $f''(0)$ 纳入即可。

{numref}`section-localapprox-finitediffs` 中给出的所有有限差分公式都是收敛的。

````{prf:example}
:label: example-fd-converge-FD11
由 $(f(h)-f(0))/h$ 给出的前向差分公式 {eq}`forwardFD11` 满足

```{math}
:label: fd1trunc
\begin{split}
\tau_f(h) &= f'(0) - \frac{ f(h)-f(0)}{h} \\
&=f'(0) - h^{-1} \left[ \bigl( f(0) + h f'(0) + \tfrac{1}{2}h^2f''(0)+ \cdots \bigr) - f(0) \right] \\
& = -\frac{1}{2}h f''(0) + O(h^2).
\end{split}
```

主要结论是：当 $h\to 0$ 时，截断误差为 $O(h)$。
````

## 精度阶

我们尤其关心收敛公式中 $\tau_f\to 0$ 的速度。

```{index} ! order of accuracy; of a finite-difference formula
```

::::{prf:definition} 有限差分公式的精度阶
:label: definition-orderfd
若有限差分公式的截断误差满足 $\tau_f(h)=O(h^m)$，其中 $m$ 为正整数，则称 $m$ 为该公式的**精度阶**。
::::

因此，{numref}`Example {number} <example-fd-converge-FD11>` 中的前向差分公式精度阶为 1，即它是**一阶精度**的。在其他条件相同的情况下，精度阶越高越好，因为 $m$ 越大，$O(h^m)$ 越快趋于零。一般来说，在有限差分公式中使用更多函数值（即增加 {eq}`fdformula` 中权重的个数）会提高精度阶；{numref}`table-FDcenter` 和 {numref}`table-FDforward` 展示了这一点。

准确阶数通过将 $\tau_f$ 在 $h=0$ 处展开为泰勒级数，并只保留首项来计算。[^trunc]

[^trunc]: “截断误差”一词源于这样的想法：有限差分公式是有限的，因此必须截断级数表示，因而不可能对所有函数都完全准确。

````{prf:example}
:label: example-fd-converge-FD12
我们来计算中心差分公式 {eq}`centerFD12` 的截断误差：
  
```{math}
:label: fd2trunc
\begin{split}
  \tau_f(h) &= f'(0) - \frac{ f(h)-f(-h)}{2h}\\
  &= f'(0) - (2h)^{-1} \left[ \bigl( f(0) + h f'(0) + \tfrac{1}{2}h^2f''(0)+ \tfrac{1}{6}h^3f'''(0)+ O(h^4) \bigr) \right.\\
  &\qquad - \left.  \bigl( f(0) - h f'(0) + \tfrac{1}{2}h^2f''(0) - \tfrac{1}{6}h^3f'''(0)+O(h^4) \bigr) \right] \\
  &= -(2h)^{-1} \left[ \tfrac{1}{3}h^3f'''(0) + O(h^4) \right] = O(h^2).
\end{split}
```

因此，该方法的准确阶数为 2。
````

::::{prf:example} 有限差分的收敛性
:label: demo-fdconverge-order12

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fdconverge-order12-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fdconverge-order12-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fdconverge-order12-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ippatuaf&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_ax2aqv08%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 稳定性

有限差分公式的截断误差 $\tau_f(h)$ 由一个首项 $O(h^m)$ 主导，其中 $m$ 为整数。该误差随 $h\to 0$ 而减小。不过，我们还没有考虑舍入误差的影响。为尽量简化讨论，我们来考察前向差分公式

```{math}
\delta(h) = \frac{f(x+h)-f(x)}{h}.
```

```{index} machine epsilon
```

当 $h\to 0$ 时，尽管 $f(x+h)$ 和 $f(x)$ 的值未必接近零，它们的差却趋于零。这正是发生相消误差的典型情形！事实上，当 $h\to 0$ 时，有限差分公式本质上是病态的。具体来说，回忆一下，计算 $f(x+h)-f(x)$ 这一问题的条件数为

```{math}
\kappa(h) = \frac{ \max\{\,|f(x+h)|,|f(x)|\,\} }{ |f(x+h)-f(x) | },
```

这意味着计算结果的相对误差约为 $\kappa(h) \macheps$。因此，我们实际算得的 $\delta$ 数值为

```{math}
\begin{split}
\tilde{\delta}(h) &= \frac{f(x+h)-f(x)}{h}\, (1+\kappa(h)\macheps) \\
&= \delta(h) + \frac{ \max\{\,|f(x+h)|,|f(x)|\,\} }{ |f(x+h)-f(x) | }\cdot \frac{f(x+h)-f(x)}{h} \cdot \macheps.
\end{split}
```

因此，当 $h\to 0$ 时，

```{math}
\bigl| \tilde{\delta}(h) - \delta(h) \bigr| = \frac{ \max\{\,|f(x+h)|,|f(x)|\,\} }{ h}\,\macheps \sim  |f(x)|\, \macheps\cdot h^{-1}.
```

将截断误差和舍入误差合并，得到

```{math}
:label: FDround
\bigl|  f'(x) - \tilde{\delta}(h) \bigr| \le \bigl| \tau_f(h) \bigr| + \bigl|f(x) \bigr|\, \macheps \, h^{-1}.
```

```{index} subtractive cancellation
```

方程 {eq}`FDround` 表明，随着 $h$ 减小，截断误差 $\tau$ 会趋于零；但由于相减消去，舍入误差反而会*增大*。当 $h$ 取某个值时，这两项误差的大小大致相等。此时

```{math}
\bigl|f(x)\bigr|\, \macheps\, h^{-1} \approx C h, \quad \text{or} \quad h \approx K \sqrt{\rule[0.05em]{0mm}{0.4em}\macheps},
```

其中常数 $K$ 取决于 $x$ 和 $f$，但与 $h$ 无关。总之，对于一阶有限差分方法，节点间距的最优值与 $\macheps^{\,\,1/2}$ 成正比。（这一观察解释了 {numref}`函数 {number} <function-fdjac>` 中 `δ` 的取值。）

对于截断阶为 $m$ 的方法，相减消去的细节略有不同，但结论可以推广。

::::{prf:observation}
在存在舍入误差的情况下，使用 $m$ 阶有限差分方法进行计算时，节点间距的最优值满足

```{math}
:label: FDtruncbalance
h_\text{opt} \approx \macheps^{\,\,1/(m+1)},
```

总误差的最优值约为 $\macheps^{\,\, m/(m+1)}$。
::::

换一种说法，对于一阶公式，我们最多只能期待获得约一半的机器有效数字精度。随着 $m$ 增大，我们能越来越充分地利用机器所能提供的精度。与低阶方法相比，高阶有限差分方法效率更高，也更不易受到舍入误差的影响。

::::{prf:example} 有限差分中的舍入误差
:label: demo-fdconverge-round

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fdconverge-round-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fdconverge-round-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fdconverge-round-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_o07y7rbl&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_i1fsob3d%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

``````{exercise}
:label: problem-fdconverge-observed
⌨ 对 $f(x)=\cos(x^3)$，计算 $f'(4\pi/5)$ 的中心二阶有限差分近似，其中 $h=2^{-1},2^{-2},\ldots,2^{-8}$。在双对数图上绘制误差随 $h$ 的变化，并与二阶收敛作图比较。
``````

``````{exercise}
:label: problem-fdconverge-derivation
✍ 推导公式 {eq}`backwardFD11` 的截断误差 $\tau_{f}(h)$ 在 $h=0$ 处泰勒级数展开的前两个非零项。
``````

``````{exercise}
:label: problem-fdconverge-fwd2
✍ 计算 {numref}`table-FDforward` 第二行所定义的有限差分公式的截断误差 $\tau_{f}(h)$ 的泰勒级数展开中的首个非零项（包括系数）。
``````

``````{exercise}
:label: problem-fdconverge-fwd3
✍ 计算 {numref}`table-FDforward` 第三行所定义的有限差分公式的截断误差 $\tau_{f}(h)$ 的泰勒级数展开中的首个非零项（包括系数）。
``````

``````{exercise}
:label: problem-fdconverge-center2
✍ 证明公式 {eq}`centerFD22` 是二阶精度的。
``````

``````{exercise}
:label: problem-fdconverge-muc
✍ 推导有限差分公式的另一种方法是**未定系数法**。从 {eq}`fdformula` 出发，

```{math}
:numbered: false
f'(x) \approx \frac{1}{h}\sum_{k=-p}^q a_k f(x+kh),
```

将每个 $f(x+k h)$ 在 $h=0$ 处展开成级数。收集各次幂 $h$ 的系数后，得到

```{math}
:numbered: false
\frac{1}{h} \sum_{k=-p}^q a_k f(x+kh) = \frac{b_0}{h} + b_1 f'(x) + b_2 f''(x)h + \cdots,
```

其中

```{math}
:numbered: false
b_i = \sum_{k=-p}^q k^i a_k.
```

为了使结果尽可能接近 $f'(x)$，我们施加以下条件 

```{math}
:numbered: false
b_0 = 0,\, b_1=1,\, b_2=0,\, b_3=0,\,\ldots,\,b_{p+q}=0.
```

这就得到一个关于权重的线性方程组。

**(a)** 取 $p=q=2$，写出关于 $a_{-2}$、$a_{-1}$、$a_0$、$a_1$、$a_2$ 的方程组。

**(b)** 验证 {numref}`table-FDcenter` 中相应一行的系数满足你在 (a) 中写出的方程。

**(c)** 用待定系数法推导 $p=1$、$q=2$ 时的有限差分公式。
``````
