---
numbering:
  enumerator: 9.7.%s
---
(section-globalapprox-improper)=

# 反常积分

```{index} improper integral
```

当积分区间无界，或被积函数本身无界时，我们称该积分为*反常积分*。反常积分给数值计算带来了特殊的挑战。

## 无穷区间

当积分区间为 $(-\infty,\infty)$ 时，被积函数必须在 $x \to \pm \infty$ 时衰减，反常积分才会有限。这就带来了截断积分区间的可能：

```{math}
:label: infiniteinterval
\int_{-\infty}^{\infty} f(x)\, dx \approx  \int_{-M}^{M} f(x)\, dx.
```

我们可以用梯形公式或自适应积分器等方法，对这个积分作有限离散化。不过，这种方法可能效率不高。

::::{prf:example}
:label: example-improper-slowdecay
考虑函数 $f(x)=1/(1+x^2)$ 的积分：

$$
  \int_{-\infty}^\infty \frac{1}{1+x^{2}}\, dx = \pi.
$$

这种情况下，我们可以轻松估计截断对结果的影响。当 $M$ 较大时，

$$
\int_M^\infty f\,dx \approx \int_M^\infty x^{-2}\,dx =  M^{-1}.
$$

对区间 $(-\infty,-M)$ 上的积分，同样的估计也成立。举例来说，若要达到八位有效数字的精度，就需要取 $M > 2 \times 10^8$ 进行截断。
::::

## 双指数变换

为了优于直接截断，我们希望让函数衰减得更快。实际做法是进行变量代换 $x(t)$。如果当 $|t| \to \infty$ 时，$|x(t)|$ 增长得很快，那么 $f(x(t))$ 关于 $t$ 的衰减就会比它关于 $x$ 的衰减更快。

一种实现这一点的方法是采用

```{math}
:label: DEquadtrans1
  x(t) = \sinh\left(  \sinh t \right).
```

注意到当 $t \rightarrow \pm\infty$ 时，其渐近行为为

```{math}
:label: sinh-asymp
  \left| \sinh(t) \right| \sim \frac{1}{2} e^{ |t| },
```

可知在同样的极限下，

$$
x(t) \approx \pm \frac{1}{2} \exp\left( \frac{1}{2} e^{ |t| } \right).
$$

```{index} ! double exponential transformation
```

因此，{eq}`DEquadtrans1` 常称为**双指数变换**。

根据链式法则，

```{math}
:label: DEquadchain1
\begin{split}
\int_{-\infty}^\infty f(x)\, dx &= \int_{-\infty}^\infty f(x(t))\frac{dx}{dt}\, dt \\
  &= \int_{-\infty}^\infty f(x(t))\, \cosh\left( \sinh t \right)  \cosh t  \, dt.
\end{split}
```

链式法则引入的指数项呈双重指数增长，但新变量下 $f$ 衰减得更快，足以抵消这种增长。

::::{prf:example} 通过变量变换加快衰减
:label: demo-improper-decay
再次考虑 {numref}`例 %s <example-improper-slowdecay>` 中的 $f(x)=1/(1+x^2)$，其中 $x(t)$ 由 {eq}`DEquadtrans1` 给出。当 $t\to\infty$ 时，

$$
f(x(t)) \approx x^{-2} \approx 4 \exp\left( -e^{t} \right).
$$

{eq}`DEquadchain1` 中的链式法则项变为

$$
\cosh\left( \sinh t \right)  \cosh t
\approx \frac{1}{2} \exp\left( \frac{1}{2} e^t  \right)  \cdot \frac{1}{2} e^t,
$$

因此，乘积大致为

$$
2 \exp\left( t -\frac{1}{2} e^t  \right).
$$

所以，{eq}`DEquadchain1` 中的被积函数整体上关于 $t$ 呈双重指数衰减，这主要是因为 $f$ 的分母中含有 $x$ 的平方。当 $t\to-\infty$ 时，结论也相同。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-improper-decay-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-improper-decay-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-improper-decay-python
:::
````
`````

::::

{numref}`函数 {number} <function-intinf>` 通过将自适应积分器 {numref}`函数 {number} <function-intadapt>` 用于 {eq}`DEquadchain1`，实现双重指数积分。它逐步增大 $M$，将积分区间截断为 $-M\le t \le M$，直到被积函数小到相对于误差容限可以忽略为止。

``````{prf:algorithm} intinf
:label: function-intinf

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-intinf-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-intinf-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-intinf-python
:::
````
`````
``````

::::{prf:example} 无穷区间
:label: demo-improper-intinf
对于 $f(x)=1/(1+x^2)$，我们将直接在 $x$ 变量下截断积分区间的方法，与 {numref}`函数 {number} <function-intinf>` 中的双重指数方法进行比较。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-improper-intinf-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-improper-intinf-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-improper-intinf-python
:::
````
`````

::::

## 被积函数的奇点

如果当 $x$ 趋近积分区间的端点时，$f$ 渐近趋于无穷大，那么它的精确积分可能有限，也可能发散。若 $f$ 可积，那么奇点附近的积分区间就需要比其余部分划分得更细。

考虑

```{math}
:label: intsing
\int_0^1 f(x)\,dx,
```

其中，$f$ 和/或 $f$ 的某个导数在左端点 $0$ 处无界。变量代换

```{math}
:label: DEquadtrans2
  x(t) = \frac{2}{1+\exp(2 \sinh t)}
```

满足 $x(0)=1$，且当 $t\to\infty$ 时 $x\to 0^+$，因此它将积分区间变换为 $t\in(0,\infty)$，并把奇点移到无穷远处。由链式法则可得

```{math}
:label: DEquadchain2
\begin{split}
  \int_{0}^1 f(x)\, dx &= \int_{0}^\infty f(x(t)) \frac{dx}{dt}\, dt \\
  &= \int_{0}^\infty f(x(t)) \frac{\cosh t}{\cosh(\sinh t)^2}  \,  dt.
\end{split}
```

现在，双指数分母抵消了 $f$ 和 $\cosh t$ 的共同增长，因此可以轻松截断 {eq}`DEquadchain2`。在 {numref}`函数 {number} <function-intsing>` 中，这种变量变换与自适应积分结合使用。

``````{prf:algorithm} intsing
:label: function-intsing

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-intsing-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-intsing-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-intsing-python
:::
````
`````
``````

::::{prf:example} 端点处的奇点
:label: demo-improper-intsing
用 {numref}`函数 {number} <function-intsing>` 计算

$$
\int_0^{0.01} \frac{1}{\sqrt{x}}\, dx.
$$

由于积分区间不是 $[0,1]$，我们必须先作变量代换 $s=100t$，得到

$$
\int_0^{1} \frac{1}{10\sqrt{s}}\, ds = 0.2.
$$

为了使用 {numref}`函数 {number} <function-intadapt>`，我们必须在左端截断积分区间，以免在 $f$ 为无穷大的零点处求值。由于从 $0$ 到 $\delta$ 的积分为 $\tfrac{1}{5} \sqrt{\delta}$，因此取 $\delta=(5 \epsilon)^2$，即可达到误差容限 $\epsilon$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-improper-intsing-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-improper-intsing-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-improper-intsing-python
:::
````
`````

::::

双指数积分法是处理广义积分的一种有效通用方法，通常比在原变量下截断积分区间效果更好。针对特定奇点类型也有专门方法，效果可能更佳，但要正确使用这些方法，需要做更多解析工作。

## 习题

``````{exercise}
:label: problem-improper-intinf
⌨ 使用 {numref}`函数 {number} <function-intinf>` 估算下列积分，误差容限分别取 $10^{-3},10^{-6},10^{-9},10^{-12}$。对每个结果，给出实际误差和所用节点数。

**(a)** $\displaystyle\int_{-\infty}^\infty \dfrac{1}{1+x^2+x^4}\, dx = \dfrac{\pi}{\sqrt{3}}$

**(b)** $\displaystyle\int_{-\infty}^\infty e^{-x^2}\cos(x)\, dx = e^{-1/4}\sqrt{\pi}$

**(c)** $\displaystyle\int_{-\infty}^\infty (1+x^2)^{-2/3}\, dx = \dfrac{\sqrt{\pi}\,\Gamma(1/6)}{\Gamma(2/3)}$  （用 `gamma()` 计算 $\Gamma()$）
``````

``````{exercise}
:label: problem-improper-intsing
⌨ 使用 {numref}`函数 {number} <function-intsing>` 估算下列积分；必要时，可先将积分改写成 {eq}`intsing` 的形式，使奇点位于左端点。误差容限取 $10^{-3},10^{-6},10^{-9},10^{-12}$，并对每个结果给出实际误差和所用节点数。

**(a)** $\displaystyle\int_{0}^1 (\log x)^2\, dx = 2$

**(b)** $\displaystyle\int_{0}^{\pi/4} \sqrt{\tan(x)}\, dx = \dfrac{\pi}{\sqrt{2}}$

**(c)** $\displaystyle\int_{0}^1 \frac{1}{\sqrt{1-x^2}}\, dx = \dfrac{\pi}{2}$
``````

``````{exercise}
:label: problem-improper-semiinf
对于 $x\in [0,\infty)$ 这样的半无穷区间上的积分，另一个双指数变换很有用：$x(t)=\exp\left( \sinh t \right)$.

**(a)** ✍ 证明 $t\in(-\infty,\infty)$ 映射到 $x\in (0,\infty)$. 

**(b)** ✍ 为 $\int_0^\infty f(x)\,dx$ 推导与 {eq}`DEquadchain1` 类似的链式法则公式。 

**(c)** ✍ 证明将 $t$ 截断到 $[-M,M]$ 会将 $x$ 截断到 $[1/\mu,\mu]$，其中 $\mu$ 为某个正数。 

**(d)** ⌨ 为半无穷区间上的积分问题编写函数 `intsemi(f,tol)`。用积分测试该函数

$$  
\displaystyle\int_0^\infty \frac{e^{-x}}{\sqrt{x}}\,dx = \sqrt{\pi}.
$$
``````
