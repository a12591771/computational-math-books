---
numbering:
  enumerator: 5.6.%s
---
(section-localapprox-integration)=

# 数值积分

在微积分中，你学过求定积分的一种优雅方法：运用微积分基本定理，求出被积函数的一个原函数。两者之间的联系如此深刻而普遍，以至于我们很容易忽略一点：定积分是一个独立于求原函数而存在的数值。然而，大多数可以想到的被积函数都无法用熟悉的函数表示其原函数。

::::{prf:example} 数值积分
:label: demo-int-antideriv

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-int-antideriv-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-int-antideriv-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-int-antideriv-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_82u18amh&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_my8rxrtn%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

```{index} ! numerical integration
```

```{index} see: quadrature; numerical integration
```

数值积分也称作较旧的术语“求积”。它通过组合在各节点处采样得到的被积函数值来计算积分。本节假设节点等距，并采用如下定义：

```{math}
:label: nc-nodes
  t_i = a +i h, \quad h=\frac{b-a}{n}, \qquad i=0,\ldots,n.
```

::::{prf:definition} 数值积分公式
:label: definition-integrationformula
{term}`数值积分公式`是由一组**权重** $w_0,\ldots,w_n$ 构成的列表，这些权重经过选取，使得对某一类函数中的所有 $f$，都有

```{math}
:label: quadrature
  \begin{split}
    \int_a^b f(x)\, dx \approx h \sum_{i=0}^n w_if(t_i) =  h \bigl[ w_0f(t_0)+w_1f(t_1)+\cdots w_nf(t_n) \bigr],
  \end{split}
```

其中 $t_i$ 的定义见 {eq}`nc-nodes`。这些权重与 $f$ 和 $h$ 无关。
::::

即使没有显式给出生成数据的函数，数值积分公式也可以应用于一列数据值。不过，在本节的讲解和实现中，我们假设已知 $f$，并且可以在任意位置计算它的函数值。

```{index} interpolation; by piecewise polynomials
```

推导积分公式的一种直接方法，是仿照推导有限差分的方法：先求出插值函数，再对它精确地进行运算。

## 梯形公式

最重要的积分公式之一，是对分段线性插值函数积分所得的公式（见 {numref}`section-localapprox-pwlin`）。利用 {eq}`plbasis` 中插值函数的基函数表示，可得

```{math}
\int_a^b f(x) \, dx \approx \int_a^b \sum_{i=0}^n f(t_i) H_i(x)\, dx = \sum_{i=0}^n f(t_i) \left[ \int_a^b H_i(x)\, dx \right].
```

因此，权重为 $w_i = h^{-1} \int_a^b H_i(x)\, dx$。利用三角形面积，很容易推出

```{math}
:label: hatintegral
w_i = \begin{cases}
1, & i=1,\ldots,n-1,\\
\frac{1}{2}, & i=0,n.
\end{cases}
```

综合以上结果，得到公式

```{math}
:label: trapezoid
\begin{split}
  \int_a^b f(x)\, dx \approx T_f(n) &= h\left[
    \frac{1}{2}f(t_0) + f(t_1) + f(t_2) + \cdots + f(t_{n-1}) +
    \frac{1}{2}f(t_n) \right].
\end{split}
```

```{index} ! trapezoid formula; for integration
```

::::{prf:definition} 梯形公式
:label: definition-trapezoidint
{term}`梯形公式`是一种具有 {eq}`quadrature` 所示形式的数值积分公式，其中

$$
w_i = \begin{cases}
  \frac{1}{2},& i=0 \text{ or } i=n, \\
  1, & 0 < i < n.
  \end{cases}
$$
::::

从几何上看，如 {numref}`fig-trapezoid` 所示，梯形公式将近似曲线 $y=f(x)$ 下方区域的梯形面积相加。[^comp]

[^comp]: 有些教材区分单个子区间 $[t_{k-1},t_k]$ 上的公式，以及将整个区间上的各个子区间公式相加后得到 {eq}`trapezoid` 的*复合*公式。

梯形公式是积分公式中的瑞士军刀。{numref}`函数 {number} <function-trapezoid>` 给出了一个简短的实现。

```{figure} figures/trapezoid.svg
:name: fig-trapezoid
梯形积分公式。分段线性插值函数确定一系列梯形，用来近似曲线下方的区域。
```

``````{prf:algorithm} 梯形公式
:label: function-trapezoid

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-trapezoid-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-trapezoid-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-trapezoid-python
:::
````
`````
``````

与有限差分公式一样，数值积分公式也有截断误差。

```{index} ! truncation error; of a numerical integration formula, ! order of accuracy; of numerical integration
```

::::{prf:definition} 数值积分公式的截断误差
:label: definition-truncationint
对于数值积分公式 {eq}`quadrature`，其{term}`截断误差`为

```{math}
:label: truncint
\tau_f(h) = \int_a^b f(x) \, dx - h \sum_{i=0}^{n} w_i f(t_i).
```

{term}`精度阶`的定义见 {numref}`定义 {number} <definition-orderfd>`。
::::

在 @theorem-pwlin-converge 中，我们指出，当节点间距均为 $h$ 时，分段线性插值函数的逐点误差在 $h\rightarrow 0$ 时有 $O(h^2)$ 的上界。用 $I$ 表示 $f$ 的精确积分，用 $p$ 表示分段线性插值函数，可得

```{math}
\begin{split}
  I - T_f(n) = I - \int_a^b p(x)\, dx &= \int_a^b \bigl[f(x)-p(x)\bigr] \, dx \\
  &\le (b-a) \max_{x\in[a,b]} |f(x)-p(x)| = O(h^2).
\end{split}
```

```{index} ! Euler–Maclaurin formula
```

截断误差更完整的表达式称为**欧拉–麦克劳林公式**，

```{math}
:label: eulermaclaurin
\begin{split}
\int_a^b f(x)\, dx &= T_f(n) - \frac{h^2}{12} \left[ f'(b)-f'(a) \right] + \frac{h^4}{720} \left[ f'''(b)-f'''(a) \right] + O(h^6) \\
    &= T_f(n) - \sum_{k=1}^\infty \frac{B_{2k}h^{2k}}{(2k)!}  \left[ f^{(2k-1)}(b)-f^{(2k-1)}(a) \right],
\end{split}
```

其中 $B_{2k}$ 是称为*伯努利数*的常数。除非恰好有 $f'(b)=f'(a)$，否则我们应预期截断误差为二阶，无法达到更高阶。

::::{prf:observation}
梯形积分公式具有二阶精度。
::::

::::{prf:example} 梯形积分
:label: demo-int-trap

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-int-trap-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-int-trap-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-int-trap-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_rz64mguz&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_oq3ws1ce%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

(section-integration-extrapolation)=

## 外推

如果计算 $f$ 的函数值代价很高，我们就希望用高阶公式尽可能充分地利用这些函数值，以获得更高的精度。实现这一目标有许多途径；例如，我们可以对一个 not-a-knot 三次样条插值函数进行积分。不过，样条函数很难手算，因此在计算机问世之前，人们就已经发展出其他方法。

```{index} ! extrapolation
```

了解误差的结构后，就可以利用{term}`外推`提高精度。假设某个量 $A_0$ 由算法 $A(h)$ 近似，其误差展开式为

```{math}
:label: extraperror
  A_0 = A(h) + c_1 h + c_2 h^2 + c_3 h^3 + \cdots.
```

关键在于，我们不必知道误差常数 $c_k$ 的具体值，只需知道这些常数存在且与 $h$ 无关。

用 $I$ 表示 $f$ 的精确积分，则梯形公式满足

```{math}
  I = T_f(n) + c_2 h^2 + c_4 h^{4} + \cdots,
```

这一点可由欧拉–麦克劳林公式 {eq}`eulermaclaurin` 证明。误差常数取决于 $f$，一般无法计算，但我们知道这个展开式成立。为方便起见，我们将误差展开式改写成关于 $n=O(h^{-1})$ 的形式：

```{math}
:label: traperrorexpansion
  I = T_f(n) + c_2 n^{-2} + c_4 n^{-4} + \cdots.
```

现在注意到

```{math}
:label: traperrorexpansion2n
  I = T_f(2n) + \tfrac{1}{4} c_2 n^{-2} + \tfrac{1}{16} c_4 n^{-4} + \cdots.
```

因此，如果我们恰当地组合 {eq}`traperrorexpansion` 和 {eq}`traperrorexpansion2n`，就能消去误差中的二阶项。具体来说，定义

```{math}
:label: nc-simpson
  S_f(2n) = \frac{1}{3} \Bigl[ 4 T_f(2n) - T_f(n) \Bigr].
```

（我们用 $2n$ 而非 $n$ 表示外推结果所对应的节点数，因为计算结果总共需要这么多个节点。）于是

```{math}
:label: extraplevel1
  I - S_f(2n) = O(n^{-4}) = b_4 n^{-4} + b_6 n^{-6} + \cdots.
```

```{index} ! Simpson's formula
```

公式 {eq}`nc-simpson` 称为**辛普森公式**，也称*辛普森求积法*。@problem-integration-simpson 中将介绍另一种表述和推导。

公式 {eq}`extraplevel1` 也是一个形如 {eq}`extraperror` 的误差展开式，因此我们还可以继续外推！这次只需稍作修改。考虑到

```{math}
  I - S_f(4n) = \tfrac{1}{16} b_4 n^{-4} + \tfrac{1}{64} b_6 n^{-6} + \cdots,
```

这次应采用如下组合

```{math}
:label: nc-sixth
  R_f(4n) = \frac{1}{15} \Bigl[ 16 S_f(4n) - S_f(2n) \Bigr],
```

其精度为六阶。显然，我们可以重复这一过程，得到八阶乃至更高阶的精度。这种方法称为**龙贝格积分**；这里不再全面介绍它。

## 节点加倍

注意，在 {eq}`nc-sixth` 中，$R_f(4n)$ 依赖于 $S_f(2n)$ 和 $S_f(4n)$，而后两者又依赖于 $T_f(n)$、$T_f(2n)$ 和 $T_f(4n)$。每次应用梯形公式时将节点数加倍，有一个实用的好处。如 {numref}`figure-node-doubling` 所示，将 $n$ 加倍时，新节点约占一半，其余节点上已计算的函数值都可以重复使用。

```{figure} figures/node-doubling.svg
:name: figure-node-doubling
将节点间距减半后，只会在中点处增加新节点，因此可以重复使用已有节点上的函数值进行外推。
```

具体来说，

```{math}
:label: nc-doubling
\begin{split}
  T_f(2m) & = \frac{1}{2m} \left[  \frac{1}{2} f(a) + \frac{1}{2} f(b) + \sum_{i=1}^{2m-1}  f\Bigl( a + \frac{i}{2m} \Bigr) \right]\\[1mm]
  & = \frac{1}{2m} \left[  \frac{1}{2} f(a) + \frac{1}{2} f(b)\right] + \frac{1}{2m} \sum_{k=1}^{m-1}  f\Bigl( a+\frac{2k}{2m} \Bigr)  + \frac{1}{2m} \sum_{k=1}^{m} f\Bigl( a+\frac{2k-1}{2m} \Bigr) \\[1mm]
  &=  \frac{1}{2m} \left[  \frac{1}{2} f(a) + \frac{1}{2} f(b) + \sum_{k=1}^{m-1} f\Bigl( a+\frac{k}{m} \Bigr) \right] + \frac{1}{2m} \sum_{k=1}^{m}  f\Bigl( a+\frac{2k-1}{2m} \Bigr)  \\[1mm]
  &= \frac{1}{2} T_f(m) + \frac{1}{2m} \sum_{k=1}^m  f\left(t_{2k-1} \right),
\end{split}
```

最后一行中提到的节点是相对于 $n=2m$ 而言的。因此，从 $n=m$ 增加到 $n=2m$ 时，只需在较细网格的奇数编号节点处重新计算被积函数。

::::{prf:example} 用外推法积分
:label: demo-int-extrap

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-int-extrap-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-int-extrap-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-int-extrap-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_1ib04uyh&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_v212f3ne%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

% 必须保留为 #1

``````{exercise}
:label: problem-integration-tests
⌨ 对下面每个积分，使用 {numref}`函数 {number} <function-trapezoid>`，取 $n=10\cdot 2^k$ 个节点（$k=1,2,\ldots,10$）估算积分。绘制误差的双对数图，并验证或否定二阶精度。（这些积分摘自 {cite}`baileyComparisonThree2005`。）

**(a)** $\displaystyle \int_0^1 x\log(1+x)\, dx = \frac{1}{4}$

**(b)** $\displaystyle \int_0^1 x^2 \tan^{-1}x\, dx = \frac{\pi-2+2\log 2}{12}$

**(c)** $\displaystyle \int_0^{\pi/2}e^x \cos x\, dx = \frac{e^{\pi/2}-1}{2}$

**(d)** $\displaystyle \int_0^1 \sqrt{x} \log(x) \, dx = -\frac{4}{9}$（注意：被积函数在 $x\to 0$ 时的极限为零，但不能直接在 $x=0$ 处计算它。可以改从 $x=\macheps$ 开始积分。）

**(e)** $\displaystyle \int_0^1 \sqrt{1-x^2}\,\, dx = \frac{\pi}{4}$
``````

```{index} ! Gregory integration formula
```

``````{exercise}
:label: problem-integration-gregory
✍ 梯形公式的 Euler–Maclaurin 误差展开式 {eq}`eulermaclaurin` 表明，如果能消去由 $f'(b)-f'(a)$ 引起的误差项，就能得到四阶精度。我们不应假设可以直接获得 $f'$，但用有限差分近似它也能达到同样的目的。设用 @table-fdforward 第二行的三点前向差分公式近似 $f'(a)$，并用其对称的后向差分公式近似 $f'(b)$。证明由此得到的修正梯形公式为

```{math}
:label: gregory
G_f(h) = T_f(h) - \frac{h}{24} \left[ 3\Bigl( f(t_n)+f(t_0) \Bigr) -4\Bigr( f(t_{n-1}) + f(t_1) \Bigr) + \Bigl( f(t_{n-2})+f(t_2)   \Bigr) \right],
```

这称为**Gregory 积分公式**。
``````

``````{exercise}
:label: problem-integration-gregoryuse
⌨ 对 @problem-integration-tests 的 (a)–(c) 中的积分，使用 Gregory 积分公式 {eq}`gregory` 代替梯形公式。将观察到的误差与四阶收敛作比较。

``````

``````{exercise}
:label: problem-integration-simpson
✍  不借助外推，推导辛普森公式。

**(a)** 证明

```{math}
:numbered: false
p(x) = \beta + \frac{\gamma-\alpha}{2h}\, x + \frac{\alpha-2\beta+\gamma}{2h^2}\, x^2
```

在三点 $(-h,\alpha)$、$(0,\beta)$ 和 $(h,\gamma)$ 处插值。

**(b)** 求

```{math}
:numbered: false
\int_{-h}^h p(s)\, ds,
```

其中 $p$ 是 (a) 部分中的二次多项式，并将结果表示为 $h$、$\alpha$、$\beta$ 和 $\gamma$ 的函数。

**(c)** 假设节点等距，形式为 $t_i=a+ih$，其中 $h=(b-a)/n$，$i=0,\ldots,n$。假设用 $p(x)$ 近似子区间 $[t_{i-1},t_{i+1}]$ 上的 $f$。利用 (b) 部分的结果求出

```{math}
\int_{t_{i-1}}^{t_{i+1}} f(x)\, dx \approx \frac{h}{3} \bigl[ f(t_{i-1}) + 4f(t_i) + f(t_{i+1}) \bigr].
```

（作变量代换 $s=x-t_i$。）

**(d)** 现在再假设 $n=2m$，其中 $m$ 为整数。推导辛普森公式：

```{math}
:label: simpson
\begin{split}
\int_a^b f(x)\, dx \approx  \frac{h}{3}\bigl[ &f(t_0) + 4f(t_1) + 2f(t_2) + 4f(t_3) + 2f(t_4) + \cdots\\
&+ 2f(t_{n-2}) + 4f(t_{n-1}) + f(t_n) \bigr].
\end{split}
```
``````

``````{exercise}
:label: problem-integration-simpsonextrap
✍  根据 {eq}`nc-simpson` 中 $S_f$ 的定义，证明辛普森公式 {eq}`simpson` 与 $S_f(n)$ 等价。
``````

``````{exercise}
:label: problem-integration-simpsonconverge
⌨ 对 @problem-integration-tests 的 (a)–(c) 部分中的积分应用辛普森公式 {eq}`simpson`，并将误差与四阶收敛作比较。
``````

``````{exercise}
:label: problem-integration-sublinear
⌨ 对 $n=10,20,30,\ldots,200$，计算下列积分的梯形公式近似值：

```{math}
\int_{0}^1 \frac{1}{2.01+\sin (6\pi x)-\cos(2\pi x)} \,d x \approx 0.9300357672424684.
```

分别绘制绝对误差关于 $n$ 的图，一幅采用双对数坐标，另一幅采用半对数坐标。图形表明，误差的渐近行为为 $C \alpha^n$，其中 $C>0$ 且 $0<\alpha<1$。这一结果与 {eq}`eulermaclaurin` 有何关系？

``````

``````{exercise}
:label: problem-integration-extrap6
⌨ 对 @problem-integration-tests 的 (a)–(c) 部分中的积分，取 $n=32,48,72,108,162$ 时的梯形公式结果，进行两级外推，得到六阶精度的结果，并列表比较误差。
``````

``````{exercise}
:label: problem-integration-extrap8
✍ 找出一个类似于 {eq}`nc-sixth` 的公式，用两个 $R_f$ 的值外推得到一个八阶精度的结果。
``````