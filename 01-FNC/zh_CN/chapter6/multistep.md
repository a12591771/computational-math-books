---
numbering:
  enumerator: 6.6.%s
---
(section-ivp-multistep)=

# 多步法

在 Runge–Kutta 方法中，我们从 $u_i$ 出发，通过多次计算 $f$（即多个阶段）来求得 ${u}_{i+1}$，从而达到较高精度。与此不同，多步法利用解的更多历史信息，也就是利用近期的过去值，来提高精度。为讨论本节及后续各节的内容，我们先引入以下简写记号

```{math}
:label: multistepfi
f_i = f(t_i,u_i).
```

```{index} ! multistep method, ! implicit IVP solver
```

::::{prf:definition} 初值问题的多步法
:label: definition-multistep
$k$ 步{term}`多步法`（或*线性多步法*）由以下差分方程给出：

```{math}
:label: multistep
\begin{split}
u_{i+1} &= a_{k-1}u_i + \cdots + a_0 u_{i-k+1} \qquad \\ 
& \qquad + h ( b_kf_{i+1} + \cdots + b_0 f_{i-k+1}),
\end{split}
```

其中，$a_j$ 和 $b_j$ 都是常数。若 $b_k=0$，该方法是**显式的**；否则，它是{term}`隐式的`。  
::::

在{eq}`multistep`中，$u$ 和 $f$ 写成了标量，但一般情况下它们也可以是向量。

要将{eq}`multistep`用作数值方法，我们需要依次取 $i=k-1,\ldots,n-1$。$u_0$ 由初始条件确定，但我们还需要某种方法来生成**起始值**

```{math}
u_1=\alpha_1, \quad \ldots \quad u_{k-1}=\alpha_{k-1}.
```

```{index} Runge–Kutta method
```

实际应用中，起始值通常用 RK 公式求得。[^whyRK]

[^whyRK]: 既然无论如何都得用 RK 方法来启动，为什么还要费心使用多步公式呢？因为对于某些问题，即使精度阶相同，多步法也可能更有效。

差分公式{eq}`multistep`根据过去已知的解及其导数值来定义 ${u}_{i+1}$。在 $b_k=0$ 的显式情形下，方程{eq}`multistep`直接给出未知量 ${u}_{i+1}$ 的计算公式，只需使用时间层 $t_i$ 及更早时刻的值。因此，只要保存近期的历史信息，每个时间步只需新计算一次 $f$。

然而，对于隐式方法，$b_k\neq 0$，{eq}`multistep`具有如下形式

```{math}
  {u}_{i+1} - hb_kf(t_{i+1},{u}_{i+1}) = F(u_i,u_{i-1},\ldots,u_{i-k+1}).
```

```{index} rootfinding problem
```

现在，要求解的未知量 ${u}_{i+1}$ 出现在函数 $f$ 的自变量中。一般来说，这个方程是关于 ${u}_{i+1}$ 的非线性求根问题，无法通过公式在有限步内求解。显式和隐式多步公式的实现方法将在 {numref}`section-ivp-implicit` 中详细讨论。

```{index} ! Adams–Bashforth formula, ! Adams–Moulton formula, ! backward differentiation formula for IVPs
```

与 RK 公式一样，多步法完全由少数几个常数的取值确定。{numref}`table-adams` 和 {numref}`table-BD` 列出了一些最著名且最重要的公式。**阿达姆斯–巴什福思**（AB）方法是显式的，而**阿达姆斯–莫尔顿**（AM）方法和**后向微分公式**（BD）是隐式的。这些表格还列出了各方法的精度阶，我们很快就会定义这个概念。按照惯例，我们用两字母缩写加上精度阶来称呼多步法，例如 AB3 方法。

```{index} ! trapezoid formula; for an IVP
```

```{table} 阿达姆斯多步公式的系数。所有公式均有 $a_{k-1}=1$ 且 $a_{k-2} = \cdots = a_0 = 0$。
:label: table-adams

| 名称/精度阶 | 步数 $k$ |       $b_k$       |     $b_{k-1}$     |     $b_{k-2}$      |     $b_{k-3}$     |     $b_{k-4}$     |
|:----------:|:---------:|:-----------------:|:-----------------:|:------------------:|:-----------------:|:-----------------:|
|    AB1     |     1     |         0         |         1         |      （欧拉法）       |                   |                   |
|    AB2     |     2     |         0         |   $\frac{3}{2}$   |   $-\frac{1}{2}$   |                   |                   |
|    AB3     |     3     |         0         |  $\frac{23}{12}$  |  $-\frac{16}{12}$  |  $\frac{5}{12}$   |                   |
|    AB4     |     4     |         0         |  $\frac{55}{24}$  |  $-\frac{59}{24}$  |  $\frac{37}{24}$  |  $-\frac{9}{24}$  |
|    AM1     |     1     |         1         |       0           |   （后向欧拉法） |                   |                   |
|    AM2     |     1     |   $\frac{1}{2}$   |   $\frac{1}{2}$   |    （梯形法）     |                   |
|    AM3     |     2     |  $\frac{5}{12}$   |  $\frac{8}{12}$   |  $-\frac{1}{12}$   |                   |                   |
|    AM4     |     3     |  $\frac{9}{24}$   |  $\frac{19}{24}$  |  $-\frac{5}{24}$   |  $\frac{1}{24}$   |                   |
|    AM5     |     4     | $\frac{251}{720}$ | $\frac{646}{720}$ | $-\frac{264}{720}$ | $\frac{106}{720}$ | $-\frac{19}{720}$ |
```

(table-BD)=

```{table} 后向差分公式的系数。所有公式均有 $b_k\neq 0$，且 $b_{k-1} = \cdots = b_0 = 0$。

| 名称/阶数 | 步数 $k$ | $a_{k-1}$       | $a_{k-2}$        | $a_{k-3}$       | $a_{k-4}$       | $b_k$           |
|:----------:|:---------:|:---------------:|:----------------:|:---------------:|:---------------:|:---------------:|
| BD1        | 1         | 1               |（后向欧拉法）    |                 |                 | 1               |
| BD2        | 2         | $\frac{4}{3}$   | $-\frac{1}{3}$   |                 |                 | $\frac{2}{3}$   |
| BD3        | 3         | $\frac{18}{11}$ | $-\frac{9}{11}$  | $\frac{2}{11}$  |                 | $\frac{6}{11}$  |
| BD4        | 4         | $\frac{48}{25}$ | $-\frac{36}{25}$ | $\frac{16}{25}$ | $-\frac{3}{25}$ | $\frac{12}{25}$ |
```

## 生成多项式

```{index} ! generating polynomials
```

多步法可以用一对多项式来概括。

::::{prf:definition} 生成多项式
:label: definition-generatingpolynomials
多步法的{term}`生成多项式`是多项式 $\rho(z)$ 和 $\sigma(z)$，定义为

```{math}
:label: genpoly
\begin{split}
  \rho(z) &= z^k - a_{k-1} z^{k-1} - \cdots - a_0,\\
  \sigma(z) &= b_k z^k + b_{k-1}z^{k-1} + \cdots + b_0,
\end{split}
```

其中的系数与 @multistep 中的系数相同。

::::

例如，AB3 方法完全由下式确定：

```{math}
  \rho(z) = z^3-z^2, \qquad \sigma(z) = \tfrac{1}{12}(23z^2-16z+5).
```

:::{prf:observation}
设 $\rho$ 和 $\sigma$ 是某个多步法的生成多项式，则：

1. 多项式 $\rho(z)$ 是首一多项式（即其首项系数为 1）。
2. $\rho$ 的次数等于步数 $k$。
3. 对隐式方法，$\sigma(z)$ 的次数为 $k$；对显式方法，其次数小于 $k$。
:::

生成多项式与数值方法之间的联系需要稍作抽象。设 $\mathcal{Z}$ 是一个*前移算子*。例如，$\mathcal{Z} t_i = t_{i+1}$、$\mathcal{Z}^3 u_{i-1} = u_{i+2}$，依此类推。利用这个算子，差分公式 {eq}`multistep` 可以简洁地写成

```{math}
:label: multistepshift
  \rho(\mathcal{Z}) u_{i-k+1} = h \sigma(\mathcal{Z}) f_{i-k+1}.
```

## 截断误差与整体误差

```{index} ! truncation error; of a multistep IVP formula
```

局部截断误差的定义很容易推广到多步法。

:::{prf:definition} 多步初值问题方法的局部截断误差与精度阶
:label: definition-multisteplte
对于由 {eq}`multistep` 定义的多步公式，{term}`局部截断误差`为

```{math}
:label: MSLTE
  \tau_{i+1}(h) = \frac{\hat{u}(t_{i+1}) - a_{k-1}\hat{u}(t_i) - \cdots - a_0
    \hat{u}(t_{i-k+1})}{h} - \bigl[ b_kf(t_{i+1},\hat{u}(t_{i+1})) + \cdots +
  b_0f(t_{i-k+1},\hat{u}(t_{i-k+1})) \bigr].
```

如果局部截断误差满足 $\tau_{i+1}(h)=O(h^p)$，那么 $p$ 就是该公式的**精度阶**。若 $p>0$，则称该方法**相容**。
::::

````{prf:example}
一阶 Adams–Moulton 方法也称为**后向欧拉法**，因为它的差分方程为

```{math}
  {u}_{i+1} = u_i + hf_{i+1},
```

它等价于对 $u'(t_{i+1})$ 作后向差分近似。AM1 的特征多项式为 $\rho(z) = z-1$ 和 $\sigma(z) = z$。

根据定义推导局部截断误差：

```{math}
\begin{split}
    h\tau_{i+1}(h) &= \hat{u}(t_{i+1}) - \hat{u}(t_i) - hf\bigl(t_{i+1},\hat{u}(t_{i+1})\bigr) \\
    &= \hat{u}(t_i) + h\hat{u}'(t_i) + \frac{h^2}{2}\hat{u}''(t_i) + O(h^3)
    - \hat{u}(t_i) -h \hat{u}'(t_{i+1}) \\
    &= h\hat{u}'(t_i) + \frac{h^2}{2}\hat{u}''(t_i) + O(h^3)
    - h[\hat{u}'(t_i) + h\hat{u}''(t_i) + O(h^2)]\\
    &= - \frac{h^2}{2}\hat{u}''(t_i) + O(h^3).
\end{split}
```

因此，$\tau_{i+1}(h)=O(h)$，AM1（后向欧拉法）是一阶方法。
````

````{prf:example}
AB2 方法的公式为

```{math}
  {u}_{i+1} = u_i + h\left(\frac{3}{2} f_i - \frac{1}{2} f_{i-1} \right).
```

生成多项式为 $\rho(z)=z^2-z$ 和 $\sigma(z) = (3z-1)/2$。由局部截断误差可知，该方法为二阶方法：

```{math}
\begin{split}
  h\tau_{i+1}(h)
  & = \hat{u}(t_{i+1}) - \hat{u}(t_i) - h\left[
    \frac{3}{2}f(t_i,\hat{u}(t_i)) - \frac{1}{2}f(t_{i-1},\hat{u}(t_{i-1}))
    \right]                                                                                   \\
  & = \hat{u}(t_i) + h\hat{u}'(t_i) + \frac{h^2}{2}\hat{u}''(t_i) + \frac{h^3}{6}\hat{u}'''(t_i) + O(h^4) \\
  & \qquad - \hat{u}(t_i) - \frac{3h}{2}\hat{u}'(t_i)  \\
  &\qquad  + \frac{h}{2} \bigl[\hat{u}'(t_i) - h\hat{u}''(t_i) + \frac{h^2}{2}\hat{u}'''(t_i) + O(h^3)\bigr]        \\
  & = \frac{5h^3}{12}\hat{u}'''(t_i) + O(h^4),
\end{split}
```

因此，$\tau_{i+1}(h)=O(h^2)$。
````

我们不展开分析，但本节多步法的主要结论与单步法相同。

:::{prf:observation}
{numref}`table-adams` 和 {numref}`table-BD` 中各方法的整体误差以与局部截断误差相同的阶收敛。
:::

## 公式的推导

{numref}`table-adams` 中那些系数是怎么来的？这个问题有多种回答方式，而 Adams 方法和 BD 方法各有其独特的推导思路。Adams 方法的推导始于这样一个观察：

```{math}
:label: adamsderive
  \hat{u}(t_{i+1}) = \hat{u}(t_i) + \int_{t_i}^{t_{i+1}} \hat{u}'(t) \, dt =
  \hat{u}(t_i) + \int_{t_i}^{t_{i+1}} f\bigl(t,\hat{u}(t)\bigr) \, dt.
```

因此，$k$ 步 Adams 方法总有 $\rho(z)=z^k-z^{k-1}$。虽然我们不知道被积函数在上述积分区间上的具体形式，但可以用 $f$ 在历史时刻的取值构造一个多项式插值函数来近似它。对这个多项式可以进行解析积分，从而推导出系数 $b_0,\ldots,b_k$。

(example-am2derive)=

````{prf:example}
我们用 $(t_i,f_i)$ 和 $(t_{i+1},f_{i+1})$ 两个点来推导一个单步 AM 方法。相应的插值多项式是线性函数

```{math}
p(t) = f_i\frac{t_{i+1}-t}{t_{i+1}-t_i} + f_{i+1}\frac{t-t_i}{t_{i+1}-t_i}.
```

令 $s=t-t_i$，并代入 $h=t_{i+1}-t_i$，计算就会简单一些：

```{math}
\int_{t_i}^{t_{i+1}} p(t)  \, d t = \int_0^h p(t_i+s) \, d s
= h^{-1} \int_0^h [ (h-s)f_i + s f_{i+1} ]\, d s = \frac{h}{2}(f_i + f_{i+1}).
```

```{index} trapezoid formula; for an IVP
```

因此，$\sigma(z)=\tfrac{1}{2}z + \tfrac{1}{2}$。与定积分的梯形公式类似，AM2 对分段线性插值函数进行精确积分，因此它也常称为*梯形法*。
````

在 AB 方法中，插值多项式的次数为 $k-1$，因此插值误差为 $O(h^k)$。积分后得到 $O(h^{k+1})$ 的局部误差，进而得到 $O(h^k)$ 的全局误差。AM 方法的插值多项式次数高一阶，因此在步数相同的情况下，其精度阶高一阶。

后向微分公式的思路与 Adams 方法互为补充：用多项式 $q$ 插值解的取值 ${u}_{i+1},\ldots,u_{i-k+1}$，再根据 $f(t,\hat{u})=\hat{u}'(t)$，令

```{math}
:label: bdfderive
  f_{i+1} =q'(t_{i+1}).
```

$q'(t_{i+1})$ 可以用过去的解值构造有限差分近似，由此得到 $\rho(z)$ 的系数以及 $\sigma(z)=b_k z^k$。

:::{prf:example}
查阅 {numref}`table-FDforward`，可得有限差分近似

$$
q'(t_{i+1}) \approx \frac{1}{h} \left( \frac{3}{2} u_{i+1} - 2 u_i + \frac{1}{2} u_{i-1} \right),
$$

由此得到

$$
h f_{i+1} = \frac{3}{2} u_{i+1} - 2 u_i + \frac{1}{2} u_{i-1}.
$$

整理后，再除以 $u_{i+1}$ 的系数进行归一化，得到 $\rho(z)=z^2 - \tfrac{4}{3}z + \tfrac{1}{3}$ 和 $\sigma(z) = \tfrac{2}{3}z^2$，这就是 BD2 方法。
:::

## 习题

``````{exercise}
:label: problem-multistep-generating
✍ 对每种方法，写出生成多项式 $\rho(z)$ 和 $\sigma(z)$。

**(a)** AM2 $\quad$
**(b)** AB2 $\quad$
**(c)** BD2 $\quad$
**(d)** AM3 $\quad$
**(e)** AB3
``````

``````{exercise}
:label: problem-multistep-am1
✍ 对每个初值问题，求 AM1（后向欧拉法）给出的第一个解值 $u_1$。（提醒：这是一个隐式公式，因此你可能需要求解一个非线性方程。如果 $u_1$ 有多个可能值，请选取最接近 $u_0$ 的那个。）

**(a)** $u' = -2t u, \quad 0 \le t \le 2, \quad u_0 = 2, \quad h = 0.2$

**(b)** $u' = u + t, \quad 0 \le t \le 1, \quad u_0 = 2, \quad h = 0.1$

**(c)** $(1+x^3)uu' = x^2,\quad 0 \le x \le 3, \quad u_0=1, , \quad h = 0.5$
``````

``````{exercise}
:label: problem-multistep-am2
✍ 将前一题中的后向欧拉法改为 AM2（梯形法），并完成该题。
``````

``````{exercise}
:label: problem-multistep-lte1
✍ 对每种方法，利用 {eq}`MSLTE` 求局部截断误差的首项。

**(a)** AM2

**(b)** AB2

**(c)** BD2
``````

``````{exercise}
:label: problem-multistep-lte2
✍/ ⌨ 对每种方法，利用 {eq}`MSLTE` 求局部截断误差的首项。（建议使用计算机代数。）

**(a)** AM3

**(b)** AB3

**(c)** BD4
``````

``````{exercise}
:label: problem-multistep-derivation
✍ 经过点 $(s_1,y_1)$、$(s_2,y_2)$ 和 $(s_3,y_3)$ 的二次插值多项式公式为

```{math}
:numbered: false
p(x) = \frac{(x-s_2)(x-s_3)}{(s_1-s_2)(s_1-s_3)}\,y_1 +
\frac{(x-s_1)(x-s_3)}{(s_2-s_1)(s_2-s_3)}\,y_2 +
\frac{(x-s_1)(x-s_2)}{(s_3-s_1)(s_3-s_2)}\,y_3.
```

**(a)** 利用 {eq}`adamsderive` 和经过三点的插值多项式，推导 AM3 方法的系数。

**(b)** 利用 {eq}`bdfderive` 和经过三点的插值多项式，推导 BD2 方法的系数。
``````

``````{exercise}
:label: problem-multistep-bd2
✍ 在点 $z=1$ 处展开级数，证明对 BD2 有

```{math}
:numbered: false
\frac{\rho(z)}{\sigma(z)} - \log(z) = O\bigl( (z-1)^3 \bigr).
```
``````

``````{exercise}
:label: problem-multistep-ab3am3
✍/⌨ 在点 $z=1$ 处展开级数，证明对 AB3 和 AM3 有

```{math}
:numbered: false
\frac{\rho(z)}{\sigma(z)} - \log(z) = O\bigl( (z-1)^4 \bigr).
```

（建议使用计算机代数系统。）
``````
