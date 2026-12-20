---
numbering:
  enumerator: 5.4.%s
  heading_1: true
---
(section-localapprox-finitediffs)=

# 有限差分

现在我们转向插值函数最常见、最重要的应用之一：求函数的导数。由于求导是线性运算，我们只讨论关于节点值呈线性的公式。

```{index} ! finite differences
```

::::{prf:definition} 有限差分公式
:label: definition-finitedifference
{term}`有限差分公式`是由一列数值 $a_{-p},\ldots,a_q$ 组成的公式，这些数值称为**权重**。对于某一类函数中的所有 $f$，公式都满足

```{math}
:label: fdformula
  f'(x) \approx \frac{1}{h} \sum_{k=-p}^{q} a_k f(x + kh).
```

这些权重与 $f$ 和 $h$ 无关。如果当 $h\to 0$ 时，对某一适当的函数类，近似式的极限成为等式，就称该公式是**收敛的**。
::::

请注意，虽然 {eq}`fdformula` 用于求单个点 $x$ 处的导数，但同一个公式也可以用于不同的 $x$。通常，我们会在等距节点网格 $a,a+h,a+2h,\ldots,b$ 上使用该公式，此时每个节点处的 $f$ 值都会参与多次公式计算。下面的 {numref}`Example {number} <example-finitediffs-fd1bd1>` 将展示这一点。

## 常见例子

{eq}`fdformula` 有三个很有用的特殊情形，值得特别关注。

```{index} ! forward difference, ! backward difference, ! centered difference
```

::::{prf:definition} 前向、后向和中心有限差分公式
若 {eq}`fdformula` 中 $p=0$，则称其为**前向差分公式**；若 $q=0$，则称其为**后向差分公式**；若 $p=q$，则称其为**中心差分公式**。
::::

最简单的前向差分公式源自我们熟悉的导数极限定义：

```{math}
:label: forwardFD11
  f'(x) \approx \frac{f(x+h)-f(x)}{h},
```

这是一个满足 $p=0$、$q=1$、$a_0=-1$ 和 $a_1=1$ 的 {eq}`fdformula`。类似地，我们有后向差分公式

```{math}
:label: backwardFD11
  f'(x) \approx \frac{f(x)-f(x-h)}{h},
```

其中 $p=1$、$q=0$。

::::{prf:example}
:label: example-finitediffs-fd1bd1
设 $f(x)=x^2$，并在区间 $[0,1]$ 上取 $h=\frac{1}{4}$。由此得到节点 $0,\frac{1}{4},\frac{1}{2},\frac{3}{4},1$。计算 $f$ 在这些节点处的值，得到

```{math}
:numbered: false
f(0) = 0, \; f\left(\tfrac{1}{4}\right) = \tfrac{1}{16},\; f\left(\tfrac{1}{2}\right)=\tfrac{1}{4},\; f\left(\tfrac{3}{4}\right)=\tfrac{9}{16}, \; f(1)=1.
```

由此得到四个前向差分估计：

```{math}
:numbered: false
\begin{aligned}
f'(0) & \approx 4\left(\tfrac{1}{16}-0\right), &\quad
f'\left(\tfrac{1}{4}\right)& \approx 4\left(\tfrac{1}{4}-\tfrac{1}{16}\right), \\
f'\left(\tfrac{1}{2}\right)& \approx 4\left(\tfrac{9}{16}-\tfrac{1}{4}\right), &\quad
f'\left(\tfrac{3}{4}\right) &\approx 4\left(1-\tfrac{9}{16}\right).
\end{aligned}
```

我们也得到四个后向差分估计：

```{math}
:numbered: false
\begin{aligned}
f'\left(\tfrac{1}{4}\right) &\approx 4\left(\tfrac{1}{16}-0\right), &\quad
f'\left(\tfrac{1}{2}\right) &\approx 4\left(\tfrac{1}{4}-\tfrac{1}{16}\right), \\
f'\left(\tfrac{3}{4}\right) &\approx 4\left(\tfrac{9}{16}-\tfrac{1}{4}\right), &\quad
f'\left(1\right) &\approx 4\left(1-\tfrac{9}{16}\right).
\end{aligned}
```

注意，每次用到的都是同四个差分，只是我们把它们解释为在不同节点处的导数估计。
::::

正如{numref}`例 {number} <example-finitediffs-fd1bd1>`所指出的，{eq}`forwardFD11`和{eq}`backwardFD11`之间唯一实质性的区别，就是我们把 $f'$ 看作在左节点还是右节点处取值。根据对称性，我们自然会想到在两节点的中点处估计它。这正是构造中心差分公式的出发点。

下面取 $p=q=1$，推导最短的中心差分公式。为方便起见，令 $x=0$；这不会影响结果。这样一来，{eq}`fdformula`中就可以使用 $f(-h)$、$f(0)$ 和 $f(h)$。

注意，{eq}`forwardFD11`就是经过点 $\bigl(0,f(0)\bigr)$ 和 $\bigl(h,f(h)\bigr)$ 的直线的斜率。要利用这三个函数值，一种方法是对插值经过 $\bigl(-h,f(-h)\bigr)$ 的二次多项式求导（另见@problem-finitediffs-interp）：

```{math}
:label: fdinterp2
Q(x) = \frac{x(x-h)}{2h^2} f(-h) - \frac{x^2-h^2}{h^2} f(0) + \frac{x(x+h)}{2h^2} f(h).
```

于是得到

```{math}
:label: centerFD12
f'(0) \approx Q'(0) = \frac{f(h)-f(-h)}{2h}.
```

这个结果等价于{eq}`fdformula`中取 $p=q=1$，权重为 $a_{-1}=-\frac{1}{2}$、$a_0=0$ 和 $a_1=\frac{1}{2}$ 的情形。注意，推导过程中虽然用到了 $f(0)$，但它最终对应的权重为零。

除了形式上的对称之美，我们还会在{numref}`section-localapprox-fd-converge`中看到，与单边公式相比，{eq}`centerFD12`还有另一项重要优点。

```{index} interpolation; by polynomials
```

原则上，我们可以用同一套步骤推导任意有限差分公式：先对给定的函数值作插值，再对插值函数精确求导。{numref}`table-FDcenter`列出了中心差分的一些结果，{numref}`table-FDforward`则列出了前向差分的一些结果。两张表都给出了在 $x=0$ 处估计导数所用的权重。要得到后向差分，只需将{numref}`table-FDforward`中任意一行的系数变号并倒序排列；参见@problem-finitediffs-backward。

```{table} 中心有限差分公式的权重。
:label: table-FDcenter

| 阶数             | $-4h$           | $-3h$            | $-2h$          | $-h$           | $0$ | $h$           | $2h$            | $3h$            | $4h$             |
|:----------------:|:---------------:|:----------------:|:--------------:|:--------------:|:---:|:-------------:|:---------------:|:---------------:|:----------------:|
| 2                |                 |                  |                | $-\frac{1}{2}$ | $0$ | $\frac{1}{2}$ |                 |                 |                  |
| 4                |                 |                  | $\frac{1}{12}$ | $-\frac{2}{3}$ | $0$ | $\frac{2}{3}$ | $-\frac{1}{12}$ |                 |                  |
| 6                |                 | $-\frac{1}{60}$  | $\frac{3}{20}$ | $-\frac{3}{4}$ | $0$ | $\frac{3}{4}$ | $-\frac{3}{20}$ | $\frac{1}{60}$  |                  |
| 8                | $\frac{1}{280}$ | $-\frac{4}{105}$ | $\frac{1}{5}$  | $-\frac{4}{5}$ | $0$ | $\frac{4}{5}$ | $-\frac{1}{5}$  | $\frac{4}{105}$ | $-\frac{1}{280}$ |
```

```{table} 前向有限差分公式的权重。要得到后向差分，只需改变系数的符号并将系数顺序反转。
:label: table-FDforward

| 阶数          | $0$              | $h$ | $2h$           | $3h$          | $4h$           |
|:-------------:|:----------------:|:---:|:--------------:|:-------------:|:--------------:|
|  1            | $-1$             | $1$ |                |               |                |
|  2            | $-\frac{3}{2}$   | 2   | $-\frac{1}{2}$ |               |                |
|  3            | $-\frac{11}{6}$  | 3   | $-\frac{3}{2}$ | $\frac{1}{3}$ |                |
|  4            | $-\frac{25}{12}$ | $4$ | $-3$           | $\frac{4}{3}$ | $-\frac{1}{4}$ |
```

在公式中采用更多函数值，主要是为了提高精度。精度用{term}`精度阶`衡量，表格中列出了相应结果，[第 5.5 节](#section-localapprox-fd-converge)将进一步讨论。

````{prf:example}
根据表格，下面给出三个具体的有限差分公式：

```{math}
\begin{split}
f'(0) &\approx \tfrac{1}{h} \left[ \tfrac{1}{12} f(-2h)
- \tfrac{2}{3} f(-h) + \tfrac{2}{3} f(h) - \tfrac{1}{12} f(2h) \right], \\[1mm]
f'(0) &\approx \tfrac{1}{h} \left[ -\tfrac{3}{2} f(0) + 2 f(h) -\tfrac{1}{2} f(2h) \right], \\[1mm]
f'(0) &\approx \tfrac{1}{h} \left[ \tfrac{1}{2} f(-2h) - 2 f(-h) + \tfrac{3}{2} f(0) \right].
\end{split}
```
````

::::{prf:example} 有限差分
:label: demo-finitediffs-fd1

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-finitediffs-fd1-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-finitediffs-fd1-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-finitediffs-fd1-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_979cx78a&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_m2yu82jt%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 高阶导数

许多应用都需要函数的二阶导数。一个看似自然的做法是对有限差分再取有限差分。例如，将 {eq}`centerFD12` 应用于 $f'$，得到

```{math}
f''(0) \approx  \frac{ f'(h) - f'(-h) }{2h}.
```

然后，再将 {eq}`centerFD12` 应用于其中的 $f'$ 近似值，得到

```{math}
:label: fd-twocenter
f''(0) \approx  \frac{ f(-2h) - 2 f(0) + f(2h) }{4h^2}.
```

这是一个有效的公式，但它用到了 $\pm 2h$ 处的函数值，而不是距离更近的 $\pm h$ 处的函数值。更好的做法也更容易推广：回到 {eq}`fdinterp2` 中的二次多项式 $Q(x)$，用 $Q''(0)$ 近似 $f''(0)$。这样得到

```{math}
:label: centerFD22
  f''(0) \approx  \frac{ f(-h) - 2 f(0) + f(h) }{h^2},
```

这就是最简单的**中心二阶差分公式**。与求一阶导数时一样，我们可以在 {eq}`fdformula` 中选取更大的 $p$ 和 $q$，得到新的公式，例如

```{math}
:label: forwardFD21
f''(0) \approx \frac{ f(0) - 2 f(h) + f(2h) }{h^2},
```

以及

```{math}
:label: forwardFD22
f''(0) \approx \frac{ 2f(0) - 5 f(h) + 4 f(2h) -f(3h) }{h^2}.
```

对于二阶导数，把前向差分改写为后向差分时，需要颠倒权重的顺序，但*不*改变权重的符号。

::::{prf:example} $f''$ 的有限差分
:label: demo-finitediffs-fd2

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-finitediffs-fd2-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-finitediffs-fd2-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-finitediffs-fd2-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_tru1vcjk&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_uolj4jwg%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 任意节点

虽然在等距节点处取函数值是常见且方便的情形，但节点位置也可以任意选取。有限差分公式的一般形式为

```{math}
:label: fdgenformula
  f^{(m)}(0) \approx \sum_{k=0}^{r} c_{k,m} \,f(t_k).
```

我们不再假设节点等距，因此公式中没有可用的“$h$”。和之前一样，对自变量作任意平移后，权重仍可直接使用。权重仍可通过“插值再求导”的步骤求出，但代数运算会变得复杂。所幸，有一种优雅的递推算法——**Fornberg 算法**，可以计算任意所需公式的权重。我们不作推导，直接给出该算法，见 {numref}`函数 {number} <function-fdweights>`。

``````{prf:algorithm} fdweights
:label: function-fdweights

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-fdweights-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-fdweights-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-fdweights-python
:::
````
`````
``````

::::{prf:example} 任意节点上的有限差分
:label: demo-finitediffs-fd-weights

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-finitediffs-fd-weights-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-finitediffs-fd-weights-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-finitediffs-fd-weights-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ese8nyii&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_ghl0waib%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-finitediffs-interp
✍ 本题涉及由 {eq}`fdinterp2` 定义的 $Q(x)$。  

**(a)** 证明 $Q(x)$ 在 $x=-h$、$x=0$ 和 $x=h$ 处分别插值 $f$ 的三个函数值。

**(b)** 证明 $Q'(0)$ 给出由 {eq}`centerFD12` 定义的有限差分公式。

``````

``````{exercise}
:label: problem-finitediffs-backward
**(a)** ✍ {numref}`table-FDforward` 列出了 {eq}`fdformula` 中 $p=0$ 时的向前差分公式。证明变量替换 $g(x) = f(-x)$ 会将这些公式变为 $q=0$ 时的向后差分公式，并仿照 {numref}`table-FDforward` 写出向后差分公式的表格。

**(b)** ⌨ 给定节点 $t_0=0.9$、$t_1=1$、$t_2=1.1$，以及 $f(x) = \sin(2x)$。利用 {numref}`table-FDcenter` 和 {numref}`table-FDforward` 中的公式，分别计算 $f'$ 在这三个节点处的二阶精度近似。
``````

``````{exercise}
:label: problem-finitediffs-centered
⌨ 设 $f(x)=e^{-x}$、$x=0.5$、$h=0.2$。利用 {numref}`Function {number} <function-fdweights>` 求出以 $x$ 为中心的五个节点上所需的权重，计算 $f$ 的一阶、二阶、三阶和四阶导数的有限差分近似。列表给出各阶导数的数值及相应误差。
``````

``````{exercise}
:label: problem-finitediffs-table
⌨ 仿照 @demo-finitediffs-fd-weights，利用 {numref}`Function {number} <function-fdweights>`，分别对长度为 3、5、7 和 9 的中心节点向量生成一张类似于 {numref}`table-FDcenter` 的表，列出二阶导数 $f''(0)$ 的有限差分公式。（无需给出精度阶数，只需列出权重。）
``````

``````{exercise}
:label: problem-finitediffs-tan
⌨ 本题中设 $f(x)=\tan(2x)$。

**(a)** ⌨ 使用 {numref}`Function {number} <function-fdweights>`，利用五个节点 $t_j=0.3+jh$（$j=-2,\ldots,2$）和 $h=0.05$，求 $f''(0.3)$ 的有限差分近似，并与 $f''(0.3)$ 的精确值比较。

**(b)** ⌨ 对节点 $t_j=0.75+jh$，重复 (a) 中的步骤，求 $f''(0.75)$ 的近似。为什么有限差分结果如此不准确？（提示：画出 $f$ 的图像或许会有所帮助。）
``````

``````{exercise}
:label: problem-finitediffs-fdbd
✍ 先对 $f'$ 应用 {eq}`forwardFD11`，再在所得结果中用 {eq}`backwardFD11` 代替 $f'$，求由此得到的 $f''(0)$ 有限差分公式。  
``````

``````{exercise}
:label: problem-finitediffs-lhopital
**(a)** ✍ 利用洛必达法则证明，当 $h\to 0$ 时，中心差分公式近似 {eq}`centerFD12` 收敛为等式。

**(b)** ✍ 推导有限差分权重 {eq}`fdformula` 必须满足的两个条件，这两个条件来自要求公式在 $h\to 0$ 时收敛。（提示：考虑应用洛必达法则需要满足什么条件，以及应用该法则后的结果。）
``````
