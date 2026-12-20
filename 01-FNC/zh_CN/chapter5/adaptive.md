---
numbering:
  enumerator: 5.7.%s
---
(section-localapprox-adaptive)=

# 自适应积分

```{index} numerical integration
```

到目前为止，我们计算积分时只使用等距节点。但有些问题显然更适合采用非均匀分布的节点，@demo-adapt-motive 展示了这样的例子。

::::{prf:example} 自适应积分的动机
:label: demo-adapt-motive

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-adapt-motive-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-adapt-motive-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-adapt-motive-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_tf3ppcd8&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_gwqmrine%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

我们希望有一种算法，能够自动检测并应对 @demo-adapt-motive 中的情形。这种特性称为**自适应性**。

## 误差估计

```{index} Simpson's formula
```

理想情况下，我们希望根据积分结果的误差来决定如何调整。若能准确知道误差，就等于知道了精确答案；不过，我们可以利用 {numref}`section-localapprox-integration` 中的外推技术来估计误差。考虑从梯形公式的估计值出发，经过一级外推得到的辛普森公式 {eq}`extraplevel1`：

```{math}
:label: extraplevel1repeat
  S_f(2n) = \frac{1}{3} \Bigl[ 4 T_f(2n) - T_f(n) \Bigr].
```

我们预期这种方法具有四阶精度，即，

```{math}
  \int_a^b f(x)\, dx = S_f(2n) + O(n^{-4}),
```

还可以进一步外推，得到六阶精度，见 {eq}`nc-sixth`：

```{math}
:label: extraplevel2repeat
  R_f(4n) = \frac{1}{15} \Bigl[ 16 S_f(4n) - S_f(2n) \Bigr].
```

由于精度阶更高，$R_f(4n)$ 应当比 $S_f(4n)$ 更准确。因此，可以用下面的量较好地估计两个辛普森近似值中较准确者的误差：

```{math}
:label: adapterr
  E = R_f(4n) - S_f(4n) = \frac{S_f(4n) - S_f(2n)}{15}.
```

```{index} adaptivity; in integration, divide and conquer
```

## 分而治之

如果我们判断 $|E|$ 已经足够小，就可以结束计算。作出这一判断时需要谨慎。例如，假设精确积分值为 $10^{20}$。若要求 $|E| < \delta\ll 1$，那么在双精度下毫无意义，因为这要求超过 20 位有效数字。因此，只检查误差的绝对大小并不合适。反过来，考虑积分：

```{math}
  \int_{10^{-6}}^{2\pi} 2 \sin x\, dx \approx -10^{-12}.
```

我们很可能会采样到绝对值大于（例如）$1/2$ 的被积函数值，因此，要得到这个很小的结果，就必须依赖相消。我们不能指望得到超过 4–5 位有效数字，所以也不建议严格检验相对误差。换言之，我们可以要求误差相对于数据（即被积函数）足够小；被积函数的量级为 $O(1)$，但误差不必相对于答案本身足够小。

通常，我们同时使用相对误差和绝对误差，并在其中任一项足够小时停止计算。代数形式的检验条件为

```{math}
:label: absreltolerance
  |E| < \delta_a + \delta_r |S|,
```

其中，$S$ 是积分的近似值，$\delta_a$ 和 $\delta_r$ 分别是给定的绝对误差容限和相对误差容限。

当 $|E|$ 不满足 {eq}`absreltolerance` 时，我们将区间 $[a,b]$ 二等分，利用恒等式

```{math}
  \int_a^b f(x)\, dx = \int_a^{(a+b)/2} f(x)\, dx + \int_{(a+b)/2}^b f(x)\, dx,
```

然后分别计算两个半区间上的积分近似值。对每个半区间，都递归地应用辛普森公式和误差估计准则，并在需要时继续二等分。这种方法在计算机科学中称为**分而治之**：递归地把问题拆分成更容易处理的部分，再将结果合并。

## 实现

通常只需使用最简公式 $S_f(4)$ 及其误差估计 $E$ 来决定如何自适应计算。计算 $S_f(4)$ 需要三个梯形公式估计值 $T_f(1)$、$T_f(2)$ 和 $T_f(4)$。正如 {eq}`nc-doubling` 和 @demo-int-extrap 中所述，只需计算 $T_f(4)$ 中的五个被积函数值，就足以得到上述所有估计值。

{numref}`函数 {number} <function-intadapt>` 给出了一个实现。它使用五个函数值，计算 $n=1$、$n=2$ 和 $n=4$ 时的三个梯形公式估计值，并两次应用更新公式 {eq}`nc-doubling`。接着，它计算两个辛普森近似值，并用 {eq}`adapterr` 估计误差。

如果误差估计通过测试 {eq}`absreltolerance`，就返回较好的辛普森近似值，作为给定区间上的积分值。否则，将区间二分，递归调用程序计算两个子区间上的积分，再将结果相加，得到整个区间上的积分。

```{index} Julia; keyword function arguments
```

(function-intadapt)=

``````{prf:algorithm} intadapt

`````{tab-set}
````{tab-item} Julia
:sync: julia

:::{embed} #function-intadapt-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab

:::{embed} #function-intadapt-matlab
:::
```` 

````{tab-item} Python
:sync: python

:::{embed} #function-intadapt-python
:::
````
`````
``````

::::{prf:example} 使用自适应积分
:label: demo-adapt-usage

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-adapt-usage-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-adapt-usage-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-adapt-usage-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_vqy6ce7i&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_qo6l8ei1%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

自适应积分及其误差估计虽然功能强大，但也要付出一定代价。误差估计不可能在所有情况下都完美无缺，因此有时结果的精度达不到要求，有时则会对被积函数求值过多。如果积分只是更大规模计算中的一个步骤，还可能出现一些不易察觉的问题（见 @problem-adaptive-nonsmooth）。

## 练习

% 必须保留为 #1

``````{exercise}
:label: problem-adaptive-tests
⌨ 对下面的每个积分，使用 {numref}`函数 {number} <function-intadapt>`，依次取误差容限 $10^{-2},10^{-3},\ldots,10^{-12}$。将误差和所用的被积函数求值节点数列成表格，并绘制收敛图，如 @demo-adapt-usage 中所示，与四阶精度作比较。（这些积分选自 {cite}`baileyComparisonThree2005`。）

**(a)** $\displaystyle \int_0^1 x\log(1+x)\, dx = \frac{1}{4}$

**(b)** $\displaystyle \int_0^1 x^2 \tan^{-1}x\, dx = \frac{\pi-2+2\log 2}{12}$

**(c)** $\displaystyle \int_0^{\pi/2}e^x \cos x\, dx = \frac{e^{\pi/2}-1}{2}$

**(d)** $\displaystyle \int_{0}^1 \sqrt{x} \log(x) \, dx = -\frac{4}{9}$（注意：当 $x\to 0$ 时，被积函数的极限为零；但你必须谨慎实现该函数，使其在 $x=0$ 时返回 $f(0)=0$，或者将积分下限设为 $x=\macheps$。）

**(e)** $\displaystyle \int_0^1 \sqrt{1-x^2}\, dx = \frac{\pi}{4}$
``````

``````{exercise}
:label: problem-adaptive-estimate
⌨ 对下面的每个积分：(i) 仿照 @demo-adapt-usage，求出至少 12 位有效数字的真值；(ii) 使用 {numref}`函数 {number} <function-intadapt>`，以 $10^{-8}$ 为误差容限计算积分；(iii) 计算绝对误差和所用节点数；(iv) 利用欧拉–麦克劳林公式 {eq}`eulermaclaurin` 中的 $O(h^2)$ 项，估算复合梯形公式采用固定步长时，为达到 $10^{-8}$ 的绝对误差所需的节点数。

**(a)** $\displaystyle \int_{0.1}^3 \operatorname{sech}(\sin(1/x))\, d x$

**(b)** $\rule[2em]{0pt}{0pt} \displaystyle\int_{-0.9}^9 \ln((x+1)^3))\, d x$

**(c)** $\rule[2em]{0pt}{0pt} \displaystyle\int_{-\pi}^\pi \cos(x^3)\, d x$

``````

```{index} improper integral
```

``````{exercise}
:label: problem-adaptive-improper
⌨ 对于 $\gamma>0$，像 $\displaystyle \int_0^1 x^{-\gamma}\, dx$ 这样的积分，其被积函数在一个或两个端点处无界，称为*反常积分*。尽管存在奇点，只要 $\gamma<1$，该积分仍有有限值。处理 $f(t_0)$ 取无穷值这一问题的一种方法，是用一个很小的数 $\epsilon$ 替换积分下限。（第 9 章将介绍处理反常积分的一种更稳健的方法。）

使用 {numref}`函数 {number} <function-intadapt>`，取容差 $10^{-14}$，当 $\gamma=2/3$ 且 $\epsilon=10^{-15},10^{-16},\ldots,10^{-45}$ 时，绘制误差关于 $\epsilon$ 的双对数图。
``````

``````{exercise}
:label: problem-adaptive-extrapolation
⌨ 按照我们在 {numref}`函数 {number} <function-intadapt>` 中的思路，一个有点奇怪的结果是：算法只用我们认为更准确的六阶结果来估计误差；实际返回的却是据称精度较低的 $S_f(2n)$。改为返回外推值 $R_f(4n)$ 的做法称为*局部外推*。

修改 {numref}`函数 {number} <function-intadapt>`，使其采用局部外推；然后重复 @problem-adaptive-tests 的 (a) 和 (e) 两部分，并将观测到的收敛情况分别与四阶和六阶收敛进行比较。
``````

```{index} sine integral function
```

``````{exercise}
:label: problem-adaptive-si
⌨ *正弦积分函数*定义为

```{math}
:numbered: false
\operatorname{Si}(x) = \int_0^x \frac{\sin z}{z}\, dz.
```

使用 {numref}`函数 {number} <function-intadapt>` 绘制 Si 在区间 $[1,10]$ 上的图像。注意：需要将积分下限替换为 $\macheps$。
``````

``````{exercise}
:label: problem-adaptive-nonsmooth
⌨  自适应积分也有一些微妙的缺点。本练习以*误差函数*为基础。误差函数是一个光滑函数，定义如下：

```{math}
:numbered: false
\operatorname{erf}(x) = \frac{2}{\sqrt{\pi}}\int_0^x e^{-s^2}\,ds.
```

**(a)** 定义函数 $g$，用 $n=300$ 的 {numref}`函数 {number} <function-trapezoid>` 近似 erf。在区间 $[0,3]$ 内取 500 个点，绘制误差 $g(x)-\operatorname{erf}(x)$。

**(b)** 再定义一个近似函数 $h$，用误差容限 $10^{-7}$ 调用 {numref}`函数 {number} <function-intadapt>`。像 (a) 一样绘制 $h$ 的误差。为什么它看起来与前一种情形很不一样？

**(c)** 假设你想通过对两个近似函数之一使用求根方法，求出满足 $\operatorname{erf}(x) = .95$ 的 $x$。为什么 (a) 中的近似更合适？
``````
