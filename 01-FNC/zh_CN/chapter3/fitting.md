---
numbering:
  enumerator: 3.1.%s
---
(section-leastsq-fitting)=

# 将函数拟合到数据

```{index} interpolation; by polynomials
```

在 {numref}`section-linsys-polyinterp` 中，我们看到如何用多项式插值数据，也就是说，构造一个连续函数，使其在给定点处取指定值。但在许多应用中，插值未必合适。

::::{prf:example} 温度数据插值
:label: demo-fitting-tempinterp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fitting-tempinterp-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fitting-tempinterp-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fitting-tempinterp-python
:::
```` 
`````

::::

```{index} data fitting
```

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_icey153m&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_4vs9d66g%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

很多时候，放宽插值要求可以得到更好的结果。对于多项式，这样做可以降低多项式的次数，从而限制其局部极大值点和极小值点的数量。设给定点为 $(t_i,y_i)$，其中 $i=1,\ldots,m$。我们用以下多项式表示这些数据：

```{math}
:label: vanderls
y \approx f(t) = c_1 + c_2t + \cdots + c_{n-1} t^{n-2} + c_n t^{n-1},
```

其中 $n<m$。与 {eq}`vandersystem` 一样，我们可以用矩阵向量乘法表示一组 $f$ 值。换言之，我们要寻找一个近似解：

```{math}
:label: vandersystemrect
\begin{bmatrix} y_1 \\ y_2 \\ y_3 \\ \vdots \\ y_m \end{bmatrix} \approx
\begin{bmatrix}
f(t_1)                               \\
f(t_2)                               \\
f(t_3)                               \\
\vdots                               \\
f(t_m)
\end{bmatrix} =
\begin{bmatrix}
1      & t_1    & \cdots & t_1^{n-1} \\
1      & t_2    & \cdots & t_2^{n-1} \\
1      & t_3    & \cdots & t_3^{n-1} \\
\vdots & \vdots &        & \vdots    \\
1      & t_m    & \cdots & t_m^{n-1} \\
\end{bmatrix}
\begin{bmatrix}
c_1                                  \\
c_2                                  \\
\vdots                               \\
c_n
\end{bmatrix}
= \mathbf{V} \mathbf{c}.
```

```{index} Vandermonde matrix
```

注意，$\mathbf{V}$ 的结构与 {eq}`vandersystem` 中的范德蒙德矩阵相同，但它是一个 $m\times n$ 矩阵，因此行数多于列数。一般来说，用 $n<m$ 个变量不可能满足 $m$ 个条件，我们称这样的系统为**超定系统**。我们不能精确地求解该系统，而必须寻找最佳近似。下文将明确说明“最佳近似”的含义；首先要指出的是，Julia 在求解方阵系统和超定系统时，使用的都是同一种反斜杠记法。

::::{prf:example} 拟合温度数据
:label: demo-fitting-tempfit

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fitting-tempfit-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fitting-tempfit-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fitting-tempfit-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ges4y8cc&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_iscymz9h%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 最小二乘问题的形式

一般来说，我们的拟合函数具有如下形式

```{math}
:label: fitbasis
f(t) = c_1 f_1(t) + \cdots + c_n f_n(t)
```

其中，$f_1,\ldots,f_n$ 都是已知函数，不含待定参数。因此，只有 $c_1,\ldots,c_n$ 需要确定。线性最小二乘问题的关键特征是，拟合函数对未知参数只具有*线性*依赖关系。例如，形如 $f(t)=c_1 + c_2 e^{c_3 t}$ 的函数就不属于这一类。

对于每个观测点 $(t_i,y_i)$，我们定义残差为 $y_i - f(t_i)$。一种合理的拟合准则是最小化

```{math}
  R(c_1,\ldots,c_n) = \sum_{i=1}^m\, [ y_i - f(t_i) ]^2,
```

在所有可能的参数取值 $c_1,\ldots,c_n$ 中取最小值。我们可以用线性代数将这个问题写成 $R=\mathbf{r}^T \mathbf{r}$，其中

```{math}
\mathbf{r} =
\begin{bmatrix}
y_1 \\ y_2 \\ \vdots \\y_{m-1} \\ y_m
\end{bmatrix} -
\begin{bmatrix}
f_1(t_1) & f_2(t_1) & \cdots & f_n(t_1) \\[1mm]
f_1(t_2) & f_2(t_2) & \cdots & f_n(t_2) \\[1mm]
& \vdots \\
f_1(t_{m-1}) & f_2(t_{m-1}) & \cdots & f_n(t_{m-1}) \\[1mm]
f_1(t_m) & f_2(t_m) & \cdots & f_n(t_m) \\[1mm]
\end{bmatrix}
\begin{bmatrix}
c_1 \\ c_2 \\ \vdots \\ c_n
\end{bmatrix}.
```

注意到 $\mathbf{r}^T\mathbf{r}=\| \mathbf{r} \|_2^2$，并将变量重新命名以统一表述后，我们得到一般形式的{term}`线性最小二乘问题`。

```{index} ! argmin
```

```{index} ! linear least-squares problem
```

````{prf:definition} 线性最小二乘问题
:label: definition-leastsq
给定 $\mathbf{A}\in\real^{m \times n}$ 和 $\mathbf{b}\in\real^m$，其中 $m>n$，求

```{math}
:label: linls
\argmin_{{\mathbf{x}\in \real^n}} \, \twonorm{\mathbf{b}-\mathbf{A} \mathbf{x}}^2.
```
````

:::{note}
@linls 中的记号 **argmin** 表示要找出使目标函数取得最小值的 $\mathbf{x}$。
:::

```{note}
@linls 也可以描述为一个{term}`超定 <overdetermined>`线性系统。由于系统 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的行数多于列数，它对 $\mathbf{x}$ 施加了过多约束，因此无法同时满足所有约束。
```

```{index} norm; vector
```

虽然我们可以选择在任意向量范数下进行最小化，但 2-范数是最常见、也最方便的选择。*本章余下部分我们只使用 2-范数。* 在 $\mathbf{A}$ 非奇异且 $m=n$ 的特殊情形下，线性最小二乘问题与线性方程组问题的定义一致：$\mathbf{A}\mathbf{x}=\mathbf{b}$ 的解满足 $\mathbf{r}=\boldsymbol{0}$，而 $\| \mathbf{r} \|_2^2 \ge 0$ 的全局最小值正是零。

## 变量替换

```{index} data fitting; by straight line
```

多项式最小二乘拟合中最熟悉、最常见的情形是直线 $f(t) = c_1 + c_2 t$。某些其他拟合函数也可以通过变量变换化为这种形式。例如，假设我们想用 $g(t)= a_1 e^{a_2 t}$ 拟合数据。那么

```{math}
:label: exptransfit
\log y \approx \log g(t) = (\log a_1) + a_2 t = c_1 + c_2 t.
```

```{index} data fitting; power law
```

虽然用 $g(t)$ 拟合 $y_i$ 时，拟合参数之间是非线性关系，但用直线拟合 $\log y$ 则是一个线性问题。类似地，幂律关系 $y\approx f(t)=a_1 t^{a_2}$ 等价于

```{math}
:label: powtransfit
\log y \approx (\log a_1) + a_2 (\log t).
```

因此，可以将变量 $z=\log y$ 表示为变量 $s=\log t$ 的线性函数并进行拟合。实际应用中，分别使用半对数图和双对数图，可以轻松识别这两种情形——指数拟合和幂律拟合。

::::{prf:example} 拟合幂律
:label: demo-fitting-pirate
数千年来，人们一直着迷于寻找 $\pi$ 的数值近似。一条著名公式是

$$
\displaystyle \frac{\pi^2}{6} = 1 + \frac{1}{2^2} + \frac{1}{3^2} + \cdots.
$$

设 $s_k$ 为上面级数的前 $k$ 项之和，并令 $p_k = \sqrt{6s_k}$。下面给出一种精巧的方法，用简洁的代码计算这两个数列。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-fitting-pirate-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-fitting-pirate-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-fitting-pirate-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_rtd5uk4p&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_ekr5corr%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-fitting-minimize 
✍ 设 $f$ 是一个二阶可微的非负实函数。证明：如果存在 $x^*$ 使得 $f'(x^*)=0$ 且 $f''(x^*)>0$，那么 $x^*$ 是函数 $[f(x)]^2$ 的局部极小点。（这说明，在最小二乘问题中求极小值时，可以省去平方根。）

``````

``````{exercise}
:label: problem-fitting-census
⌨ 下面给出美国人口普查数据，单位为百万。普查每十年进行一次，数据从 1790 年开始，到 2010 年结束。

``` julia
3.929, 5.308, 7.240, 9.638, 12.87, 17.07, 23.19, 31.44, 39.82, 50.19, 62.95, 76.21,
92.22, 106.0, 122.8, 132.2, 150.7, 179.3, 203.3, 226.5, 248.7, 281.4, 308.7
```

**(a)** 为这些数据拟合一个最佳三次多项式。将数据绘制为散点，并在同一图中绘制覆盖整个时间范围的三次多项式光滑曲线。标注坐标轴。拟合结果对 2000 年、2010 年和 2020 年的人口有何预测？

**(b)** 查找 2000 年、2010 年和 2020 年美国的实际人口，并与 (a) 中的预测值比较。
``````

``````{exercise}
:label: problem-fitting-movie
⌨  以下是 2012 年电影《饥饿游戏》在美国每周的票房收入（单位：美元）。（来源：boxofficemojo.com。）

```julia
189932838, 79406327, 46230374, 26830921, 18804290,
13822248, 7474688, 6129424, 4377675, 3764963, 2426574,
1713298, 1426102, 1031985, 694947, 518242, 460578, 317909
```

将这些数据拟合为 $y(t)\approx a e^{b t}$ 的形式。先使用坐标轴的常规线性刻度，将数据与拟合曲线绘制在一起；再将纵轴改为对数刻度，重新绘制。 
``````

``````{exercise}
:label: problem-fitting-periodic
⌨ 本题要求你在一个周期 $0 < t \le 2\pi$ 上，求周期函数 $g(t)=e^{\sin(t-1)}$ 的近似。定义以下数据：

```{math}
:numbered: false
t_i = \frac{2\pi i}{60}, \quad y_i = g(t_i), \quad i=1,\ldots,60.
```

**(a)** 求最小二乘拟合的系数

```{math}
:numbered: false
y(t) \approx c_1 + c_2t + \cdots + c_7 t^6.
```

将数据点与拟合曲线绘制在同一张图上。

**(b)** 求最小二乘拟合的系数

```{math}
:numbered: false
y \approx d_1 + d_2\cos(t) + d_3\sin(t) + d_4\cos(2t) + d_5\sin(2t).
```

与 (a) 不同，这里的拟合函数本身是周期函数。将数据点与拟合曲线绘制在同一张图上。（拟合效果应优于多项式拟合，尤其是在端点附近。）
``````

``````{exercise}
:label: problem-fitting-tanh
⌨ 定义一个向量，其元素为 $0, 0.5, 1, 1.5, \dots, 10$；再定义另一个向量，其元素为 $y_i = \tanh(t_i)$。

**(a)** 用三次多项式拟合这些数据。在区间 $0 \le t \le 10$ 上，将数据与多项式拟合曲线绘制在同一张图上。（拟合效果不会很好。）

**(b)** 用函数 $c_1 + c_2z + c_3z^2 + c_4z^3$ 拟合这些数据，其中 $z=t^2/(1+t^2)$。将数据与拟合曲线绘制在同一张图上。新变量 $z$ 的什么特性使这种拟合比原来的三次多项式拟合好得多？

``````

``````{exercise}
:label: problem-fitting-pi
⌨ 求 $\pi$ 的一个级数是

```{math}
:numbered: false
\frac{\pi}{2} = 1 + \frac{1}{3} + \frac{1\cdot 2}{3\cdot5} + \frac{1\cdot 2\cdot 3}{3\cdot 5\cdot 7} + \cdots.
```

令 $s_k$ 为右侧前 $k$ 项的和，并令 $e_k=|s_k-\pi/2|$。

**(a)** 计算 $k=1,\ldots,20$ 时的 $e_k$，并在对数-线性坐标下绘制这个数列。

**(b)** 用最小二乘拟合 $e_k \approx a \cdot b^k$，求出 $a$ 和 $b$，并将拟合曲线叠加到 (a) 中的图上。
``````

``````{exercise}
:label: problem-fitting-planets
 ⌨ 开普勒发现，行星的轨道周期 $\tau$ 与其到太阳的平均距离 $R$ 满足关系 $\tau=c R^{\alpha}$，其中 $\alpha$ 是一个简单的有理数。请根据下表进行线性最小二乘拟合，以确定 $\alpha$ 最可能的简单有理数值。

| 行星 | 与太阳的距离（百万千米） | 轨道周期（天） |
|---------|:--------------------------------------------:|:-----------:|
| 水星 | 57.9 | 88.0 |
| 金星 | 108.2 | 224.7 |
| 地球 | 149.6 | 365.2 |
| 火星 | 228.0 | 687.0 |
| 木星 | 778.5 | 4331 |
| 土星 | 1432 | 10750 |
| 天王星 | 2867 | 30590 |
| 海王星 | 4515 | 59800 |


``````{exercise}
:label: problem-fitting-inverse
 ✍ 证明，求形如

```{math}
:numbered: false
y(t) \approx \frac{a}{t+b}
```

的拟合可以通过改写方程转化为一个线性拟合问题（其中待定系数不同）。
``````

``````{exercise}
:label: problem-fitting-lft
 ✍ 说明如何将其转化为一个线性最小二乘拟合问题，从而在 $t>1$ 时求出数据拟合问题 $y(t)\approx t/(at+b)$ 中的常数 $a$ 和 $b$。
``````
