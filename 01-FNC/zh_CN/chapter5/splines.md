---
numbering:
  enumerator: 5.3.%s
---
(section-localapprox-splines)=

# 三次样条

```{index} interpolation; by piecewise polynomials
```

分段线性插值函数是连续的，但其导数不连续。我们通常希望插值函数更光滑，也就是说，希望它有若干阶连续导数。最常用的选择是分段三次函数。

```{index} ! cubic spline, ! spline (cubic spline)
```

::::{prf:definition} 三次样条
:label: definition-cubicspline
{term}`三次样条 <cubic spline>` 是一种分段三次函数，在每一点都具有两个连续导数。
::::

我们用 $S(x)$ 表示三次样条插值函数。和前面一样，设给定互不相同的节点 $t_0 < t_1 < \cdots < t_n$（节点不必等距）以及数据 $y_0,\ldots,y_n$。对每个 $k=1,\ldots,n$，按定义，样条函数 $S(x)$ 在区间 $[t_{k-1},t_k]$ 上是一个三次多项式 $S_k(x)$，将其写作

```{math}
:label: splinepw
 S_k(x) = a_k + b_k(x-t_{k-1}) + c_k(x-t_{k-1})^2 + d_k(x-t_{k-1})^3, \qquad k=1,\ldots,n,
```

其中 $a_k,b_k,c_k,d_k$ 是待定的值。总共有 $4n$ 个这样的待定系数。

## 光滑性条件

通过施加以下约束，我们可以保证 $S$ 在每一点至少有两个连续导数。

**1. $S_k$ 在两个端点处都插值。**

代数上，我们要求对每个 $k=1,\dots,n$，都有 $S_k(t_{k-1})=y_{k-1}$ 和 $S_k(t_k)=y_k$。根据 {eq}`splinepw`，这些条件可写为

```{math}
:label: spline0a
a_k = y_{k-1},
```

```{math}
:label: spline0b
    a_k + b_k  h_k + c_k h_k^2 + d_k h_k^3 = y_{k}, \qquad k=1,\ldots,n,
```

其中用到了如下定义

```{math}
:label: splineh
h_k = t_{k}-t_{k-1}, \qquad k=1,\ldots,n.
```

$h_k$ 的值由节点确定。关键在于，约束方程中的未知系数只以*线性*形式出现。因此，我们将用线性代数来表示这些约束。左端点插值约束 {eq}`spline0a` 的矩阵形式为

```{math}
:label: spline0asys
\begin{bmatrix}
  \mathbf{I} & \boldsymbol{0} & \boldsymbol{0} & \boldsymbol{0}
\end{bmatrix}
\begin{bmatrix}
    \mathbf{a} \\ \mathbf{b} \\ \mathbf{c} \\ \mathbf{d}
\end{bmatrix}
=
  \begin{bmatrix}
  y_0 \\ \vdots \\ y_{n-1}
\end{bmatrix},
```

其中 $\mathbf{I}$ 是 $n\times n$ 单位矩阵。由 {eq}`spline0b` 给出的右端点插值约束可写为

```{math}
:label: spline0bsys
\begin{bmatrix}
  \mathbf{I} & \mathbf{H} & \mathbf{H}^2 & \mathbf{H}^3
\end{bmatrix}
\begin{bmatrix}
  \mathbf{a} \\ \mathbf{b} \\ \mathbf{c} \\ \mathbf{d}
\end{bmatrix}
  =
\begin{bmatrix}
  y_1 \\ \vdots \\ y_{n}
\end{bmatrix},
```

其中定义了对角矩阵

```{math}
:label: splinehsys
\mathbf{H}  =
\begin{bmatrix}
  h_1 & & & \\ & h_2 & & \\ & & \ddots & \\ & & & h_n
\end{bmatrix}.
```

合起来，{eq}`spline0asys` 和 {eq}`spline0bsys` 表示关于未知量的 $2n$ 个标量约束。

**2. $S'(x)$ 在内节点处连续。**

我们不知道插值函数在各节点处的斜率应当是多少，但希望从节点左侧和右侧趋近时，斜率相同。因此，在相邻两段分段定义的交界节点处，我们得到约束，例如 $S_1'(t_1)=S_2'(t_1)$，其余节点同理。总共有

```{math}
:label: spline1
b_k + 2 c_k h_k + 3 d_k h_k^2 = b_{k+1}, \qquad k=1,\dots,n-1.
```

把未知量移到左边后，这些约束可写成如下方程组：

```{math}
:label: spline1sys
\mathbf{E}
\begin{bmatrix}
  \boldsymbol{0} & \mathbf{J} & 2\mathbf{H} & 3\mathbf{H}^2
\end{bmatrix}
\begin{bmatrix}
  \mathbf{a} \\ \mathbf{b} \\ \mathbf{c} \\ \mathbf{d}
  \end{bmatrix}
= \boldsymbol{0},
```

这里我们定义了

```{math}
:label: splineJ
\mathbf{J} =
\begin{bmatrix}
  1  & -1 & & & \\ & 1 & -1 & & \\ & & \ddots & \ddots & \\ & & &1 & -1 \\ & & & & 1
\end{bmatrix},
```

而 $\mathbf{E}$ 是从单位矩阵中删去最后一行得到的 $(n-1)\times n$ 矩阵：

```{math}
:label: splineE
\mathbf{E} =
\begin{bmatrix}
  1  & 0 & & & \\ & 1 & 0 & & \\ & & \ddots & \ddots & \\ & & & 1&  0
\end{bmatrix}.
```

在左侧乘以 $\mathbf{E}$，会删去任意矩阵或向量的最后一行。因此，{eq}`spline1sys` 表示关于未知量的 $n-1$ 个约束。（注意，内节点只有 $n-1$ 个。）

**3. $S''(x)$ 在内节点处连续。**

这些约束同样只适用于内节点 $t_1,\dots,t_{n-1}$，形式为 $S_1''(t_1)=S_2''(t_1)$，其余节点同理。再次利用 {eq}`splinepw`，得到

```{math}
:label: spline2
  2 c_k + 6 d_k h_k = 2c_{k+1}, \qquad k=1,\dots,n-1.
```

写成方程组的形式（约去两边的因子 2）后，得到

```{math}
:label: spline2sys
\mathbf{E}
\begin{bmatrix}
\boldsymbol{0} & \boldsymbol{0} & \mathbf{J} & 3\mathbf{H}
\end{bmatrix}
\begin{bmatrix}
\mathbf{a} \\ \mathbf{b} \\ \mathbf{c} \\ \mathbf{d}
\end{bmatrix}
= \boldsymbol{0}.
```

## 端点条件

到目前为止，方程 {eq}`spline0asys`、{eq}`spline0bsys`、{eq}`spline1sys` 和 {eq}`spline2sys` 对分段定义 {eq}`splinepw` 中的 $4n$ 个未知量给出了 $2n+(n-1)+(n-1)=4n-2$ 个线性约束。要得到方阵系统，我们还必须再添加两个约束。如果应用给出了端点处 $S'$ 或 $S''$ 的值，就可以直接使用这些值。否则，主要有以下两种选择：

- **自然样条：** $\quad S_1''(t_0)=S_n''(t_n)=0$
- **非节点样条：** $\quad S_1'''(t_1)=S_2'''(t_1), \;  S_{n-1}'''(t_{n-1})=S_n'''(t_{n-1})$

自然样条具有重要的理论性质，而非节点样条的逐点精度更高；我们在后续内容中只讨论非节点样条。

在非节点样条中，三次多项式 $S_1$ 和 $S_2$ 在节点 $t_1$ 处的函数值以及前三阶导数都相等。因此，它们必定是同一个三次多项式！$S_{n-1}$ 和 $S_n$ 也一样。[^nak] 我们可以利用这些事实，从约束条件组成的线性方程组中消去一些待定系数。不过，与其重新整理代数推导，我们不如直接在方程组中再添两行，表示以下条件：

[^nak]: 这解释了非节点样条这个名称：对于样条函数，不同分段定义的交接点称为“节点”。

```{math}
:label: splinenak
d_1=d_2, \quad  d_{n-1}=d_n.
```

{eq}`spline0asys`、{eq}`spline0bsys`、{eq}`spline1sys`、{eq}`spline2sys` 和 {eq}`splinenak` 合在一起，构成一个阶数为 $4n$ 的方形线性方程组。求解该方程组，即可得到定义 {eq}`splinepw` 中分段三次多项式的系数。这与分段线性插值函数有一个重要区别：后者不需要求解线性方程组。事实上，虽然可以像构造帽函数那样，为三次样条插值函数构造一组基函数，但无法用闭式形式构造一组*基数*基函数，因此求解线性方程组是无法避免的。

## 实现

``````{prf:algorithm} spinterp
:label: function-spinterp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-spinterp-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-spinterp-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-spinterp-python
:::
````
`````
``````

{numref}`函数 {number} <function-spinterp>` 给出了三次非节点样条插值的一种实现。为清晰起见，代码基本遵循上文的描述。也可以采用一些简化做法——例如，不使用 $\mathbf{E}$，而是直接删除它左乘的任意矩阵的最后一行。请注意，线性方程组只组装并求解一次；返回的求值函数只需使用由此得到的系数。这样，我们就可以多次调用该函数来计算 $S$，而不必重复进行线性代数运算。

## 条件性与收敛

::::{prf:example} 三次样条
:label: demo-splines-splines

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-splines-splines-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-splines-splines-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-splines-splines-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_3sl1xhmp&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_3z1ejfz9%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

除了比分段线性插值函数更加光滑外，非节点结点三次样条还将精度阶提高到了 4。

````{prf:theorem}
设 $f(x)$ 在 $[a,b]$ 上有四阶连续导数（即 $f\in C^4[a,b]$）。令 $S_n(x)$ 为数据点 $\bigl(t_i,f(t_i)\bigr)$（$i=0,\ldots,n$）的非节点结点三次样条插值函数，其中 $t_i=a+i h$，$h=(b-a)/n$。那么，当 $h$ 充分小时，存在常数 $C>0$，使得

```{math}
:label: nakaccuracy
\bigl\| f - S_n \bigr\|_\infty \le Ch^4.
```
````

样条插值的条件性比情况分段线性插值复杂得多。首先，由于必须同时求出所有三次多项式的系数，向量 $\mathbf{y}$ 中每个数据值都会影响整个区间上的 $S$。其次，$S$ 的取值可能比 $\mathbf{y}$ 中所有数据值的绝对值都大（见 @problem-splines-overshoot）。更详细的讨论可参阅更高阶的教材。

## 练习
<!-- 
只有 3 个节点，没法做 NaK！
-->
``````{exercise}
:label: problem-splines-system
✍ 对每种情况，写出线性方程组的矩阵和右端项。该方程组用于确定所给函数及节点向量对应的非节点结点三次样条插值函数的系数。

**(a)** $\cos(\pi^2 x^2 ), \: \mathbf{t} = [-1,0,1,4]$

**(b)** $\cos(\pi^2 x^2), \: \mathbf{t} = [0,\tfrac{1}{2},\tfrac{3}{4},1]$

**(c)** $\ln(x), \:  \mathbf{t} = [1,2,3,4]$

**(d)** $\sin(x^2),\: \mathbf{t} = [-1,0,1,2]$
``````

``````{exercise}
:label: problem-splines-systemsolve
⌨ （接续 @problem-splines-system。）对 @problem-splines-system 中的每种情况，求解你写出的线性系统。然后绘制所得三次样条在第二个节点与第三个节点之间的图像。
``````

``````{exercise}
:label: problem-splines-spinterp
⌨ 对给定的函数、区间和 $n$ 值，定义 $n+1$ 个等距节点。然后使用 {numref}`函数 {number} <function-spinterp>`，绘制利用这些节点得到的三次样条插值函数，并同时绘出节点处的数据以及给定区间上的原函数。

**(a)** $\cos(\pi x^2)$，区间为 $[0,4]$，$n=18$

**(b)** $\ln(x)$，区间为 $[1,20]$，$n=4$

**(c)** $\sin\left(\frac{1}{x}\right)$，区间为 $\left[\frac{1}{2},7\right]$，$n=9$
``````

``````{exercise}
:label: problem-splines-convergence
⌨ 对给定的函数和区间，使用 {numref}`函数 {number} <function-spinterp>`，分别对 $n=10,20,40,80,160,320,640$ 时的 $n+1$ 个等距节点进行三次样条插值。对每个 $n$，通过在区间内的 1600 个点处计算函数值和插值函数值，估计误差

```{math}
:numbered: false
E(n) = \| f-p \|_\infty = \max_x | f(x) - p(x) |
```

。绘制 $E$ 关于 $n$ 的双对数图，并添加直线 $E=Cn^{-4}$，其中常数 $C$ 可自行选取。

**(a)** $\cos(\pi x^2)$，区间为 $[0,4]$

**(b)** $\ln(x)$，区间为 $[1,20]$

**(c)** $\sin\left(\frac{1}{x}\right)$，区间为 $\left[\frac{1}{2},7\right]$

``````

``````{exercise}
:label: problem-splines-overshoot
⌨ 虽然基数三次样条无法用闭式表达，但可以通过数值方法求得。每个基数样条都插值于单位矩阵的一列所给出的数据。取节点 $\mathbf{t} = \bigl[0,\, 0.075,\, 0.25,\, 0.55,\, 1]\$。在区间 $[0,1]$ 上绘制这组节点对应的五个基函数。
``````

``````{exercise}
:label: problem-splines-quadratic
✍ 假设定义一个分段二次样条，使其插值给定的 $n+1$ 个值，且一阶导数连续。仿照本节的推导，写出所有插值条件和连续性条件。要使系数方程组成为方阵，还需要增加多少个条件？
``````

``````{exercise}
:label: problem-splines-periodic
**(a)** ✍ 若 $y_0=y_n$，三次样条的端点条件还可以取为令 $S(x)$ 成为周期函数。这意味着 $S'$ 和 $S''$ 也都是周期函数。用分段系数写出这两个约束对应的代数方程。

**(b)** ⌨ 修改 {numref}`函数 {number} <function-spinterp>`，使其计算周期样条插值函数。绘制 $f(x) =\exp(\sin(3x))$ 在区间 $[0,2\pi/3]$ 上的插值函数图像，并取 $n=8$ 个等距节点进行测试。
``````