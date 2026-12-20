---
numbering:
  enumerator: 9.5.%s
---
(section-globalapprox-trig)=

# 三角插值

到目前为止，我们使用的全局逼近函数都是多项式。多项式用途广泛，也容易处理，但并不总是最佳选择。

假设我们要逼近一个周期函数 $f$，并用标准区间 $[-1,1]$ 表示它的一个周期。从数学上说，周期性意味着对所有实数 $x$，都有 $f(x+2)=f(x)$。我们可以用多项式插值或投影 $f$。不过，用同样具有周期性的函数代替多项式，似乎更合理。

```{index} ! trigonometric polynomial
```

::::{prf:definition} 三角多项式
:label: definition-trigpoly
对于整数 $n$，次数为 $n$ 的**三角多项式**是

```{math}
:label: trigpoly-real
p(x) = \frac{a_0}{2} + \sum_{k=1}^n  a_k \cos(k\pi x) + b_k \sin(k\pi x)
```

其中 $a_k,b_k$ 为实常数。
::::

```{index} ! interpolation; by trigonometric polynomials
```

事实证明，三角插值允许我们重新采用等距节点，而不会遇到问题。因此，我们在区间 $[-1,1]$ 内定义 $N=2n+1$ 个等距节点：

```{math}
:label: trignodes
  t_k = \frac{2k}{N}, \quad k=-n,\ldots,n.
```

如果 $N$ 为偶数，本节中的公式则需要做一些细微但重要的调整。这里我们修改了标准的编号方式，以便更清楚地展示区间 $[-1,1]$ 关于 $x=0$ 的对称性。注意，端点 $\pm 1$ **不**是节点。

和往常一样，我们有样本值 $y_{-n},\ldots,y_n$，它们可能表示函数 $f(x)$ 在各节点处的取值。现在我们还假设这些样本值可以向两个方向无限周期延拓，即对任意整数 $m$，都有 $y_{k+mN}=y_k$。

## 基函数

```{index} cardinal function
```

我们可以明确写出等距三角插值的基函数。首先定义

```{math}
:label: trigcardinal
\tau(x) = \frac{2}{N} \left( \frac{1}{2} + \cos \pi x + \cos 2\pi x
    + \cdots + \cos n\pi x\right) = \frac{\sin(N\pi x/2)}{N\sin(\pi x/2)}.
```

以下事实可以直接验证。（见 @problem-trig-checktau。）

::::{prf:theorem}
:label: theorem-triginterp-cardinal
给定 {eq}`trigcardinal` 中 $\tau$ 的定义，

1. $\tau(x)$ 是次数为 $n$ 的三角多项式。
2. $\tau(x)$ 是以 2 为周期的函数。
3. 对任意非零整数 $k$，$\tau(t_k)=0$。
4. $\displaystyle \lim_{x \to 0} \tau(x) = 1.$

再给定 {eq}`trignodes` 中的节点 $t_k$，函数 $\tau_k(x) = \tau(x-t_k)$ 构成三角插值的基数基。
::::

由于函数 $\tau_{-n},\ldots,\tau_n$ 构成基数基，插值函数的系数就是采样得到的函数值。也就是说，对点 $(t_k,y_k)$ 作插值得到的函数为

```{math}
:label: trigcardinalinterp
p(x) = \sum_{k=-n}^n y_k \tau_k(x).
```

三角插值函数具有谱收敛性，即在最大范数下，误差随 $N$ 指数衰减。

## 实现

{numref}`函数 {number} <function-triginterp>` 给出了基于 {eq}`trigcardinalinterp` 的三角插值实现。该函数接受一个由等距节点组成的 $N$ 维向量。虽然上文没有给出偶数 $N$ 时的公式，代码仍包含了这种情形。

```{index} ! Julia; ternary operator, ! Julia; eachindex, ! Julia; isodd
```

``````{prf:algorithm} triginterp
:label: function-triginterp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-triginterp-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-triginterp-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-triginterp-python
:::
````
`````
``````

::::{prf:example} 三角插值
:label: demo-trig-interp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-trig-interp-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-trig-interp-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-trig-interp-python
:::
````
`````

::::

## 快速傅里叶变换

虽然插值函数的基函数形式实用且稳定，但还有一种根本不同的表示方法。它从三角插值函数 {eq}`trigpoly-real` 的一个等价复数形式出发，

```{math}
:label: trigpoly-complex
  p(x) = \sum_{k=-n}^n c_k e^{ik\pi x}.
```

两种形式通过欧拉公式联系起来：

```{math}
:label: eulerformula
  e^{i\theta} = \cos(\theta) + i\sin(\theta),
```

由此得到以下恒等式：

```{math}
:label: eulersincos
  \cos \theta = \frac{e^{i \theta}+e^{-i\theta}}{2}, \qquad \sin \theta = \frac{e^{i \theta}-e^{-i\theta}}{2i}.
```

具体来说，我们有

```{math}
c_k = \begin{cases} \frac{1}{2} a_0, & k=0, \\[1mm] 
\frac{1}{2}(a_k - i b_k), & k> 0, \\[1mm]
\overline{c_{-k}}, & k < 0. 
\end{cases}
```

当数据为实数时，采用全实数形式似乎更自然；不过，复值形式能导出更简洁优美的公式，因此更为常用。

由区间 $[-1,1]$ 内的 $N=2n+1$ 个插值节点确定 $N$ 个系数 $c_k$。在这些节点处计算复指数函数的值，得到如下 $N\times N$ 线性方程组：

$$
    \mathbf{F}\mathbf{c} = \mathbf{y}, \qquad \mathbf{F} = \bigl[  e^{\,is\pi t_r}  \bigr]_{\, r=-n,\ldots,n,\, s=-n,\ldots,n,}
$$

求解该方程组即可得到这些系数。矩阵 $\mathbf{F}$ 除了一个标量因子外是酉矩阵，因此只需进行一次矩阵—向量乘法，就能用 $O(N^2)$ 次运算求解该方程组。

```{index} ! FFT (fast Fourier transform)
```

不过，20 世纪最重要的算法发现之一（尽管并非完全原创）是：利用一种如今称为**快速傅里叶变换**（**FFT**）的算法，只需 $O(N\log N)$ 次运算就能求解该线性方程组。

```{index} ! Julia; fft
```

`FFTW` 程序包提供了函数 `fft` 来执行这种变换，但它采用的约定与我们的约定略有不同。它要求节点位于区间 $[0,2)$，而不是 $(-1,1)$，并按以下顺序返回三角多项式的系数：

$$
\begin{bmatrix}
  c_0, & c_1, & \cdots & c_n, & c_{-n}, & \cdots & c_{-1}
\end{bmatrix}.
$$

::::{prf:example} FFT
:label: demo-trig-fft

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-trig-fft-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-trig-fft-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-trig-fft-python
:::
````
`````

::::

傅里叶分析的理论与计算内容极其丰富，应用范围也十分广泛。这里我们只作了最简要的介绍。

## 习题

``````{exercise}
:label: problem-trig-convergence
⌨  下列函数都是以 2 为周期的。使用 {numref}`函数 {number} <function-triginterp>`，绘制一个 3 行 1 列的图组，在 $[-1,1]$ 上画出函数及其三角插值函数，分别取 $n=3$、$6$ 和 $9$。然后，对 $n=2,3,\ldots,30$，在至少 $1000$ 个采样点上计算三角插值函数的最大范数误差，并绘制半对数收敛图。

**(a)** $f(x) = e^{\sin (2\pi x)}\qquad$
**(b)** $f(x) = \log [2+ \sin (3 \pi x ) ]\qquad$
**(c)** $f(x) = \cos^{12}[\pi (x-0.2)]$
``````

```{index} ! aliasing
```

``````{exercise}
:label: problem-trig-aliasing
**(a)** ✍ 证明：如果 $r-s=mN$，其中 $m$ 为整数，那么函数 $\sin(r\pi x)$ 和 $\sin(s\pi x)$ 在 {eq}`trignodes` 给出的所有节点处都相同。这个重要现象称为*混叠*，这意味着在固定的节点集上只能区分有限多个频率。

**(b)** ⌨  以 $N=11$、$s=2$、$r=-9$ 为例，用图形演示 (a) 部分。具体来说，在同一张图上绘制这两个函数，并标出一些点，以显示它们在所有插值节点处相交。
``````

``````{exercise}
:label: problem-trig-checktau
✍ 验证方程 {eq}`trigcardinal` 中给出的基数函数满足：(a) 它以 2 为周期；(b) 在节点 {eq}`trignodes` 处，当 $k\neq 0$ 时，$\tau(t_k)=0$；(c) $\lim_{x\to0}\tau(x)=1$。
``````

``````{exercise}
:label: problem-trig-cardinal
✍ 证明 {eq}`trigcardinal` 中的两个表达式相等。（提示：令 $z=e^{i\pi x/2}$，并利用欧拉恒等式用 $z$ 重写求和式。）
``````

```{index} Gibbs phenomenon
```

``````{exercise}
:label: problem-trig-gibbs
⌨ 谱收敛以函数具有无穷阶连续导数为前提。与此相反的是具有跳跃间断的函数。对跳跃间断进行三角插值会导致完全不收敛，这一现象著名地称为*吉布斯现象*。

**(a)** 定义 `f(x) = sign(x+eps())`。该函数在 $x=-\macheps$ 处从 $-1$ 跳变到 $1$。绘制函数在 $-0.05\le x \le 0.15$ 上的图像。

**(b)** 取 $n=30$ 和 $N=2n+1$。使用 {numref}`函数 {number} <function-triginterp>`，将 $f$ 的三角插值函数图像添加到 (a) 中的图像上。

**(c)** 对 $n=80$ 和 $n=180$ 重复 (b)。

**(d)** 你应该会看到，插值函数在阶跃附近出现超调和振荡。随着 $n$ 增大，超调区域的宽度会减小，但超调幅度会趋近于一个极限值。放大图像，求出超调幅度，精确到小数点后两位。
``````

``````{exercise}
:label: problem-trig-nonperiodic
⌨ 令 $f(x)=x$。绘制 $f$ 以及当 $n=6,20,50$ 时长度为 $N=2n+1$ 的三角插值函数在 $-1\le x \le 1$ 上的图像。函数的什么特征导致了较大的误差？
``````
