---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 5 章

## 函数 

(function-hatfun-python)=
``````{dropdown} 帽函数
:open:
```{literalinclude} fncbook/fncbook/chapter05.py
:filename: hatfun.py
:start-at: def hatfun
:end-at: return evaluate
:language: python
:linenos: true
```
``````

(function-plinterp-python)=
``````{dropdown} 分段线性插值
:open:
```{literalinclude} fncbook/fncbook/chapter05.py
:filename: plinterp.py
:start-at: def plinterp
:end-at: return evaluate
:language: python
:linenos: true
```
``````

(function-spinterp-python)=
``````{dropdown} 三次样条插值
:open:
```{literalinclude} fncbook/fncbook/chapter05.py
:filename: spinterp.py
:start-at: def spinterp
:end-at: return evaluate
:language: python
:linenos: true
```
``````

(function-fdweights-python)=
``````{dropdown} Fornberg 有限差分权重算法
:open:
```{literalinclude} fncbook/fncbook/chapter05.py
:filename: fdweights.py
:start-at: def fdweights
:end-at: return np.array
:language: python
:linenos: true
```
``````

(function-trapezoid-python)=
``````{dropdown} 数值积分的梯形公式
:open:
```{literalinclude} fncbook/fncbook/chapter05.py
:filename: trapezoid.py
:start-at: def trapezoid
:end-at: return T, t, y
:language: python
:linenos: true
```
``````

(function-intadapt-python)=
``````{dropdown} 自适应积分
:open:
```{literalinclude} fncbook/fncbook/chapter05.py
:filename: intadapt.py
:start-at: def intadapt
:language: python
:linenos: true
```
:::{admonition} 关于代码
:class: dropdown
用户调用 {numref}`函数 {number} <function-intadapt>` 时，预期只需提供 `f`、`a`、`b` 和 `tol`。其他参数则采用默认值，以计算端点处的函数值、区间中点以及中点处的函数值。函数内部的递归调用会提供这些信息，因为计算过程中已经得到了它们。
::: 
``````

## 示例

```{code-cell} ipython3
:tags: remove-cell
exec(open("FNC_init.py").read());
```

### 5.1 @section-localapprox-interpolation

(demo-interpolation-global-python)=
``````{dropdown} @demo-interpolation-global
:open:
下面给出一些点，我们可以把它们看作未知函数在 $[-1,1]$ 上的观测值。

```{code-cell}
n = 5
t = linspace(-1, 1, n + 1)
y = t**2 + t + 0.05 * sin(20 * t)
fig, ax = subplots()
plot(t, y, "o", label="data")
xlabel("$x$"),  ylabel("$y$");
```

```{index} ! Python; polyfit
```

用 `fit` 计算得到的多项式插值函数看起来很合理。这种函数，你会乐意带回家介绍给父母认识。

```{code-cell}
p = poly1d(polyfit(t, y, n))  # interpolating polynomial
tt = linspace(-1, 1, 400)
ax.plot(tt, p(tt), label="interpolant")
ax.legend()
fig
```

现在考虑另一组点，它们几乎以完全相同的方式生成。

```{code-cell}
n = 18
t = linspace(-1, 1, n + 1)
y = t**2 + t + 0.05 * sin(20 * t)
fig, ax = subplots()
plot(t, y, "o", label="data")
xlabel("$x$"),  ylabel("$y$");
```

这些点本身并没有什么特别之处。但看看多项式插值函数会变成什么样。

```{code-cell}
p = poly1d(polyfit(t, y, n))
ax.plot(tt, p(tt), label="interpolant")
ax.legend()
fig
```

肯定存在一些函数，能更符合直觉地代表这些点吧！
``````

(demo-interpolation-pwise-python)=
``````{dropdown} @demo-interpolation-pwise
:open:
我们回顾一下 @demo-interpolation-global 中的数据。

```{code-cell}
clf
n = 12
t = linspace(-1, 1, n + 1)
y = t**2 + t + 0.5 * sin(20 * t)
fig, ax = subplots()
scatter(t, y, label="data")
xlabel("$x$"),  ylabel("$y$");
```

下面使用 {numref}`section-localapprox-pwlin` 中的 `plinterp`，构造一个在每对相邻节点之间线性变化的插值函数。

```{code-cell}
from scipy.interpolate import interp1d
tt = linspace(-1, 1, 400)
p = interp1d(t, y, kind="linear")
ax.plot(tt, p(tt), label="piecewise linear")
ax.legend()
fig
```

```{index} ! Python; interp1d
```

我们也可以选用更光滑的分段三次插值函数：

```{code-cell}
scatter(t, y, label="data")
p = interp1d(t, y, kind="cubic")
tt = linspace(-1, 1, 400)
plot(tt, p(tt), label="cubic spline")
xlabel("$x$"),  ylabel("$y$")
legend();
```
``````

(demo-interp-cond-python)=
``````{dropdown} @demo-interp-cond
:open:
在 @demo-interpolation-pwise 中，我们看到，对一组任意选取的数据，整体多项式插值与分段多项式插值会有很大差异。基函数与条件数密切相关，从基函数也能清楚地看出同样的现象。

```{code-cell}
clf
n = 18
t = linspace(-1, 1, n + 1)
y = zeros(n + 1)
y[9] = 1.0
p = interp1d(t, y, kind="cubic")

scatter(t, y, label="data")
tt = linspace(-1, 1, 400)
plot(tt, p(tt), label="cardinal function")
title("Cubic spline cardinal function")
legend();
```

分段三次插值的基函数的绝对值处处不超过 1。所有这些基函数都具有这一性质，因此使用它们进行插值时，条件数总是较好。但整体多项式的情况就大不相同了。

```{code-cell}
p = poly1d(polyfit(t, y, n))
scatter(t, y, label="data")
plot(tt, p(tt), label="cardinal function")
xlabel("$x$")
ylabel("$y$")
title("Polynomial cardinal function")
legend();
```

从图中可以看出，在这些节点上进行多项式插值时，条件数至少为 500。
``````

### 5.2 @section-localapprox-pwlin

(demo-pwlin-hat-python)=
``````{dropdown} @demo-pwlin-hat
:open:
我们先定义一组含四个节点的数据（也就是说，在我们的公式中 $n=3$）。

```{code-cell}
t = array([0, 0.55, 0.7, 1])
```

我们绘制帽函数 $H_0,\ldots,H_3$。

```{code-cell}
x = linspace(0, 1, 300)
for k in range(4):
    H = FNC.hatfun(t, k)
    subplot(4, 1, k+1)
    plot(x, H(x), "-")
    plot(t, H(t), "o")
    ylabel(f"$H_{k}(x)$")
    xticks([])
xlabel("$x$");
```
``````

(demo-pwlin-usage-python)=
``````{dropdown} @demo-pwlin-usage
:open:
我们为 $f(x)=e^{\sin 7x}$ 构造分段线性插值函数。

```{code-cell}
f = lambda x: exp(sin(7 * x))
x = linspace(0, 1, 400)
fig, ax = subplots()
plot(x, f(x), label="function")
xlabel("$x$")
ylabel("$f(x)$");
```

首先对函数采样，生成数据。

```{code-cell}
t = array([0, 0.075, 0.25, 0.55, 0.7, 1])  # nodes
y = f(t)  # function values

ax.plot(t, y, "o", label="nodes")
ax.legend()
fig
```

现在，我们创建一个可调用函数，用它计算任意 $x$ 处的分段线性插值函数值，然后绘制该插值函数。

```{code-cell}
p = FNC.plinterp(t, y)
ax.plot(x, p(x), label="interpolant")
ax.legend()
fig
```
``````

(demo-pwlin-converge-python)=
``````{dropdown} @demo-pwlin-converge
:open:
我们测量 $x \in [0,1]$ 上对 $e^{\sin 7x}$ 进行分段线性插值时的收敛速度。

```{code-cell}
f = lambda x: exp(sin(7 * x))
x = linspace(0, 1, 10000)  # sample the difference at many points
N = 2 ** arange(3, 11)
err = zeros(N.size)
for i, n in enumerate(N):
    t = linspace(0, 1, n + 1)  # interpolation nodes
    p = FNC.plinterp(t, f(t))
    err[i] = max(abs(f(x) - p(x)))
print(err)
```

正如预期的那样，$n$ 增大 10 倍，误差就缩小到原来的百分之一。在收敛图中，通常让 $h$ 从左向右*减小*，因此我们预计在双对数图上会得到斜率为 $-2$ 的直线。

```{code-cell}
order2 = 0.1 * (N / N[0]) ** (-2)
loglog(N, err, "-o", label="observed error")
loglog(N, order2, "--", label="2nd order")
xlabel("$n$")
ylabel("$\|f-p\|_\infty$")
legend();
```
``````

### 5.3 @section-localapprox-splines 

(demo-splines-splines-python)=
``````{dropdown} @demo-splines-splines
:open:
下面用几个节点给出一个样条插值函数。

```{code-cell}
f = lambda x: exp(sin(7 * x))

x = linspace(0, 1, 500)
fig, ax = subplots()
ax.plot(x, f(x), label="function")

t = array([0, 0.075, 0.25, 0.55, 0.7, 1])  # nodes
y = f(t)  # values at nodes

xlabel("$x$")
ylabel("$y$")
ax.scatter(t, y, label="nodes")
```

```{code-cell}
S = FNC.spinterp(t, y)
ax.plot(x, S(x), label="spline")
ax.legend()
fig
```

现在，我们来考察节点数增加时的收敛速度。

```{code-cell}
N = floor(2 ** linspace(3, 8, 17)).astype(int)
err = zeros(N.size)
for i, n in enumerate(N):
    t = linspace(0, 1, n + 1)  # interpolation nodes
    p = FNC.spinterp(t, f(t))
    err[i] = max(abs(f(x) - p(x)))
print(err)
```

由于预期收敛阶为 $O(h^4)=O(n^{-4})$，我们绘制误差的双对数图，并预期得到斜率为 $-4$ 的直线。

```{code-cell}
order4 = (N / N[0]) ** (-4)
loglog(N, err, "-o", label="observed error")
loglog(N, order4, "--", label="4th order")
xlabel("$n$")
ylabel("$\|f-S\|_\infty$")
legend();
```
``````

### 5.4 @section-localapprox-finitediffs

(demo-finitediffs-fd1-python)=
``````{dropdown} @demo-finitediffs-fd1
:open:
若 $f(x)=e^{\,\sin(x)}$，则 $f'(0)=1$。

```{code-cell}
f = lambda x: exp(sin(x))
```

下面给出 {numref}`table-FDcenter` 中的前两个中心差分。

```{code-cell}
h = 0.05
CD2 = (-f(-h) + f(h)) / (2*h)
CD4 = (f(-2*h) - 8*f(-h) + 8*f(h) - f(2*h)) / (12*h)
print(f"CD2 is {CD2:.9f} and CD4 is {CD4:.9f}")
```

下面给出 {numref}`table-FDforward` 中的前两个前向差分。

```{code-cell}
FD1 = (-f(0) + f(h)) / h
FD2 = (-3*f(0) + 4*f(h) - f(2*h)) / (2*h)
print(f"FD1 is {FD1:.9f} and FD2 is {FD2:.9f}")
```

最后，反转前向差分并改变符号，就得到下面的后向差分。

```{code-cell}
BD1 = (-f(-h) + f(0)) / h
BD2 = (f(-2*h) - 4*f(-h) + 3*f(0)) / (2*h)
print(f"BD1 is {BD1:.9f} and BD2 is {BD2:.9f}")
```
``````

(demo-finitediffs-fd2-python)=
``````{dropdown} @demo-finitediffs-fd2
:open:
若 $f(x)=e^{\,\sin(x)}$，则 $f''(0)=1$。

```{code-cell}
f = lambda x: exp(sin(x))
```

下面是由 {eq}`centerFD22` 给出的一个中心差分估计。

```{code-cell}
h = 0.05
CD2 = (f(-h) - 2*f(0) + f(h)) / h**2
print(f"CD2 is {CD2:.9f}")
```

对于相同的 $h$，下面给出由 {eq}`forwardFD21` 和 {eq}`forwardFD22` 得到的前向差分估计。

```{code-cell}
FD1 = (f(0) - 2*f(h) + f(2*h)) / h**2
FD2 = (2*f(0) - 5*f(h) + 4*f(2*h) - f(3*h)) / h**2
print(f"FD1 is {FD1:.9f} and FD2 is {FD2:.9f}")
```

最后，反转 {eq}`forwardFD21` 和 {eq}`forwardFD22`，就得到下面的后向差分估计。

```{code-cell}
BD1 = (f(-2*h) - 2*f(-h) + f(0)) / h**2
BD2 = (-f(-3*h) + 4*f(-2*h) - 5*f(-h) + 2*f(0)) / h**2
print(f"BD1 is {BD1:.9f} and BD2 is {BD2:.9f}")
```
``````

(demo-finitediffs-fd-weights-python)=
``````{dropdown} @demo-finitediffs-fd-weights
:open:
我们将用五个节点估计 $\cos(x^2)$ 在 $x=0.5$ 处的导数。

```{code-cell}
t = array([0.35, 0.5, 0.57, 0.6, 0.75])   # nodes
f = lambda x: cos(x**2)
dfdx = lambda x: -2 * x * sin(x**2)
exact_value = dfdx(0.5)
```

我们需要平移节点，使导数的估计点位于 $x=0$。（要从向量中减去一个标量，必须使用 `.-` 运算符。）

```{code-cell}
w = FNC.fdweights(t - 0.5, 1)
```

有限差分公式是权重向量与各节点处函数值向量的点积（即内积）。

```{code-cell}
fd_value = dot(w, f(t))
```

取等距节点且令 $h=1$，就能得到有限差分表中的权重。例如，下面给出一个使用四个节点的单边公式。

```{code-cell}
print(FNC.fdweights(linspace(0, 3, 4), 1))
```
``````

### 5.5 @section-localapprox-fd-converge

(demo-fdconverge-order12-python)=
``````{dropdown} @demo-fdconverge-order12
:open:
我们来观察例 {numref}`Example {number} <example-fd-converge-FD11>` 和例 {numref}`Example {number} <example-fd-converge-FD12>` 中的公式应用于函数 $\sin(e^{x+1})$ 在 $x=0$ 处时的收敛情况。

```{code-cell}
f = lambda x: sin(exp(x + 1))
exact_value = exp(1) * cos(exp(1))
```

我们将对一系列 $h$ 值并行计算这些公式。

```{code-cell}
h_ = array([5 / 10**(n+1) for n in range(6)])
FD = zeros((len(h_), 2))
for (i, h) in enumerate(h_):
    FD[i, 0] = (f(h) - f(0)) / h 
    FD[i, 1] = (f(h) - f(-h)) / (2*h)
results = PrettyTable()
results.add_column("h", h_)
results.add_column("FD1", FD[:, 0])
results.add_column("FD2", FD[:, 1])
print(results)
```

从这张表中容易看出的只有：FD2 似乎收敛到与 FD1 相同的结果，但收敛得更快。误差表能提供更多信息。

```{code-cell}
errors = FD - exact_value
results = PrettyTable()
results.add_column("h", h_)
results.add_column("error in FD1", errors[:, 0])
results.add_column("error in FD2", errors[:, 1])
print(results)
```

每一行中，$h$ 都缩小了 10 倍，因此，一阶方法的误差缩小 10 倍，二阶方法的误差缩小 100 倍。

图形对比也很有用。在双对数坐标下，当 $h\to 0$ 时，误差曲线应当是一条直线，其斜率就是精度阶数。不过，收敛图通常约定让 $h$ 从左向右递减，因此图中斜率的符号会反转。

```{code-cell}
plot(h_, abs(errors), "o-", label=["FD1", "FD2"])
gca().invert_xaxis()
# Add lines for perfect 1st and 2nd order.
loglog(h_, h_, "--", label="$O(h)$")
loglog(h_, h_**2, "--", label="$O(h^2)$")
xlabel("$h$")
ylabel("error")
legend();
```
``````

(demo-fdconverge-round-python)=
``````{dropdown} @demo-fdconverge-round
:open:
设 $f(x)=e^{-1.3x}$。我们用一阶、二阶和四阶有限差分公式估计 $f'(0)=-1.3$。

```{code-cell}
f = lambda x: exp(-1.3 * x)
exact = -1.3

h_ = array([1 / 10**(n+1) for n in range(12)])
FD = zeros((len(h_), 3))
for (i, h) in enumerate(h_):
    nodes = h * linspace(-2, 2, 5)
    vals = f(nodes)
    FD[i, 0] = dot(array([0, 0, -1, 1, 0]) / h, vals)
    FD[i, 1] = dot(array([0, -1/2, 0, 1/2, 0]) / h, vals)
    FD[i, 2] = dot(array([1/12, -2/3, 0, 2/3, -1/12]) / h, vals)

results = PrettyTable()
results.add_column("h", h_)
results.add_column("FD1", FD[:, 0])
results.add_column("FD2", FD[:, 1])
results.add_column("FD4", FD[:, 2])
print(results)
```

它们似乎都收敛到 $-1.3$。不过，收敛图揭示了误差中一些有意思的特征。

```{code-cell}
loglog(h_, abs(FD[:, 0] + 1.3), "-o", label="FD1")
loglog(h_, abs(FD[:, 1] + 1.3), "-o", label="FD2")
loglog(h_, abs(FD[:, 2] + 1.3), "-o", label="FD4")
gca().invert_xaxis()
plot(h_, 0.1 * 2 ** (-52) / h_, "--", color="k", label="$O(h^{-1})$")
xlabel("$h$")
ylabel("total error")
title("FD error with roundoff")
legend();
```

同样，图中 $h$ 从左向右递减。开始时，误差主要来自截断误差；随着 $h$ 减小，四阶公式的截断误差下降得最快。然而，$h$ 继续减小时，舍入误差不断增大，最终与截断误差相当，继而占据主导地位。精度阶数越高，两类误差的交叉点就越靠左（效率越高）、越靠下（精度越高）。
``````

### 5.6 @section-localapprox-integration
(demo-int-antideriv-python)=
``````{dropdown} @demo-int-antideriv
:open:
$e^x$ 的原函数当然还是它本身。因此，用微积分基本定理计算 $\int_0^1 e^x\,dx$ 易如反掌。

```{code-cell}
exact = exp(1) - 1
```

```{index} ! Python; quad
```

`scipy.integrate` 模块提供了多个函数，可以不先求原函数，直接数值估计积分值。正如你在这里看到的，这种方法往往同样准确。


```{code-cell}
from scipy.integrate import quad
Q, errest = quad(exp, 0, 1, epsabs=1e-13, epsrel=1e-13)
print(Q)

```

数值方法也稳健得多。例如，$e^{\,\sin x}$ 没有实用的原函数。但用数值方法计算它并不更困难。

```{code-cell}
Q, errest = quad(lambda x: exp(sin(x)), 0, 1, epsabs=1e-13, epsrel=1e-13)
print(Q)
```

观察这些函数的图像时，令人惊讶的是，其中一个积分属于基础微积分，另一个在解析上却几乎无从下手。从数值计算的角度看，它们几乎是同一个问题。

```{code-cell}
x = linspace(0, 1, 300)
subplot(1, 2, 1)
plot(x, exp(x))
ylim([0, 2.7]), title("exp(x)")
subplot(1, 2, 2)
plot(x, exp(sin(x)))
ylim([0, 2.7]), title("exp(sin(x))");
```
``````

(demo-int-trap-python)=
``````{dropdown} @demo-int-trap
:open:
我们将用梯形公式近似计算函数 $f(x)=e^{\sin 7x}$ 在区间 $[0,2]$ 上的积分。

```{code-cell}
f = lambda x: exp(sin(7 * x))
a, b = 0, 2
```

由于没有精确值可用，我们将用 `quad` 函数求出一个高精度结果。

```{code-cell}
from scipy.integrate import quad
I, errest = quad(f, a, b, epsabs=1e-13, epsrel=1e-13)
print(f"Integral = {I:.14f}")
```

下面给出 $n=40$ 时的梯形公式计算结果及其误差。

```{code-cell}
T, t, y = FNC.trapezoid(f, a, b, 40)
print(f"Trapezoid estimate is {T:.14f} with error {I - T:.2e}")
```

为了检验收敛阶，我们将 $n$ 依次增大若干个数量级，并观察误差如何减小。

```{code-cell}
n_ = 40 * 2 ** arange(6)
err = zeros(size(n_))
print("     n     error")
for k, n in enumerate(n_):
    T, t, y = FNC.trapezoid(f, a, b, n)
    err[k] = I - T
    print(f"{n:6d}   {err[k]:8.3e} ")
```

$n$ 每增大 10 倍，误差就大约缩小 100 倍，这与二阶收敛相符。另一个检验方法是：当 $n\to\infty$ 时，双对数图应趋近于斜率为 $-2$ 的直线。

```{code-cell}
loglog(n_, abs(err), "-o", label="results")
loglog(n_, 3e-3 * (n_ / n_[0]) ** (-2), "--", label="2nd order")
gca().invert_xaxis()
xlabel("$n$")
ylabel("error")
legend()
title("Convergence of trapezoidal integration");
``````

(demo-int-extrap-python)=
``````{dropdown} @demo-int-extrap
:open:
We estimate $\displaystyle\int_0^2 x^2 e^{-2x}\, dx$ using extrapolation. First we use `quadgk` to get an accurate value.

```{code-cell}
from scipy.integrate import quad
f = lambda x: x**2 * exp(-2 * x)
a = 0
b = 2
I, errest = quad(f, a, b, epsabs=1e-13, epsrel=1e-13)
print(f"Integral = {I:.14f}")
```

我们先在 $n=N$ 个节点上使用梯形公式。

```{code-cell}
N = 20    # the coarsest formula
n = N
h = (b - a) / n
t = h * arange(n + 1)
y = f(t)
```

现在可以应用权重，得到估计值 $T_f(N)$。

```{code-cell}
T = zeros(3)
T[0] = h * (sum(y[1:-1]) + y[0] / 2 + y[-1] / 2)
print(f"error (2nd order): {I - T[0]:.2e}")
```

接下来将节点数加倍到 $n=2N$，但只需在每隔一个的内部节点上计算 $f$，再应用 {eq}`nc-doubling`。

```{code-cell}
n = 2 * n
h = h / 2
t = h * arange(n + 1)
T[1] = T[0] / 2 + h * sum(f(t[1:-1:2]))
print("error (2nd order):", I - T[:2])
```

正如二阶估计所预期的那样，误差缩小到了原来的约四分之一。我们可以重复同一段代码，再次将 $n$ 加倍。

```{code-cell}
n = 2 * n
h = h / 2
t = h * arange(n + 1)
T[2] = T[1] / 2 + h * sum(f(t[1:-1:2]))
print("error (2nd order):", I - T[:3])
```

现在我们进行第一次外推，得到辛普森公式的结果。对 $i=1$ 和 $i=2$，分别按相同方式组合 `T[i]` 和 `T[i+1]`。

```{code-cell}
S = array([(4 * T[i + 1] - T[i]) / 3 for i in range(2)])
print("error (4th order):", I - S)
```

得到两个辛普森近似值 $S_f(N)$ 和 $S_f(2N)$ 后，我们还可以再外推一次，得到六阶精度的结果。

```{code-cell}
R = (16 * S[1] - S[0]) / 15
print("error (6th order):", I - R)
```

我们可以把误差排成一个三角表：

```{code-cell}
results = PrettyTable()
results.add_column("2nd order", I - T)
results.add_column("4th order", concatenate(([nan],I - S)))
results.add_column("6th order", [nan, nan, I - R])
print(results)
```

如果计算时间主要花在计算 $f$ 的函数值上，那么几乎不增加成本，我们就得到了一个结果，其准确数字位数约为梯形公式最佳结果的两倍。
``````

### 5.7 @section-localapprox-adaptive

(demo-adapt-motive-python)=
``````{dropdown} @demo-adapt-motive
:open:
这个函数随 $x$ 增大而变得越来越振荡。

```{code-cell}
f = lambda x: (x + 1) ** 2 * cos((2 * x + 1) / (x - 4.3))
x = linspace(0, 4, 600)
plot(x, f(x))
xlabel("$x$")
ylabel("$f(x)$");
```

因此，在这个区间的左半段，梯形公式比在右半段更准确。

```{code-cell}
n_ = 50 * 2 ** arange(4)
Tleft = zeros(4)
Tright = zeros(4)
for i, n in enumerate(n_):
    Tleft[i] = FNC.trapezoid(f, 0, 2, n)[0]
    Tright[i] = FNC.trapezoid(f, 2, 4, n)[0]
print("left half:", Tleft)
print("right half:", Tright)
```

```{code-cell}
from scipy.integrate import quad
left_val, err = quad(f, 0, 2, epsabs=1e-13, epsrel=1e-13)
right_val, err = quad(f, 2, 4, epsabs=1e-13, epsrel=1e-13)

print("    n     left error   right error")
for k in range(n_.size):
    print(f"  {n_[k]:4}    {Tleft[k]-left_val:8.3e}    {Tright[k]-right_val:8.3e}")
```

图像和数值结果都表明，区间右半段应比左半段使用更多节点。
``````

(demo-adapt-usage-python)=
``````{dropdown} @demo-adapt-usage
:open:
我们将对 @demo-adapt-motive 中的函数求积分。

```{code-cell}
from scipy.integrate import quad
f = lambda x: (x + 1) ** 2 * cos((2 * x + 1) / (x - 4.3))
I, errest = quad(f, 0, 4, epsabs=1e-12, epsrel=1e-12)
print("integral:", I)    # 'exact' value
```

我们计算积分，并在曲线下方标出选取的节点。

```{code-cell}
Q, t = FNC.intadapt(f, 0, 4, 0.001)
print("number of nodes:", t.size)

x = linspace(0, 4, 600)
plot(x, f(x), "k")
stem(t, f(t))
xlabel("$x$"); ylabel("$f(x)$");
```

结果发现，误差比我们要求的略大。这只是一个估计，并非保证。

```{code-cell}
print("error:", I - Q)
```

我们来看看被积函数的计算次数和误差如何随所要求的容差变化。

```{code-cell}
tol_ = 10.0 ** arange(-4, -12, -1)
err_ = zeros(tol_.size)
num_ = zeros(tol_.size, dtype=int)
print("    tol         error     # f-evals")
for i, tol in enumerate(tol_):
    Q, t = FNC.intadapt(f, 0, 4, tol)
    err_[i] = I - Q
    num_[i] = t.size
    print(f"  {tol:6.1e}    {err_[i]:10.3e}    {num_[i]:6d}")
```

可以看到，尽管误差并没有小于估计值，但这两列数据同步下降。如果不再考察关于 $h$ 的收敛性（因为此时 $h$ 的定义不太明确），而是考察关于实际选取的节点数的收敛性，那么其精度接近底层辛普森格式的四阶精度。

```{code-cell}
loglog(num_, abs(err_), "-o", label="results")
order4 = 0.01 * (num_ / num_[0]) ** (-4)
loglog(num_, order4, "--", label="$O(n^{-4})$")
xlabel("number of nodes"), ylabel("error")
legend()
title("Convergence of adaptive quadrature");
```
``````