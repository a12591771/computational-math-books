---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 9 章

## 函数

(function-polyinterp-python)=
``````{dropdown} 重心多项式插值
:open:
```{literalinclude} fncbook/fncbook/chapter09.py
:filename: polyinterp.py
:start-at: def polyinterp
:end-at: return np.vectorize(p)
:language: python
:linenos: true
```

````{admonition} 代码说明
:class: dropdown
如 {numref}`例 %s <example-writeoutbary2>` 所述，权重中的公共缩放因子不会影响重心公式 {eq}`bary2`。第 9--10 行利用这一点对节点重新缩放，以避免数值过小或过大，导致超出双精度浮点数的表示范围。

返回值是一个用于计算多项式插值函数的函数。在这个函数中，`isinf` 用来检测 `Inf` 或 `-Inf`；当 $x$ 恰好等于某个节点时，就会出现这种情况。此时，函数返回相应的数据值。
````
``````

(function-triginterp-python)=
``````{dropdown} 三角插值
:open:
```{literalinclude} fncbook/fncbook/chapter09.py
:filename: triginterp.py
:start-at: def triginterp
:end-at: return np.vectorize(p)
:language: python
:linenos: true
```

````{admonition} 代码说明
:class: dropdown
第 13 行的写法称为*三元运算符*。它是 `if`–`else` 语句的简写形式，可根据条件真假给出两种结果。第 19 行使用 `eachindex(y)`；与 `1:length(y)` 相比，它还适用于索引形式较为特殊的向量。
````
``````

(function-ccint-python)=
``````{dropdown} Clenshaw–Curtis 积分
:open:
```{literalinclude} fncbook/fncbook/chapter09.py
:filename: ccint.py
:start-at: def ccint
:end-at: return I, x
:language: python
:linenos: true
```
``````

(function-glint-python)=
``````{dropdown} Gauss–Legendre 积分
:open:
```{literalinclude} fncbook/fncbook/chapter09.py
:filename: glint.py
:start-at: def glint
:end-at: return I, x
:language: python
:linenos: true
```
``````

(function-intinf-python)=
``````{dropdown} 在 $(-\infty,\infty)$ 上积分
:open:
```{literalinclude} fncbook/fncbook/chapter09.py
:filename: intinf.py
:start-at: def intinf
:end-at: return I, x
:language: python
:linenos: true
```

::::{admonition} 代码说明
:class: dropdown
第 17 行的 `isinf(x(M))` 检查 $x(M)$ 是否大于双精度浮点数的最大值；若是，数值就会*上溢*为 `Inf`。
::::
``````

(function-intsing-python)=
``````{dropdown} 端点有奇异性的积分
:open:
```{literalinclude} fncbook/fncbook/chapter09.py
:filename: intsing.py
:start-at: def intsing
:end-at: return I, x
:language: python
:linenos: true
```

::::{admonition} 代码说明
:class: dropdown
第 17 行的 `iszero(x(M))` 检查 $x(M)$ 是否小于双精度浮点数所能表示的最小正数；若是，数值就会*下溢*为零。
::::
``````

## 例子

```{code-cell}
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 9.1 @section-globalapprox-polynomial

(demo-polynomial-lagrange-python)=
``````{dropdown} @demo-polynomial-lagrange
:open:
下面给出一个节点向量。

```{code-cell}
t = array([1, 1.5, 2, 2.25, 2.75, 3])
n = 5
```

我们来应用 $k=2$ 时的基数拉格朗日多项式定义。首先定义多项式 $q$，使它在除 $i=k$ 以外的所有节点处都为零。然后用 $q(t_k)$ 对 $q$ 归一化，得到 $\ell_2$。

```{code-cell}
k = 2
q = lambda x: prod([x - t[i] for i in range(n + 1) if i != k])
ell_k = lambda x: q(x) / q(t[k])
```

作图可以确认所得结果具有基数性质。

```{code-cell}
x = linspace(1, 3, 500)
plot(x, [ell_k(xx) for xx in x])
y = zeros(n+1)
y[k] = 1
plot(t, y, "ko")
xlabel("$x$"),  ylabel("$\\ell_2(x)$")
title(("Lagrange cardinal function"));
```

注意，$\ell_k$ 并非处处介于零和一之间，这与帽函数不同。
``````

(demo-polynomial-error-python)=
``````{dropdown} @demo-polynomial-error
:open:

```{code-cell}
t = array([1, 1.6, 1.9, 2.7, 3])
n = len(t) - 1
Phi = lambda x: prod([x - ti for ti in t])
x = linspace(1, 3, 500)
plot(x, [abs(Phi(xj)) / 5 for xj in x], label="$\\frac{1}{5}|\\Phi(x)|$")

from scipy.interpolate import BarycentricInterpolator as interp
p = interp(t, log(t))
plot(x, abs(log(x) - p(x)), label="$|f(x)-p(x)|$")
plot(t, zeros(t.size), "ko", label="nodes")
xlabel("$x$"),  ylabel("error")
title("Interpolation error and upper bound"),  legend();
```

根据插值的定义，误差在节点处为零。误差界和误差本身一样，在每对相邻节点之间各有一个局部最大值。
``````

### 9.2 @section-globalapprox-barycentric

(demo-barycentric-example-python)=
``````{dropdown} @demo-barycentric-example
:open:
```{code-cell}
f = lambda x: sin(exp(2 * x))
x = linspace(0, 1, 500)
fig, ax = subplots()
ax.plot(x, f(x), label="function")
```

```{code-cell}
t = linspace(0, 1, 4)
y = f(t)
p = FNC.polyinterp(t, y)

ax.plot(x, p(x), label="interpolant")
ax.plot(t, y, "ko", label="nodes")
ax.legend()
ax.set_title("Interpolation on 4 nodes")
fig
```

这些曲线必须在插值节点处相交。$n=6$ 时，插值函数明显更好。

```{code-cell}
plot(x, f(x), label="function")
t = linspace(0, 1, 7)
y = f(t)
p = FNC.polyinterp(t, y)
plot(x, p(x), label="interpolant")
plot(t, y, "ko", label="nodes")
legend(),  title("Interpolation on 7 nodes");
```
``````

### 9.3 @section-globalapprox-stability

(demo-stability-equispaced-python)=
``````{dropdown} @demo-stability-equispaced
:open:
我们在区间 $[0,1]$ 上选取一个函数。 

```{code-cell} 
f = lambda x: sin(exp(2 * x))
```

下面给出 $f$ 及其在七个等距节点上的多项式插值函数的图像。

```{code-cell} 
:tags: hide-input
x = linspace(0, 1, 500)
plot(x, f(x), label="function")
t = linspace(0, 1, 7)
y = f(t)
p = FNC.polyinterp(t, y)
plot(x, p(x), label="interpolant")
plot(t, y, 'ko', label="nodes")
legend(),  title("Equispaced interpolant, n=6");
```

结果看起来相当不错。我们想考察误差随 $n$ 增大的变化。我们将在大量点上对连续插值函数取样，并计算最大范数，以此估计连续插值函数的误差。

```{code-cell} 
:tags: hide-input
N = arange(5, 65, 5)
err = zeros(N.size)
x = linspace(0, 1, 1001)         # for measuring error
for k, n in enumerate(N):
    t = linspace(0, 1, n + 1)    # equally spaced nodes
    y = f(t)  # interpolation data
    p = FNC.polyinterp(t, y)
    err[k] = max(abs(f(x) - p(x)))

semilogy(N, err, "-o")
xlabel("$n$"),  ylabel("max error")
title(("Polynomial interpolation error"));
```

误差起初如预期般减小，随后却开始增大。这两个阶段的变化率都是关于 $n$ 的指数级，即为 $O(K^n$，其中 $K$ 是常数；在半对数图上，这两段曲线看起来都是直线。
``````

(demo-stability-errfun-python)=
``````{dropdown} @demo-stability-errfun
:open:
对于不同的 $n$，我们绘制等距节点对应的 $|\Phi(x)|$ 在区间 $[-1,1]$ 上的图像。 

```{code-cell} 
:tags: hide-input
x = linspace(-1, 1, 1601)
for n in range(10, 60, 10):
    t = linspace(-1, 1, n + 1)
    Phi = array([prod(xk - t) for xk in x])
    semilogy(x, abs(Phi), ".", markersize=2)
xlabel("$x$")
ylabel("$|\Phi(x)|$")
ylim([1e-25, 1])
title(("Effect of equispaced nodes"));
```

每当 $\Phi$ 在某个插值节点处穿过零点，纵轴取对数刻度时，该点的函数值就应趋于 $-\infty$。这解释了曲线上为何有许多尖 cusp。
``````

(demo-stability-runge-python)=
``````{dropdown} @demo-stability-runge
:open:
这个函数在整个实数轴上有无穷阶连续导数，看起来很容易在 $[-1,1]$ 上逼近。

```{code-cell} 
f = lambda x: 1 / (x**2 + 16)
x = linspace(-1, 1, 1601)
plot(x, f(x))
title("Test function");
```

我们先对若干较小的 $n$ 值进行等距节点多项式插值。

```{code-cell} 
:tags: hide-input
N = arange(4, 16, 4)
label = []
for k, n in enumerate(N):
    t = linspace(-1, 1, n + 1)  # equally spaced nodes
    y = f(t)  # interpolation data
    p = FNC.polyinterp(t, y)
    err = abs(f(x) - p(x))
    semilogy(x, err, ".", markersize=2)
    label.append(f"degree {n}")

xlabel("$x$"),  ylabel("$|f(x)-p(x)|$")
ylim([1e-20, 1])
legend(label),  title("Error for low degrees");
```

目前看来收敛效果相当好，尽管并非一致收敛。不过，请注意当我们继续增大次数时会发生什么。

```{code-cell} 
:tags: hide-input
N = 12 + 15 * arange(1, 4)
labels = []
for k, n in enumerate(N):
    t = linspace(-1, 1, n + 1)  # equally spaced nodes
    y = f(t)  # interpolation data
    p = FNC.polyinterp(t, y)
    err = abs(f(x) - p(x))
    semilogy(x, err, ".", markersize=2)
    labels.append(f"degree {n}")
xlabel("$x$"),  ylabel("$|f(x)-p(x)|$"),  ylim([1e-20, 1])
legend(labels),  title("Error for higher degrees");
```

中间部分的误差相对于函数值已无法低于机器精度。因此，为了维持中间与两端之间不断扩大的差距，误差曲线在两端会以指数速度向上抬升，从而破坏收敛。
``````

(demo-stability-errcheb-python)=
``````{dropdown} @demo-stability-errcheb
:open:
现在我们来看切比雪夫节点集对应的误差指示函数 $\Phi$。

```{code-cell} 
:tags: hide-input
x = linspace(-1, 1, 1601)
labels = []
for n in range(10, 60, 10):
    theta = pi * arange(n + 1) / n
    t = -cos(theta)
    Phi = array([prod(xk - t) for xk in x])
    semilogy(x, abs(Phi), ".")
    labels.append(f"degree {n}")

xlabel("$x$"),  ylabel("$|\\Phi(x)|$"),  ylim([1e-18, 1e-2])
legend(labels),  title("Error indicator for Chebyshev nodes");
```

与等距节点的情形相比，$|\Phi|$ 随着 $n$ 增大而指数级减小，并且在区间上几乎处处如此。
``````

(demo-stability-rungefix-python)=
``````{dropdown} @demo-stability-rungefix
:open:
这里再次给出 @demo-stability-runge 中的函数；使用等距节点时，正是这个函数引发了龙格现象。

```{code-cell} 
f = lambda x: 1 / (x**2 + 16)
```

```{code-cell} 
:tags: hide-input
x = linspace(-1, 1, 1601)
labels = []
for k, n in enumerate([4, 10, 16, 40]):
    t = -cos(pi * arange(n + 1) / n)         # Chebyshev nodes
    y = f(t)                                 # interpolation data
    p = FNC.polyinterp(t, y)
    err = abs(f(x) - p(x))
    semilogy(x, err, ".", markersize=2)
    labels.append(f"degree {n}")

xlabel("$x$"),  ylabel("$|f(x)-p(x)|$"),  ylim([1e-20, 1])
legend(labels),  title("Error for Chebyshev interpolants");
```

当次数达到 16 时，误差在整个区间上都不超过机器精度 epsilon；更重要的是，随着 $n$ 增大，误差仍保持在这一水平。注意，正如误差指示函数所预测的那样，对每个 $n$ 值，误差在整个区间上都大致一致。
``````

(demo-stability-spectral-python)=
``````{dropdown} @demo-stability-spectral
:open:

```{code-cell} 
:tags: hide-input
n = arange(20, 420, 20)
algebraic = 100 / n**4
spectral = 10 * 0.85**n

subplot(2, 1, 1)
loglog(n, algebraic, 'o-', label="algebraic")
loglog(n, spectral, 'o-', label="spectral")
xlabel('n'),  ylabel('error') 
title('log–log'), ylim([1e-16, 1]);
legend() 

subplot(2, 1, 2)
semilogy(n, algebraic, 'o-', label="algebraic")
semilogy(n, spectral, 'o-', label="spectral")
xlabel('n'),  ylabel('error')
title('log–linear') ,  ylim([1e-16, 1]);  
legend();
```
``````

### 9.4 @section-globalapprox-orthogonal

(demo-orthogonal-approx-python)=
``````{dropdown} @demo-orthogonal-approx
:open:
我们来求 $e^x$ 在区间 $[−1,1]$ 上的近似。可以在比如 15 个点处对它取样，再求出与这些数据最拟合的直线。

```{code-cell}
from numpy.linalg import lstsq
t = linspace(-1, 1, 15)
y = exp(t)
plot(t, y, label="function")

V = [[ti**j for j in range(2)] for ti in t]
c = lstsq(V, y, rcond=None)[0]
print("fit coeffs:", c)

x = linspace(-1, 1, 600)
plot(x, c[1] + c[0] * x, label="fit")
xlabel("x"),  ylabel("value")
legend(),  title("Least squares fit of exp(x)");
```

15 个点并没有什么特别之处。增加点数也不会让结果有太大变化。

```{code-cell}
t = linspace(-1, 1, 150)
y = exp(t)
plot(t, y, label="function")

V = [[ti**j for j in range(2)] for ti in t]
c = lstsq(V, y, rcond=None)[0]
print("fit coeffs:", c)

x = linspace(-1, 1, 600)
plot(x, c[1] + c[0] * x, label="fit")
xlabel("x"),  ylabel("value")
legend(),  title("Least squares fit of exp(x)");
```

这种情况与插值不同：插值函数的次数会随节点数增加而提高。这里的线性拟合显然正趋近于某个极限，我们可以把它看作连续最小二乘拟合。

```{code-cell}
n = arange(40, 420, 60)
results = PrettyTable(["n", "intercept", "slope"])
slope = zeros(n.size)
intercept = zeros(n.size)

for k in range(n.size):
    t = linspace(-1, 1, n[k])
    y = exp(t)
    V = [[ti**j for j in range(2)] for ti in t]
    c = lstsq(V, y, rcond=None)[0]
    results.add_row([n[k], c[1], c[0]])

print(results)
```
``````

### 9.5 @section-globalapprox-trig

(demo-trig-interp-python)=
``````{dropdown} @demo-trig-interp
:open:
我们不使用显式公式，而是直接输入这样一组数据：某个节点处的值为 1，其余节点处的值为 0。这样就能得到一个基数函数。
```{tip}
:class: dropdown
输入 `\div` 后按 <kbd>Tab</kbd>，即可得到符号 `÷`。它对两个整数相除，返回不带余数的商。
```

```{code-cell}
N = 7
n = int((N - 1) / 2)
t = 2 * arange(-n, n + 1) / N
y = zeros(N)
y[n] = 1

p = FNC.triginterp(t, y)
x = linspace(-1, 1, 600)
plot(x, p(x))
plot(t, y, "ko")

xlabel("x"),  ylabel("tau(x)")
title("Trig cardinal function");
```

这里给出一个 2 周期函数及其一个插值函数。

```{code-cell}
f = lambda x: exp(sin(pi * x) - 2 * cos(pi * x))

plot(x, f(x), label="periodic function")
y = f(t)

p = FNC.triginterp(t, y)
plot(x, p(x), label="trig interpolant")
plot(t, y, "ko", label="nodes")

xlabel("$x$"),  ylabel("$p(x)$")
legend(),  title("Trig interpolation");
```

插值函数呈谱收敛。这里我们把 $N$ 取得远远过大，只是为了说明：与多项式插值不同，等距节点上的三角插值是稳定的。注意，当 $N$ 为偶数时，$n$ 的值不是整数，但仍可用于定义节点。

```{code-cell}
:tags: hide-input
N = arange(2, 62, 2)
err = zeros(N.size)

x = linspace(-1, 1, 1601)    # for measuring error
for k in range(N.size):
    n = (N[k] - 1) / 2
    t = 2 * arange(-n, n + 1) / N[k]
    p = FNC.triginterp(t, f(t))
    err[k] = max(abs(f(x) - p(x)))

semilogy(N, err, "-o")
xlabel("N"),  ylabel("max error")
title("Convergence of trig interpolation");
```
``````

(demo-trig-fft-python)=
``````{dropdown} @demo-trig-fft
:open:
这个函数的频率成分为 $2\pi$、$-2\pi$ 和 $\pi$。 

```{code-cell}
f = lambda x: 3 * cos(2 * pi * x) - exp(1j * pi * x)
```

使用 `fft` 时，我们在区间 $[0,2)$ 上设置节点。

```{code-cell}
n = 4
N = 2 * n + 1
t = 2 * arange(0, N) / N    # nodes in [0,2)
y = f(t)
```

我们使用 `fft` 进行傅里叶分析，然后查看得到的系数。

```{code-cell}
from scipy.fftpack import fft, ifft, fftshift
c = fft(y) / N
freq = hstack([arange(n+1), arange(-n,0)])
results = PrettyTable()
results.add_column("freq", freq) 
results.add_column("coefficient", c)
results
```

注意，$1.5 e^{2i\pi x}+1.5 e^{-2i\pi x} = 3 \cos(2\pi x)$，因此这个结果是合理的。

傅里叶对数学最重要的贡献，是指出*每个*周期函数都只是若干频率的组合——一般来说频率有无穷多个，但在计算中会截断。这里我们来查看 $f(x) = \exp( \sin(\pi x) )$ 的系数的模。

```{code-cell}
:tags: hide-input
f = lambda x: exp(sin(pi * x))    # content at all frequencies
n = 9;  N = 2*n + 1;
t = 2 * arange(0, N) / N    # nodes in [0,2)
c = fft(f(t)) / N

semilogy(range(-n, n+1), abs(fftshift(c)), "o")
xlabel("$k$"),  ylabel("$|c_k|$")
title("Fourier coefficients");
```

光滑函数的傅里叶系数幅值会随频率增加而指数衰减。这种衰减率决定了插值误差的收敛速度。
``````

### 9.6 @section-globalapprox-integration

(demo-integration-ellipse-python)=
``````{dropdown} @demo-integration-ellipse
:open:
```{code-cell}
f = lambda t: pi * sqrt(cos(pi * t) ** 2 + sin(pi * t) ** 2 / 4)
N = arange(4, 48, 6)
perim = zeros(N.size)
for k in range(N.size):
    h = 2 / N[k]
    t = h * arange(N[k]) - 1
    perim[k] = h * sum(f(t))
err = abs(perim - perim[-1])    # use the last value as reference
results = PrettyTable()
results.add_column("N", N)
results.add_column("perimeter", perim)
results.add_column("error", err)
results
```
每当 $n$ 增加一个固定量，近似结果的精度大约就提高一位，这与谱收敛相符。
``````

(demo-integration-compare-python)=
``````{dropdown} @demo-integration-compare
:open:
先考虑积分 

$$
\int_{-1}^1 \frac{1}{1+4x^2} \, dx = \arctan(2).
$$

```{code-cell}
f = lambda x: 1 / (1 + 4 * x**2)
exact = arctan(2)
```

我们比较这两种谱积分方法在一系列 $n$ 值下的表现。

```{code-cell}
:tags: hide-input
N = range(8, 100, 4)
errCC = zeros(len(N))
errGL = zeros(len(N))
for k, n in enumerate(N):
    errCC[k] = exact - FNC.ccint(f, n)[0]
    errGL[k] = exact - FNC.glint(f, n)[0]

semilogy(N, abs(errCC), "-o", label="Clenshaw–Curtis")
semilogy(N, abs(errGL), "-o", label="Gauss–Legendre")
xlabel("number of nodes"),  ylabel("error"),  ylim(1e-16, 0.01)
legend(),  title("Spectral integration");
```

（缺少的点对应误差恰好为零的情况。）这里，高斯–勒让德方法的确收敛得更快，但速度还不到两倍。

现在试试一个峰值更尖锐的被积函数：
 
 $$\int_{-1}^1 \frac{1}{1+16x^2} \, dx = \frac{1}{2}\arctan(4).$$ 

```{code-cell}
f = lambda x: 1 / (1 + 16 * x**2)
exact = atan(4) / 2
```

```{code-cell}
:tags: hide-input
N = range(8, 100, 4)
errCC = zeros(len(N))
errGL = zeros(len(N))
for k, n in enumerate(N):
    errCC[k] = exact - FNC.ccint(f, n)[0]
    errGL[k] = exact - FNC.glint(f, n)[0]

semilogy(N, abs(errCC), "-o", label="Clenshaw–Curtis")
semilogy(N, abs(errGL), "-o", label="Gauss–Legendre")
xlabel("number of nodes"),  ylabel("error"),  ylim(1e-16, 0.1)
legend(),  title("Spectral integration");
```

两种方法的结果非常接近，直到 $n=40$ 左右，克伦肖–柯蒂斯方法才开始变慢。

现在，我们将谱方法的表现与前面 `intadapt` 中的自适应方法进行比较。我们指定不同的误差容限，并记录误差以及对 $f$ 的求值总次数。

```{code-cell}
:tags: hide-input
loglog(N, abs(errCC), "-o", label="ccint")
loglog(N, abs(errGL), "-o", label="glint")

tol_ = 1 / 10 ** arange(2, 15)
n = zeros(tol_.size)
errAdapt = zeros(tol_.size)
for k, tol in enumerate(tol_):
    Q, t = FNC.intadapt(f, -1, 1, tol)
    errAdapt[k] = exact - Q
    n[k] = t.size

loglog(n, abs(errAdapt), "-o", label="intadapt")
loglog(n, 1 / (n**4), "--", label="4th order")
xlabel("number of nodes"),  ylabel("error"),  ylim(1e-16, 1)
legend(),  title("Spectral vs 4th order");
```

`intadapt` 的核心是一个四阶公式，结果也基本符合这一收敛阶。除误差容限最宽松的情况外，两种谱方法都远比这个低阶方法高效。对于其他被积函数，尤其是函数在积分区间上的变化不均匀时，自适应方法可能更有竞争力。

``````

### 9.7 @section-globalapprox-improper

(demo-improper-decay-python)=
``````{dropdown} @demo-improper-decay
:open:
```{code-cell}
f = lambda x: 1 / (1 + x**2)
x = linspace(-4, 4, 500)
subplot(2, 1, 1)
plot(x, f(x)),  yscale('log')
xlabel('x'),  ylabel('f(x)'),  ylim([1e-16, 1])  
title('Original integrand')   

xi = lambda t: sinh( pi * sinh(t) / 2 )
dxi_dt = lambda t: pi/2 * cosh(t) * cosh( pi * sinh(t) / 2 )
integrand = lambda t: f(xi(t)) * dxi_dt(t)
subplot(2, 1, 2)
plot(x, integrand(x)),  yscale('log')
xlabel('t'),  ylabel('f(x(t))'),  ylim([1e-16, 1])  
title('Transformed integrand')   
```

这幅图表明，如果对变量 $t$ 从 $-4$ 积分到 $4$，就能捕捉到所有大于机器精度的被积函数值。
``````

(demo-improper-intinf-python)=
``````{dropdown} @demo-improper-intinf
:open:
```{code-cell}
:tags: hide-input
f = lambda x: 1 / (1 + x**2)
exact = pi
tol = array([1 / 10**d for d in arange(5, 14, 0.5)])
err = zeros((tol.size, 2))
length = zeros((tol.size, 2))
for k in range(tol.size):
    I1, x1 = FNC.intadapt(f, -2/tol[k], 2/tol[k], tol[k])
    I2, x2 = FNC.intinf(f, tol[k])
    err[k] = abs(exact - array([I1, I2]))
    length[k] = [x1.size, x2.size]
loglog(length, err, "-o")
# plot(len,err,m=:o,label=["direct" "double exponential"])
n = array([100, 10000])
loglog(n, 1000 / n**4, 'k--')
xlabel("number of nodes"),  ylabel("error")
title("Comparison of integration methods")
legend(["direct", "double exponential", "4th-order"], loc="lower left");
```

由于底层自适应积分方法采用辛普森公式，两种方法的收敛阶都大致为四阶。不过，在求积节点数相同的情况下，双指数方法的精度始终高出 2 到 3 个数量级。
``````

(demo-improper-intsing-python)=
``````{dropdown} @demo-improper-intsing
:open:

```{code-cell}
:tags: hide-input
f = lambda x: 1 / (10 * sqrt(x))
exact = 0.2
tol = array([1 / 10**d for d in arange(5, 14, 0.5)])
err = zeros((tol.size, 2))
length = zeros((tol.size, 2))
for k in range(tol.size):
    I1, x1 = FNC.intadapt(f, (5 * tol[k])**2, 1, tol[k])
    I2, x2 = FNC.intsing(f, tol[k])
    err[k] = abs(exact - array([I1, I2]))
    length[k] = [x1.size, x2.size]
loglog(length, err, "-o")
# plot(len,err,m=:o,label=["direct" "double exponential"])
n = array([100, 10000])
loglog(n, 30 / n**4, 'k--')
xlabel("number of nodes"),  ylabel("error")
title("Comparison of integration methods")
legend(["direct", "double exponential", "4th-order"], loc="lower left");
```

与 @demo-improper-intinf 中的情况一样，双指数方法比直接积分精确几个数量级。换句话说，达到相同精度所需的节点数要少得多。
``````
