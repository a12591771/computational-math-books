---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 9 章

## 函数

(function-polyinterp-julia)=
``````{dropdown} 重心多项式插值
:open:
```{literalinclude} FNCFunctions/src/chapter09.jl
:filename: polyinterp.jl
:start-after: # begin polyinterp
:end-before: # end polyinterp
:language: julia
:linenos: true
```

````{admonition} 代码说明
:class: dropdown
如 {numref}`示例 %s <example-writeoutbary2>` 所述，权重乘以同一个缩放因子不会影响重心公式 {eq}`bary2`。第 9--10 行利用这一性质对节点重新缩放，以避免出现极小或极大的数，从而防止数值超出双精度浮点数的表示范围。

返回值是一个用于计算多项式插值函数的函数。在这个函数中，`isinf` 用于检测 `Inf` 或 `-Inf`；当 $x$ 恰好等于某个节点时，就会出现这种情况。此时，函数返回对应的数据值。
````
``````

(function-triginterp-julia)=
``````{dropdown} 三角插值
:open:
```{literalinclude} FNCFunctions/src/chapter09.jl
:filename: triginterp.jl
:start-after: # begin triginterp
:end-before: # end triginterp
:language: julia
:linenos: true
```

````{admonition} 代码说明
:class: dropdown
第 13 行的结构称为*三元运算符*。它是 `if`–`else` 语句的简写，根据条件为真或为假，给出两个备选结果。第 19 行使用 `eachindex(y)`；对于索引形式可能更复杂的向量，这种写法比 `1:length(y)` 更通用。
````
``````

(function-ccint-julia)=
``````{dropdown} Clenshaw–Curtis 积分
:open:
```{literalinclude} FNCFunctions/src/chapter09.jl
:filename: ccint.jl
:start-after: # begin ccint
:end-before: # end ccint
:language: julia
:linenos: true
```
``````

(function-glint-julia)=
``````{dropdown} Gauss–Legendre 积分
:open:
```{literalinclude} FNCFunctions/src/chapter09.jl
:filename: glint.jl
:start-after: # begin glint
:end-before: # end glint
:language: julia
:linenos: true
```
``````

(function-intinf-julia)=
``````{dropdown} 在 $(-\infty,\infty)$ 上积分
:open:
```{literalinclude} FNCFunctions/src/chapter09.jl
:filename: intinf.jl
:start-after: # begin intinf
:end-before: # end intinf
:language: julia
:linenos: true
```

::::{admonition} 代码说明
:class: dropdown
第 17 行的测试 `isinf(x(M))` 检查 $x(M)$ 是否大于双精度浮点数的最大值；若是，$x(M)$ 就会*上溢*为 `Inf`。
::::
``````

(function-intsing-julia)=
``````{dropdown} 端点有奇异性的积分
:open:
```{literalinclude} FNCFunctions/src/chapter09.jl
:filename: intsing.jl
:start-after: # begin intsing
:end-before: # end intsing
:language: julia
:linenos: true
```

::::{admonition} 代码说明
:class: dropdown
第 17 行的测试 `iszero(x(M))` 检查 $x(M)$ 是否小于双精度浮点数中最小的正数；若是，$x(M)$ 就会*下溢*为零。
::::
``````

## 例子

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```

### 9.1 @section-globalapprox-polynomial

(demo-polynomial-lagrange-julia)=
``````{dropdown} @demo-polynomial-lagrange
:open:
下面给出一个节点向量。

```{code-cell}
t = [ 1, 1.5, 2, 2.25, 2.75, 3 ]
n = length(t) - 1;
```

我们来应用 $k=2$ 时基数拉格朗日多项式的定义。首先，定义一个多项式 $q$，使它在所有节点上都为零，唯独第 $i=k$ 个节点除外。然后将 $q$ 除以 $q(t_k)$ 进行归一化，得到 $\ell_2$。
```{tip}
:class: dropdown
字符 ℓ 可通过输入 `\ell`<kbd>Tab</kbd> 得到。
```

```{code-cell}
k = 2
q(x) = prod(x - t[i] for i in [0:k-1; k+1:n] .+ 1)
ℓₖ(x) = q(x) / q(t[k+1]);
```

作图可以验证所得结果具有基数性质。

```{code-cell}
using Plots
plot(ℓₖ, 1, 3)
y = zeros(n+1);  y[k+1] = 1
scatter!(t, y, color=:black,
    xaxis=(L"x"),  yaxis=(L"\ell_2(x)"),
    title="Lagrange cardinal function")
```

注意，$\ell_k$ 并非处处介于零和一之间，这与帽函数不同。
``````

(demo-polynomial-error-julia)=
``````{dropdown} @demo-polynomial-error
:open:

```{code-cell}
using Polynomials

t =  [ 1, 1.6, 1.9, 2.7, 3 ]
Φ(x) = prod(x - tᵢ for tᵢ in t)
plot(x -> 0.2 * abs(Φ(x)), 1, 3, label=L"\frac{1}{5}|\Phi(t)|")

p = Polynomials.fit(t, log.(t))
plot!(t -> abs(log(t) - p(t)), 1, 3, label=L"|f(x)-p(x)|")
scatter!(t, zeros(size(t)), color=:black,
    xaxis=(L"x"), title="Interpolation error and upper bound")
```

根据插值的定义，误差在各节点处为零。误差界和误差本身一样，在每对相邻节点之间各有一个局部最大值。
``````

### 9.2 @section-globalapprox-barycentric

(demo-barycentric-example-julia)=
``````{dropdown} @demo-barycentric-example
:open:
```{code-cell}
using Plots
f(x) = sin(exp(2x))
plot(f, 0, 1, label="function", legend=:bottomleft)
```

```{code-cell}
t = (0:3) / 3
y = f.(t)
scatter!(t, y, color=:black, label="nodes")
```

```{code-cell}
p = FNC.polyinterp(t, y)
plot!(p, 0, 1, label="interpolant", title="Interpolation on 4 nodes")
```

这些曲线必定在插值节点处相交。$n=6$ 时，插值函数明显更好。

```{code-cell}
plot(f, 0, 1, label="function", legend=:bottomleft)
t = (0:6) / 6
y = f.(t)
p = FNC.polyinterp(t, y)
scatter!(t, y, color=:black, label="nodes")
plot!(p, 0, 1, label="interpolant", title="Interpolation on 7 nodes")
```
``````

### 9.3 @section-globalapprox-stability

(demo-stability-equispaced-julia)=
``````{dropdown} @demo-stability-equispaced
:open:
我们选取一个定义在区间 $[0,1]$ 上的函数。 

```{code-cell} 
f(x) = sin(exp(2x));
```

下面给出 $f$ 及其在七个等距节点上的多项式插值函数的图像。

```{code-cell} 
:tags: hide-input
using Plots
plot(f, 0, 1, label="function", legend=:bottomleft)
t = range(0, 1, 7)    # 7 equally spaced nodes
y = f.(t)
scatter!(t, y, label="nodes")

p = FNC.polyinterp(t, y)
plot!(p, 0, 1, label="interpolant", title="Equispaced interpolant, n=6")
```

图像看起来相当不错。我们希望跟踪误差随 $n$ 增大时的变化。我们将在大量点上对连续插值函数取样，并用最大范数估计误差。

```{code-cell} 
:tags: hide-input
n = 5:5:60
err = zeros(size(n))
x = range(0, 1, 2001)             # for measuring error
for (k, n) in enumerate(n)
    t = range(0, 1, n+1)          # equally spaced nodes
    y = f.(t)                     # interpolation data
    p = FNC.polyinterp(t, y)
    err[k] = norm((@. f(x) - p(x)), Inf)
end
plot(n, err, m=:o, 
    xaxis=(L"n"), yaxis=(:log10, "max error"),
    title="Interpolation error for equispaced nodes")
```

误差起初如预期般减小，随后开始增大。这两个阶段的变化率都随 $n$ 指数增长，即为 $O(K^n)$，其中 $K$ 是常数；因此在半对数图上看起来是线性的。
``````

(demo-stability-errfun-julia)=
``````{dropdown} @demo-stability-errfun
:open:
对于不同的 $n$ 值，我们绘制等距节点对应的 $|\Phi(x)|$ 在区间 $[-1,1]$ 上的图像。 

```{code-cell} 
:tags: hide-input
plot(xaxis=(L"x"), yaxis=(:log10, L"|\Phi(x)|", [1e-25, 1]), legend=:bottomleft)
x = range(-1, 1, 2001)
for n in 10:10:50
    t = range(-1, 1, n+1)
    Φ(x) = prod(x - t for t in t)
    scatter!(x, abs.(Φ.(x)), m=(1, stroke(0)), label="n=$n")
end
title!("Error indicator for equispaced nodes")
```

每当 $\Phi$ 在一个插值节点处经过零点时，它在对数刻度上的取值就会趋于 $-\infty$，这解释了曲线上众多的尖点。
``````

(demo-stability-runge-julia)=
``````{dropdown} @demo-stability-runge
:open:
这个函数在整个实数轴上有无穷阶连续导数，而且看起来很容易在 $[-1,1]$ 上逼近。

```{code-cell} 
f(x) = 1 / (x^2 + 16)
plot(f, -1, 1, title="Test function", legend=:none)
```

我们先对一些较小的 $n$ 值进行等距节点多项式插值。

```{code-cell} 
:tags: hide-input
plot(xaxis=(L"x"), yaxis=(:log10, L"|f(x)-p(x)|", [1e-20, 1]))
x = range(-1, 1, 2501)
n = 4:4:12
for (k, n) in enumerate(n)
    t = range(-1, 1, n+1)           # equally spaced nodes
    y = f.(t)                       # interpolation data
    p = FNC.polyinterp(t, y)
    err = @. abs(f(x) - p(x))
    plot!(x, err, m=(1, :o, stroke(0)), label="degree $n")
end
title!("Error for low degrees")
```

到目前为止，收敛效果看起来相当不错，不过并不一致。然而，请注意当我们继续提高次数时会发生什么。

```{code-cell} 
:tags: hide-input
n = @. 12 + 15 * (1:3)
plot(xaxis=(L"x"), yaxis=(:log10, L"|f(x)-p(x)|", [1e-20, 1]))
for (k, n) in enumerate(n)
    t = range(-1, 1, n+1)           # equally spaced nodes
    y = f.(t)                       # interpolation data
    p = FNC.polyinterp(t, y)
    err = @. abs(f(x) - p(x))
    plot!(x, err, m=(1, :o, stroke(0)), label="degree $n")
end
title!("Error for higher degrees")
```

中间区域的收敛误差已经无法低于相对于函数值的机器精度。因此，为了维持中心与两端之间不断扩大的差距，误差曲线在两端会以指数速度上升，从而破坏收敛性。
``````

(demo-stability-errcheb-julia)=
``````{dropdown} @demo-stability-errcheb
:open:
现在我们来考察切比雪夫节点集对应的误差指示函数 $\Phi$。

```{code-cell} 
:tags: hide-input
plot(xaxis=(L"x"), yaxis=(:log10, L"|\Phi(x)|", [1e-18, 1e-2]))
x = range(-1, 1, 2001)
for n in 10:10:50
    t = [-cospi(k / n) for k in 0:n]
    Φ(x) = prod(x - t for t in t)
    plot!(x, abs.(Φ.(x)), m=(1, :o, stroke(0)), label="n=$n")
end
title!("Error indicator for Chebyshev nodes")
```

与等距节点的情形相反，$|\Phi|$ 随 $n$ 增大而指数下降，并且在区间上几乎处处均匀下降。
``````

(demo-stability-rungefix-julia)=
``````{dropdown} @demo-stability-rungefix
:open:
这里再次给出 @demo-stability-runge 中的函数；在等距节点下，该函数会引发龙格现象。

```{code-cell} 
f(x) = 1 / (x^2 + 16);
```

```{code-cell} 
:tags: hide-input

plot(label="", xaxis=(L"x"), yaxis=(:log10, L"|f(x)-p(x)|", [1e-20, 1]))
x = range(-1, 1, 2001)
for (k, n) in enumerate([4, 10, 16, 40])
    t = [-cospi(k / n) for k in 0:n]
    y = f.(t)                           # interpolation data
    p = FNC.polyinterp(t, y)
    err = @. abs(f(x) - p(x))
    plot!(x, err, m=(1, :o, stroke(0)), label="degree $n")
end
title!("Error for Chebyshev interpolants")
```

当次数达到 16 时，误差在整个区间上都不超过机器精度；更重要的是，随着 $n$ 增大，误差仍保持在这一水平。注意，正如误差指示函数所预示的那样，对于每个 $n$ 值，误差在整个区间上都是均匀的。
``````

(demo-stability-spectral-julia)=
``````{dropdown} @demo-stability-spectral
:open:

```{code-cell} 
:tags: remove-cell
using Logging
disable_logging(Logging.Warn);
```

```{code-cell} 
:tags: hide-input
n = 20:20:400
algebraic = @. 100 / n^4
spectral = @. 10 * 0.85^n
plot(n, [algebraic spectral], layout=(1, 2), subplot=1,
    xaxis=(L"n", :log10),  yaxis=(:log10, (1e-15, 1)),
    label=["algebraic" "spectral"],  title="Log-log")
plot!(n, [algebraic spectral], subplot=2,
    xaxis=L"n",  yaxis=(:log10, (1e-15, 1)),
    label=["algebraic" "spectral"],  title="log-linear")
```
``````

### 9.4 @section-globalapprox-orthogonal

(demo-orthogonal-approx-julia)=
``````{dropdown} @demo-orthogonal-approx
:open:
我们来近似区间 $[−1,1]$ 上的 $e^x$。可以在比如 15 个点上对它采样，再求出最拟合这些数据的直线。

```{code-cell}
using Plots
plot(exp, -1, 1, label="function")
t = range(-1, 1, 15)
y = exp.(t)
V = [ti^j for ti in t, j in 0:1]  # Vandermonde-ish
c = V \ y
plot!(t -> c[1] + c[2] * t, -1, 1;
    label="linear fit for 15 points", legend=:bottomright,
    xaxis=("x"),  yaxis=("value"),
    title="Least-squares fit of exp(x)")
```

20 个点并没有什么特别之处。选更多的点，结果也不会有太大变化。

```{code-cell}
t = range(-1, 1, 150)
y = exp.(t)
V = [ ti^j for ti in t, j=0:1 ]
c = V \ y
plot!(t -> c[1] + c[2]*t, -1, 1,
    label="linear fit for 150 points",  legend=:bottomright,
    xaxis=("x"),  yaxis=("value"),
    title="Least-squares fit of exp(x)")
```

这与插值不同：插值函数的次数会随节点数增加。这里，线性拟合显然趋近于某个极限，我们可以把它看作连续最小二乘拟合。

```{code-cell}
n = 40:60:400
slope = zeros(size(n))
intercept = zeros(size(n))

for (k, n) in enumerate(n)
    t = range(-1, 1, n)
    y = exp.(t)
    V = [ ti^j for ti in t, j in 0:1 ]
    c = V \ y
    intercept[k], slope[k] = c
end

pretty_table((;n, intercept, slope);
    column_labels=["n", "intercept", "slope"], backend=:html)
```
``````

### 9.5 @section-globalapprox-trig

(demo-trig-interp-julia)=
``````{dropdown} @demo-trig-interp
:open:
我们不使用显式公式，而是输入一组数据来得到基函数：在一个节点处取值为 1，在其他节点处取值为 0。
```{tip}
:class: dropdown
整数相除时，运算符 `÷`（输入 `\div` 后按 <kbd>Tab</kbd>）会返回不带余数的商。
```

```{code-cell}
using Plots
N = 7
n = (N - 1) ÷ 2
t = 2 * (-n:n) / N
y = zeros(N)
y[n+1] = 1

p = FNC.triginterp(t, y);
plot(p, -1, 1)

scatter!(t, y, color=:black, 
    xaxis=(L"x"),  yaxis=(L"\tau(x)"),
    title="Trig cardinal function, N=$N")
```

这里给出一个 2-周期函数及其一个插值函数。

```{code-cell}
f(x) = exp( sinpi(x) - 2*cospi(x) )
y = f.(t)
p = FNC.triginterp(t, y)

plot(f, -1, 1, label="function",
    xaxis=(L"x"),  yaxis=(L"p(x)"),
    title="Trig interpolation, N=$N", legend=:top)
scatter!(t, y, m=:o, color=:black, label="nodes")
plot!(p, -1, 1, label="interpolant")
```

```{index} ! Julia; ÷
```

插值函数呈谱收敛。这里我们让 $N$ 取了远大于所需的值，以展示与多项式插值不同，三角插值在等距节点上是稳定的。注意，当 $N$ 为偶数时，$n$ 的值不是整数，但仍可用于定义节点。

```{code-cell}
:tags: hide-input
N = 2:2:60
err = zeros(size(N))
x = range(-1, 1, 2501)  # for measuring error
for (k,N) in enumerate(N)
    n = (N-1) / 2;   t = 2*(-n:n) / N;
    p = FNC.triginterp(t, f.(t))
    err[k] = norm(f.(x) - p.(x), Inf)
end

plot(N, err, m=:o,
    xaxis=(L"N"),  yaxis=(:log10, "max error"),
    title="Convergence of trig interpolation")
```
``````

(demo-trig-fft-julia)=
``````{dropdown} @demo-trig-fft
:open:
这个函数的频率成分为 $2\pi$、$-2\pi$ 和 $\pi$：

```{code-cell}
f(x) = 3 * cospi(2x) - cispi(x)    # cispi(x) := exp(1im * π * x);
```

使用 `fft` 时，我们在区间 $[0,2)$ 上设置节点。

```{code-cell}
n = 4;  N = 2n+1;
t = [ 2j / N for j in 0:N-1 ]      # nodes in [0,2)
y = f.(t);
```

我们使用 `fft` 进行傅里叶分析，然后考察得到的系数。

```{code-cell}
using FFTW
c = fft(y) / N
freq = [0:n; -n:-1]
pretty_table((;freq, coef=round.(c, sigdigits=5)); 
    column_labels=["k", "coefficient"], backend=:html)
```

注意，$1.5 e^{2i\pi x}+1.5 e^{-2i\pi x} = 3 \cos(2\pi x)$，所以这个结果是合理的。

傅里叶对数学最重要的贡献，是指出 *每个* 周期函数都只是若干频率的组合——一般来说频率有无穷多个，但用于计算时会截断。这里我们考察 $f(x) = \exp( \sin(\pi x) )$ 的各个系数的模。

```{code-cell}
:tags: hide-input
f(x) = exp( sin(pi*x) )     # content at all frequencies
n = 9;  N = 2n+1;
t = [ 2j / N for j in 0:N-1 ]      # nodes in [0,2)
c = fft(f.(t)) / N

freq = [0:n; -n:-1]
scatter(freq, abs.(c);
    xaxis=(L"k", [-n, n]),  yaxis=(L"|c_k|", :log10), 
    title="Fourier coefficients",  legend=:none)
```

光滑函数的傅里叶系数幅值会随频率指数衰减。这种衰减率决定了插值误差的收敛情况。
``````

### 9.6 @section-globalapprox-integration

(demo-integration-ellipse-julia)=
``````{dropdown} @demo-integration-ellipse
:open:
```{code-cell}
f(t) = π * sqrt( cospi(t)^2 + sinpi(t)^2 / 4 )
n = 4:4:48
perim = zeros(size(n))
for (k, n) in enumerate(n)
    h = 2 / n
    t = @. h * (0:n-1) - 1
    perim[k] = h * sum(f.(t))
end
err = @. abs(perim[1:end-1] - perim[end])    # use last value as "exact"
formatters = [fmt__printf("%.15f", 2:2), fmt__printf("%.2e", 3:3)]
pretty_table((n=n[1:end-1], per=perim[1:end-1], err=err); 
    column_labels=["n", "perimeter", "error estimate"], formatters, backend=:html)
```
$n$ 每增加一个固定量，近似结果的精度大约就提高一位，这与谱收敛相符。
``````

(demo-integration-compare-julia)=
``````{dropdown} @demo-integration-compare
:open:
先考虑积分

$$
\int_{-1}^1 \frac{1}{1+4x^2} \, dx = \arctan(2).
$$

```{code-cell}
f(x)= 1 / (1 + 4x^2);
exact = atan(2);
```

我们在一系列不同的 $n$ 值下比较这两种谱积分方法。

```{code-cell}
:tags: hide-input
using Plots
n = 8:4:96
err = zeros(length(n), 2)
for (k, n) in enumerate(n)
  err[k, 1] = abs(exact - FNC.ccint(f, n)[1])
  err[k, 2] = abs(exact - FNC.glint(f, n)[1])
end

err[iszero.(err)] .= NaN    # remove from log-scale plot
plot(n, err, m=:o, label=["CC" "GL"],
    xaxis=("number of nodes"),  yaxis=(:log10, "error", [1e-16, 1]), 
    title="Spectral integration")
```

（缺失的点对应误差恰好为零的情形。）这里 Gauss–Legendre 方法的确收敛得更快，但速度不到两倍。

现在试试一个峰值更尖锐的被积函数：
 
 $$\int_{-1}^1 \frac{1}{1+16x^2} \, dx = \frac{1}{2}\arctan(4).$$ 

```{code-cell}
f(x) = 1 / (1 + 16x^2);
exact = atan(4) / 2;
```

```{code-cell}
:tags: hide-input
n = 8:4:96
err = zeros(length(n), 2)
for (k,n) in enumerate(n)
  err[k, 1] = abs(exact - FNC.ccint(f, n)[1])
  err[k, 2] = abs(exact - FNC.glint(f, n)[1])
end

err[iszero.(err)] .= NaN    # remove from log-scale plot
plot(n, err, m=:o, label=["CC" "GL"],
    xaxis=("number of nodes"),  yaxis=(:log10, "error", [1e-16, 1]), 
    title="Spectral integration")
```

在 $n\approx 40$ 之前，两种方法的表现非常接近；此时 Clenshaw–Curtis 方法开始变慢。

现在我们来比较谱方法与前面在 `intadapt` 中介绍的自适应方法的表现。我们将指定不同的误差容限，并记录误差以及对 $f$ 的总求值次数。

```{code-cell}
:tags: hide-input
tol = 10 .^(-2.0:-2:-14)
n = zeros(size(tol))  
errAdapt = zeros(size(tol))
for (k, tol) in enumerate(tol)
  Q, t = FNC.intadapt(f, -1, 1, tol)
  errAdapt[k] = abs(exact - Q)
  n[k] = length(t)
end

errAdapt[iszero.(errAdapt)] .= NaN
plot!(n, errAdapt, m=:o, label="intadapt")
plot!(n, n.^(-4), l=:dash, label="4th order",
        xaxis=(:log10),  title="Spectral vs 4th order" )
```

`intadapt` 的核心是一个四阶公式，结果也与这一收敛阶相当吻合。除了误差容限最宽松的情形外，两种谱方法都比低阶方法高效得多。对于其他被积函数，尤其是其变化在区间内不均匀的函数，自适应方法可能更有竞争力。

``````

### 9.7 @section-globalapprox-improper

(demo-improper-decay-julia)=
``````{dropdown} @demo-improper-decay
:open:
```{code-cell}
:tags: hide-input
using Plots
f(x) = 1 / (1 + x^2)
plot(f, -4, 4, layout=(2, 1),
    xlabel=L"x", 
    yaxis=(:log10, L"f(x)", (1e-16, 2)),
    title="Original integrand")

ξ(t) = sinh( π * sinh(t) / 2 )
dξ_dt(t) = π/2 * cosh(t) * cosh(π * sinh(t) / 2)
g(t) = f(ξ(t)) * dξ_dt(t)

plot!(g,-4, 4, subplot=2,
    xlabel=L"t",
    yaxis=(:log10, L"f(x(t))\cdot x'(t)", (1e-16, 2)),
    title="Transformed integrand")
```

这张图表明，在 $t\in[-4,4]$ 上积分，就能捕捉到被积函数值大于机器精度的所有部分。
``````

(demo-improper-intinf-julia)=
``````{dropdown} @demo-improper-intinf
:open:
```{code-cell}
:tags: hide-input
f(x) = 1 / (1 + x^2)
tol = [1 / 10^d for d in 5:0.5:14]
err = zeros(length(tol), 2)
len = zeros(Int, length(tol), 2)
for (i, tol) in enumerate(tol)
    I1, x1 = FNC.intadapt(f, -2/tol, 2/tol, tol)
    I2, x2 = FNC.intinf(f, tol)
    @. err[i,:] = abs(π - [I1, I2])
    @. len[i,:] = length([x1, x2])
end
plot(len, err, m=:o, label=["direct" "double exponential"])
n = [100, 10000]
plot!(n, 1000n.^(-4), 
    color=:black,  l=:dash,
    label="fourth-order",  legend=:bottomleft,
    xaxis=(:log10, "number of nodes"), 
    yaxis=(:log10, "error"),
    title="Comparison of integration methods")
```

由于底层自适应积分方法采用辛普森公式，两种方法的收敛阶都大致为四阶。不过，在求积节点数相同的情况下，双指数方法的精度始终高出 2--3 个数量级。
``````

(demo-improper-intsing-julia)=
``````{dropdown} @demo-improper-intsing
:open:

```{code-cell}
:tags: hide-input
f(x) = 1 / (10 * sqrt(x))
tol = [1 / 10^d for d in 5:0.5:14]
err = zeros(length(tol), 2)
len = zeros(Int, length(tol), 2)
for (i, tol) in enumerate(tol)
    I1, x1 = FNC.intadapt(f, (5tol)^2, 1, tol)
    I2, x2 = FNC.intsing(f, tol)
    @. err[i, :] = abs(0.2 - [I1, I2])
    @. len[i, :] = length([x1, x2])
end
plot(len, err, m=:o, label=["direct" "double exponential"])
n = [30, 3000]
plot!(n, 30n.^(-4);
    color=:black,  l=:dash,
    label="fourth-order",  legend=:bottomleft,
    xaxis=(:log10, "number of nodes"),
    yaxis=(:log10, "error"),
    title="Comparison of integration methods")
```

与 @demo-improper-intinf 中的情况一样，双指数方法比直接积分精确几个数量级。换句话说，达到相同精度所需的节点数要少得多。
``````
