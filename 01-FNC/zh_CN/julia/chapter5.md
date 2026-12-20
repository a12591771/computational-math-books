---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering: 
  headings: false
---
# 第 5 章

## 函数


(function-hatfun-julia)=
``````{dropdown} 帽函数
:open:
```{literalinclude} FNCFunctions/src/chapter05.jl
:filename: hatfun.jl
:start-after: # begin hatfun
:end-before: # end hatfun
:language: julia
:linenos: true
```
``````

(function-plinterp-julia)=
``````{dropdown} 分段线性插值
:open:
```{literalinclude} FNCFunctions/src/chapter05.jl
:filename: plinterp.jl
:start-after: # begin plinterp
:end-before: # end plinterp
:language: julia
:linenos: true
```
``````

(function-spinterp-julia)=
``````{dropdown} 三次样条插值
:open:
```{literalinclude} FNCFunctions/src/chapter05.jl
:filename: spinterp.jl
:start-after: # begin spinterp
:end-before: # end spinterp
:language: julia
:linenos: true
```
``````

(function-fdweights-julia)=
``````{dropdown} Fornberg 有限差分权重算法
:open:
```{literalinclude} FNCFunctions/src/chapter05.jl
:filename: fdweights.jl
:start-after: # begin fdweights
:end-before: # end fdweights
:language: julia
:linenos: true
```
``````

(function-trapezoid-julia)=
``````{dropdown} 数值积分的梯形公式
:open:
```{literalinclude} FNCFunctions/src/chapter05.jl
:filename: trapezoid.jl
:start-after: # begin trapezoid
:end-before: # end trapezoid
:language: julia
:linenos: true
```
``````

(function-intadapt-julia)=
``````{dropdown} 自适应积分
:open:
```{literalinclude} FNCFunctions/src/chapter05.jl
:filename: intadapt.jl
:start-after: # begin intadapt
:end-before: # end intadapt
:language: julia
:linenos: true
```
:::{admonition} 关于代码
:class: dropdown
用户调用 {numref}`函数 {number} <function-intadapt>` 时，预期只需提供 `f`、`a`、`b` 和 `tol`。我们会用其他参数的默认值，计算函数在区间端点和区间中点处的函数值。函数内部的递归调用会提供这些信息，因为这些值在计算过程中已经算出。
:::
``````

## 例子

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
1+1;
```

### 5.1 @section-localapprox-interpolation

(demo-interpolation-global-julia)=
``````{dropdown} @demo-interpolation-global
:open:
下面给出一些点，我们可以把它们看作未知函数在 $[-1,1]$ 上的观测值。

```{code-cell}
using Plots
n = 5
t = range(-1, 1, n+1)
y = @. t^2 + t + 0.05 * sin(20t)
scatter(t, y, label="data", legend=:top)
```

```{index} ! Julia; fit
```

用 `fit` 计算得到的多项式插值函数看起来很合理。这种函数，拿回家介绍给父母也不失体面。

```{code-cell}
using Polynomials
p = Polynomials.fit(t, y, n)     # interpolating polynomial
plot!(p, -1, 1, label="interpolant")
```

现在再看另一组点，它们的生成方式几乎完全相同。

```{code-cell}
n = 18
t = range(-1, 1, n+1)
y = @. t^2 + t + 0.05 * sin(20t)
scatter(t, y, label="data", leg=:top)
```

这些点本身并没有什么特别之处。不过，看看多项式插值函数会变成什么样。

```{code-cell}
p = Polynomials.fit(t, y, n)
x = range(-1, 1, 1000)    # use a lot of points
plot!(x, p.(x), label="interpolant")
```

那些点肯定有更符合直觉的代表函数吧！
``````

(demo-interpolation-pwise-julia)=
``````{dropdown} @demo-interpolation-pwise
:open:
回顾一下 @demo-interpolation-global 中的数据。

```{code-cell}
n = 12
t = range(-1, 1, n+1)
y = @. t^2 + t + 0.5 * sin(20t)
scatter(t, y, label="data", leg=:top)
```

下面给出一个插值函数：它在每对相邻节点之间都是线性的，使用 {numref}`section-localapprox-pwlin` 中的 `plinterp` 生成。

```{code-cell}
p = FNC.plinterp(t, y)
plot!(p, -1, 1, label="piecewise linear")
```

```{index} ! Julia; Spline1D
```

我们也可以选择更光滑的分段三次插值函数，使用 `Dierckx` 包中的 `Spline1D` 生成。

```{code-cell}
using Dierckx
p = Spline1D(t, y)
plot!(x -> p(x), -1, 1, label="piecewise cubic")
```
``````

(demo-interp-cond-julia)=
``````{dropdown} @demo-interp-cond
:open:
在 @demo-interpolation-pwise 中，我们看到，对一组任意选取的数据进行多项式插值与分段多项式插值，结果差别很大。基函数也能清楚地体现出这种差异；基函数与条件数密切相关。

```{code-cell}
n = 18
t = range(-1, 1, n+1)
y = [zeros(9); 1; zeros(n - 9)];  # data for 10th cardinal function

scatter(t, y, label="data")
```

```{code-cell}
ϕ = Spline1D(t, y)
plot!(x -> ϕ(x), -1, 1;
    label="spline",
    xlabel=L"x",  ylabel=L"\phi(x)",
    title="Piecewise cubic cardinal function")
```

分段三次插值的基函数绝对值处处不大于 1。所有这些基函数都具有这一性质，因此用它们进行插值时，条件数总是较好。但全局多项式的情况就大不相同了。

```{code-cell}
scatter(t, y, label="data")

ϕ = Polynomials.fit(t, y, n)
plot!(x -> ϕ(x), -1, 1;
    label="polynomial",  legend=:top,
    xlabel=L"x",  ylabel=L"\phi(x)", 
    title="Polynomial cardinal function")
```

从图中可以看出，在这些节点上进行多项式插值时，条件数至少为 500。
``````

### 5.2 @section-localapprox-pwlin

(demo-pwlin-hat-julia)=
``````{dropdown} @demo-pwlin-hat
:open:
先定义四个节点（也就是说，在我们的公式中 $n=3$）。

```{index} ! Julia; annotate!
```

```{code-cell}
t = [0, 0.55, 0.7, 1]
```

我们绘制帽函数 $H_0,\ldots,H_3$。

```{tip}
:class: dropdown
使用 `annotate!` 向图中添加文字。
```

```{code-cell}
using Plots
plt = plot(layout=(4, 1),  legend=:top,
    xlabel=L"x",  ylims=[-0.1, 1.1],  ytick=[])
for k in 0:3
    Hₖ = FNC.hatfun(t, k)
    plot!(Hₖ, 0, 1, subplot=k + 1)
    scatter!(t, Hₖ.(t), m=3, subplot=k + 1)
    annotate!(t[k+1], 0.25, text(latexstring("H_$k"), 10), subplot=k+1)
end
plt
```
``````

(demo-pwlin-usage-julia)=
``````{dropdown} @demo-pwlin-usage
:open:
我们生成 $f(x)=e^{\sin 7x}$ 的分段线性插值函数。

```{code-cell}
f = x -> exp(sin(7x))

plot(f, 0, 1, label="function", xlabel=L"x", ylabel=L"y")
```

首先对函数采样，生成数据。

```{code-cell}
t = [0, 0.075, 0.25, 0.55, 0.7, 1]    # nodes
y = f.(t)                             # function values
scatter!(t, y, label="values at nodes")
```

现在创建一个可调用函数，用它计算任意 $x$ 处的分段线性插值函数值，然后绘制该函数。

```{code-cell}
p = FNC.plinterp(t, y)
plot!(p, 0, 1, label="interpolant", title="PL interpolation")
```
``````

(demo-pwlin-converge-julia)=
``````{dropdown} @demo-pwlin-converge
:open:
我们测量 $e^{\sin 7x}$ 在 $x \in [0,1]$ 上进行分段线性插值时的收敛速度。

```{code-cell}
f = x -> exp(sin(7x))
x = range(0, 1, 10001)  # sample the difference at many points
n = @. round(Int, 10^(1:0.25:3.5))
maxerr = zeros(length(n))
for (k, n) in enumerate(n)
    t = (0:n) / n    # interpolation nodes
    p = FNC.plinterp(t, f.(t))
    err = @. f(x) - p(x)
    maxerr[k] = norm(err, Inf)
end

pretty_table((n=n[1:4:end], err=maxerr[1:4:end]);
    column_labels=["n", "max-norm error"], backend=:html)
```

正如预期，$n$ 增大到原来的 10 倍，误差就缩小到原来的 1/100。在收敛图中，通常让 $h$ 从左向右*减小*，因此在双对数图上，我们预期会看到一条斜率为 $-2$ 的直线。

```{code-cell}
h = @. 1 / n
order2 = @. 10 * (h / h[1])^2

plot(h, maxerr, m=:o, label="error", xflip=true)
plot!(h, order2;
    l=:dash,  label=L"O(h^2)",
    xaxis=(:log10, L"h"),  yaxis=(:log10, L"|| f-p\, ||_\infty"),
    title="Convergence of PL interpolation")
```
``````

### 5.3 @section-localapprox-splines 

(demo-splines-splines-julia)=
``````{dropdown} @demo-splines-splines
:open:
下面给出一个样条插值函数的示例，它只用了少数几个节点。

```{code-cell}
using Plots
f = x -> exp(sin(7x))
plot(f, 0, 1, label="function", xlabel=L"x", ylabel=L"y")

t = [0, 0.075, 0.25, 0.55, 0.7, 1]  # nodes
y = f.(t)                           # values at nodes
scatter!(t, y, label="values at nodes")
```

```{code-cell}
S = FNC.spinterp(t, y)
plot!(S, 0, 1, label="spline")
```

现在来看节点数增加时的收敛速度。

```{code-cell}
x = (0:10000) / 1e4              # sample the difference at many points
n = @. round(Int, 2^(3:0.5:7))  # numbers of nodes
err = zeros(length(n))
for (k, n) in enumerate(n)
    t = (0:n) / n
    S = FNC.spinterp(t, f.(t))
    dif = @. f(x) - S(x)
    err[k] = norm(dif, Inf)
end
pretty_table((n=n[1:2:end], err=err[1:2:end]);
    column_labels=["n", "max-norm error"], backend=:html)
```

由于我们预期收敛阶为 $O(h^4)=O(n^{-4})$，因此画出误差的双对数图，并预期得到一条斜率为 $-4$ 的直线。

```{code-cell}
order4 = @. (n / n[1])^(-4)

plot(n, [err order4];
    m=[:o :none], l=[:solid :dash],
    label=["error" "4th order"],
    xaxis=(:log10, "n"),  yaxis=(:log10, L"|| f-S\,||_\infty"),
    title="Convergence of spline interpolation")
```
``````

### 5.4 @section-localapprox-finitediffs

(demo-finitediffs-fd1-julia)=
``````{dropdown} @demo-finitediffs-fd1
:open:
若 $f(x)=e^{\,\sin(x)}$，则 $f'(0)=1$。

```{code-cell}
f = x -> exp(sin(x));
```

下面给出 {numref}`table-FDcenter` 中的前两个中心差分公式。

```{code-cell}
h = 0.05
CD2 = (-f(-h) + f(h)) / 2h
CD4 = (f(-2h) - 8f(-h) + 8f(h) - f(2h)) / 12h
@show (CD2, CD4);
```

下面给出 {numref}`table-FDforward` 中的前两个前向差分公式。

```{code-cell}
FD1 = (-f(0) + f(h)) / h
FD2 = (-3f(0) + 4f(h) - f(2h)) / 2h
@show (FD1, FD2);
```

最后，反转前向差分的方向并取负，便得到以下后向差分公式。

```{code-cell}
BD1 = (-f(-h) + f(0)) / h
BD2 = (f(-2h) - 4f(-h) + 3f(0)) / 2h
@show (BD1, BD2);
```
``````

(demo-finitediffs-fd2-julia)=
``````{dropdown} @demo-finitediffs-fd2
:open:
若 $f(x)=e^{\,\sin(x)}$，则 $f''(0)=1$。

```{code-cell}
f = x -> exp(sin(x));
```

下面给出由 {eq}`centerFD22` 得到的中心差分估计。

```{code-cell}
h = 0.05
CD2 = (f(-h) - 2f(0) + f(h)) / h^2
@show CD2;
```

取相同的 $h$，下面给出由 {eq}`forwardFD21` 和 {eq}`forwardFD22` 得到的前向差分估计。

```{code-cell}
FD1 = (f(0) - 2f(h) + f(2h)) / h^2
FD2 = (2f(0) - 5f(h) + 4f(2h) - f(3h)) / h^2
@show (FD1, FD2);
```

最后，将 {eq}`forwardFD21` 和 {eq}`forwardFD22` 中的方向反转，便得到以下后向差分估计。

```{code-cell}
BD1 = (f(-2h) - 2f(-h) + f(0)) / h^2
BD2 = (-f(-3h) + 4f(-2h) - 5f(-h) + 2f(0)) / h^2
@show (BD1, BD2);
```
``````

(demo-finitediffs-fd-weights-julia)=
``````{dropdown} @demo-finitediffs-fd-weights
:open:
我们将使用五个节点估计 $\cos(x^2)$ 在 $x=0.5$ 处的导数。

```{code-cell}
t = [0.35, 0.5, 0.57, 0.6, 0.75]   # nodes
f = x -> cos(x^2)
df_dx = x -> -2 * x * sin(x^2)
exact_value = df_dx(0.5)
```

我们需要平移这些节点，使求导的目标点位于 $x=0$。（要从向量中减去一个标量，必须使用 `.-` 运算符。）

```{code-cell}
w = FNC.fdweights(t .- 0.5, 1)
```

有限差分公式就是权重向量与节点处函数值向量的点积（即内积）。

```{code-cell}
fd_value = dot(w, f.(t))
```

取 $h=1$ 的等距节点，就能得到有限差分表中的权重。例如，下面是一个在四个节点上使用的单边公式。

```{code-cell}
FNC.fdweights(0:3, 1)
```

```{index} ! Julia; Rational
```

将节点设为 `Rational` 类型，就能得到精确值。

```{code-cell}
FNC.fdweights(Rational.(0:3), 1)
```
``````

### 5.5 @section-localapprox-fd-converge

(demo-fdconverge-order12-julia)=
``````{dropdown} @demo-fdconverge-order12
:open:
让我们观察 {numref}`例 {number} <example-fd-converge-FD11>` 和 {numref}`例 {number} <example-fd-converge-FD12>` 中的公式用于估计函数 $\sin(e^{x+1})$ 在 $x=0$ 处的导数时的收敛情况。

```{code-cell}
f = x -> sin(exp(x + 1))
exact_value = exp(1) * cos(exp(1))
```

我们将对一系列 $h$ 值并行计算这些公式。

```{code-cell}
h = [5 / 10^n for n in 1:6]
FD = zeros(length(h), 2)
for (k, h) in enumerate(h)
    FD[k, 1] = (f(h) - f(0)) / h
    FD[k, 2] = (f(h) - f(-h)) / 2h
end
pretty_table([h FD]; column_labels=["h", "FD1", "FD2"], backend=:html)
```

从这张表中容易看出的只有：FD2 似乎收敛到与 FD1 相同的结果，但收敛得更快。误差表能提供更多信息。

```{code-cell}
error_FD = @. exact_value - FD
pretty_table([h error_FD]; 
    column_labels=["h", "error in FD1", "error in FD2"], backend=:html)
```

每一行中的 $h$ 都缩小了 10 倍，因此一阶方法的误差缩小 10 倍，二阶方法的误差缩小 100 倍。

图形比较也很有帮助。在双对数坐标下，当 $h\to 0$ 时，误差曲线应当是一条直线，其斜率就是精度阶。不过，收敛图通常按从左到右 $h$ _递减_ 的顺序绘制，因此斜率的符号会反过来。

```{code-cell}
using Plots
plot(h, abs.(error_FD); 
    m=:o,  label=["FD1" "FD2"], leg=:bottomleft,
    xflip=true,  xaxis=(:log10, L"h"),  yaxis=(:log10, "error"),
    title="Convergence of finite differences")

# Add lines for perfect 1st and 2nd order.
plot!(h, [h h .^ 2], l=:dash, label=[L"O(h)" L"O(h^2)"])
```
``````

(demo-fdconverge-round-julia)=
``````{dropdown} @demo-fdconverge-round
:open:
设 $f(x)=e^{-1.3x}$。我们使用一阶、二阶和四阶有限差分公式来估计 $f'(0)=-1.3$。

```{code-cell}
f = x -> exp(-1.3 * x);
exact = -1.3

h = [1 / 10^n for n in 1:12]
FD = zeros(length(h), 3)
for (k, h) in enumerate(h)
    nodes = h * (-2:2)
    vals = @. f(nodes)
    FD[k, 1] = dot([0, 0, -1, 1, 0] / h, vals)
    FD[k, 2] = dot([0, -1, 0, 1, 0] / 2h, vals)
    FD[k, 3] = dot([1, -8, 0, 8, -1] / 12h, vals)
end
pretty_table([h FD]; column_labels=["h", "FD1", "FD2", "FD4"], backend=:html)
```

它们似乎都在收敛到 $-1.3$。不过，收敛图揭示了误差中一些有趣的结构。

```{code-cell}
err = @. abs(FD - exact)

plot(h, err;
    m=:o, label=["FD1" "FD2" "FD4"],  legend=:bottomright,
    xaxis=(:log10, L"h"),  xflip=true,  yaxis=(:log10, "error"),
    title="FD error with roundoff")

# Add line for perfect 1st order.
plot!(h, 0.1 * eps() ./ h, l=:dash, color=:black, label=L"O(h^{-1})")
```

同样，图中让 $h$ 从左向右递减。起初，截断误差占主导；四阶公式的截断误差下降得最快。然而，随着 $h$ 继续减小，舍入误差不断增大，最终先与截断误差相当，继而占据主导地位。精度阶数越高，这个交叉点就越向左（效率越高）、越向下（精度越高）。
``````

### 5.6 @section-localapprox-integration

(demo-int-antideriv-julia)=
``````{dropdown} @demo-int-antideriv
:open:
$e^x$ 的原函数当然还是它本身。因此，利用微积分基本定理计算 $\int_0^1 e^x\,dx$ 轻而易举。

```{code-cell}
exact = exp(1) - 1
```

```{index} ! Julia; quadgk
```

Julia 包 `QuadGK` 提供了通用数值积分器，无需先求原函数就能估算积分值。正如你所见，它的精度往往也不逊色。

```{code-cell}
using QuadGK
Q, errest = quadgk(x -> exp(x), 0, 1)
@show Q;
```

数值方法也稳健得多。例如，$e^{\,\sin x}$ 没有实用的原函数。但用数值方法计算它并不更困难。

```{code-cell}
Q, errest = quadgk(x -> exp(sin(x)), 0, 1)
@show Q;
```

看看这些函数的图像，令人惊讶的是，其中一个积分属于基础微积分的范畴，另一个在解析上却几乎无从下手。从数值计算的角度看，它们几乎是同一个问题。

```{code-cell}
using Plots
plot([exp, x -> exp(sin(x))], 0, 1, fill=0, layout=(2, 1), legend=false,
    xlabel=L"x", ylabel=[L"e^x" L"e^{\sin(x)}"], ylim=[0, 2.7])
```
``````

(demo-int-trap-julia)=
``````{dropdown} @demo-int-trap
:open:
我们将近似计算函数 $f(x)=e^{\sin 7x}$ 在区间 $[0,2]$ 上的积分。

```{code-cell}
f = x -> exp(sin(7x))
a, b = 0, 2;
```

由于没有精确值可用，我们借助 `QuadGK` 包计算一个高精度的结果。

```{tip}
:class: dropdown
如果一个函数有多个返回值，可以用下划线 `_` 表示要忽略的返回值。
```

```{code-cell}
Q, _ = quadgk(f, a, b, atol=1e-14, rtol=1e-14);
println("Integral = $Q")
```

下面是 $n=40$ 时的梯形公式计算结果及其误差。

```{code-cell}
T, t, y = FNC.trapezoid(f, a, b, 40)
@show (T, Q - T);
```

为了检验精度阶数，我们将 $n$ 增大若干个数量级，并观察误差如何减小。

```{code-cell}
n = [10^n for n in 1:5]
err = zeros(length(n))
for (k, n) in enumerate(n)
    T, t, y = FNC.trapezoid(f, a, b, n)
    err[k] = Q - T
end
pretty_table((n=n, err=err); 
    column_labels=["n", "error"], backend=:html)
```

每当 $n$ 增大 10 倍，误差就会缩小约 100 倍，这与二阶收敛相符。另一种检验方法是画双对数图：当 $n\to\infty$ 时，图像应趋近于斜率为 $-2$ 的直线。

```{code-cell}
plot(n, abs.(err);
    m=:o, label="results",
    xaxis=(:log10, L"n"),  yaxis=(:log10, "error"),
    title="Convergence of trapezoidal integration")

# Add line for perfect 2nd order.
plot!(n, 3e-3 * (n / n[1]) .^ (-2), l=:dash, label=L"O(n^{-2})")
```
``````

(demo-int-extrap-julia)=
``````{dropdown} @demo-int-extrap
:open:
我们用外推法估计 $\displaystyle\int_0^2 x^2 e^{-2x}\, dx$。首先，用 `quadgk` 求出一个精确度较高的值。

```{code-cell}
f = x -> x^2 * exp(-2x);
a, b = 0, 2
Q, _ = quadgk(f, a, b, atol=1e-15, rtol=1e-15)
@show Q;
```

我们先用 $n=N$ 个节点计算梯形公式。

```{code-cell}
N = 20       # the coarsest formula
n = N
h = (b - a) / n
t = h * (0:n)
y = f.(t);
```

现在可以应用权重，得到估计值 $T_f(N)$。

```{code-cell}
T = [h * (sum(y[2:n]) + y[1] / 2 + y[n+1] / 2)]
```

现在将 $n$ 加倍至 $n=2N$，但只需在每隔一个内点处计算 $f$，并应用 {eq}`nc-doubling`。

```{code-cell}
n *= 2
h /= 2
t = h * (0:n)
ynew = f.(t[2:2:n])
push!(T, T[end] / 2 + h * sum(ynew))
```

重复同样的代码，就可以再次将 $n$ 加倍。

```{code-cell}
n *= 2;  h /= 2;  t = h * (0:n)
ynew = f.(t[2:2:n])
push!(T, T[end] / 2 + h * sum(ynew))
```

现在进行第一层外推，得到辛普森公式的结果。对 $i=1$ 和 $i=2$，我们以相同方式组合元素 `T[i]` 和 `T[i+1]`。

```{code-cell}
S = [(4T[i+1] - T[i]) / 3 for i in 1:2]
```

有了两个辛普森公式的值 $S_f(N)$ 和 $S_f(2N)$，我们还可以再进行一层外推，得到六阶精度的结果。

```{code-cell}
R = (16S[2] - S[1]) / 15
```

我们可以列出误差的三角表：
```{tip}
:class: dropdown
`nothing` 的值就是 `nothing`，别无其他。
```

```{code-cell}
err = [T .- Q [nothing; S .- Q] [nothing; nothing; R - Q]]
pretty_table(err; column_labels=["order 2", "order 4", "order 6"], backend=:html)
```

如果计算时间主要由计算 $f$ 的次数决定，那么与最佳梯形公式结果相比，我们只需几乎不增加计算成本，就能得到有效数字约多一倍的结果。
``````

### 5.7 @section-localapprox-adaptive

(demo-adapt-motive-julia)=
``````{dropdown} @demo-adapt-motive
:open:
随着 $x$ 增大，这个函数的振荡越来越剧烈。

```{code-cell}
using Plots
f = x -> (x + 1)^2 * cos((2x + 1) / (x - 4.3))
plot(f, 0, 4, xlabel=L"x", ylabel=L"f(x)")
```

因此，在这个区间的左半部分，梯形公式比在右半部分更准确。

```{code-cell}
using QuadGK
left_val, _ = quadgk(f, 0, 2, atol=1e-14, rtol=1e-14)
right_val, _ = quadgk(f, 2, 4, atol=1e-14, rtol=1e-14)

n = [50 * 2^k for k in 0:3]
err = zeros(length(n), 2)
for (k, n) in enumerate(n)
    T, _ = FNC.trapezoid(f, 0, 2, n)
    err[k, 1] = T - left_val

    T, _ = FNC.trapezoid(f, 2, 4, n)
    err[k, 2] = T - right_val
end

pretty_table((n=n, lerr=err[:, 1], rerr=err[:, 2]); 
    column_labels=["n", "left error", "right error"], backend=:html)
```

图像和数值结果都表明，区间右半部分应比左半部分使用更多节点。
``````

(demo-adapt-usage-julia)=
``````{dropdown} @demo-adapt-usage
:open:
我们将对 @demo-adapt-motive 中的函数进行积分。

```{code-cell}
f = x -> (x + 1)^2 * cos((2x + 1) / (x - 4.3));
```

我们进行积分，并在曲线下方标出所选节点。

```{code-cell}
A, t = FNC.intadapt(f, 0, 4, 0.001)
@show num_nodes = length(t);

plot(f, 0, 4;
    color=:black, legend=:none,
    xlabel=L"x",  ylabel=L"f(x)", 
    title="Adaptive node selection")
plot!(t, f.(t), seriestype=:sticks, m=(:o, 2))
```

结果发现，误差比我们要求的略大。这只是一个估计，并非保证。

```{code-cell}
Q, _ = quadgk(f, 0, 4, atol=1e-14, rtol=1e-14);    # 'exact' value
println("error: $(Q-A)");
```

我们来看看，随着指定容差的变化，被积函数的求值次数和误差如何变化。

```{code-cell}
tol = [1 / 10^k for k in 4:14]
err, n = [], []
for tol in tol
    A, t = FNC.intadapt(f, 0, 4, tol)
    push!(err, Q - A)
    push!(n, length(t))
end
rows = 1:2:length(tol)
pretty_table((tol=tol[rows], err=err[rows], n=n[rows]);
    column_labels=["tolerance", "error", "number of nodes"], backend=:html)
```

可以看到，尽管误差没有小于容差，但两列数值同步减小。如果不再考察关于 $h$ 的收敛性（这里 $h$ 的定义不太明确），而是考察关于实际选取节点数的收敛性，那么我们得到的精度接近底层辛普森格式的四阶精度。

```{code-cell}
plot(n, abs.(err);
    m=:o, label="results",
    xaxis=(:log10, "number of nodes"),  yaxis=(:log10, "error"),
    title="Convergence of adaptive integration")

order4 = @. 0.01 * (n / n[1])^(-4)
plot!(n, order4, l=:dash, label=L"O(n^{-4})")
```
``````