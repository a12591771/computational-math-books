---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 10 章

## 函数

(function-shoot-julia)=
``````{dropdown} 两点边值问题的打靶法
:open:
```{literalinclude} FNCFunctions/src/chapter10.jl
:filename: shoot.jl
:start-after: # begin shoot
:end-before: # end shoot
:language: julia
:linenos: true
```

::::{admonition} 代码说明
:class: dropdown
由于第 24 行将 `x` 和 `y` 赋为空值，函数 `objective` 运行时会使用这些值，而不是在局部作用域中创建新值。因此，第 19 行会更新它们，以保存初值问题求解器最新的计算结果；这样 `levenberg` 完成求根后，就不必再次求解初值问题。 

初值问题求解器的误差容限设得比求根器的小，以免求根器在充满噪声的地形中搜索。最后请注意，第 28 行如何通过对 `eachrow(y)` 解构，将 `y` 的各列赋给不同的名称。
::::

``````

(function-diffmat2-julia)=
``````{dropdown} 二阶微分矩阵
:open:
```{literalinclude} FNCFunctions/src/chapter10.jl
:filename: diffmat2.jl
:start-after: # begin diffmat2
:end-before: # end diffmat2
:language: julia
:linenos: true
```
``````

(function-diffcheb-julia)=
``````{dropdown} 切比雪夫微分矩阵
:open:
```{literalinclude} FNCFunctions/src/chapter10.jl
:filename: diffcheb.jl
:start-after: # begin diffcheb
:end-before: # end diffcheb
:language: julia
:linenos: true
```
``````

(function-bvplin-julia)=
``````{dropdown} 线性边值问题的求解
:open:
```{literalinclude} FNCFunctions/src/chapter10.jl
:filename: bvplin.jl
:start-after: # begin bvplin
:end-before: # end bvplin
:language: julia
:linenos: true
```

::::{admonition} 代码说明
:class: dropdown
无需显式构造 {eq}`rowdeletion` 中的行删除矩阵 $\mathbf{E}$。因为它只会左乘 $\mathbf{L}$ 或 $\mathbf{r}$，所以我们只需在需要时通过索引删除相应的行。
::::
``````

(function-bvp-julia)=
``````{dropdown} 非线性边值问题的求解
:open:
```{literalinclude} FNCFunctions/src/chapter10.jl
:filename: bvp.jl
:start-line: 132
:end-line: 162
:language: julia
:linenos: true
```
:::{admonition} 代码说明
:class: dropdown
嵌套函数 `residual` 使用在函数外部计算的微分矩阵，而不是每次调用时都重新计算。与 {numref}`函数 {number} <function-bvplin>` 中一样，无需显式构造行删除矩阵 $\mathbf{E}$。在第 23--24 行，我们将 $g_1$ 和 $g_2$ 的值除以因子 $h$。这样可以让各个残差分量的尺度更加一致，并略微提高收敛的稳健性。
:::
``````

(function-fem-julia)=
``````{dropdown} 线性边值问题的分片线性有限元
:open:
```{literalinclude} FNCFunctions/src/chapter10.jl
:filename: fem.jl
:start-after: # begin fem
:end-before: # end fem
:language: julia
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```

### 10.1 @section-bvp-tpbvp

(demo-tpbvp-mems-julia)=
``````{dropdown} @demo-tpbvp-mems
:open:
```{index} ! Julia; in-place function
```

要解这个问题，我们需要为常微分方程和边界条件定义函数。第一个函数与求解初值问题时使用的函数类似：给定因变量和自变量的值，它返回计算得到的 $y_1'$ 和 $y_2'$。这里我们采用这个函数的*原地*形式，即所需的输出实际上是第一个输入参数。（注意，采用原地形式时，`return` 的返回值无关紧要。）
```{tip}
:class: dropdown
这里采用原地形式的代码，省去了反复为 `f` 分配内存所需的计算时间。对于这样的小问题，我们预计看不出差别；但对于较大的问题，节省的时间可能相当可观。
```

```{code-cell}
function ode!(f, y, λ, r)
    f[1] = y[2]
    f[2] = λ / y[1]^2 - y[2] / r
    return nothing
end;
```

为了表示边界条件 $y_2(0)=0$、$y_1(2)-1=0$，我们再次采用原地形式，定义函数来计算它们在各边界点处的残差值。我们还需要通过定义一个原型元组，指明每个边界点各有一个条件。

```{code-cell}
function bca!(ga, ya, λ)    # output, solution vector, parameter
    ga[1] = ya[2]           # at left, y[2] = 0
end
    
function bcb!(gb, yb, λ)    # output, solution vector, parameter
    gb[1] = yb[1] - 1       # at right, y[1] - 1 = 0
end;

bcresid_prototype = (zeros(1), zeros(1));    # one bc at left, one at right
```

数学问题的定义域为 $r\in [0,1]$。然而，常微分方程中有除以 $r$ 的项，因此我们要截去一小段定义域，以避开 $r=0$。

```{code-cell}
domain = (1e-15, 1.0)
```

最后还需要一个不属于数学问题本身的要素：解 $\mathbf{y}(r)$ 的初始猜测。我们将看到，它的作用与求根时牛顿法的初值相同。这里，我们为每个分量都试取一个常数。

```{code-cell}
y₀ = [1.0, 0.5]
```

现在，我们取参数值 $\lambda=0.6$，构造并求解一个 `TwoPointBVProblem`。为了帮助求解器，我们还提供一个合理的初始时间步长。 

```{code-cell}
using BoundaryValueDiffEq, OrdinaryDiffEq, Plots
bvp = TwoPointBVProblem(ode!, (bca!, bcb!), y₀, domain, 0.6; bcresid_prototype)
y = solve(bvp, Shooting(Tsit5()); dt=0.02)
plot(y;
    label = [L"w" L"w'"],
    legend = :right,
    xlabel = L"r",
    ylabel = "solution",
    title = "Solution of MEMS problem for λ=0.6",
)
```

从图上看，边界条件已经得到满足。我们可以用数值方法检查它们。

```{code-cell}
@show y(0)[2];    # y vector at r=0, 2nd component
@show y(1)[1];    # y vector at r=1, 1st component
```

如果求解器未能满足这些条件，我们就必须尝试另一个初始猜测。
``````

### 10.2 @section-bvp-shooting

(demo-shooting-naive-julia)=
``````{dropdown} @demo-shooting-naive
:open:
我们先考察射击法在 {numref}`例 {number} <example-tpbvp-mems>` 中 TPBVP 上的应用，其中 $\lambda=0.6$。
```{tip}
:class: dropdown
输入 `ϕ` 时，键入 `\phi` 后按 <kbd>Tab</kbd>。
```

```{code-cell}
λ = 0.6
ϕ = (r, w, dwdr) -> λ / w^2 - dwdr / r;
```

为了应用数值方法，我们把常微分方程改写为一阶系统。我们还必须截断定义域，以避免除以零。

```{code-cell}
f = (y, p, r) -> [y[2]; ϕ(r, y[1], y[2])]
a, b = eps(), 1.0;
```

边值问题给定 $w'(0)=y_2(0)=0$。我们可以为未知值 $w(0)=y_1(0)$ 尝试多个取值，并绘出相应的解。

```{code-cell}
using OrdinaryDiffEq, Plots
plt = plot(
    xaxis = (L"x"),  yaxis = (L"w(x)"),
    title = "Different initial values",  legend = :bottomright)

for w0 in 0.4:0.1:0.9
    IVP = ODEProblem(f, [w0, 0], (a, b))
    y = solve(IVP, Tsit5())
    plot!(y, idxs = [1], label = "w(0) = $w0")
end
plt
```

图中，从 $w(0)=0.8$ 出发的曲线最接近所要求的条件 $w(1)=1$，但它还是略大了一些。
``````

(demo-shooting-mems-julia)=
``````{dropdown} @demo-shooting-mems
:open:
我们重新考察 @demo-shooting-naive，不过这次让 {numref}`函数 {number} <function-shoot>` 代劳。

```{code-cell}
λ = 0.6
ϕ = (r, w, dwdr) -> λ / w^2 - dwdr / r;
a, b = eps(), 1.0;
```

我们指定已知的端点值和未知的端点值。

```{code-cell}
g₁(w, dw) = dw       # w' = 0 at left
g₂(w, dw) = w - 1    # w = 1 at right
r, w, dw_dx = FNC.shoot(ϕ, (a, b), g₁, g₂, [0.8, 0])
plot(r, w, title = "Shooting solution", xaxis = (L"x"), yaxis = (L"w(x)"))
```

$w$ 在 $r=1$ 处的值理论上应恰好为 1，计算结果为

```{code-cell}
@show w[end];
```

这个精度与求解初值问题时采用的误差容限相符。得到该解的初值 $w(0)$ 为

```{code-cell}
@show w[1];
```
``````

(demo-shooting-unstable-julia)=
``````{dropdown} @demo-shooting-unstable
:open:

```{code-cell}
plt = plot(
    xaxis = (L"x"),
    yaxis = ([-1.2, 0.5], L"u(x)"),
    title = "Shooting instability",
    leg = :topleft,
)
for λ in 6:4:18
    g₁(u, du) = u + 1
    g₂(u, du) = u
    ϕ = (x, u, du_dx) -> λ^2 * (u + 1)
    x, u = FNC.shoot(ϕ, (0.0, 1.0), g₁, g₂, [-1, 0])
    plot!(x, u, label = "λ=$λ")
end
plt
```

显然，随着 $\lambda$ 增大，数值解不再满足右端的边界条件，因此这些解无效。
``````

### 10.3 @section-bvp-diffmats

(demo-diffmats-2nd-julia)=
``````{dropdown} @demo-diffmats-2nd
:open:
我们测试一阶和二阶微分矩阵对函数 $x + \exp(\sin 4x)$ 在区间 $[-1,1]$ 上的作用。

```{code-cell}
f = x -> x + exp(sin(4 * x));
```

作为参考，下面给出精确的一阶和二阶导数。

```{code-cell}
df_dx = x -> 1 + 4 * exp(sin(4x)) * cos(4x);
d2f_dx2 = x -> 4 * exp(sin(4x)) * (4 * cos(4x)^2 - 4 * sin(4x));
```

我们在等距节点上离散，并计算 $f$ 在这些节点处的值。

```{code-cell}
t, Dₓ, Dₓₓ = FNC.diffmat2(18, [-1, 1])
y = f.(t);
```

于是，计算 $f$ 的前两阶导数各需要进行一次矩阵-向量乘法。

```{code-cell}
yₓ = Dₓ * y
yₓₓ = Dₓₓ * y;
```

结果表明，当 $n$ 较小时，精度较差。

```{code-cell}
using Plots
plot(df_dx, -1, 1, layout = 2, xaxis = (L"x"), yaxis = (L"f'(x)"))
scatter!(t, yₓ, subplot = 1)
plot!(d2f_dx2, -1, 1, subplot = 2, xaxis = (L"x"), yaxis = (L"f''(x)"))
scatter!(t, yₓₓ, subplot = 2)
```

收敛实验验证了精度阶。由于预期收敛速率是代数型的，我们用双对数图绘制误差。

```{code-cell}
n = @. round(Int, 2^(4:0.5:11))
err = zeros(length(n), 2)
for (k, n) in enumerate(n)
    t, Dₓ, Dₓₓ = FNC.diffmat2(n, [-1, 1])
    y = f.(t)
    err[k, 1] = norm(df_dx.(t) - Dₓ * y, Inf)
    err[k, 2] = norm(d2f_dx2.(t) - Dₓₓ * y, Inf)
end
plot(n, err, m = :o, label = [L"f'" L"f''"])
plot!(n, 10 * 10 * n .^ (-2);
    l = (:dash, :black),
    label = "2nd order",
    xaxis = (:log10, "n"),
    yaxis = (:log10, "max error"),
    title = "Convergence of finite differences")
```
``````

(demo-diffmats-cheb-julia)=
``````{dropdown} @demo-diffmats-cheb
:open:
下面给出一个 $4\times 4$ 的切比雪夫微分矩阵。

```{code-cell}
t, Dₓ = FNC.diffcheb(3, [-1, 1])
Dₓ
```

我们再次检验收敛速率。

```{code-cell}
f = x -> x + exp(sin(4 * x));
df_dx = x -> 1 + 4 * exp(sin(4 * x)) * cos(4 * x);
d2f_dx2 = x -> 4 * exp(sin(4 * x)) * (4 * cos(4 * x)^2 - 4 * sin(4 * x));
```

```{code-cell}
n = 5:5:70
err1 = zeros(size(n))
err2 = zeros(size(n))
for (k, n) in enumerate(n)
    t, Dₓ, Dₓₓ = FNC.diffcheb(n, [-1, 1])
    y = f.(t)
    err1[k] = norm(df_dx.(t) - Dₓ * y, Inf)
    err2[k] = norm(d2f_dx2.(t) - Dₓₓ * y, Inf)
end
```

由于预期收敛速率是谱收敛，我们用半对数图绘制误差。

```{code-cell}
plot(n, [err1 err2]; m = :o,
    label=[L"f'" L"f''"],
    xaxis=(L"n"),  yaxis = (:log10, "max error"),
    title="Convergence of Chebyshev derivatives")
```
``````

### 10.4 @section-bvp-linear

(demo-linear-solve-julia)=
``````{dropdown} @demo-linear-solve
:open:
```{code-cell}
exact = x -> exp(sin(x));
```

上文已将问题写成标准形式，因此可以识别常微分方程中的系数函数。每个系数函数都应编写为一个函数。

```{code-cell}
p = x -> -cos(x);
q = sin;
r = x -> 0;      # function, not value 
```

我们求解边值问题，并将结果与精确解进行比较。

```{code-cell}
x, u = FNC.bvplin(p, q, r, [0, 3π / 2], 1, exp(-1), 30);
```

```{code-cell}
using Plots
plot(exact, 0, 3π / 2, layout = (2, 1), label = "exact")
scatter!(x, u, m = :o,
    subplot=1,  label="numerical",
    yaxis=("solution"),
    title="Solution of a linear BVP")
plot!(x, exact.(x) - u, subplot = 2, xaxis = L"x", yaxis = ("error"))
```
``````

(demo-linear-converge-julia)=
``````{dropdown} @demo-linear-converge
:open:
```{code-cell}
λ = 10
exact = x -> sinh(λ * x) / sinh(λ) - 1;
```

下面的函数定义了常微分方程。

```{code-cell}
p = x -> 0
q = x -> -λ^2
r = x -> λ^2;
```

我们比较 $n$ 逐渐增大时的数值解与精确解。

```{code-cell}
n = 5 * [round(Int, 10^d) for d in 0:0.25:3]
err = zeros(length(n))
for (k, n) in enumerate(n)
    x, u = FNC.bvplin(p, q, r, [0, 1], -1, 0, n)
    err[k] = norm(exact.(x) - u, Inf)
end
pretty_table((n = n[1:4:end], err = err[1:4:end]);
    column_labels = ["n", "inf-norm error"], backend=:html)
```

当 $n$ 增大 10 倍时，误差缩小为原来的 $1/100$，这表明该方法具有二阶收敛性。

```{code-cell}
plot(n, err, m = :o,
    label = "observed",
    xaxis = (:log10, L"n"),
    yaxis = (:log10, "inf-norm error"),
    title = "Convergence for a linear BVP")
plot!(n, 0.25 * n .^ (-2), l = (:dash, :gray), label = "2nd order")
```
``````

### 10.5 @section-bvp-nonlinear

(demo-nonlinear-pendulum-julia)=
``````{dropdown} @demo-nonlinear-pendulum
:open:
第一步是定义函数 $\phi$，使其等于 $\theta''$。

```{code-cell}
ϕ = (t, θ, ω) -> -0.05 * ω - sin(θ);
```

接下来，定义边界条件。

```{code-cell}
g₁(u, du) = u - 2.5
g₂(u, du) = u + 2;
```

```{index} ! Julia; collect
```

最后，还需要给出解的一个初始估计。这里取 $n=100$，并用连接两个端点值的线性函数作为初始估计。 
```{tip}
:class: dropdown
`collect` 函数会将范围对象转换为真正的向量。
```

```{code-cell}
init = collect(range(2.5, -2, length = 101));
```

我们得到一个初始斜率为负的解，也就是说，摆一开始被推向平衡位置。

```{code-cell}
using Plots
t, θ = FNC.bvp(ϕ, [0, 5], g₁, g₂, init)
plot(t, θ;
    xaxis=(L"t"),  yaxis=(L"\theta(t)"),
    title="Pendulum over [0,5]" )
```

如果保持边界值不变而延长时间区间，初始斜率就必须相应调整。

```{code-cell}
t, θ = FNC.bvp(ϕ, [0, 8], g₁, g₂, init)
plot(t, θ;
    xaxis=(L"t"),  yaxis=(L"\theta(t)"),
    title="Pendulum over [0,8]" )
```

这一次，摆一开始被推向直立位置这一不稳定平衡态，随后在重力作用下又摆落下来。
``````

(demo-nonlinear-mems-julia)=
``````{dropdown} @demo-nonlinear-mems
:open:
下面给出问题的定义。我们使用截断后的区域，以避免在 $r=0$ 处除以零。

```{code-cell}
domain = [eps(), 1]
λ = 0.5
ϕ = (r, w, dwdr) -> λ / w^2 - dwdr / r
g₁(w, dw) = dw
g₂(w, dw) = w - 1;
```

首先，我们尝试用常数函数作为初始估计。

```{code-cell}
init = ones(301)
r, w₁ = FNC.bvp(ϕ, domain, g₁, g₂, init)

plot(r, w₁;
    xaxis = (L"r"),  yaxis = (L"w(r)"), 
    title = "Solution of the MEMS problem")
```

初始估计不必满足边界条件。事实上，换用另一个常数函数作为初始猜测，我们会得到另一个有效解。

```{code-cell}
init = 0.5 * ones(301)
r, w₂ = FNC.bvp(ϕ, domain, g₁, g₂, init)
plot!(r, w₂, title = "Two solutions of the MEMS problem")
```
``````

(demo-nonlinear-allencahn-julia)=
``````{dropdown} @demo-nonlinear-allencahn
:open:

```{code-cell}
ϕ = (x, u, dudx) -> (u^3 - u) / ϵ;
g₁(u, du) = du
g₂(u, du) = u - 1;
```

当 $\epsilon$ 较大时，很容易找到一个解。

```{code-cell}
ϵ = 0.05
init = collect(range(-1, 1, length = 141))
x, u₁ = FNC.bvp(ϕ, [0, 1], g₁, g₂, init)

plot(x, u₁;
    label=L"\epsilon = 0.05",  legend=:bottomright,
    xaxis=(L"x"),  yaxis=(L"u(x)"),
    title = "Allen–Cahn solution")
```

然而，当 $\epsilon$ 较小时，要找到合适的初始估计并不容易。请注意，下面的迭代在尚未收敛到解时就停止了。

```{code-cell}
ϵ = 0.002;
x, z = FNC.bvp(ϕ, [0, 1], g₁, g₂, init);
```

如果在这里改用第一个解作为初始估计，迭代就能成功。

```{code-cell}
x, u₂ = FNC.bvp(ϕ, [0, 1], g₁, g₂, u₁)
plot!(x, u₂; label = L"\epsilon = 0.002")
```

在这种情况下，我们可以继续往下做。

```{code-cell}
ϵ = 0.0005
x, u₃ = FNC.bvp(ϕ, [0, 1], g₁, g₂, u₂)
plot!(x, u₃, label = L"\epsilon = 0.0005")
```
``````

### 10.6 @section-bvp-galerkin
(demo-galerkin-fem-julia)=
``````{dropdown} @demo-galerkin-fem
:open:

下面给出系数函数的定义。尽管 $s$ 是常数，但为了让 {numref}`Function {number} <function-fem>` 使用它，仍须将它定义为函数。

```{code-cell}
c = x -> x^2;
q = x -> 4;
f = x -> sin(π * x);
```

```{code-cell}
using Plots
x, u = FNC.fem(c, q, f, 0, 1, 50)
plot(x, u;
    xaxis=(L"x"),  yaxis = (L"u"),
    title = "Solution by finite elements", legend=:none)
```
``````
