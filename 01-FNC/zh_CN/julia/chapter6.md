---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 6 章

## 函数

(function-euler-julia)=
``````{dropdown} 初值问题的欧拉方法
:open:
```{literalinclude} FNCFunctions/src/chapter06.jl
:filename: euler.jl
:start-after: # begin euler
:end-before: # end euler
:language: julia
:linenos: true
```
::::{admonition} 关于代码
:class: dropdown
输入参数 `ivp` 是一个 `ODEProblem`，与 @demo-basics-first 中一样。它包含字段 `ivp.f`、`ivp.tspan`、`ivp.u0` 和 `ivp.p`，这些字段完整定义了问题。输出是节点向量，以及这些节点处近似解的值向量。
::::
``````

(function-ie2-julia)=
``````{dropdown} 初值问题的改进欧拉方法
:open:
```{literalinclude} FNCFunctions/src/chapter06.jl
:filename: ie2.jl
:start-after: # begin ie2
:end-before: # end ie2
:language: julia
:linenos: true
```
``````

(function-rk4-julia)=
``````{dropdown} 初值问题的四阶 Runge–Kutta 方法
:open:
```{literalinclude} FNCFunctions/src/chapter06.jl
:filename: rk4.jl
:start-after: # begin rk4
:end-before: # end rk4
:language: julia
:linenos: true
```
``````

(function-rk23-julia)=
``````{dropdown} 基于嵌入式 RK 公式的自适应初值问题求解器
:open:
```{literalinclude} FNCFunctions/src/chapter06.jl
:filename: rk23.jl
:start-after: # begin rk23
:end-before: # end rk23
:language: julia
:linenos: true
```
::::{admonition} 关于代码
:class: dropdown
第 19 行的检查 `t[i]+h == t[i]` 用于检测 $h$ 是否已经小到无法改变 $t_i$ 的浮点数值。这可能表明底层精确解在 $t=t_i$ 附近有奇点；但无论如何，求解器都必须使用 `break` 语句退出循环并停止运行。

第 30 行中，我们结合绝对容差和相对容差来判断解值是否可接受，与 {eq}`absreltolerance` 中一样。第 41--43 行中，我们稍微低估步长因子 $q$，并防止步长大幅增加，因为拒绝一个步长的代价很高；随后，我们确保最后一步不会越过定义域的终点。

最后，第 37 行利用了 BS23 公式的一个微妙性质，称为*首末相同*（FSAL）。
虽然 {eq}`bs23` 需要四个阶段来计算二阶和三阶估计值，但从 $t_i$ 步进到 $t_{i+1}$ 时计算出的最后一个阶段，与从 $t_{i+1}$ 步进到 $t_{i+2}$ 时所需的第一个阶段完全相同。将 `s₄` 改作下一轮的 `s₁`，就能省去一次阶段计算，因此每个成功步长只需计算三次 $f$。
::::

``````

(function-ab4-julia)=
``````{dropdown} 初值问题的四阶阿达姆斯–巴什福思公式
:open:
```{literalinclude} FNCFunctions/src/chapter06.jl
:filename: ab4.jl
:start-after: # begin ab4
:end-before: # end ab4
:language: julia
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
第 15 行将 `σ` 设为生成多项式 $\sigma(z)$ 的系数，即 AB4 的系数。第 19—21 行在时间区间 $a \le t \le a+3 h$ 上设置初值问题，调用 `rk4`，以步长 $h$ 求解，并用结果填入解的前四个值。然后，第 24 行计算向量 $[f_2,f_1,f_0]$。

第 28 行根据最近的解值和时间计算 $f_i$。它被放入 `f` 的第一个位置，后面接上此前最近的三个值。这四个值正是 {eq}`ab4` 中出现的值。每个 $f_i$ 值从 `f` 的开头开始，在三次迭代中依次经过向量的各个位置，之后便被丢弃。
::::
``````

(function-am2-julia)=
``````{dropdown} 初值问题的二阶阿达姆斯–莫尔顿（梯形）公式
:open:
```{literalinclude} FNCFunctions/src/chapter06.jl
:filename: am2.jl
:start-after: # begin am2
:end-before: # end am2
:language: julia
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
第 22—23 行定义函数 $\mathbf{g}$，并调用 `levenberg` 求出新的解值，初值取欧拉法的半步结果。稳健的代码必须处理 `levenberg` 未能收敛的情况；为简洁起见，这里忽略了这一问题。
::::
``````

## 示例

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```

### 6.1 @section-ivp-basics
(demo-basics-first-julia)=
``````{dropdown} @demo-basics-first
:open:
`OrdinaryDiffEq` 软件包提供了求解初值问题的算法。下面用它来定义并求解初值问题 

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

要为 $u(t)$ 建立初值问题，必须提供一个计算 $u'$ 的函数、$u$ 的初值，以及 $t$ 区间的两个端点。应将 $t$ 区间定义为 `(a, b)`，其中至少一个值是浮点数。

```{tip}
许多实际问题都带有一些参数：这些参数在同一个问题实例中固定不变，但在不同实例之间可以变化。因此，初值问题的语法包含一个输入参数 `p`，它在整个求解过程中保持不变。这里我们不打算使用这个参数，但定义中必须包含它，求解器才能正常工作。
```

```{index} ! Julia; ODEProblem, ! Julia; solve
```

```{code-cell}
f(u, p, t) = sin((t + u)^2)     # defines du/dt, must include p argument
u₀ = -1.0                       # initial value
tspan = (0.0, 4.0)              # t interval
```

利用上述数据，我们定义一个初值问题对象，然后求解它。

```{code-cell}
using OrdinaryDiffEq
ivp = ODEProblem(f, u₀, tspan)
sol = solve(ivp);
```

可以用 `plot` 显示得到的解对象。

```{code-cell}
using Plots, LaTeXStrings
plot(sol;
    label="solution", legend=:bottom,
    xlabel=L"t",  ylabel=L"u(t)", title=L"u'=\sin((t+u)^2)")
```

解对象也像普通的可调用函数一样，可以在不同的 $t$ 值处求值。

```{code-cell}
@show sol(1.0);
```

在内部，解对象保存了一些信息，用于生成解的值和图像：

```{code-cell}
[sol.t sol.u]
```

求解器首先在自动选取的一些时刻（上表第一列）计算解的近似值（上表第二列）。要计算其他时刻处的解，对象会对这些近似值进行插值。本章将介绍如何计算离散的 $t$ 值和 $u$ 值。现在先注意一下如何从解对象中提取它们。

```{code-cell}
scatter!(sol.t, sol.u, label="discrete values")
```
``````

(demo-basics-sing-julia)=
``````{dropdown} @demo-basics-sing
:open:

方程 $u'=(u+t)^2$ 给我们带来了一些麻烦。

```{code-cell}
f(u, p, t) = (t + u)^2
ivp = ODEProblem(f, 1.0, (0.0, 1.0))
sol = solve(ivp);
```

收到的警告信息可能意味着问题的建模有误。但如果一切都处理正确，它就表明解可能无法延续到所示时刻之后。非线性常微分方程中确实可能出现这种情况。

```{code-cell}
plot(sol, label="";
    xlabel=L"t",  yaxis=(:log10, L"u(t)"), title="Finite-time blowup")
```
``````

(demo-basics-cond-julia)=
``````{dropdown} @demo-basics-cond
:open:
考虑常微分方程 $u'=u$ 和 $u'=-u$。在这两种情形下，我们都有 $\partial f/\partial u = \pm 1$，因此由 @theorem-depIC 给出的条件数界在两个问题中都是 $e^{b-a}$。然而，这两个问题的表现大不相同。在指数增长的情形 $u'=u$ 中，这个界就是实际的条件数。

```{code-cell}
:tags: [remove-input]
t = range(0, 3, length=800)
u = @. exp(t) * 1
lower, upper = @. exp(t) * 0.7, @. exp(t) * 1.3
plot(t, u;
    l=:black, ribbon=(lower, upper),
    leg=:none,  xlabel=L"t",  ylabel=L"u(t)",
    title="Exponential divergence of solutions")
```

但对于 $u'=-u$，解实际上会随时间逐渐靠近。

```{code-cell}
:tags: [remove-input]
u = @. exp(-t) * 1
lower, upper = @. exp(-t) * 0.7, @. exp(-t) * 1.3
plot(t, u;
    l=:black,  ribbon=(lower, upper),
    leg=:none,  xlabel=L"t",  ylabel=L"u(t)",
    title="Exponential convergence of solutions")
```

此时实际条件数为 1，因为解之间的初始差值是整个时间区间内最大的。因此，指数增长的上界 $e^{b-a}$ 严重高估了实际条件数。
``````

### 6.2 @section-ivp-euler

(demo-euler-converge-julia)=
``````{dropdown} @demo-euler-converge
:open:
我们考虑初值问题

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

```{code-cell}
using OrdinaryDiffEq
f(u, p, t) = sin((t + u)^2)
tspan = (0.0, 4.0)
u0 = -1.0
ivp = ODEProblem(f, u0, tspan)
```

下面是对 {numref}`函数 {number} <function-euler>` 的调用。

```{code-cell}
using Plots, LaTeXStrings
t, u = FNC.euler(ivp, 20)
plot(t, u;
    m=2,  label="n=20", 
    xlabel=L"t",  ylabel=L"u(t)", title="Solution by Euler's method")
```

我们可以定义另一个插值函数，让上面的图看起来更平滑一些。不过，推导欧拉方法时假设使用分段线性插值函数，这也限定了该方法的精度。另一种做法是增加步数，让插值函数看起来更平滑。

```{code-cell}
t, u = FNC.euler(ivp, 50)
plot!(t, u, m=2, label="n=50")
```

增大 $n$ 后，解发生了明显变化。我们知道，当 $h\to 0$ 时，插值函数和有限差分会变得更精确，因此也应预期欧拉方法会有同样的表现。我们没有精确解可供比较，所以将使用 `DifferentialEquations` 求解器构造一个精确的参考解。

```{code-cell}
u_exact = solve(ivp, reltol=1e-14, abstol=1e-14)
plot!(u_exact, l=(2, :black), label="reference")
```

现在可以进行收敛性研究了。

```{code-cell}
using LinearAlgebra, PrettyTables
n = [round(Int, 5 * 10^k) for k in 0:0.5:3]
err = []
for n in n
    t, u = FNC.euler(ivp, n)
    push!(err, norm(u_exact.(t) - u, Inf))
end
pretty_table((n=n, err=err); 
    column_labels=["n", "inf-norm error"], backend=:html)
```

每当 $n$ 增大 10 倍，误差大约就缩小到原来的十分之一。双对数图也证实了该方法具有一阶收敛性。请注意，由于 $h=(b-a)/n$，因此 $O(h)=O(n^{-1})$。

```{code-cell}
plot(n, err;
    m=:o, label="results",
    xaxis=(:log10, L"n"),  yaxis=(:log10, "inf-norm global error"),
    title="Convergence of Euler's method")

# Add line for perfect 1st order.
plot!(n, 0.5 * err[end] * (n / n[end]) .^ (-1), l=:dash, label=L"O(n^{-1})")
```
``````

### 6.3 @section-ivp-systems

(demo-systems-predator-julia)=
``````{dropdown} @demo-systems-predator
:open:
我们用一个函数来表示捕食者—猎物方程。

```{code-cell}
function predprey(u, p, t)
    α, β = p      # rename parameters for convenience
    y, z = u      # rename solution components
    s = (y * z) / (1 + β * y)     # appears in both equations
    return [y * (1 - α * y) - s, -z + s]
end;
```

和前面一样，常微分方程函数必须接受 `u`、`p` 和 `t` 三个输入，尽管这里方程并不显含 `t`。第二个输入用于传入在一次问题求解过程中保持不变的参数。

要指定初值问题，还必须给出初始条件（这里是一个 2 维向量）以及自变量的取值区间。

```{code-cell}
using OrdinaryDiffEq
u₀ = [1, 0.01]
tspan = (0.0, 60.0)
α, β = 0.1, 0.25
ivp = ODEProblem(predprey, u₀, tspan, [α, β])
```

你可以对这个初值问题系统使用任意 `DifferentialEquations` 求解器。

```{code-cell}
using Plots, LaTeXStrings
sol = solve(ivp);
plot(sol, label=["prey" "predator"],
    title="Predator-prey solution")
```

我们可以找到用于计算插值解的离散值。`sol.u` 是一个向量的向量。

```{code-cell}
t, u = sol.t, sol.u    # extract times and solution values
@show size(u);
@show t[20];
@show u[20];
```

我们也可以使用 {numref}`函数 {number} <function-euler>` 求解。

```{code-cell}
t, u = FNC.euler(ivp, 1200);
```

解 `u` 是一个向量，其中每个元素都是一个 [猎物,捕食者] 二维向量，对应 `t` 中的一个离散时刻。处理这种向量的向量输出可能有些棘手。这里，我们将它转换为一个 $n\times 2$ 矩阵。每一列对应一个分量，每一行对应一个 $t$ 值。

```{code-cell}
u = [u[j] for u in u, j in 1:2]
plot!(t[1:3:end], u[1:3:end, :];
    l=(1, :black),  m=2,
    label=["Euler prey" "Euler predator"])
```

注意到，上面的欧拉解精度迅速下降。

只有两个分量时，通常会在_相平面_上绘制解，也就是以 $u_1$ 和 $u_2$ 为坐标轴，并将时间作为曲线的参数。

```{tip}
:class: dropdown
你可以在 `solve` 生成的解的绘图中使用 `idxs`，指定解中哪些分量显示在各坐标轴上。
```

```{code-cell}
plot(sol, idxs=(1, 2),
    title="Predator-prey solution in the phase plane",
    xlabel=L"y(t)",  ylabel=L"z(t)")
```

随着时间推移，相平面上的点会向内螺旋，逐渐趋近一条称为*极限环*的闭合曲线，它表示一个周期解：


```{index} Julia; @animate
```

```{code-cell}
:tags: [hide-input, remove-output]
prey, predator = [], []
anim = @animate for t in range(0, 60, 801)
    y, z = sol(t)
    plot(prey, predator;
        title="Predator-prey solution in the phase plane",
        xlabel=L"y(t)",  ylabel=L"z(t)", legend=false)
    push!(prey, y)
    push!(predator, z)
    scatter!([y], [z], m=(5, :red))
    xlims!(0, 9)
    ylims!(0, 6)
end
mp4(anim, "figures/predator-prey.mp4")
```

![捕食者—猎物解](figures/predator-prey.mp4)
``````

(demo-systems-coupledpendula-julia)=
``````{dropdown} @demo-systems-coupledpendula
:open:
我们来实现 @example-systems-coupledpendula 中的耦合摆。我们将把两个摆分别拉向相反方向，然后同时从静止状态释放。

```{tip}
:class: dropdown
`similar` 函数会创建一个与给定值大小和类型相同的数组，但不会初始化数组内容。
```

```{code-cell}
function couple(u, p, t)
    γ, L, k = p
    g = 9.8
    udot = similar(u)
    udot[1:2] .= u[3:4]
    udot[3] = -γ * u[3] - (g / L) * sin(u[1]) + k * (u[2] - u[1])
    udot[4] = -γ * u[4] - (g / L) * sin(u[2]) + k * (u[1] - u[2])
    return udot
end

u₀ = [1.25, -0.3, 0, 0]
tspan = (0.0, 50.0);
```

首先，当两个摆彼此不耦合时，也就是 $k=0$ 时，我们来考察系统的行为。

```{tip}
:class: dropdown
这里使用 `idxs` 将两个分量绘制为时间的函数。
```

```{code-cell}
γ, L, k = 0, 0.5, 0
ivp = ODEProblem(couple, u₀, tspan, [γ, L, k])
sol = solve(ivp)
plot(sol, idxs=[1, 2]; label=[L"\theta_1" L"\theta_2"],
    xlims=[20, 50], title="Uncoupled pendulums")
```

可以看到，两个摆各自独立摆动：

```{code-cell}
:tags: [hide-input, remove-output]
anim = @animate for t in range(0, 24, 251)
    θ₁, θ₂, _ = sol(t)
    plot([0, sin(θ₁)], [0, -cos(θ₁)], l=4;
        layout=(1, 2), aspect_ratio=1, grid=false,
        xaxis=((-1.1, 1.1), false), yaxis=((-1.1, 0.1), false), legend=false)
    plot!([0, sin(θ₂)], [0, -cos(θ₂)], l=4;
        subplot=2, aspect_ratio=1, grid=false,
        xaxis=((-1.1, 1.1), false), yaxis=((-1.1, 0.1), false), legend=false)
    scatter!([sin(θ₁)], [-cos(θ₁)], m=(5, :black), msw=0, subplot=1)
    scatter!([sin(θ₂)], [-cos(θ₂)], m=(5, :black), msw=0, subplot=2)
    annotate!(-0.95, 0.25, Plots.text(@sprintf("t = %.1f", t), :left, 11); subplot=1)
end
mp4(anim, "figures/pendulums-weak.mp4")
```

![未耦合的摆](figures/pendulums-weak.mp4)

由于模型是非线性的，而且初始角度不小，两个摆的振荡周期略有不同，因此它们的相位会时而同步、时而错开。

启用耦合后，系统会呈现不同的运动状态。

```{code-cell}
k = 1    # activate coupling
ivp = ODEProblem(couple, u₀, tspan, [γ, L, k])
sol = solve(ivp)
plot(sol, idxs=[1, 2]; label=[L"\theta_1" L"\theta_2"],
    xlims=[20, 50], title="Coupled pendulums")
```

耦合会让两个摆来回交换能量：

```{code-cell}
:tags: [hide-input, remove-output]
anim = @animate for t in range(0, 50, 601)
    θ₁, θ₂, _ = sol(t)
    plot([0, sin(θ₁)], [0, -cos(θ₁)], l=4;
        layout=(1, 2), aspect_ratio=1, grid=false,
        xaxis=((-1.1, 1.1), false), yaxis=((-1.1, 0.1), false), legend=false)
    plot!([0, sin(θ₂)], [0, -cos(θ₂)], l=4;
        subplot=2, aspect_ratio=1, grid=false,
        xaxis=((-1.1, 1.1), false), yaxis=((-1.1, 0.1), false), legend=false)
    scatter!([sin(θ₁)], [-cos(θ₁)], m=(5, :black), msw=0, subplot=1)
    scatter!([sin(θ₂)], [-cos(θ₂)], m=(5, :black), msw=0, subplot=2)
    annotate!(-0.95, 0.25, Plots.text(@sprintf("t = %.1f", t), :left, 11); subplot=1)
end
mp4(anim, "figures/pendulums-strong.mp4")
```

![耦合的摆](figures/pendulums-strong.mp4)
``````

### 6.4 @section-ivp-rk

(demo-rk-converge-julia)=
``````{dropdown} @demo-rk-converge
:open:
我们求解初值问题

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

```{code-cell}
using OrdinaryDiffEq
f(u, p, t) = sin((t + u)^2)
tspan = (0.0, 4.0)
u₀ = -1.0
ivp = ODEProblem(f, u₀, tspan)
```

我们使用 `DifferentialEquations` 求解器，构造精确解的高精度近似。

```{code-cell}
u_ref = solve(ivp, reltol=1e-14, abstol=1e-14);
```

现在，我们对两种 Runge–Kutta 实现进行收敛性研究。

```{code-cell}
using LinearAlgebra, PrettyTables
n = [round(Int, 2 * 10^k) for k in 0:0.5:3]
err = zeros(length(n), 2)
for (k, n) in enumerate(n)
    t, u = FNC.ie2(ivp, n)
    err[k, 1] = norm(u_ref.(t) - u, Inf)
    t, u = FNC.rk4(ivp, n)
    err[k, 2] = norm(u_ref.(t) - u, Inf)
end
pretty_table((n=n, err2=err[:, 1], err4=err[:, 2]); 
    column_labels=["n", "IE2 error", "RK4 error"], backend=:html)
```

我们假设每个时间步的计算工作量与阶段数成正比。为了公平比较，我们以 $f$ 的求值次数为横轴。

```{code-cell}
using Plots, LaTeXStrings
plot([2n 4n], err;
    m=3, label=["IE2" "RK4"], legend=:bottomleft,
    xaxis=(:log10, "f-evaluations"),  yaxis=(:log10, "inf-norm error"),
    title="Convergence of RK methods")

plot!(2n, 0.1 * err[end,1] * (n / n[end]) .^ (-2), l=:dash, label=L"O(n^{-2})")
plot!(4n, 0.1 * err[end,2] * (n / n[end]) .^ (-4), l=:dash, label=L"O(n^{-4})")
```

在这个问题中，在很宽的精度范围内，四阶变体的效率都更高。
``````

### 6.5 @section-ivp-adaptive

(demo-adapt-basic-julia)=
``````{dropdown} @demo-adapt-basic
:open:
我们用自适应 Runge–Kutta 方法求解 $u'=e^{t-u\sin u}$。

```{code-cell}
using OrdinaryDiffEq, Plots, LaTeXStrings
f(u, p, t) = exp(t - u * sin(u))
ivp = ODEProblem(f, 0, (0.0, 5.0))
t, u = FNC.rk23(ivp, 1e-5)
plot(t, u, m=2,
    xlabel=L"t",  ylabel=L"u(t)", title="Adaptive IVP solution")
```

解在 $t=2.4$ 附近发生了非常突然的变化。因此，时间步长的变化范围达到三个数量级。

```{code-cell}
Δt = diff(t)
plot(t[1:end-1], Δt;
    xaxis=(L"t", (0, 5)), yaxis=(:log10, "step size"), title="Adaptive step sizes")
```

如果要用均匀步长达到这样的精度，所需步数为

```{code-cell}
println("minimum step size = $(minimum(Δt))")
```

另一方面，实际采用的平均步长为

```{code-cell}
println("average step size = $(sum(Δt)/(length(t)-1))")
```

我们少走了将近 1000 倍的步数！即使把每步额外增加的阶段数以及偶尔被拒绝的步也考虑进去，节省仍然显而易见。

``````

(demo-adapt-sing-julia)=
``````{dropdown} @demo-adapt-sing
:open:
在 @demo-basics-sing 中，我们见过一个初值问题的解似乎会在有限时间内爆发。解在接近爆发时增长得非常快，因此必须使用自适应步长，才能让计算结果接近爆发时刻。

```{code-cell}
f(u, p, t) = (t + u)^2
ivp = ODEProblem(f, 1, (0.0, 1.0))
t, u = FNC.rk23(ivp, 1e-5);
```

事实上，自适应步长算法失效的时刻，可以相当准确地提示奇点何时出现。

```{code-cell}
plot(t, u;
    legend=:none,
    xlabel=L"t",  yaxis=(:log10, L"u(t)"), 
    title="Finite-time blowup")

tf = t[end]
vline!([tf], l=:dash)
annotate!(tf, 1e5, latexstring(@sprintf("t = %.6f ", tf)), :right)
```
``````

### 6.7 @section-ivp-multistep

(demo-implicit-ab4-julia)=
``````{dropdown} @demo-implicit-ab4
:open:
我们用初值问题 $u'=\sin[(u+t)^2]$（$0\le t \le 4$，$u(0)=-1$）来研究 AB4 的收敛性。和往常一样，我们调用 `solve` 来得到一个精确的参考解。

```{code-cell}
using OrdinaryDiffEq
ivp = ODEProblem((u, p, t) -> sin((t + u)^2), -1.0, (0.0, 4.0))
u_ref = solve(ivp, reltol=1e-14, abstol=1e-14);
```

现在，我们对 AB4 代码进行收敛性研究。

```{code-cell}
using LinearAlgebra, PrettyTables
n = @. [round(Int, 4 * 10^k) for k in 0:0.5:3]
err = []
for n in n
    t, u = FNC.ab4(ivp, n)
    push!(err, norm(u_ref.(t) - u, Inf))
end
pretty_table((n=n, err=err); 
    column_labels=["n", "inf-norm error"], backend=:html)
```

该方法的收敛阶应为 $O(h^4)$，因此误差适合用双对数坐标表示。

```{code-cell}
using Plots, LaTeXStrings
plot(n, err, m=3, 
    label="AB4",  legend=:bottomleft,
    xaxis=(:log10, L"n"),  yaxis=(:log10, "inf-norm error"),
    title="Convergence of AB4")

plot!(n, 0.1 * err[end] * (n / n[end]) .^ (-4), l=:dash, label=L"O(n^{-4})")
```
``````

(demo-implicit-stiff-julia)=
``````{dropdown} @demo-implicit-stiff
:open:
下面这个简单的常微分方程会带来一个意外。

```{code-cell}
ivp = ODEProblem((u, p, t) -> u^2 - u^3, 0.005, (0, 400.0))
```

我们先用隐式 AM2 方法求解这个问题，取 $n=200$ 步。

```{code-cell}
tI, uI = FNC.am2(ivp, 200)

plot(tI, uI;
    label="AM2", legend=:bottomright,
    xlabel=L"t",  ylabel=L"u(t)")
```

现在，我们改用显式 AB4 方法重复这一过程。

```{code-cell}
tE, uE = FNC.ab4(ivp, 200)
scatter!(tE, uE, m=3, label="AB4", ylim=[-4, 2])
```

解一旦开始快速增长，AB4 的结果就会灾难性地出错。

```{code-cell}
uE[105:111]
```

我们希望当 $h\to 0$ 时 AB4 会收敛，所以试着增加步数。

```{code-cell}
plt = scatter(tI, uI;
    m=3,  label="AM2, n=200",  legend=:bottomright,
    xlabel=L"t",  ylabel=L"u(t)")

for n in [1000, 1600]
    tE, uE = FNC.ab4(ivp, n)
    plot!(tE, uE, label="AM4, n=$n")
end
plt
```

因此，按理说比 AM2 _更_准确的 AB4，实际上需要大约 8 倍的步数，才能得到一个看起来合理的答案！
``````

### 6.8 @section-ivp-implicit

(demo-zs-LIAF-julia)=
``````{dropdown} @demo-zs-LIAF
:open:
在临时实现中，我们将精确解用作该方法的第二个初始值。

```{code-cell}
du_dt(u, t) = u
û = exp    # exact solution
a, b = 0.0, 1.0

function LIAF(n)
    h = (b - a) / n
    t = [a + i * h for i in 0:n]
    u = [1; û(h); zeros(n - 1)]
    f_val = [du_dt(u[1], t[1]); zeros(n)]
    for i in 2:n
        f_val[i] = du_dt(u[i], t[i])
        u[i+1] = -4 * u[i] + 5 * u[i-1] + h * (4 * f_val[i] + 2 * f_val[i-1])
    end
    return t, u
end;
```

我们将计算若干个 $n$ 值对应的 $t=1$ 时刻误差。

```{code-cell}
using PrettyTables
n = [5, 10, 20, 40, 60]
err, t, u = [], [], []
for n in n
    t, u = LIAF(n)    
    push!(err, abs(û(b) - u[end]))
end
pretty_table((n=n, h=(b - a) ./ n, err=err); 
    column_labels=["n", "h", "error at t=1"], backend=:html)
```

一开始误差看起来很有希望，但随后情况急转直下。最后一次数值计算的结果图揭示了问题所在。

```{code-cell}
using Plots, LaTeXStrings
plot(t, abs.(u); m=3,  label="", xlabel=L"t",  yaxis=(:log10, L"|u(t)|"), title="A solution?")
```

显然，解随时间呈指数增长。
``````