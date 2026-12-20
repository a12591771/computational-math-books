---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 4 章

## 函数

(function-newton-julia)=
``````{dropdown} 牛顿法
:open:
```{literalinclude} FNCFunctions/src/chapter04.jl
:filename: newton.jl
:start-after: # begin newton
:end-before: # end newton
:language: julia
:linenos: true
```
```{admonition} 代码说明
:class: dropdown
{numref}`函数 {number} <function-newton>` 接受*关键字参数*。在函数声明中，这些参数写在分号之后；调用函数时，可以在参数列表中按 `keyword=value` 的形式提供它们。这里也通过函数声明中的赋值为这些参数指定了默认值。当可选参数有多个时，这种写法很实用，因为参数的顺序无关紧要。

这里的第 25 行出现了 `break` 语句，它会立即退出包含该语句的最内层循环。人们常用它作为安全阀，在迭代可能无法自行终止时及时跳出。
```
``````

(function-secant-julia)=
``````{dropdown} 割线法
:open:
```{literalinclude} FNCFunctions/src/chapter04.jl
:filename: secant.jl
:start-after: # begin secant
:end-before: # end secant
:language: julia
:linenos: true
```
```{admonition} 代码说明
:class: dropdown
为了观察该方法的收敛过程，{numref}`函数 {number} <function-secant>` 会保存并返回完整的根估计序列。不过，迭代公式只需要最近的两个估计值。代码中用 `y₁` 和 `y₂` 表示最近两次得到的 $f$ 值，体现了这一点。
```
``````

(function-newtonsys-julia)=
``````{dropdown} 求解方程组的牛顿法
:open:
```{literalinclude} FNCFunctions/src/chapter04.jl
:filename: newtonsys.jl
:start-after: # begin newtonsys
:end-before: # end newtonsys
:language: julia
:linenos: true
```
````{admonition} 代码说明
:class: dropdown
{numref}`函数 {number} <function-newtonsys>` 的输出是一个向量的向量，记录了根估计值的完整历史。由于这些值应采用浮点数表示，迭代开始前会先用 `float` 转换初始值。
````
``````

(function-fdjac-julia)=
``````{dropdown} 用有限差分计算雅可比矩阵
:open:
```{literalinclude} FNCFunctions/src/chapter04.jl
:filename: fdjac.jl
:start-after: # begin fdjac
:end-before: # end fdjac
:language: julia
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
{numref}`函数 {number} <function-fdjac>` 的编写考虑了这样的情形：$\mathbf{f}$ 将 $n$ 个变量映射为 $m$ 个值，且 $m\neq n$。这是为后面的 {numref}`section-nonlineqn-nlsq` 做准备。

注意，第三个参数 `y₀` 有一个默认值，而且这个默认值引用了参数列表中较早的参数。这样设置是因为，在某些情况下，调用 `fdjac` 的程序可能已经计算出 `y₀`，可以不增加计算开销地将其传入；而在另一些情况下，则必须重新计算。这里的设置兼顾了这两种情况。
::::
``````

(function-levenberg-julia)=
``````{dropdown} Levenberg 方法
:open:
```{literalinclude} FNCFunctions/src/chapter04.jl
:filename: levenberg.jl
:start-after: # begin levenberg
:end-before: # end levenberg
:language: julia
:linenos: true
```
``````

## 例子

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```
### 4.1 @section-nonlineqn-rootproblem
(demo-rootproblem-bessel-julia)=
``````{dropdown} @demo-rootproblem-bessel
:open:

```{code-cell}
using Plots, SpecialFunctions
J₃(x) = besselj(3, x)
plot(J₃, 0, 20;
    title="Bessel function",
    xaxis=(L"x"),  yaxis=(L"J_3(x)"),  grid=:xy)
```
从图中可以看出，根大约位于 6、10、13、16 和 19 附近。我们使用 `NLsolve` 包中的 `nlsolve` 来精确求出这些根。它使用向量变量，因此代码也要相应地编写。
```{tip}
:class: dropdown
输入 `\omega` 后按 <kbd>Tab</kbd>，即可得到字符 `ω`。
下面的参数 `ftol=1e-14` 称为**关键字参数**。这里它设定了 $|f(x)|$ 最大值的目标。
```

```{code-cell}
using NLsolve
ω = []
for guess = [6., 10. ,13., 16., 19.]
    s = nlsolve(x -> J₃(x[1]), [guess], ftol=1e-14)
    append!(ω, s.zero)
end
```

```{code-cell}
y = J₃.(ω)
pretty_table( [ω y];
    column_labels=["root estimate", "function value"], backend=:html) 
```

```{code-cell}
scatter!(ω, y, title="Bessel function with roots")
```

如果我们要找的是满足 $J_3(x)=0.2$ 的值，就必须求函数 $J_3(x)-0.2$ 的根。

```{code-cell}
r = []
for guess = [3., 6., 10., 13.]
    f(x) = J₃(x[1]) - 0.2
    s = nlsolve(f, [guess], ftol=1e-14)
    append!(r, s.zero)
end
scatter!(r, J₃.(r), title="Roots and other Bessel values")
```
``````

(demo-roots-cond-julia)=
``````{dropdown} @demo-roots-cond
:open:
先考虑函数

```{code-cell}
f(x) = (x - 1) * (x - 2);
```

:::{index} ! Julia; 展开传参
:::


在根 $r=1$ 处，$f'(r)=-1$。如果 $f$ 的函数值在每一点都受到少量噪声扰动，我们可以想象去求那条用粗带表示的函数的根，从而得到一段可能的根的范围。
```{tip}
:class: dropdown
语法 `interval...` 称为**展开传参**，意思是将 `interval` 中的各个元素依次插入。
```


```{code-cell}
interval = [0.8, 1.2]

plot(f, interval..., ribbon=0.03, aspect_ratio=1,
    xlabel=L"x", yaxis=(L"f(x)", [-0.2, 0.2]))

scatter!([1], [0], title="Well-conditioned root")
```

扰动后可能出现的根都位于粗带与 $x$ 轴相交的区间内。这个区域的宽度大约与粗带的竖直厚度相同。

相比之下，考虑函数

```{code-cell}
f(x) = (x - 1) * (x - 1.01);
```

现在，$f'(1)=-0.01$，因此 $f$ 的图像在 $x=1$ 附近会平缓得多。看看这对加粗绘图有什么影响：

```{code-cell}
plot(f, interval..., ribbon=0.03, aspect_ratio=1,
    xlabel=L"x", yaxis=(L"f(x)", [-0.2, 0.2]))

scatter!([1], [0], title="Poorly-conditioned root")
```

图中竖直方向的偏移与之前完全相同，但根在_水平方向_上可能移动的范围宽得多。事实上，如果我们把函数整体向上扰动图示的幅度，根就会消失！

``````

### 4.2 @section-nonlineqn-fixed-point

(demo-fp-spiral-julia)=
``````{dropdown} @demo-fp-spiral
:open:
让我们把二次多项式 $f(x)$ 的求根问题转化为不动点问题。

```{code-cell}
using Polynomials
p = Polynomial([3.5, -4, 1])
r = roots(p)
rmin, rmax = extrema(r)
@show rmin, rmax;
```

我们定义 $g(x)=x-f(x)$。 

```{code-cell}
g(x) = x - p(x)
```

$y=g(x)$ 与直线 $y=x$ 的交点是不动点，因此也是 $f$ 的根。（在所选绘图范围内只显示了一个交点。）

```{code-cell}
using Plots
plt = plot([g x->x], 2, 3;
    l=2, label=[L"y=g(x)" L"y=x"],
    xlabel=L"x",  ylabel=L"y", 
    aspect_ratio=1,
    title="Finding a fixed point",  legend=:bottomright)
```

如果计算 $g(2.1)$，得到的值约为 2.6，所以 2.1 不是不动点。

```{code-cell}
x = 2.1;
y = g(x)
```

不过，与 2.1 相比，$y=g(x)$ 的值离约为 2.7 的不动点近得多。那么，假设我们把 $y$ 作为新的 $x$ 值。这样改变 $x$ 坐标，相当于沿水平线移动到 $y=x$ 的图像上。

```{code-cell}
plot!([x, y], [y, y], arrow=true, color=3)
```

现在可以计算新的 $y$ 值了。这里保持 $x$ 不变，因此我们沿竖直线移动到 $g$ 的图像上。

```{code-cell}
x = y;  y = g(x)
plot!([x, x], [x, y], arrow=true, color=4)
```

可以看出，这些步骤可以按需要重复任意多次。让我们试着重复几次，看看结果如何。

```{code-cell}
for k = 1:5
    plot!([x, y], [y, y], color=3);  
    x = y       # y becomes the new x
    y = g(x)    # g(x) becomes the new y
    plot!([x, x], [x, y], color=4)  
end
plt
```

这个过程优美地螺旋收敛到我们要找的不动点。最后一次估计已经有近 4 位有效数字。

```{code-cell} 
abs(y - rmax) / rmax
```

现在，让我们用同样的方法求另一个不动点 $\approx 1.29$。我们以 1.3 作为初始近似值。

```{code-cell}
plt = plot([g x->x], 1, 2, l=2, label=[L"y=g(x)" L"y=x"], aspect_ratio=1, 
    xlabel=L"x", ylabel=L"y", title="Divergence", legend=:bottomright)

x = 1.3; y = g(x);
arrow = false
for k = 1:5
    plot!([x, y], [y, y], arrow=arrow, color=3)  
    x = y       # y --> new x
    y = g(x)    # g(x) --> new y
    plot!([x, x], [x, y], arrow=arrow, color=4)
    if k > 2; arrow = true; end
end
plt
```

这一次，迭代却把我们推得_远离_正确答案。
``````

(demo-fp-converge-julia)=
``````{dropdown} @demo-fp-converge
:open:
我们回到 @demo-fp-spiral，进一步考察观察到的收敛现象。回想一下，前面我们计算出在收敛的不动点处，$g'(p)\approx-0.42$。

```{code-cell}
p = Polynomial([3.5, -4, 1])
r = roots(p)
rmin, rmax = extrema(r)
@show rmin, rmax;
```

下面给出不动点迭代。这一次，我们记录整个近似序列。

:::{index} Julia; push!
:::

```{code-cell}
g(x) = x - p(x)
x = [2.1]
for k = 1:12
    push!(x, g(x[k]))
end
x
```

构造并绘制误差序列很有启发性。

```{code-cell}
err = @. abs(x - rmax)
plot(0:12, err;
    m=:o,
    xaxis=("iteration number"),  yaxis=("error", :log10),
    title="Convergence of fixed-point iteration")
```

很明显，迭代很快就进入线性收敛阶段。我们可以用直线最小二乘拟合来估计收敛速率。注意，计算时应排除较小的 $k$ 对应的数据，因为它们并不体现线性趋势。

```{code-cell}
y = log.(err[5:12])
p = Polynomials.fit(5:12, y, 1)
```

对斜率取指数，就能得到收敛常数 $\sigma$。

```{code-cell}
σ = exp(p.coeffs[2])
```

因此，每迭代一次，误差应缩小为原来的 $\sigma$ 倍。我们可以根据观测数据轻松检验这一点。

```{code-cell}
[err[i+1] / err[i] for i in 8:11]
```

几种求 $\sigma$ 的方法给出的结果相当一致。
``````

### 4.3 @section-nonlineqn-newton

(demo-newton-line-julia)=
``````{dropdown} @demo-newton-line
:open:

假设我们要寻找函数的一个根：

```{code-cell}
f(x) = x * exp(x) - 2
using Plots
plot(f, 0, 1.5; 
    label="function",  legend=:topleft,
    grid=:y,  ylim=[-2, 4],  xlabel=L"x",  ylabel=L"y")
```

从图像上可以看出，根在 $x=1$ 附近。因此，我们取 $x_1$ 作为初始猜测。

```{code-cell}
x₁ = 1
y₁ = f(x₁)
scatter!([x₁], [y₁], label="initial point")
```

接下来，我们利用导数求出点 $\bigl(x_1,f(x_1)\bigr)$ 处的切线。

```{code-cell}
df_dx(x) = exp(x) * (x + 1)
m₁ = df_dx(x₁)
tangent = x -> y₁ + m₁ * (x - x₁)

plot!(tangent, 0, 1.5, l=:dash, label="tangent line",
    title="Tangent line approximation")
```

我们不直接求 $f$ 的根，而是求其切线近似的根，这很简单。记这个根为 $x_2$，也就是根的下一个近似值。

```{code-cell}
@show x₂ = x₁ - y₁ / m₁
scatter!([x₂], [0], label="tangent root", title="First iteration")
```

```{code-cell}
y₂ = f(x₂)
```

残差（即 $f$ 的值）比之前小了，但还没有变成零。因此，我们根据曲线上的最新点作一条新的切线，重复这一过程。

```{code-cell}
plot(f, 0.82, 0.87;
    label="function",  legend=:topleft,
    xlabel=L"x",  ylabel=L"y",
    title="Second iteration")

scatter!([x₂], [y₂], label="starting point")

m₂ = df_dx(x₂)
tangent = x -> y₂ + m₂ * (x - x₂)
plot!(tangent, 0.82, 0.87; l=:dash, label="tangent line")

@show x₃ = x₂ - y₂ / m₂
scatter!([x₃], [0], label="tangent root")
```

```{code-cell}
y₃ = f(x₃)
```

从残差来看，我们似乎每次都更接近真正的根。
``````

(demo-newton-converge-julia)=
``````{dropdown} @demo-newton-converge
:open:
我们再次考虑求解 $x e^x=2$ 在 $x=1$ 附近的解。要应用牛顿法，需要计算残差函数 $f$ 及其导数的值。

```{code-cell}
f(x) = x * exp(x) - 2;
df_dx(x) = exp(x) * (x + 1);
```

我们不知道精确的根，因此用 `nlsolve` 求出一个近似值。

```{code-cell}
using NLsolve
r = nlsolve(x -> f(x[1]), [1.0]).zero
```

我们取 $x_1=1$ 作为初始猜测，并在循环中执行迭代，把迭代序列存入一个向量。

```{code-cell}
x = [1; zeros(4)]
for k = 1:4
    x[k+1] = x[k] - f(x[k]) / df_dx(x[k])
end
x
```

下面是误差序列。


```{code-cell}
ϵ = @. x - r
```

误差很快就降到了机器精度，因此我们改用扩展精度，以便再多迭代几次。我们把最后一次迭代的结果作为最精确的根估计。
```{tip}
:class: dropdown
`BigFloat` 使用 256 位精度，而 `Float64` 使用 53 位。不过，`BigFloat` 的运算通过软件模拟完成，速度要慢得多。
```

```{code-cell}
x = [BigFloat(1); zeros(7)]
for k = 1:7
    x[k+1] = x[k] - f(x[k]) / df_dx(x[k])
end
r = x[end]
```

```{code-cell}
ϵ = @. Float64(x[1:end-1] - r)
```

科学计数法中的指数显然呈现出平方递增的规律。我们可以用 {eq}`quadratictest` 检验比值的变化情况。

```{code-cell}
logerr = @. log10(abs(ϵ))
ratios = [NaN; [logerr[i+1] / logerr[i] for i in 1:length(logerr)-1]]
pretty_table( (iter=1:7, ϵ, logerr, ratios);
    column_labels=["iteration", "error", "log error", "ratio"], backend=:html )
```

上面的结果清楚地显示迭代收敛到 2，这为二次收敛提供了有力证据。
``````

(demo-newton-usage-julia)=
``````{dropdown} @demo-newton-usage
:open:
```{index} ! Julia; enumerate
```

假设我们想求函数 $h(x)=e^x-x$ 的反函数。这意味着给定 $y$ 后，要解方程 $y=e^x-x$ 求出 $x$；该方程没有初等形式的解。不过，如果数值给出了 $y$，我们只需把它转化为求函数 $f(x)=e^x-x-y$ 的根。
```{tip}
:class: dropdown
`enumerate` 函数在每次迭代中生成一对值：位置索引及其对应的内容。
```

```{code-cell}
g(x) = exp(x) - x
dg_dx(x) = exp(x) - 1
y = range(g(0), g(2), 200)
x = zeros(length(y))
for (i, y) in enumerate(y)
    f(x) = g(x) - y
    df_dx(x) = dg_dx(x)
    r = FNC.newton(f, df_dx, y)
    x[i] = r[end]
end

plot(g, 0, 2, aspect_ratio=1, label=L"g(x)")
plot!(y, x, label=L"g^{-1}(y)", title="Function and its inverse")
plot!(x -> x, 0, maximum(y), label="", l=(:dash, 1), color=:black)
```
``````

### 4.4 @section-nonlineqn-secant
(demo-secant-line-julia)=
``````{dropdown} @demo-secant-line
:open:


我们回到求解方程 $x e^x=2$ 的根。

```{code-cell}
using Plots
f(x) = x * exp(x) - 2;
plot(f, 0.25, 1.25;
    label="function",  legend=:topleft,
    xlabel=L"x",  ylabel=L"y")
```

从图像上可以清楚地看出，根位于 $x=1$ 附近。更精确地说，区间 $[0.5,1]$ 内有一个根。因此，我们取该区间的两个端点作为_两个_初始近似值。

```{code-cell}
x₁ = 1;
y₁ = f(x₁);
x₂ = 0.5;
y₂ = f(x₂);
scatter!([x₁, x₂], [y₁, y₂];
    label="initial points",
    title="Two initial values")
```

与其通过计算导数来构造切线，不如连接两点 $\bigl(x_1,f(x_1)\bigr)$ 和 $\bigl(x_2,f(x_2)\bigr)$，构造一个线性模型函数。这条直线称为_割线_。

```{code-cell}
m₂ = (y₂ - y₁) / (x₂ - x₁)
secant = x -> y₂ + m₂ * (x - x₂)
plot!(secant, 0.25, 1.25, label="secant line", l=:dash, color=:black,
    title="Secant line")
```

和之前一样，迭代中的下一个根估计值就是这个线性模型的根。

```{code-cell}
x₃ = x₂ - y₂ / m₂
@show y₃ = f(x₃)
scatter!([x₃], [0], label="root of secant", title="First iteration")
```

构造下一个线性模型时，我们取最近两个点所确定的直线。下一个迭代值是这条割线的根，如此继续。

```{code-cell}
m₃ = (y₃ - y₂) / (x₃ - x₂)
x₄ = x₃ - y₃ / m₃
```
``````

(demo-secant-converge-julia)=
``````{dropdown} @demo-secant-converge
:open:
我们来检查 @demo-secant-line 中割线法的收敛性。和之前一样，我们使用扩展精度，以便得到比双精度所能提供的更长的序列。

```{code-cell}
f(x) = x * exp(x) - 2
x = FNC.secant(f, BigFloat(1), BigFloat(0.5), xtol=1e-80, ftol=1e-80);
```

我们不知道精确根，因此用最后一个值作为近似。

```{code-cell}
r = x[end]
```

下面是误差序列。

```{code-cell}
ϵ = @. Float64(r - x[1:end-2])
```

光看这些数值，很难看出收敛速率。我们可以用 {eq}`superlinear-rate` 来尝试显示超线性收敛速率。

```{code-cell}
logerr = @. log10(abs(ϵ))
ratios = [NaN; [logerr[i+1] / logerr[i] for i in 1:length(logerr)-1]]
pretty_table( (iter=eachindex(ϵ), ϵ, logerr, ratios);
    column_labels=["iteration", "error", "log error", "ratio"], backend=:html )
```

和预期一样，收敛速率最终稳定在约 1.618。
``````

(demo-secant-iqi-julia)=
``````{dropdown} @demo-secant-iqi
:open:
这里我们要寻找 $x+\cos(10x)$ 的一个根，该根靠近 1。

```{code-cell}
f(x) = x + cos(10 * x)
interval = [0.5, 1.5]

plot(f, interval..., label="Function", legend=:bottomright,
    grid=:y, ylim=[-0.1, 3], xlabel=L"x", ylabel=L"y")
```

我们选取三个值来启动迭代。

```{code-cell}
x = [0.8, 1.2, 1]
y = @. f(x)
scatter!(x, y, label="initial points")
```

如果采用正向插值，我们会求出以 $x$ 为自变量、以 $y$ 为因变量的插值多项式。但这条抛物线没有实根。

```{code-cell}
using Polynomials
q = Polynomials.fit(x, y, 2)      # interpolating polynomial
plot!(x -> q(x), interval..., l=:dash, label="interpolant")
```

要进行反向插值，我们在插值中交换 $x$ 和 $y$ 的角色。

```{tip}
:class: dropdown
在绘图调用中提供两个函数，就会得到参数曲线图 $(q(y),y)$，其中 $y$ 为参数。
```

```{code-cell}
plot(f, interval..., label="Function",
    legend=:bottomright, grid=:y, xlabel=L"x", ylabel=L"y")
scatter!(x, y, label="initial points")

q = Polynomials.fit(y, x, 2)       # interpolating polynomial
plot!(y -> q(y), y -> y, -0.1, 2.6, l=:dash, label="inverse interpolant")
```

我们要找出使 $y$ 为零的 $x$ 值。这意味着计算 $q$ 在零点处的值。

```{code-cell}
q(0)
```

我们用 `BigFloat` 数重新开始这个过程，以得到一个收敛序列。

```{code-cell}
x = BigFloat.([8, 12, 10]) / 10
y = @. f(x)

for k = 3:12
    q = Polynomials.fit(y[k-2:k], x[k-2:k], 2)
    push!(x, q(0))
    push!(y, f(x[k+1]))
end

println("residual = $(f(x[end]))")
```

就目前的精度而言，我们得到的是一个精确根。

```{code-cell}
r = x[end]
ϵ = @. Float64(abs(r - x[1:end-1]))
logerr = @. log10(abs(ϵ))
ratios = [NaN; [logerr[i+1] / logerr[i] for i in 1:length(logerr)-1]]
pretty_table( (iter=eachindex(ϵ), ϵ, logerr, ratios);
    column_labels=["iteration", "error", "log error", "ratio"], backend=:html )
```

收敛很可能是超线性的，收敛阶大约为 $\alpha=1.8$。
``````

### 4.5 @section-nonlineqn-newtonsys

(demo-newtonsys-converge-julia)=
``````{dropdown} @demo-newtonsys-converge
:open:
非线性方程组由其残差和雅可比矩阵定义。
```{tip}
:class: dropdown
把雅可比矩阵的所有元素写在同一条语句里时要小心。空格会分隔各列，因此 `x[3]-1` 和 `x[3] - 1` 并不相同。
```

```{code-cell}
function func(x)
    [exp(x[2] - x[1]) - 2,
        x[1] * x[2] + x[3],
        x[2] * x[3] + x[1]^2 - x[2]
    ]
end;

function jac(x)
    [
        -exp(x[2] - x[1])  exp(x[2] - x[1])  0
        x[2]  x[1]  1
        2*x[1]  x[3]-1  x[2]
    ]
end;
```

我们使用 `BigFloat` 类型的初始值，并相应地设置较小的停止容差，以便得到足够长的序列来测量收敛情况。

```{code-cell}
x₁ = BigFloat.([0, 0, 0])
ϵ = eps(BigFloat)
x = FNC.newtonsys(func, jac, x₁, xtol=ϵ, ftol=ϵ);
```

我们计算最后一个结果的残差，以检查其质量。

```{code-cell}
r = x[end]
@show residual = norm(func(r));
```

我们取误差范数序列，并对其取对数，以便观察指数。

```{code-cell}
logerr = [Float64(log(norm(r - x[k]))) for k in 1:length(x)-1]
ratios = [NaN; [logerr[i+1] / logerr[i] for i in 1:length(logerr)-1]]
pretty_table( (iter=eachindex(logerr), logerr, ratios);
    column_labels=["iteration", "log error", "ratio"], backend=:html )
```

这个比值平稳地趋近于 2，这符合二次收敛的预期。
``````

### 4.6 @section-nonlineqn-quasinewton

(demo-quasi-levenberg-julia)=
``````{dropdown} @demo-quasi-levenberg
:open:
要解非线性方程组，我们只需编写定义该方程组的函数，不必编写它的雅可比矩阵。

```{code-cell}
f(x) = 
    [
        exp(x[2] - x[1]) - 2,
        x[1] * x[2] + x[3],
        x[2] * x[3] + x[1]^2 - x[2]
    ]
```

除此之外，使用方式与 `newtonsys` 函数相同。

```{code-cell}
x₁ = [0.0, 0.0, 0.0]
x = FNC.levenberg(f, x₁)
```

检查根的精度总是明智的做法，可以通过测量残差（后向误差）来检查。

```{code-cell}
r = x[end]
println("backward error = $(norm(f(r)))")
```

观察范数的收敛情况，可以发现其收敛阶介于线性与二次之间，和割线法类似。

```{code-cell}
logerr = [log(norm(r - x[k])) for k in 1:length(x)-1]
ratios = [NaN; [logerr[i+1] / logerr[i] for i in 1:length(logerr)-1]]
pretty_table((iter=eachindex(logerr), logerr, ratios);
    column_labels=["iteration", "log error", "ratio"], backend=:html )
```
``````

### 4.7 @section-nonlineqn-nlsq

(demo-nlsq-converge-julia)=
``````{dropdown} @demo-nlsq-converge
:open:
我们将观察 {numref}`函数 {number} <function-levenberg>` 在最小二乘残差不同的情况下的收敛情况。先取一个从 $\real^2$ 映射到 $\real^3$ 的函数，以及一个接近最优点的点。

```{code-cell}
g(x) = [sin(x[1] + x[2]), cos(x[1] - x[2]), exp(x[1] - x[2])]
p = [1, 1];
```

```{index} ! Julia; @sprintf
```

函数 $\mathbf{g}(\mathbf{x}) - \mathbf{g}(\mathbf{p})$ 显然在 $\mathbf{p}$ 处的残差为零。我们将对这个函数作不同程度的扰动，从而得到非零残差。
```{tip}
:class: dropdown
`@sprintf` 可以按照 C 函数 `printf` 的格式，将数值格式化为字符串。
```

```{code-cell}
using Printf, LaTeXStrings
plt = plot(xlabel="iteration", yaxis=(:log10, "error"),
    title="Convergence of Gauss–Newton")
for R in [1e-3, 1e-2, 1e-1]
    # Define the perturbed function.
    f(x) = g(x) - g(p) + R * normalize([-1, 1, -1])
    x = FNC.levenberg(f, [0, 0])
    r = x[end]
    err = [norm(x - r) for x in x[1:end-1]]
    normres = norm(f(r))
    plot!(err, label=latexstring(@sprintf("||f||=%.2g", normres)))
end
plt
```

在扰动最小的情形下，最小化后的残差小于 $10^{-3}$，收敛看起来很可能是二次的。扰动再大一级时，收敛一开始也很相似，但随后突然停滞了很长时间。在扰动最大的情形下，二次收敛阶段几乎消失了，整体趋势看起来是线性的。
``````

(demo-nlsq-MM-julia)=
``````{dropdown} @demo-nlsq-MM
:open:
```{code-cell}
m = 25;
s = range(0.05, 6, m)
w_exact = @. 2s / (0.5 + s)
w = @. w_exact + 0.15 * cos(2 * exp(s / 16) * s);    # smooth noise added
```

```{code-cell}
scatter(s, w, label="noisy data",
    xlabel="s", ylabel="v", leg=:bottomright)
plot!(s, w_exact, l=:dash, color=:black, label="perfect data")
```

```{index} ! Julia; destructuring
```

我们的思路是假装不知道这些数据是如何产生的，然后用非线性最小二乘法求出理论模型函数 $v(s)$ 的参数。在 {eq}`nlsq-misfit` 中，变量 $s$ 扮演 $t$ 的角色，而 $v$ 扮演 $g$ 的角色。
```{tip}
:class: dropdown
在赋值语句左侧写上以逗号分隔的多个变量，可以对右侧进行**解构**，例如从向量的各个元素中分别赋值。
```

```{code-cell}
function misfit(x)
    V, Km = x    # rename components for clarity
    return @. V * s / (Km + s) - w
end;
```

雅可比矩阵中的导数是对 $\mathbf{x}$ 中的参数求的。

```{code-cell}
function misfitjac(x)
    V, Km = x    # rename components for clarity
    J = zeros(m, 2)
    J[:, 1] = @. s / (Km + s)              # dw/dV
    J[:, 2] = @. -V * s / (Km + s)^2         # dw/d_Km
    return J
end;
```

```{code-cell}
x₁ = [1, 0.75]
x = FNC.newtonsys(misfit, misfitjac, x₁)

@show V, Km = x[end];    # final values
```

最终得到的数值与我们用来生成无噪声数据的 $V=2$、$K_m=0.5$ 相当接近。从图形上看，模型与原始数据也很接近。

```{code-cell}
model(s) = V * s / (Km + s)
plot!(model, 0, 6, label="nonlinear fit")
```

对于这个特定模型，我们还可以将拟合过程线性化。将模型改写为 

```{math}
:enumerated: false
\frac{1}{w} = \frac{\alpha}{s} + \beta = \alpha \cdot s^{-1} + \beta
```

其中新的拟合参数为 $\alpha=K_m/V$ 和 $\beta=1/V$。这对应的失配函数各分量为

$$f_i([\alpha,\beta]) = \left(\alpha \cdot \frac{1}{s_i} + \beta\right) - \frac{1}{w_i}$$
对于 $i=1,\ldots,m$。虽然这个失配函数关于 $s$ 和 $w$ 是非线性的，但关于未知参数 $\alpha$ 和 $\beta$ 是线性的。因此，我们可以将其建模并求解为一个线性最小二乘问题。

```{code-cell}
A = [s.^(-1) s.^0]
u = 1 ./ w
α, β = A \ u
```

这两种拟合结果不同，因为它们优化的量并不相同。

```{code-cell}
linmodel(x) = 1 / (β + α / x)
plot!(linmodel, 0, 6, label="linearized fit")
```

在这个例子中，真正的非线性拟合显然更好。它针对原始测量量的残差进行优化，而不是针对我们为了算法方便而选取的变换量。
``````