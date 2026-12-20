---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 13 章

## 函数

(function-tensorgrid-julia)=
``````{dropdown} 创建张量积网格
:open:
```{literalinclude} FNCFunctions/src/chapter13.jl
:filename: tensorgrid.jl
:linenos: true
:language: julia
:start-after: # begin tensorgrid
:end-before: # end tensorgrid
```
``````

(function-poissonfd-julia)=
``````{dropdown} 用有限差分法求解泊松方程
:open:
```{literalinclude} FNCFunctions/src/chapter13.jl
:filename: poissonfd.jl
:linenos: true
:language: julia
:start-after: # begin poissonfd
:end-before: # end poissonfd
```
``````

(function-elliptic-julia)=
``````{dropdown} 用切比雪夫配点法求解椭圆型偏微分方程
:open:
```{literalinclude} FNCFunctions/src/chapter13.jl
:filename: elliptic.jl
:linenos: true
:language: julia
:start-after: # begin elliptic
:end-before: # end elliptic
```
::::{admonition} 关于代码
:class: dropdown
这里使用布尔索引访问边界值。这种写法有一个优点，虽然本例没有用到：也可以通过布尔非运算符 `!` 访问其余点。请注意，索引数组的尺寸必须与被索引对象相同，或者是一个元素个数相同的向量。例如，在此函数中，`X[idx]`、`X[isboundary]` 和 `u[idx]` 都是有效写法，但 `u[isboundary]` 无效。
::::
``````

## 示例

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```

### 13.1 @section-twodim-tensorprod

(demo-tensorprod-gridfun-julia)=
``````{dropdown} @demo-tensorprod-gridfun
:open:
这里给出了 {numref}`例 {number} <example-tensorprod-smallgrid>` 中的网格。

```{code-cell}
m = 4
x = range(0, 2, m+1)
n = 2
y = range(1, 3, n+1);
```

给定 $f(x,y)$，我们可以用推导式语法求出 $\operatorname{mtx}(f)$。

```{code-cell}
f = (x, y) -> cos(π * x * y - y)
F = [f(x, y) for x in x, y in y]
```

我们可以先选取一个密得多的网格，再绘制函数的精美图像。

```{warning}
Julia 的 `Plots` 包中的等高线图和曲面图绘制函数，要求传入的 mtx($f$) 按照我们的约定取转置。如果忘了转置，要么会报错，要么绘出的图会把坐标轴互换。
```

```{tip}
:class: dropdown
要突出显示相对于零水平的偏离，可以使用 `redsblues` 这类色图，并用 `clims` 设置对称的颜色范围。
```

```{code-cell}
using Plots
m, n = 80, 60
x = range(0, 2, m+1);
y = range(1, 3, n+1);
F = [f(x, y) for x in x, y in y]
contour(x, y, F';
    levels=21,  aspect_ratio=1,
    color=:redsblues,  clims=(-1, 1),
    xlabel="x",  ylabel="y" )
``` 

``````

(demo-tensorprod-disksphere-julia)=
``````{dropdown} @demo-tensorprod-disksphere
:open:
对于用极坐标形式给出的函数，例如 $f(r,\theta)=1-r^4$，只需在 $(r,\theta)$ 平面上取网格，就能轻松构造定义在单位圆盘上的函数。

```{code-cell}
r = range(0, 1, 41)
θ = range(0, 2π, 81)
F = [1 - r^4 for r in r, θ in θ]
plot(r, θ, F';
    legend=:none, 
    color=:viridis,  fill=true,
    xlabel="r",  ylabel="θ", 
    title="A polar function")
```

当然，我们更习惯在 $(x,y)$ 平面上而不是 $(r,\theta)$ 平面上看这类图。

对于这类函数，沿直线 $r=0$ 的函数值必须相同，直线 $\theta=0$ 上的函数值也应与 $\theta=2\pi$ 上的函数值相同。否则，把定义域解释为单位圆盘就毫无意义。如果函数用 $x$ 和 $y$ 表示，那么可以利用 {eq}`unitdiskparam` 将 $x$ 和 $y$ 写成 $r$ 和 $\theta$ 的函数。

``````

(demo-tensorprod-diff-julia)=
``````{dropdown} @demo-tensorprod-diff
:open:
我们定义一个函数，并列出它的两个精确偏导数以供参考。

```{code-cell}
u = (x, y) -> sin(π * x * y - y);
∂u_∂x = (x, y) -> π * y * cos(π * x * y - y);
∂u_∂y = (x, y) -> (π * x - 1) * cos(π * x * y - y);
```

我们使用等距网格和 `diffmat2` 实现的二阶有限差分。

```{code-cell}
m, n = 80, 70;
x, Dx, _ = FNC.diffmat2(m, [0, 2]);
y, Dy, _ = FNC.diffmat2(n, [1, 3]);
mtx = (f, x, y) -> [f(x, y) for x in x, y in y];
```

下面是在网格上绘出的精确一阶偏导数。

```{code-cell}
plot(layout=(1, 2), aspect_ratio=1, xlabel="x", ylabel="y")
contour!(x, y, mtx(∂u_∂x, x, y)';
    levels=12, colormap=:viridis, subplot=1, title="∂u/∂x")
contour!(x, y, mtx(∂u_∂y, x, y)';
    levels=12, colormap=:viridis, subplot=2, title="∂u/∂y")
```

接下来，我们计算这些偏导数在网格上的有限差分近似。

```{code-cell}
U = mtx(u, x, y)
∂xU = Dx * U
∂yU = U * Dy';
```

最后，我们用关于零对称的颜色映射，将有限差分近似与精确值进行比较。


```{code-cell}
err_x = mtx(∂u_∂x, x, y) - ∂xU
err_y = mtx(∂u_∂y, x, y) - ∂yU

plot(layout=(1, 2), aspect_ratio=1, 
    xlabel="x", ylabel="y")
M = maximum(abs, err_x)
contour!(x, y, err_x';
    levels=15, clims=(-M, M), colormap=:redsblues, fill=true,
    l=false, subplot=1, title="∂u/∂x error")
M = maximum(abs, err_y)
contour!(x, y, err_y';
    levels=15, clims=(-M, M), colormap=:redsblues, fill=true,
    l=false, subplot=2, title="∂u/∂y error")
```

不出所料，导数本身较大的地方，误差也最大。

``````

### 13.2 @section-twodim-diffadv

(demo-diffadv-vec-julia)=
``````{dropdown} @demo-diffadv-vec
:open:

```{code-cell}
m = 2;
n = 3;
V = rand(1:9, m, n);
v = vec(V)
```

`unvec` 操作是 vec 的逆操作。

```{code-cell}
unvec = z -> reshape(z, m, n)
unvec(v)
```
``````

(demo-diffadv-heat-julia)=
``````{dropdown} @demo-diffadv-heat
:open:

我们先定义矩形区域的离散化。

```{code-cell}
m, n = (60, 25)
x, Dx, Dxx = FNC.diffper(m, [-1, 1])
y, Dy, Dyy = FNC.diffper(n, [-1, 1])
mtx, X, Y, unvec, _ = FNC.tensorgrid(x, y);
```

下面是在网格上取值的初始条件。

```{code-cell}
u_init = (x, y) -> sin(4 * π * x) * exp(cos(π * y))
U₀ = mtx(u_init)
M = maximum(abs, U₀)
contour(x, y, U₀';
    color=:redsblues,  clims=(-M, M), 
    aspect_ratio=1,
    xaxis=("x", (-1, 1)),  yaxis=("y", (-1, 1)), 
    title="Initial condition" )
```

下面的函数计算未知量的时间导数；这些未知量具有向量形状。不过，实际计算是在矩阵形状下进行的。

```{code-cell}
function du_dt(u, α, t)
    U = unvec(u)
    Uxx = Dxx * U
    Uyy = U * Dyy'            # 2nd partials
    du_dt = α * (Uxx + Uyy)    # PDE
    return vec(du_dt)
end;
```

由于这个问题是抛物型的，适合采用刚性时间积分器。

```{code-cell}
using OrdinaryDiffEq, OrdinaryDiffEqRosenbrock
IVP = ODEProblem(du_dt, vec(U₀), (0, 0.2), 0.1)
sol = solve(IVP, Rodas4P());
```

我们可以使用上面定义的函数 `sol`，求出任意时刻的解。它输出网格上的数值矩阵 $\mathbf{U}$。动画展示了解如何逐渐趋于一个均匀值。

```{tip}
:class: dropdown
绘制任意时刻的解时，我们使用与初始条件相同的颜色刻度，这样更便于比较图像。
```

```{code-cell}
:tags: remove-output, hide-input
anim = @animate for t in range(0, 0.2, 81)
    surface(x, y, unvec(sol(t))';
        color=:redsblues,  clims=(-M, M),
        xaxis=(L"x", (-1, 1)), 
        yaxis=(L"y", (-1, 1)), 
        zlims=(-M, M),
        title=@sprintf("Heat equation, t=%.3f", t),
        dpi=150, colorbar=:none)
end
mp4(anim, "figures/2d-heat.mp4");
```

![二维热方程](figures/2d-heat.mp4)

``````

(demo-diffadv-advdiff-julia)=
``````{dropdown} @demo-diffadv-advdiff
:open:

第一步是对区域进行离散。

```{code-cell}
m, n = 50, 36
x, Dx, Dxx = FNC.diffcheb(m, [-1, 1])
y, Dy, Dyy = FNC.diffcheb(n, [-1, 1])
mtx, X, Y, _ = FNC.tensorgrid(x, y)
U₀ = mtx( (x, y) -> (1 + y) * (1 - x)^4 * (1 + x)^2 * (1 - y^4) );
```

我们定义 `extend` 和 `chop` 函数来处理狄利克雷边界条件。

```{code-cell}
chop = U -> U[2:m, 2:n]
z = zeros(1, n-1)
extend = W -> [zeros(m+1) [z; W; z] zeros(m+1)];
```

接下来，我们定义 `pack` 和 `unpack` 函数，并再次调用 @function-tensorgrid，获取内部点的重塑函数。

```{code-cell}
_, _, _, unvec, _ = FNC.tensorgrid(x[2:m], y[2:n])
pack = U -> vec(chop(U))
unpack = w -> extend(unvec(w));
```

现在可以定义初值问题，并用刚性求解器求解。

```{code-cell}
function dw_dt(w, ϵ, t)
    U = unpack(w)
    Ux, Uxx = Dx * U, Dxx * U
    Uyy = U * Dyy'
    dU_dt = @. 1 - Ux + ϵ * (Uxx + Uyy)
    return pack(dU_dt)
end
using OrdinaryDiffEq, OrdinaryDiffEqRosenbrock
IVP = ODEProblem(dw_dt, pack(U₀), (0.0, 2), 0.05)
w = solve(IVP, Rodas4P());
```

在某个指定的 $t$ 值处计算解时，我们得到一个由内部网格值组成的向量。上面定义的同一个 `unpack` 函数可以将它转换成完整的网格值矩阵。

```{code-cell}
U = t -> unpack(w(t))
contour(x, y, U(0.5)';
    fill=true,  color=:blues,  levels=20, l=0,
    aspect_ratio=1,  xlabel=L"x",  ylabel=L"y",
    title="Solution at t = 0.5")
```

```{code-cell}
:tags: remove-output, hide-input
anim = @animate for t in 0:0.02:2
    U = unpack(w(t))
    surface(x, y, U';
        layout=(1, 2),  size=(640, 320),
        xlabel=L"x",  ylabel=L"y",  zaxis=((0, 2.3), L"u(x,y)"),
        color=:blues,  alpha=0.66,  clims=(0, 2.3), colorbar=:none,
        title="Advection-diffusion",  dpi=150)
    contour!(x, y, U'; 
        levels=24, 
        aspect_ratio=1,  subplot=2, 
        xlabel=L"x",  ylabel=L"y",
        color=:blues,  clims=(0, 2.3),  colorbar=:none,
        title=@sprintf("t = %.2f", t))
end
mp4(anim, "figures/2d-advdiff.mp4");
```

![二维对流扩散方程](figures/2d-advdiff.mp4)
``````

(demo-diffadv-wave-julia)=
``````{dropdown} @demo-diffadv-wave
:open:
我们从离散和初始条件开始。

```{code-cell}
m, n = 40, 40
x, Dx, Dxx = FNC.diffcheb(m, [-2, 2])
y, Dy, Dyy = FNC.diffcheb(n, [-2, 2])
mtx, X, Y, _ = FNC.tensorgrid(x, y)
U₀ = mtx( (x, y) -> (x + 0.2) * exp(-12 * (x^2 + y^2)) )
V₀ = zeros(size(U₀));
```

我们需要为 $u$ 分量定义截取和扩展操作。这与 @demo-diffadv-advdiff 中的做法相同。

```{code-cell}
chop = U -> U[2:m, 2:n]
extend = U -> [zeros(m+1) [zeros(1, n-1); U; zeros(1, n-1)] zeros(m+1)];
```

对于内部网格和完整网格，`vec` 都相同，但两者对应的 `unvec` 操作定义不同。

```{code-cell}
_, _, _, unvec_v, _ = FNC.tensorgrid(x, y)
_, _, _, unvec_u, _ = FNC.tensorgrid(x[2:m], y[2:n])
N = (m-1) * (n-1)    # number of interior unknowns

pack = (U, V) -> [vec(chop(U)); vec(V)]
unpack = w -> (extend(unvec_u(w[1:N])), unvec_v(w[N+1:end]));
```

现在可以定义初值问题并求解。由于这个问题是双曲型的，非刚性积分器比刚性积分器更快。

```{code-cell}
function dw_dt(w, c, t)
    U, V = unpack(w)
    du_dt = V
    dv_dt = c^2 * (Dxx * U + U * Dyy')
    return pack(du_dt, dv_dt)
end

IVP = ODEProblem(dw_dt, pack(U₀, V₀), (0, 4.0), 1)
sol = solve(IVP, Tsit5())
U = t -> unpack(sol(t))[1];
```

```{code-cell}
:tags: remove-output, hide-input
anim = @animate for t in 0:4/100:4
    Ut = U(t)
    surface(x, y, Ut';
        layout=(1, 2), size=(640, 320),
        xlabel=L"x",  ylabel=L"y",  zaxis=((-0.1, 0.1), L"u(x,y)"),
        color=:redsblues,  alpha=0.66,  clims=(-0.1, 0.1), colorbar=:none,
        title="Wave equation",  dpi=150)
    contour!(x, y, Ut'; 
        levels=24,  subplot=2, 
        aspect_ratio=1,
        xlabel=L"x",  ylabel=L"y",
        color=:redsblues,  clims=(-0.1, 0.1), 
        colorbar=:none,  title=@sprintf("t = %.2f", t))
end
mp4(anim, "figures/2d-wave.mp4");
```

![二维波动方程](figures/2d-wave.mp4)
``````

### 13.3 @section-twodim-laplace

(demo-laplace-kron-julia)=
``````{dropdown} @demo-laplace-kron
:open:

```{code-cell}
A = [1 2; -2 0]
```

```{code-cell}
B = [1 10 100; -5 5 3]
```

手动应用定义，可得

```{code-cell}
A_kron_B = [
    A[1, 1]*B A[1, 2]*B;
    A[2, 1]*B A[2, 2]*B
    ]
```

```{index} ! Julia; kron
```

结果应与下面的结果相同。

```{code-cell}
kron(A, B)
```
``````

(demo-laplace-fd-julia)=
``````{dropdown} @demo-laplace-fd
:open:
为便于说明，我们采用一个粗略的离散化。

```{code-cell}
m, n = 6, 5
x, Dx, Dxx = FNC.diffmat2(m, [0, 3])
y, Dy, Dyy = FNC.diffmat2(n, [-1, 1])
mtx, X, Y, unvec, is_boundary = FNC.tensorgrid(x, y);
```

下面来看一下我们称为 $\mathbf{L}$ 的矩阵（离散拉普拉斯矩阵），此时还没有根据边界条件作任何修改。克罗内克积与有限差分的组合会产生一种典型的稀疏结构。

```{code-cell}
using SparseArrays, Plots
A = kron(I(n+1), sparse(Dxx)) + kron(sparse(Dyy), I(m+1))
spy(A;
    color=:blues,  m=3,
    title="System matrix before boundary conditions")
```

方程的数量等于 $(m+1)(n+1)$，也就是网格上的总点数。

```{code-cell}
N = (m+1) * (n+1)
```

现在，我们使用 @function-tensorgrid 的最终输出。它是一个布尔数组，指出网格中的哪些点位于边界上。

```{code-cell}
spy(sparse(is_boundary);
    m=3,  color=:darkblue, 
    legend=:none,  title="Boundary points",
    xaxis=("column index", [0, n+2]), 
    yaxis=("row index", [0, m+2]))
```

为了施加狄利克雷边界条件，我们用边界指示数组索引系统矩阵的行。

```{code-cell}
I_N = I(N)
idx = vec(is_boundary)
A[idx, :] .= I_N[idx, :];     # Dirichlet conditions

spy(A;
    color=:blues,  m=3, title="System matrix with boundary modifications")
```

接下来，在网格上计算 $\phi$，得到线性系统的右端向量；然后修改边界行，使其对应边界值——本例中边界值为零。

```{code-cell}
ϕ = (x, y) -> x^2 - y + 2
b = vec(mtx(ϕ));
b[idx] .= 0;    # Dirichlet values
```

现在可以求解线性系统 $\mathbf{A}\mathbf{u}=\mathbf{b}$，得到 $\mathbf{u}$，再将其重排为矩阵形式 $\mathbf{U}$，即网格上的解。

```{code-cell}
u = A \ b
U = unvec(u)
```
``````

(demo-laplace-poisson-julia)=
``````{dropdown} @demo-laplace-poisson
:open:

首先，在 $[0,1]\times[0,2]$ 上定义问题。

```{code-cell}
f = (x, y) -> -sin(3x * y - 4y) * (9y^2 + (3x - 4)^2);
g = (x, y) -> sin(3x * y - 4y);
xspan = [0, 1];
yspan = [0, 2];
```

下面是有限差分解。

```{code-cell}
x, y, U = FNC.poissonfd(f, g, 40, xspan, 60, yspan);
```

```{code-cell}
surface(x, y, U';
    color=:viridis,
    title="Solution of Poisson's equation",
    xaxis=(L"x"),  yaxis=(L"y"),  zaxis=(L"u(x,y)"),
    right_margin=3Plots.mm,  camera=(70, 50))
```

误差是关于 $x$ 和 $y$ 的光滑函数。它在边界上必须为零；否则，就说明我们对边界条件的实现有误。

```{code-cell}
error = [g(x, y) for x in x, y in y] - U;
M = maximum(abs, error)
contour(x, y, error';
    levels=17, 
    clims=(-M, M), color=:redsblues, 
    colorbar=:bottom,  aspect_ratio=1,
    title="Error", 
    xaxis=(L"x"),  yaxis=(L"y"),
    right_margin=7Plots.mm)
plot!([0, 1, 1, 0, 0], [0, 0, 2, 2, 0], l=(2, :black))
```
``````

### 13.4 @section-twodim-nonlinear

(demo-nonlinear2d-mems-julia)=
``````{dropdown} @demo-nonlinear2d-mems
:open:
我们只需为偏微分方程定义 {eq}`nonlinpdepde` 中的 $\phi$，再为边界条件定义一个平凡的零函数。

```{code-cell}
λ = 1.5
ϕ = (X, Y, U, Ux, Uxx, Uy, Uyy) -> @. Uxx + Uyy - λ / (U + 1)^2;
g = (x, y) -> 0;
```

下面是 $m=15$、$n=8$ 时的解。

```{code-cell}
u = FNC.elliptic(ϕ, g, 15, [0, 2.5], 8, [0, 1]);
```

```{code-cell}
using Plots
x = range(0, 2.5, 100)
y = range(0, 1, 50)
U = [u(x, y) for x in x, y in y]
contourf(x, y, U';
    color=:blues,  l=0,
    aspect_ratio=1,
    xlabel=L"x",  ylabel=L"y",  zlabel=L"u(x,y)",
    title="Deflection of a MEMS membrane",
    right_margin=3Plots.mm)
```

没有精确解时，我们怎样才能确信数值解是准确的？首先，Levenberg 迭代收敛了，也没有发出警告，因此我们可以相信离散方程组已经求解。边界值很容易检查。例如，

```{code-cell}
x_test = range(0, 2.5, 100)
norm([u(x, 0) - g(x, 0) for x in x_test], Inf)
```

假设我们正确地编码了偏微分方程，那么剩下的误差来源就是离散化产生的截断误差。我们可以稍微加密网格，观察数值解的变化，从而估计截断误差。

```{code-cell}
x_test = range(0, 2.5, 6)
y_test = range(0, 1, 6)
mtx_test, _ = FNC.tensorgrid(x_test, y_test)
mtx_test(u)
```

```{code-cell}
u = FNC.elliptic(ϕ, g, 25, [0, 2.5], 14, [0, 1]);
mtx_test(u)
```

原来的解看起来精确到大约四位数字。

``````

(demo-nonlinear-advdiff-julia)=
``````{dropdown} @demo-nonlinear-advdiff
:open:

```{code-cell}
ϕ = (X, Y, U, Ux, Uxx, Uy, Uyy) -> @. 1 - Ux - 2Uy + 0.05 * (Uxx + Uyy)
g = (x, y) -> 0
u = FNC.elliptic(ϕ, g, 32, [-1, 1], 32, [-1, 1]);
```

```{code-cell}
x = y = range(-1, 1, 80)
U = [u(x, y) for x in x, y in y]
contourf(x, y, U';
    color=:viridis, 
    aspect_ratio=1,
    xlabel=L"x",  ylabel=L"y",  zlabel=L"u(x,y)",
    title="Steady advection–diffusion")
```

``````

(demo-nonlinear2d-allencahn-julia)=
``````{dropdown} @demo-nonlinear2d-allencahn
:open:

下面定义了正方形 $[0,1]^2$ 上的偏微分方程，以及一个非平凡的 Dirichlet 边界条件。

```{code-cell}
ϕ = (X, Y, U, Ux, Uxx, Uy, Uyy) -> @. U * (1 - U^2) + 0.05 * (Uxx + Uyy)
g = (x, y) -> tanh(5 * (x + 2y - 1));
```

我们求解这个偏微分方程，然后绘制结果。

```{code-cell}
u = FNC.elliptic(ϕ, g, 36, [0, 1], 36, [0, 1]);
```

```{code-cell}
x = y = range(0, 1, 80)
U = [u(x, y) for x in x, y in y]
contourf(x, y, U';
    color=:viridis, 
    aspect_ratio=1,
    xlabel=L"x",  ylabel=L"y",  zlabel=L"u(x,y)", 
    title="Steady Allen-Cahn",
    right_margin=3Plots.mm)
```
``````