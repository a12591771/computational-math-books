---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 12 章

## 示例

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
pwd();
```

### 12.1 @section-advection-traffic

(demo-traffic-advection-julia)=
``````{dropdown} @demo-traffic-advection
:open:

在下面的定义中，我们允许将速度 $c$ 指定为 `ODEProblem` 的一个参数。

```{code-cell}
x, Dₓ, Dₓₓ = FNC.diffper(300, [-4, 4]);
f = (u, c, t) -> -c * (Dₓ*u);
```

下面的初始条件在数学意义上并非周期的，但偏差小于机器精度。我们指定 RK4 作为求解器。  

```{code-cell}
using OrdinaryDiffEq, OrdinaryDiffEqLowOrderRK
u_init = @. 1 + exp( -3x^2 )
IVP = ODEProblem(f, u_init, (0., 4.), 2)
sol = solve(IVP, RK4());
```

```{code-cell}
:tags: hide-input
using Plots
plt = plot(
    legend=:bottomleft,
    title="Advection with periodic boundary",
    xaxis=(L"x"),  yaxis=(L"u(x,t)"))
for t in (0:4) * 2/3
    plot!(x, sol(t), label=@sprintf("t=%.1f", t))
end
plt
```

动画清楚地展示了解的变化。波包以速度 2 向右移动；由于采用周期边界条件，它从右侧离开时会从左侧重新进入。

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0, 4, 120) 
    plot(x, sol(t),
        title=@sprintf("Advection equation, t = %.2f", t),
        xaxis=(L"x"),  yaxis=([1, 2], L"u(x,t)"),
        dpi=150)
end
mp4(anim, "figures/advection-periodic.mp4")
```
![周期边界下的平流方程](figures/advection-periodic.mp4)

``````

(demo-traffic-solve-julia)=
``````{dropdown} @demo-traffic-solve
:open:
下面给出定义该问题所需的参数和函数。

```{code-cell}
ρc = 1080;  ρm = 380;  q_m = 10000;
dQ0 = ρ -> 4q_m * ρc^2 * (ρc-ρm) * ρm * (ρm-ρ) / (ρ*(ρc-2*ρm) + ρc*ρm)^3;
```

这里我们在 $m=800$ 个点上建立离散化。

```{code-cell}
x, Dₓ, Dₓₓ = FNC.diffper(800, [0, 4]);
```

接下来，我们定义由线法得到的常微分方程。

```{code-cell}
ode = (ρ, ϵ, t) -> -dQ0.(ρ) .* (Dₓ*ρ) + ϵ * (Dₓₓ*ρ);
```

第一个初始条件对应中等密度，并带有一个小波包。由于存在扩散，我们对初值问题使用刚性求解器。

```{code-cell}
using OrdinaryDiffEqRosenbrock: Rodas4P
ρ_init = @. 400 + 10 * exp( -20*(x-3)^2 )
IVP = ODEProblem(ode, ρ_init, (0., 1.), 0.02)
sol = solve(IVP, Rodas4P());
```

```{code-cell}
:tags: hide-input
plt = plot(
    legend=:topleft, 
    title="Traffic flow",
    xaxis=(L"x"),  yaxis=("car density"))
for t in 0:0.2:1
    plot!(x, sol(t), label=@sprintf("t=%.1f", t))
end
plt
```

波包在道路上缓慢向后移动，同时逐渐扩散并因扩散作用而慢慢消退。

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0,0.9,91) 
    plot(x, sol(t);
        xaxis=(L"x"),  yaxis=([400,410], "density"),
        dpi=150,  title=@sprintf("Traffic flow, t=%.2f",t))
end
mp4(anim, "figures/traffic-small.mp4")
```
![交通流](figures/traffic-small.mp4)

现在，我们使用一个波包更大的初始条件。注意，这个解的 $y$ 轴刻度与前一个解大不相同。

```{code-cell}
using OrdinaryDiffEqRosenbrock: Rodas4P
ρ_init = @. 400 + 80 * exp( -16*(x - 3)^2 )
IVP = ODEProblem(ode, ρ_init, (0., 0.5), 0.02)
sol = solve(IVP, Rodas4P());
```

```{code-cell}
:tags: hide-input
plt = plot(
    legend=:topleft,
    title="Traffic jam",
    xaxis=(L"x"),  yaxis=("car density"))
for t in range(0, 0.5, 11)
    plot!(x, sol(t), label=@sprintf("t=%.1f", t))
end
plt
```

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0, 0.5, 101) 
    plot(x, sol(t);
        xaxis=(L"x"),  yaxis=([400,480], "density"),
        dpi=150,  title=@sprintf("Traffic jam, t=%.2f",t))
end
mp4(anim,"figures/traffic-jam.mp4")
```
![交通拥堵](figures/traffic-jam.mp4)

在这种情况下，密度凸起沿道路向后传播。它在迎面车流一侧变得更陡，而在另一侧下降得慢得多。驾车者会感受到密度突然升高，随后又缓慢下降，车速也随之逐渐提高。（你还会看到一些短暂的高频振荡。正如本章稍后在较简单的情形中将要讨论的，这些振荡由不稳定性引起。）

``````

### 12.2 @section-advection-upwind

(demo-upwind-cfl-julia)=
``````{dropdown} @demo-upwind-cfl
:open:
时间推进采用自适应显式方法 `RK4`。

```{code-cell}
using OrdinaryDiffEq, OrdinaryDiffEqLowOrderRK
m = 400;
x, Dₓ = FNC.diffper(m, [0, 1])
u_init = x -> exp( -80 * (x - 0.5)^2 )
ode = (u, c, t) -> -c * (Dₓ*u)
IVP = ODEProblem(ode, u_init.(x), (0., 2.), 2.)
u = solve(IVP, RK4());
```

```{code-cell}
:tags: hide-input
using Plots
t = range(0, 2, 81);
U = reduce(hcat, u(t) for t in t)
contour(x, t, U'; 
    color=:redsblues,  clims=(-1, 1),
    xaxis=(L"x"),  yaxis=(L"t"),
    title="Linear advection",  right_margin=3Plots.mm)
```

在上面的时空图中，可以看到初始隆起以恒定速度向右传播。每当 $t$ 增加 $1/2$ 的整数倍，它就会完整穿过一次计算区域。

如果将 $h$ 缩小一半（即将 $m$ 加倍），那么 CFL 条件表明，时间步长也应缩小一半。

```{code-cell}
println("Number of time steps for m = 400: $(length(u.t))")

m = 800;
x, Dₓ = FNC.diffper(m, [0, 1])
IVP = ODEProblem(ode, u_init.(x), (0., 2.), 2.)
u = solve(IVP, RK4())
println("Number of time steps for m = 800: $(length(u.t))")
```
``````

(demo-upwind-direction-julia)=
``````{dropdown} @demo-upwind-direction
:open:
如果在区间 $[0,1]$ 上以速度 $c=-1$ 求解平流方程，那么右边界处于迎风／流入方向。因此，适定的边界条件是 $u(1,t)=0$。

我们仿照 {numref}`函数 {number} <function-parabolic>` 来构造一个解。由于 $u(x_m,t)=0$，我们为 $\mathbf{v}$ 定义不含 $u_m$ 的常微分方程内部问题 {eq}`mol-interior`。每次计算 $\mathbf{v}'$ 时，都必须先将数据延拓到 $x_m$ 处。

```{code-cell}
m = 100
x, Dₓ = FNC.diffmat2(m, [0, 1])

interior = 1:m
extend = v -> [v; 0]

function ode!(f, v, c, t)
    u = extend(v)
    uₓ = Dₓ * u
    @. f = -c * uₓ[interior]
end;
```

现在，我们求解一个具有单个隆起的初始条件。

```{code-cell}
init = @. exp( -80*(x[interior] - 0.5)^2 )
ivp = ODEProblem(ode!, init, (0., 1), -1)
u = solve(ivp);
```

```{code-cell}
t = range(0, 0.75, 80)
U = reduce(hcat, extend(u(t)) for t in t)
contour(x, t, U';
    color=:blues,  clims=(0, 1), 
    xaxis=(L"x"),  yaxis=(L"t"),
    title="Advection with inflow BC")
```

可以看到，隆起平稳地从下风端离开计算区域。

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0, 1, 161) 
    plot(x, extend(u(t));
        label=@sprintf("t = %.4f", t), 
        xaxis=(L"x"),  yaxis=(L"u(x, t)", (0, 1)), 
        title="Advection equation with inflow BC",  dpi=150)
end
mp4(anim,"figures/advection-inflow.mp4")
```

![具有流入边界条件的平流](figures/advection-inflow.mp4)


如果不采用 $u(1,t)=0$，而改为施加下风边界条件 $u(0,t)=0$，那么只需更改内部节点的索引，并调整补入零值的位置。

```{code-cell}
interior = 2:m+1
extend = v -> [0; v]

init = @. exp( -80*(x[interior] - 0.5)^2 )
ivp = ODEProblem(ode!, init, (0., 0.25), -1)
u = solve(ivp);
```

```{code-cell}
:tags: hide-input
t = range(0, 0.2, 61)
U = reduce(hcat, extend(u(t)) for t in t)
contour(x, t, U'; 
    color=:redsblues,  clims=(-1, 1),
    xaxis=(L"x"),  yaxis=(L"t"), 
    title="Advection with outflow BC",  right_margin=3Plots.mm)
```

这一次，波峰一碰到边界，解就立刻爆掉了，因为边界处的要求彼此冲突。

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0, 0.2, 41) 
    plot(x, extend(u(t));
        label=@sprintf("t = %.4f", t),
        xaxis=(L"x"),  yaxis=(L"u(x,t)", (0, 1)), 
        title="Advection equation with outflow BC",  dpi=150)
end
mp4(anim,"figures/advection-outflow.mp4")
```
![具有流出边界条件的平流](figures/advection-outflow.mp4)

``````

### 12.3 @section-advection-absstab

(demo-absstab-advection-julia)=
``````{dropdown} @demo-absstab-advection
:open:
当 $c=1$ 时，特征值全为纯虚数。

```{code-cell}
:tags: hide-input
using Plots
x, Dₓ = FNC.diffper(40, [0, 1])
λ = eigvals(Dₓ);
scatter(real(λ), imag(λ);
    aspect_ratio = 1,  frame=:zerolines,
    xlabel="Re λ",  ylabel="Im λ", 
    title="Eigenvalues for pure advection",  legend=:none)
```

取时间步长 $\tau=0.1$，并与欧拉法和后向欧拉法的稳定区域进行比较（阴影部分表示稳定区域）：

```{code-cell}
:tags: hide-input
zc = @. cispi(2 * (0:360) / 360);     # points on |z|=1
z = zc .- 1;                          # shift left by 1
plot(Shape(real(z), imag(z)), color=RGB(.8, .8, 1))
ζ = 0.1 * λ
scatter!(real(ζ), imag(ζ);
    aspect_ratio=1,  frame=:zerolines,
    xaxis=("Re ζ", [-5, 5]),  yaxis=("Im ζ", [-5, 5]),
    title="Euler for advection")
```

对于欧拉法，显然无论取什么正实数 $\tau$，都无法让 $\zeta$ 的取值落入稳定区域。对于平流问题，任何不包含虚轴上任何点的稳定区域，都意味着该方法不合适。

```{code-cell}
:tags: hide-input
z = zc .+ 1;                        # shift circle right by 1
plot(Shape([-6, 6, 6, -6], [-6, -6, 6, 6]), color=RGB(.8, .8, 1))
plot!(Shape(real(z), imag(z)), color=:white)
scatter!(real(ζ), imag(ζ);
    aspect_ratio=1,  frame=:zerolines,
    xaxis=("Re ζ", [-5, 5]),  yaxis=("Im ζ", [-5, 5]),
    title="Backward Euler for advection")
```

A 稳定的后向欧拉法给出了完全相反的结论：无论时间步长 $\tau$ 取何值，它都绝对稳定。
``````

(demo-absstab-advdiff-julia)=
``````{dropdown} @demo-absstab-advdiff
:open:
当 $\epsilon\approx 0$ 时，平流-扩散算子的特征值接近虚轴；随着 $\epsilon$ 增大，特征值逐渐靠近负实轴。

```{code-cell}
:tags: hide-input
plt = plot(
    legend=:topleft,
    aspect_ratio=1,
    xlabel="Re λ",  ylabel="Im λ",
    title="Eigenvalues for advection-diffusion")
x, Dₓ, Dₓₓ = FNC.diffper(40, [0, 1]);
for ϵ in [0.001, 0.01, 0.05]
    λ = eigvals(-Dₓ + ϵ*Dₓₓ)
    scatter!(real(λ), imag(λ), m=:o, label="\\epsilon = $ϵ")
end
plt
```
``````

(demo-absstab-inflow-julia)=
``````{dropdown} @demo-absstab-inflow
:open:
删去最后一行和最后一列后，离散算子的所有特征值都落在复平面的左半平面内。

```{code-cell}
x, Dₓ, _ = FNC.diffcheb(40, [0, 1])
A = Dₓ[1:end-1, 1:end-1];     # delete last row and column
λ = eigvals(A);
```

```{code-cell}
:tags: hide-input

scatter(real(λ), imag(λ);
    m=3,  aspect_ratio=1,
    legend=:none,  frame=:zerolines,
    xaxis=([-300, 100], "Re λ"),  yaxis=("Im λ"),
    title="Eigenvalues of advection with zero inflow") 
```

注意，最右侧特征值的实部至多为

```{code-cell}
maximum(real(λ))
```

因此，当 $t\to\infty$ 时，所有解都会指数衰减至零。这与我们对解的观察一致：最终，所有东西都会流出计算区域。

``````

### 12.4 @section-advection-wave

(demo-wave-boundaries-julia)=
``````{dropdown} @demo-wave-boundaries
:open:

```{code-cell}
m = 200
x, Dₓ = FNC.diffcheb(m, [-1, 1]);
```

$u$ 的边界值已给定为零，因此它们不是常微分方程组中的未知量。根据需要，将这些值加上或删去即可。

```{code-cell}
extend = v -> [0; v; 0]
chop = u -> u[2:m];
```

下面的函数计算系统在内部节点处的时间导数。

```{code-cell}
ode = function(w, c, t)
    u = extend(w[1:m-1])
    z = w[m:2m]
    du_dt = Dₓ * z
    dz_dt = c^2 * (Dₓ * u)
    return [ chop(du_dt); dz_dt ]
end;
```

初始条件取为 $u$ 的一个单峰函数。

```{code-cell}
u_init = @. exp( -100*(x + 0.5)^2 )
z_init = -u_init
w_init = [ chop(u_init); z_init ];  
```

由于波动方程是双曲型方程，因此可以使用非刚性显式求解器。

```{code-cell}
using OrdinaryDiffEq, OrdinaryDiffEqLowOrderRK
IVP = ODEProblem(ode, w_init ,(0., 2.), 2)
w = solve(IVP, RK4());
```

我们只绘制原变量 $u$ 的结果。它在内部节点处的值对应复合变量 $\mathbf{w}$ 的索引 `1:m-1`。

```{code-cell}
using Plots
t = range(0, 2, 80)
U = [extend(w(t)[1:m-1]) for t in t]
contour(x, t, hcat(U...)';
    levels=24,
    color=:redsblues,  clims=(-1, 1),
    xlabel=L"x",  ylabel=L"t",
    title="Wave equation",  right_margin=3Plots.mm)
```

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0 ,2, 120)
    plot(x, extend(w(t)[1:m-1]);
        label=@sprintf("t=%.3f",t),
        xaxis=(L"x"),  yaxis=([-1, 1], L"u(x,t)"),
        dpi=150,  title="Wave equation")
end
mp4(anim, "figures/wave-boundaries.mp4")
```

![带边界的波动方程](figures/wave-boundaries.mp4)

原来的波峰分裂成两个振幅不同的部分，各以速度 $c=2$ 传播。它们彼此穿过，互不干扰。波峰遇到边界时会完全反射，但形状倒转。在时刻 $t=2$，解看起来与初始条件完全相同。

``````

(demo-wave-speed-julia)=
``````{dropdown} @demo-wave-speed
:open:
常微分方程组的实现需要稍作修改。

```{code-cell}
ode = function(w,c,t)
    u = extend(w[1:m-1])
    z = w[m:2m]
    du_dt = Dₓ*z
    dz_dt = c.^2 .* (Dₓ*u)
    return [ chop(du_dt); dz_dt ]
end;
```

通过初值问题求解器，将变化的波速作为额外参数传入。

```{code-cell}
c = @. 1 + (sign(x)+1)/2
IVP = ODEProblem(ode, w_init, (0., 5.), c)
w = solve(IVP, RK4());
```

```{code-cell}
t = range(0, 5, 80)
U = [extend(w(t)[1:m-1]) for t in t]
contour(x, t, hcat(U...)';
    color=:redsblues,  clims=(-1,1),
    levels=24,
    xlabel=L"x",  ylabel=L"t",
    title="Wave equation",
    right_margin=3Plots.mm
    )
```

```{code-cell}
:tags: hide-input, remove-output
anim = @animate for t in range(0,5,181)
    plot(Shape([-1, 0, 0, -1], [-1, -1, 1, 1]), color=RGB(.8, .8, .8), l=0, label="")
    plot!(x, extend(w(t, idxs=1:m-1));
        label=@sprintf("t=%.2f", t), 
        xaxis=(L"x"),  yaxis=([-1, 1], L"u(x,t)"),
        dpi=150,  title="Wave equation, variable speed")
end
mp4(anim, "figures/wave-speed.mp4")
```

![变速波动方程](figures/wave-speed.mp4)

每次波穿过 $x=0$ 处的界面，都会产生反射波和透射波。根据能量守恒，这两列波的振幅都小于入射波的振幅。
``````