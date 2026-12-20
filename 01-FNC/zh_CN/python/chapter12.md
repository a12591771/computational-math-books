---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 12 章

## 示例

```{code-cell}
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 12.1 @section-advection-traffic

(demo-traffic-advection-python)=
``````{dropdown} @demo-traffic-advection
:open:

 在下面的定义中，我们允许将速度 $c$ 指定为 `ODEProblem` 的参数。

```{code-cell}
x, Dx, Dxx = FNC.diffper(300, [-4, 4])
f = lambda t, u: -c * (Dx @ u)
```

下面的初始条件在数学上并非周期函数，但偏差小于机器精度。我们指定 RK4 作为求解器。  

```{code-cell}
from scipy.integrate import solve_ivp
u_init = 1 + exp(-3 * x**2)
c = 2
sol = solve_ivp(f, [0, 3.0], u_init, method="Radau", dense_output=True)
```

```{code-cell}
:tags: hide-input
for t in arange(0, 3, 2/3):
    plot(x, sol.sol(t), label=f"t = {t:.1f}")
legend()
xlabel("$x$"),  ylabel("$u(x,t)$")
title("Advection with periodic boundary");
```

动画很好地展示了解的变化。波峰以速度 2 向右移动；由于周期条件，它从右侧移出后会从左侧重新进入。 

```{code-cell}
:tags: hide-input
from matplotlib import animation
fig, ax = subplots()
curve = ax.plot(x, u_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

ax.set_xlabel("$x$")
ax.set_ylabel("$u(x,t)$")
ax.set_ylim(0.9, 2.1)
ax.set_title("Advection equation with periodic boundary")

def snapshot(t):
    curve.set_ydata(sol.sol(t))
    time_text.set_text(f"t = {t:.2f}")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 3, 201)
    )
anim.save("advection-periodic.mp4", fps=30)
close()
```

![周期边界下的平流](advection-periodic.mp4)

``````

(demo-traffic-solve-python)=
``````{dropdown} @demo-traffic-solve
:open:
下面给出定义该问题所需的参数和函数。 

```{code-cell}
rho_c = 1080
rho_m = 380
q_m = 10000
Q0prime = (
    lambda rho: q_m
    * 4
    * rho_c**2
    * (rho_c - rho_m)
    * rho_m
    * (rho_m - rho)
    / (rho * (rho_c - 2 * rho_m) + rho_c * rho_m) ** 3
)
```

这里我们在 $m=800$ 个点上构造离散化。

```{code-cell}
x, Dx, Dxx = FNC.diffper(800, [0, 4])
```

接下来，我们定义由线法得到的常微分方程。

```{code-cell}
ode = lambda t, rho: -Q0prime(rho) * (Dx @ rho) + ep * (Dxx @ rho)
```

第一个初始条件的密度适中，并带有一个小波峰。由于存在扩散，我们对这个初值问题使用刚性求解器。

```{code-cell}
rho_init = 400 + 10 * exp(-20 * (x - 3) ** 2)
ep = 0.02
sol = solve_ivp(ode, [0, 1.0], rho_init, method="Radau", dense_output=True)
```

```{code-cell}
:tags: hide-input
for t in linspace(0, 1, 6):
    plot(x, sol.sol(t), label=f"t = {t:.1f}")

xlabel("$x$"),  ylabel("car density")
legend(),  title("Traffic flow");
```

波峰沿道路缓慢向后移动，同时逐渐扩散，并因扩散作用而渐渐消失。

```{code-cell}
:tags: hide-input
fig, ax = subplots()
curve = ax.plot(x, rho_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$")
ax.set_ylabel("density")
ax.set_ylim(400, 410)
ax.set_title("Traffic flow")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 1, 101)
    )
anim.save("traffic-small.mp4", fps=30)
close()
```

![交通流模拟](traffic-small.mp4)

现在我们使用带有较大波峰的初始条件。注意，这个解的 $y$ 轴刻度与前一个解大不相同。

```{code-cell}
rho_init = 400 + 80 * exp(-16 * (x - 3) ** 2)
sol = solve_ivp(ode, [0, 0.5], rho_init, method="Radau", dense_output=True)
```

```{code-cell}
:tags: hide-input
for t in linspace(0, 0.5, 6):
    plot(x, sol.sol(t), label=f"t = {t:.1f}")

xlabel("$x$"),  ylabel("car density")
legend(),  title("Traffic jam");
```

```{code-cell}
:tags: hide-input
fig, ax = subplots()
curve = ax.plot(x, rho_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$")
ax.set_ylabel("density")
ax.set_ylim(400, 480)
ax.set_title("Traffic jam")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 0.5, 101)
    )
anim.save("traffic-jam.mp4", fps=30)
close()
```

![交通拥堵模拟](traffic-jam.mp4)

在这种情况下，密度凸起沿道路向后传播。它在迎着来车的一侧变得更陡，而在另一侧下降得慢得多。驾驶员会感受到密度骤然升高，随后密度缓慢下降，车速也随之逐渐提高。（还可以看到一些短暂的高频振荡。正如本章稍后在较简单的情形中将讨论的那样，这些振荡由不稳定性引起。）

``````

### 12.2 @section-advection-upwind
(demo-upwind-cfl-python)=
``````{dropdown} @demo-upwind-cfl
:open:
在时间推进时，我们使用自适应显式方法 `RK45`。

```{code-cell}
from scipy.integrate import solve_ivp
x, Dx, Dxx = FNC.diffper(400, [0, 1])
u_init = exp(-80 * (x - 0.5) ** 2)
c = 2
ode = lambda t, u: -c * (Dx @ u)
sol = solve_ivp(ode, (0, 2), u_init, method="RK45", dense_output=True)
u = sol.sol
```

```{code-cell}
:tags: hide-input
t = linspace(0, 2, 81)
U = vstack([u(tj) for tj in t])
contour(x, t, U, levels=arange(0.15, 1.0, 0.2))
xlabel("$x$"),  ylabel("$t$")
title("Linear advection");
```

从上面的时空图可以看到，初始波峰以恒定速度向右传播。每经过 $t=1/2$ 的整数倍时间，它就会完整地穿过一次计算区域。 

如果把 $h$ 缩小一半（也就是把 $m$ 加倍），那么根据 CFL 条件，时间步长也应缩小一半。

```{code-cell}
print(f"{len(sol.t) - 1} time steps taken for m = 400")

x, Dx, Dxx = FNC.diffper(800, [0, 1])
u_init = exp(-80 * (x - 0.5) ** 2)
sol = solve_ivp(ode, (0, 2), u_init, method="RK45", dense_output=True)
print(f"{len(sol.t) - 1} time steps taken for m = 800")
```
``````

(demo-upwind-direction-python)=
``````{dropdown} @demo-upwind-direction
:open:
如果在区间 $[0,1]$ 上以速度 $c=-1$ 求解平流方程，那么右边界就是迎风边界（流入边界）。因此，一个适定的边界条件是 $u(1,t)=0$。

我们将仿照{numref}`函数 {number} <function-parabolic>`构造解。由于 $u(x_m,t)=0$，我们定义关于 $\mathbf{v}$ 的常微分方程内部问题 {eq}`mol-interior`，其中不包含 $u_m$。每次计算 $\mathbf{v}'$ 时，都必须先把数据延拓回 $x_m$ 处。

```{code-cell}
m = 80
x, Dx, Dxx = FNC.diffmat2(m, [0, 1])

chop = lambda u : u[:-1]
extend = lambda v: hstack([v, 0])

ode = lambda t, v: -c * chop( Dx @ extend(v) )
c = -1
```

现在，我们求解一个初始条件为单个波峰的情形。

```{code-cell}
u_init = exp(-80 * (x - 0.5) ** 2)
sol = solve_ivp(ode, (0, 1), chop(u_init), method="RK45", dense_output=True)
u = lambda t: extend(sol.sol(t))
```

```{code-cell}
t = linspace(0, 1, 80)
U = [u(tj) for tj in t]
contour(x, t, U, levels=arange(0.15, 1.0, 0.2))
xlabel("$x$"),  ylabel("$t$")
title("Advection with inflow BC");
```

我们看到，波峰平稳地从顺风端离开计算区域。

```{code-cell}
:tags: hide-input
from matplotlib import animation
fig, ax = subplots()
curve = ax.plot(x, u_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$")
ax.set_ylabel("$u(x,t)$")
ax.set_ylim(-0.1, 1.1)
ax.set_title("Advection with inflow BC")

def snapshot(t):
    curve.set_ydata(u(t))
    time_text.set_text(f"t = {t:.2f}")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 1, 101)
    )
anim.save("advection-inflow.mp4", fps=30)
close()
```

![带流入边界条件的平流](advection-inflow.mp4)

如果不施加 $u(1,t)=0$，而是试图施加顺风边界条件 $u(0,t)=0$，那么只需更改内部节点的索引，并调整零值的添加位置。

```{code-cell}
chop = lambda u : u[1:]
extend = lambda v: hstack([0, v])

sol = solve_ivp(ode, (0, 1), chop(u_init), method="RK45", dense_output=True)
u = lambda t: extend(sol.sol(t))
```

```{code-cell}
:tags: hide-input
U = [u(tj) for tj in t]
clf
contour(x, t, U, levels=arange(0.15, 1.0, 0.2))
xlabel("$x$"),  ylabel("$t$")
title("Outflow boundary condition");
```

这一次，波峰一碰到边界，解就会发散，因为边界处的要求彼此冲突。

```{code-cell}
:tags: hide-input
fig, ax = subplots()
curve = ax.plot(x, u_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$")
ax.set_ylabel("$u(x,t)$")
ax.set_ylim(-0.1, 1.1)
ax.set_title("Advection with outflow BC")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 0.5, 51)
    )
anim.save("advection-outflow.mp4", fps=30)
close()
```

![对流方程的流出边界条件](advection-outflow.mp4)
``````

### 12.3 @section-advection-absstab

(demo-absstab-advection-python)=
``````{dropdown} @demo-absstab-advection
:open:
当 $c=1$ 时，特征值全是纯虚数。

```{code-cell}
:tags: hide-input
from scipy.linalg import eigvals
x, Dx, Dxx = FNC.diffper(40, [0, 1])
lamb = eigvals(Dx)

plot(real(lamb), imag(lamb), "o")
axis([-40, 40, -40, 40])
axis("equal")
title("Eigenvalues for pure advection");
```

取时间步长 $\tau=0.1$，并与欧拉法和后向欧拉法的稳定域（图中阴影部分）进行比较：

```{code-cell}
:tags: hide-input
zc = exp(2j * pi * arange(361) / 360)
# points on |z|=1

z = zc - 1    # shift circle left by 1
fill(real(z), imag(z), color=(0.8, 0.8, 1))
plot(real(0.1 * lamb), imag(0.1 * lamb), "o")
axis([-5, 5, -5, 5]),  axis("equal")
title("Euler");
```

对于欧拉法，很明显，无论取哪个 $\tau>0$，都无法让 $\zeta$ 的取值落在稳定域内。任何稳定域都不包含虚轴的数值方法，都不适合求解对流方程。

```{code-cell}
:tags: hide-input
z = zc + 1    # shift circle right by 1
fill([-6, 6, 6, -6], [-6, -6, 6, 6], color=(0.8, 0.8, 1))
fill(real(z), imag(z), color="w")
plot(real(0.1 * lamb), imag(0.1 * lamb), "o")
axis([-5, 5, -5, 5])
axis("equal")
title("Backward Euler");
```

A 稳定的后向欧拉法则给出完全相反的结论：无论时间步长 $\tau$ 取何值，它都绝对稳定。
``````

(demo-absstab-advdiff-python)=
``````{dropdown} @demo-absstab-advdiff
:open:
当 $\epsilon\approx 0$ 时，对流—扩散方程的特征值接近虚轴；随着 $\epsilon$ 增大，特征值逐渐靠近负实轴。

```{code-cell}
:tags: hide-input
x, Dx, Dxx = FNC.diffper(40, [0, 1])
for ep in [0.001, 0.01, 0.05]:
    lamb = eigvals(-Dx + ep * Dxx)
    plot(real(lamb), imag(lamb), "o", label=f"epsilon={ep:.1g}")
axis("equal")
legend()
title("Eigenvalues for advection-diffusion");
```
``````

(demo-absstab-inflow-python)=
``````{dropdown} @demo-absstab-inflow
:open:
删除最后一行和最后一列后，离散问题的所有特征值都落在复平面的左半部。 

```{code-cell}
from scipy.linalg import eigvals
x, Dx, Dxx = FNC.diffcheb(40, [0, 1])
A = -Dx[1:, 1:]  # leave out first row and column

lamb = eigvals(A)
plot(real(lamb), imag(lamb), "o")
xlim(-300, 100),  axis("equal"),  grid(True)
title("Eigenvalues of advection with zero inflow");
```

注意，最右侧特征值的实部至多为

```{code-cell}
print(f"rightmost extent of eigenvalues: {max(real(lamb)):.3g}")
```

因此，所有解都会随 $t\to\infty$ 指数衰减至零。这与我们对解的观察一致：最终，所有东西都会流出计算区域。

``````

### 12.4 @section-advection-wave

(demo-wave-boundaries-python)=
``````{dropdown} @demo-wave-boundaries
:open:

```{code-cell}
m = 200
x, Dx, Dxx = FNC.diffmat2(m, [-1, 1])
```

$u$ 的边界值已给定为零，因此它们不是常微分方程组中的未知量。我们只需按需要将这些值加入或移除。

```{code-cell}
chop = lambda u: u[1:-1]
extend = lambda v: hstack([0, v, 0])
```

下面的函数计算系统在内点处的时间导数。

```{code-cell}
def dw_dt(t, w):
    u = extend(w[:m-1])
    z = w[m-1:]
    du_dt = Dx @ z
    dz_dt = c**2 * (Dx @ u)
    return hstack([chop(du_dt), dz_dt])
```

初始条件取为一个单峰函数 $u$。

```{code-cell}
u_init = exp(-100 * x**2)
z_init = -u_init
w_init = hstack([chop(u_init), z_init])
```

由于波动方程是双曲型方程，我们可以使用非刚性显式求解器。

```{code-cell}
from scipy.integrate import solve_ivp
c = 2
sol = solve_ivp(dw_dt, (0, 2), w_init, dense_output=True)
u = lambda t: extend(sol.sol(t)[:m-1])   # extract the u component
```

我们只绘制原变量 $u$ 的结果。它在内点处的取值对应复合变量 $\mathbf{w}$ 的索引 `1:m-1`。

```{code-cell}
t = linspace(0, 2, 80)
U = [u(tj) for tj in t]
contour(x, t, U, levels=24, cmap="RdBu", vmin=-1, vmax=1)
xlabel("$x$"),  ylabel("$t$")
title("Wave equation with boundaries");
```

```{code-cell}
:tags: hide-input
from matplotlib import animation
fig, ax = subplots()
curve = ax.plot(x, u_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$")
ax.set_ylabel("$u(x,t)$")
ax.set_ylim(-1.05, 1.05)
ax.set_title("Wave equation with boundaries")

def snapshot(t):
    curve.set_ydata(u(t))
    time_text.set_text(f"t = {t:.2f}")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 2, 161)
    )
anim.save("wave-boundaries.mp4", fps=30)
close()
```

![带边界的波动方程](wave-boundaries.mp4)

原来的单峰波分裂成两个振幅不同的波包，各以速度 $c=2$ 传播。它们彼此穿过，互不干扰。波包遇到边界时会完全反射，但形状上下颠倒。在时刻 $t=2$，解看起来与初始条件完全相同。

``````

(demo-wave-speed-python)=
``````{dropdown} @demo-wave-speed
:open:
变量波速设定为可重复使用

```{code-cell}
m = 120
x, Dx, Dxx = FNC.diffcheb(m, [-1, 1])
c = 1 + (sign(x) + 1) / 2
u_init = exp(-100 * x**2)
z_init = -u_init
w_init = hstack([chop(u_init), z_init])

sol = solve_ivp(dw_dt, (0, 5), w_init, dense_output=True, method="Radau")
u = lambda t: extend(sol.sol(t)[:m-1])
```

```{code-cell}
t = linspace(0, 5, 150)
U = [u(tj) for tj in t]
contour(x, t, U, levels=24, cmap="RdBu", vmin=-1, vmax=1)
xlabel("$x$"),  ylabel("$t$")
title("Wave equation with variable speed");
```

```{code-cell}
:tags: hide-input
fig, ax = subplots()
curve = ax.plot(x, u_init)[0]
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$")
ax.set_ylabel("$u(x,t)$")
ax.set_ylim(-1.05, 1.05)
ax.set_title("Wave equation with variable speed")

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 5, 251)
    )
anim.save("wave-speed.mp4", fps=30)
close()
```

![变波速下的波动方程](wave-speed.mp4)

每次波穿过 $x=0$ 处的界面时，都会产生一个反射波和一个透射波。根据能量守恒，它们的振幅都小于入射波。
``````