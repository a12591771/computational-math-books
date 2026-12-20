---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 11 章

## 函数

(function-diffper-python)=
``````{dropdown} 周期边界条件下的微分矩阵
:open:
```{literalinclude} fncbook/fncbook/chapter11.py
:filename: diffper.py
:start-at: def diffper
:end-at: return x, Dx, Dxx
:language: python
:linenos: true
```
``````

(function-parabolic-python)=
``````{dropdown} 用线法求解抛物型偏微分方程
:open:
```{literalinclude} fncbook/fncbook/chapter11.py
:filename: parabolic.py
:start-at: def parabolic
:end-at: return x, lambda t
:language: python
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 11.1 @section-diffusion-blackscholes

(demo-blackscholes-solve-python)=
``````{dropdown} @demo-blackscholes-solve
:open:
考虑以下参数取值下的 Black–Scholes 问题：

```{code-cell}
Smax, T = 8, 6
K = 3
sigma = 0.06
r = 0.08
```

我们对空间和时间进行离散。

```{code-cell}
m = 200
h = Smax / m
x = h * arange(m+1)
n = 1000
tau = T / n
t = tau * arange(n+1)
lamb, mu = tau / h**2, tau / h
```

我们设定初始条件，然后向前推进时间。

```{code-cell}
V = zeros([m + 1, n + 1])
V[:, 0] = maximum(0, x - K)
for j in range(n):
    # Fictitious value from Neumann condition.
    Vfict = 2 * h + V[m-1, j]
    Vj = hstack([V[:, j], Vfict])
    # First row is zero by the Dirichlet condition.
    for i in range(1, m+1):
        diff1 = Vj[i+1] - Vj[i-1]
        diff2 = Vj[i+1] - 2 * Vj[i] + Vj[i-1]
        V[i, j+1] = (
            Vj[i]
            + (lamb * sigma**2 * x[i] ** 2 / 2) * diff2
            + (r * x[i] * mu) / 2 * diff1
            - r * tau * Vj[i]
        )
```

下面的图展示了每隔 250 个时间步得到的解。

```{code-cell}
select_times = 250 * arange(5)
show_times = t[select_times]

for j, col in enumerate(select_times):
    plot(x, V[:, col], label=f"t={show_times[j]:.1f}")

legend()
xlabel("stock price"),  ylabel("option value")
title("Black-Scholes solution");
```

```{index} Python; animation
```

另一种展示方式是播放解的动画。

```{code-cell}
:tags: remove-output
from matplotlib import animation
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(0, 8), ylim=(0, 6))
ax.grid()
ax.set_title("Black-Scholes solution")

line, = ax.plot([], [], '-', lw=2)
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

def animate(j):
    line.set_data(x, V[:, j])
    time_text.set_text(f"t = {t[j]:.2f}")
    return line, time_text

anim = animation.FuncAnimation(
    fig, animate, frames=range(0, n+1, 10), blit=True);
anim.save("black-scholes-6.mp4", fps=30)
close()
```

![Black–Scholes 解](black-scholes-6.mp4)

回想一下，时间变量实际上表示*距执行时刻的时间*，这样就不难理解这些结果。假设你离期权的执行时刻很近。如果当前股价是 $S=2$，那么股价最终高于执行价格 $K=3$ 的可能性不大，因此期权价值很低。另一方面，如果当前 $S=3$，那么期权很可能会在执行时刻被行使；要从中获利，你就需要支付相当于股价很大一部分的金额。随着距执行时刻的时间增加，人们预期股价更有可能有所上涨，因此在每个固定的 $S$ 处，期权的价值都会增大。 
``````

(demo-blackscholes-unstable-python)=
``````{dropdown} @demo-blackscholes-unstable
:open:
我们试着完全照搬 @demo-blackscholes-solve 中的做法，只把模拟时间延长到 $T=8$。

```{code-cell}
T = 8
n = 1000;  tau = T / n
t = tau * arange(n + 1)
lamb, mu = tau / h**2, tau / h

V = zeros([m+1, n+1])
V[:, 0] = maximum(0, x - K)
for j in range(n):
    # Fictitious value from Neumann condition.
    Vfict = 2 * h + V[m - 1, j]
    Vj = hstack([V[:, j], Vfict])
    # First row is zero by the Dirichlet condition.
    for i in range(1, m + 1):
        diff1 = Vj[i + 1] - Vj[i - 1]
        diff2 = Vj[i + 1] - 2 * Vj[i] + Vj[i - 1]
        V[i, j + 1] = (
            Vj[i]
            + (lamb * sigma**2 * x[i] ** 2 / 2) * diff2
            + (r * x[i] * mu) / 2 * diff1
            - r * tau * Vj[i]
        )

select_times = 250 * arange(5)
show_times = t[select_times]

for j, col in enumerate(select_times):
    plot(x, V[:, col], label=f"t={show_times[j]:.1f}")

legend()
xlabel("stock price")
ylim([0, 6]);  ylabel("option value")
title("Black-Scholes solution");
```

```{code-cell}
:tags: remove-output
from matplotlib import animation
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(0, 8), ylim=(0, 6))
ax.grid()
ax.set_title("Black-Scholes solution...?")

line, = ax.plot([], [], '-', lw=2)
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

def animate(j):
    line.set_data(x, V[:, j])
    time_text.set_text(f"t = {t[j]:.2f}")
    return line, time_text

anim = animation.FuncAnimation(
    fig, animate, frames=range(0, n+1), blit=True);
anim.save("black-scholes-8.mp4", fps=24)
close()
```

![Black–Scholes 解出现问题](black-scholes-8.mp4)

这个所谓的解简直荒谬！
``````

### 11.2 @section-diffusion-methodlines

(demo-methodlines-heatFE-python)=
``````{dropdown} @demo-methodlines-heatFE
:open:
我们来实现 {numref}`例 {number} <example-methodlines-heatFE>` 中的方法，采用二阶空间半离散。

```{code-cell}
m = 100
x, Dx, Dxx = FNC.diffper(m, [0, 1])

tfinal = 0.15  
n = 2400                 # number of time steps  
tau = tfinal / n         # time step
t = tau * arange(n+1)    # time values
```

接下来设置初始条件。它在数学上并非周期函数，但端点处的函数值和导数都很小，因此在数值计算中可以把它视为周期函数。

```{code-cell}
U = zeros([m, n+1])
U[:, 0] = exp(-60 * (x - 0.5) ** 2)
plot(x, U[:, 0])
xlabel("x");  ylabel("u(x,0)")
title("Initial condition");
```

欧拉时间步进在每个时间步都用 {eq}`Eulerxx` 中的常矩阵乘以解向量。由于该矩阵是稀疏的，我们会将它声明为稀疏矩阵，不过当 $m$ 这么小时，运行时间的节省可能并不明显。

```{code-cell}
import scipy.sparse as sp
I = sp.eye(m)
A = I + tau * sp.csr_array(Dxx)
for j in range(n):
    U[:, j+1] = A @ U[:, j]

plot(x, U[:, :31:10])
ylim([-0.25, 1])
xlabel("$x$");  ylabel("$u(x,t)$")
legend([f"$t={tj:.2e}$" for tj in t[:60:20]])
title("Heat equation by forward Euler");
```

从上面的结果可以看到，开始时一切似乎都很顺利：初始峰逐渐展宽、变矮。但随后解出现了非物理的增长。

```{code-cell}
:tags: hide-input
from matplotlib import animation
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(0, 1), ylim=(-1, 2))
ax.grid()

line, = ax.plot([], [], '-', lw=2)
ax.set_title("Heat equation by forward Euler")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

def animate(j):
    line.set_data(x, U[:, j])
    time_text.set_text(f"t = {t[j]:.2e}")
    return line, time_text

anim = animation.FuncAnimation(
    fig, animate, frames=range(0, 100), blit=True)
anim.save("diffusionFE.mp4", fps=24)
close()
```

![欧拉解的不稳定性](diffusionFE.mp4)

范数随时间呈指数增长。

```{code-cell}
M = abs(U).max(axis=0)  # max in each column
semilogy(t[:500], M[:500])
xlabel("$t$");  ylabel("$\\max_x |u(x,t)|$")
title("Nonphysical growth");
```
``````

(demo-methodlines-heatBE-python)=
``````{dropdown} @demo-methodlines-heatBE
:open:
现在我们对热方程使用后向欧拉法。从数学上看，这相当于乘以一个矩阵的*逆矩阵*；但在数值计算中，我们将其解释为求解一个线性系统。我们将沿用 @demo-methodlines-heatFE 中的设置。

```{code-cell}
from scipy.sparse.linalg import spsolve
B = sp.csr_matrix(I - tau * Dxx)
for j in range(n):
    U[:, j + 1] = spsolve(B, U[:, j])

plot(x, U[:, ::500])
xlabel("$x$")
ylabel("$u(x,t)$")
legend([f"$t={tj:.2g}$" for tj in t[::500]])
title("Heat equation by backward Euler");
```

```{code-cell}
:tags: hide-input
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(0, 1), ylim=(-0.25, 1))
ax.grid()

line, = ax.plot([], [], '-', lw=2)
ax.set_title("Backward Euler")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

anim = animation.FuncAnimation(
    fig, animate, frames=range(0, n+1, 20), blit=True)
anim.save("diffusionBE.mp4", fps=30)
close()
```

![稳定的后向欧拉解](diffusionBE.mp4)

这个解看起来符合物理规律：中心处的高浓度向外扩散，直到解基本变为常数。注意，解在整个过程中始终保持空间周期性。
``````
(demo-methodlines-auto-python)=
``````{dropdown} @demo-methodlines-auto
:open:
我们像之前一样，在 $x$ 方向设置半离散形式和初始条件。

```{code-cell}
m = 100
x, Dx, Dxx = FNC.diffper(m, [0, 1])
u0 = exp(-60 * (x - 0.5) ** 2)
```

不过，这次我们对初值问题 $\mathbf{u}'=\mathbf{D}_{xx}\mathbf{u}$ 使用标准求解器 `solve_ivp`。

```{code-cell}
from scipy.integrate import solve_ivp
tfinal = 0.05
f = lambda t, u: Dxx @ u
sol = solve_ivp(f, [0, tfinal], u0, method="RK45", dense_output=True)

t = linspace(0, 0.05, 5)
plot(x, sol.sol(t))
xlabel("$x$"),  ylabel("$u(x,t)$")
legend([f"$t={tj:.4g}$" for tj in t])
title("Heat equation by RK45");
```

解似乎是正确的。不过，考虑到解的变化如此平滑，自动选取的时间步数还是多得出奇。

```{code-cell}
print(f"RK45 took {len(sol.t) - 1} steps")
```

现在我们改用另一种求解器 `BDF`。

```{code-cell}
sol = solve_ivp(f, [0, tfinal], u0, method="BDF")
print(f"BDF took {len(sol.t) - 1} steps")
```

选取的步数减少了 20 倍！
``````

### 11.3 @section-diffusion-absstab
(demo-absstab-regions-python)=
``````{dropdown} @demo-absstab-regions
:open:
欧拉法和后向欧拉法用于求解 $\mathbf{u}'=\mathbf{D}_{xx}\mathbf{u}$。

```{code-cell}
m = 40
Dxx = FNC.diffper(m, [0, 1])[2]
```

这个矩阵的特征值均为实数且为负：

```{code-cell}
from scipy.linalg import eigvals
lamb = eigvals(Dxx)
plot(real(lamb), imag(lamb), "o")
xlabel("Re $\\lambda$")
ylabel("Im $\\lambda$")
title("Eigenvalues");
```

欧拉法在复平面上满足 $|\zeta+1| \le 1$ 的区域内绝对稳定：

```{code-cell}
:tags: hide-input
phi = 2 * pi * arange(361) / 360
z = exp(1j * phi) - 1  # unit circle shifted to the left by 1

fill(real(z), imag(z), color=(0.8, 0.8, 1))
xlabel("Re $\\lambda$")
ylabel("Im $\\lambda$")
axis("equal")
title("Stability region");
```

为了进入这个区域，我们必须找到 $\tau$，使得对所有特征值 $\lambda$ 都有 $\lambda \tau > -2$。这给出了 $\tau$ 的上界。

```{code-cell}
lambda_min = min(real(lamb))
max_tau = -2 / lambda_min
print(f"predicted max time step is {max_tau:.3e}")
```

这里我们绘出了所得的 $\zeta=\lambda \tau$ 的取值。

```{code-cell}
zeta = lamb * max_tau
fill(real(z), imag(z), color=(0.8, 0.8, 1))
plot(real(zeta), imag(zeta), "o")
xlabel("Re $\\lambda$")
ylabel("Im $\\lambda$")
axis("equal")
title("Stability region and $\zeta$ values");
```

对于后向欧拉法，稳定区域为 $|\zeta-1|\ge 1$。由于这些值全都位于负实轴上，因此无论选择什么 $\tau$，所有 $\zeta$ 值都会落在该区域内。

```{code-cell}
:tags: hide-input
fill([-6, 6, 6, -6], [-6, -6, 6, 6], color=(0.8, 0.8, 1))
z = exp(1j * phi) + 1
# unit circle shifted right by 1
fill(real(z), imag(z), color="w")

plot(real(zeta), imag(zeta), "o")
axis([-4, 2, -3, 3])
axis("equal")
xlabel("Re $\\lambda$")
ylabel("Im $\\lambda$")
title("Stability region and $\\zeta$ values");
```
``````


### 11.4 @section-diffusion-stiffness
(demo-stiffness-oregon-python)=
``````{dropdown} @demo-stiffness-oregon
:open:
在 {numref}`例 {number} <example-stiffness-oregon>` 中，我们推导了 Oregonator 模型的雅可比矩阵。下面给出该常微分方程的一个数值解。

```{code-cell}
:tags: hide-input
from scipy.integrate import solve_ivp
q, s, w = (8.375e-6, 77.27, 0.161)

def ode(t, u):
    return array(
        [
            s * (u[1] - u[0] * u[1] + u[0] - q * u[0]**2),
            (-u[1] - u[0] * u[1] + u[2]) / s,
            w * (u[0] - u[2]),
        ]
    )

u0 = array([1.0, 2.0, 3.0])
tspan = (0, 500)
start = timer()
sol = solve_ivp(ode, tspan, u0, method="BDF")
semilogy(sol.t, sol.y.T)
xlabel("$t$"),  ylabel("$u(t)$")
title("Oregonator");
```

对于数值解的每一个取值，我们都可以计算雅可比矩阵的特征值。这里我们在复平面上绘出了所有这些特征值。

```{code-cell}
:tags: hide-input
J = lambda u: array(
    [
        [-s * (u[1] + 1 - 2 * q * u[0]), s * (1 - u[0]), 0],
        [-u[1] / s, (-1 - u[0]) / s, 1 / s],
        [w, 0, -w],
    ]
)

from scipy.linalg import eigvals

lamb = array([eigvals(J(u)) for u in sol.y.T])
ax = figure().add_subplot(projection='3d')
for i in range(3):
    ax.plot(real(lamb[:, i]), imag(lamb[:, i]), sol.t, ".")
ax.set_xlabel("Re $\\lambda$")
ax.set_ylabel("Im $\\lambda$")
ax.set_zlabel("$t$")
ax.set_title("Oregonator eigenvalues");
```

可以看到，有一个特征值在负实轴上跨越了很大的范围，并主导着稳定性方面的考量。
``````

(demo-stiffness-explicit-python)=
``````{dropdown} @demo-stiffness-explicit
:open:
`BDF` 求解器适用于刚性问题；从 @demo-stiffness-oregon 求解 Oregonator 模型时，它所需的时间步数很少。

```{code-cell}
tspan = (0, 25)
start = timer()
sol = solve_ivp(ode, tspan, u0, method="BDF")
print(f"stiff solver took {timer() - start:.3f} seconds with {len(sol.t) - 1} time steps")
```

但如果我们对这个问题应用 {numref}`函数 {number} <function-rk23>`，步长就会缩小到足以应对那个较大的负特征值。

```{code-cell}
start = timer()
t, u = FNC.rk23(ode, tspan, u0, 1e-6)
print(f"rk23 solver took {timer() - start:.3f} seconds with {len(t) - 1} time steps")
```

从雅可比矩阵的特征值出发，将它们乘以局部时间步长，就能得到有效的 $\zeta(t)$。下图绘出了各个时间层上的 $\zeta(t)$，并按对角化系统的各个分量着色。

```{code-cell}
:tags: hide-input
zeta = zeros([len(t)- 1, 3]) + 0j    # complex array
for i in range(len(t) - 1):
    dt = t[i+1] - t[i]
    lamb = eigvals(J(u[:, i]))
    zeta[i] = lamb * dt
plot(real(zeta), imag(zeta), ".")
axis("equal")
xlabel("Re $\\zeta$")
ylabel("Im $\\zeta$")
title("Oregonator stability");
```

粗略地说，$\zeta$ 值都落在 {numref}`figure-stabreg_bd_rk` 中的 RK2 稳定域内或其附近。它们偶尔偏离稳定域是可能的，但如果反复在这种情况下进行时间步进，就会导致不稳定。

``````

### 11.5 @section-diffusion-boundaries
(demo-boundaries-heat-python)=
``````{dropdown} @demo-boundaries-heat
:open:
首先，我们定义 PDE 及各个边界条件对应的函数。

```{code-cell}
phi = lambda t, x, u, ux, uxx: uxx
ga = lambda u, ux: u
gb = lambda u, ux: u - 2
```

接下来，我们编写一个函数来定义初始条件。这个初始条件严格满足边界条件。

```{code-cell}
init = lambda x: 1 + sin(pi * x/2) + 3 * (1 - x**2) * exp(-4*x**2)
```

现在，我们可以用 {numref}`函数 {number} <function-parabolic>` 求解这个问题。

```{code-cell}
x, u = FNC.parabolic(phi, (-1, 1), 60, ga, gb, (0, 0.75), init)

for t in arange(0,0.5,0.1):
    plot(x, u(t), label=f"t={t:.2f}")
xlabel("$x$"),  ylabel("$u(x,t)$")
legend()
title("Heat equation with Dirichlet boundaries");
```

```{code-cell}
:tags: hide-input
from matplotlib import animation
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(-1, 1), ylim=(0, 4.2))

line, = ax.plot([], [], '-')
ax.set_title("Heat equation with Dirichlet boundaries")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

def animate(t):
    line.set_data(x, u(t))
    time_text.set_text(f"t = {t:.2e}")
    return line, time_text

anim = animation.FuncAnimation(
    fig, animate, frames=linspace(0, 0.75, 201), blit=True)
anim.save("boundaries-heat.mp4", fps=30)
close()
```
![具有狄利克雷边界条件的热方程](boundaries-heat.mp4)

``````


(demo-boundaries-bratu-python)=
``````{dropdown} @demo-boundaries-bratu
:open:

```{code-cell}
phi = lambda t, x, u, ux, uxx: u**2 + uxx
ga = lambda u, ux: u
gb = lambda u, ux: ux
init = lambda x: 400 * x**4 * (1 - x)**2
x, u = FNC.parabolic(phi, (0, 1), 60, ga, gb, (0, 0.1), init);
```

```{code-cell}
:tags: hide-input
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(0, 1), ylim=(0, 10))

line, = ax.plot([], [], '-')
ax.set_title("Heat equation with source")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

anim = animation.FuncAnimation(
    fig, animate, frames=linspace(0, 0.1, 101), blit=True)
anim.save("boundaries-source.mp4", fps=30)
close()
```

![含源项的热方程](boundaries-source.mp4)
``````

(demo-boundaries-bs-python)=
``````{dropdown} @demo-boundaries-bs
:open:

```{code-cell}
K = 3;  sigma = 0.06;  r = 0.08;  Smax = 8;
phi = lambda t, x, u, ux, uxx: sigma**2/2 * (x**2 * uxx) + r*x*ux - r*u
ga = lambda u, ux: u
gb = lambda u, ux: ux - 1
```

```{code-cell}
u0 = lambda x: maximum(0, x - K)
x, u = FNC.parabolic(phi, (0, Smax), 80, ga, gb, (0, 15), u0);
```

```{code-cell}
:tags: hide-input
fig = figure()
ax = fig.add_subplot(autoscale_on=False, xlim=(0, Smax), ylim=(-0.5, 8))

line, = ax.plot([], [], '-')
ax.set_title("Black–Scholes equation with boundaries")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)

anim = animation.FuncAnimation(
    fig, animate, frames=linspace(0, 15, 151), blit=True)
anim.save("boundaries-bs.mp4", fps=30)
close()
```
![具有边界条件的 Black–Scholes 方程](boundaries-bs.mp4)

回忆一下，$u$ 表示看涨期权的价值，时间从执行时刻向过去倒推。期限越长，由于预期股价会上涨，期权的价值就越高。
``````