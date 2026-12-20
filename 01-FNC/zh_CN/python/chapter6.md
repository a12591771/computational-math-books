---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 6 章

## 函数

(function-euler-python)=
``````{dropdown} 初值问题的欧拉法
:open:
```{literalinclude} fncbook/fncbook/chapter06.py
:filename: euler.py
:start-at: def euler
:end-at: return t
:language: python
:linenos: true
```
``````

(function-ie2-python)=
``````{dropdown} 初值问题的改进欧拉法
:open:
```{literalinclude} fncbook/fncbook/chapter06.py
:filename: ie2.py
:start-at: def ie2
:end-at: return t
:language: python
:linenos: true
```
``````

(function-rk4-python)=
``````{dropdown} 初值问题的四阶 Runge–Kutta 法
:open:
```{literalinclude} fncbook/fncbook/chapter06.py
:filename: rk4.py
:start-at: def rk4
:end-at: return t
:language: python
:linenos: true
```
``````

(function-rk23-python)=
``````{dropdown} 基于嵌入式 RK 公式的自适应初值问题求解器
:open:
```{literalinclude} fncbook/fncbook/chapter06.py
:filename: rk23.py
:start-at: def rk23
:end-at: return
:language: python
:linenos: true
```
::::{admonition} 关于代码
:class: dropdown
第 19 行的检查 `t[i]+h==t[i]` 用于检测 $h$ 是否已经小到无法改变 $t_i$ 的浮点数值。这可能意味着底层精确解在 $t=t_i$ 附近存在奇点；但无论如何，求解器都必须使用 `break` 语句退出循环并停止运行。

第 30 行使用绝对容差和相对容差的组合来判断解值是否可接受，参见 {eq}`absreltolerance`。第 41--43 行略微低估步长因子 $q$，并限制步长的大幅增加，因为拒绝一个步长的代价很高；随后，我们还要确保最后一步不会越过定义域的终点。

最后，第 37 行利用了 BS23 公式的一项微妙性质，称为“首末相同”（first same as last，FSAL）。
虽然 {eq}`bs23` 需要四个阶段才能得到一对二阶和三阶估计，但从 $t_i$ 推进到 $t_{i+1}$ 时计算出的最后一个阶段，与从 $t_{i+1}$ 推进到 $t_{i+2}$ 时所需的第一个阶段完全相同。把 `s₄` 重新用作下一轮的 `s₁`，就能省去一次阶段计算；因此，每个成功步只需计算三次 $f$。
::::

``````

(function-ab4-python)=
``````{dropdown} 初值问题的四阶 Adams–Bashforth 公式
:open:
```{literalinclude} fncbook/fncbook/chapter06.py
:filename: ab4.py
:start-at: def ab4
:end-at: return t
:language: python
:linenos: true
```
::::{admonition} 关于代码
:class: dropdown
第 15 行将 `σ` 设为 AB4 的生成多项式 $\sigma(z)$ 的系数。第 19--21 行在时间区间 $a \le t \le a+3 h$ 上设置初值问题，调用 `rk4` 以步长 $h$ 求解，并用所得结果填入解的前四个值。随后，第 24 行计算向量 $[f_2,f_1,f_0]$。

第 28 行根据最近一次的解值和时间计算 $f_i$。计算结果放入 `f` 的第一个位置，后面接上此前最近的三个值。这四个值正是 {eq}`ab4` 中出现的值。每个具体的 $f_i$ 值从 `f` 的开头开始，经过三次迭代后依次移过向量中的每个位置，随后便被丢弃。
::::
``````

(function-am2-python)=
``````{dropdown} 二阶 Adams–Moulton（梯形）公式求解初值问题
:open:
```{literalinclude} fncbook/fncbook/chapter06.py
:filename: am2.py
:start-at: def am2
:end-at: return t
:language: python
:linenos: true
```
::::{admonition} 关于代码
:class: dropdown
第 22–23 行定义函数 $\mathbf{g}$，并调用 `levenberg` 求新的解值；初始值取欧拉法走半步得到的结果。稳健的代码应当处理 `levenberg` 未能收敛的情况，但为简洁起见，这里略过了这个问题。
::::
``````

## 例子

```{code-cell} ipython3
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 6.1 @section-ivp-basics

(demo-basics-first-python)=
``````{dropdown} @demo-basics-first
:open:
下面我们用 `scipy.integrate` 中的 `solve_ivp` 来定义并求解初值问题

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

要为 $u(t)$ 建立一个初值问题，我们必须提供一个计算 $u'$ 的函数、$u$ 的初值，以及 $t$ 所在区间的两个端点。

```{index} ! Python; solve_ivp
```

```{code-cell}
f = lambda t, u: sin((t + u) ** 2)
tspan = [0.0, 4.0]
u0 = array([-1.0])
```

请注意，尽管这里讨论的是标量函数 $u(t)$ 的问题，我们仍须将初始条件设为一个单分量向量。

```{code-cell}
from scipy.integrate import solve_ivp
sol = solve_ivp(f, tspan, u0)
```

所得的解对象有 `t` 和 `y` 两个字段，分别存放自变量和因变量的值；无论我们在自己的代码中使用什么变量名，这两个字段名都不变。

```{code-cell}
print("t shape:", sol.t.shape)
print("u shape:", sol.y.shape)
plot(sol.t, sol.y[0, :], "-o")
xlabel("$t$"), ylabel("$u(t)$")
title(("Solution of $u' = sin((t+u)^2)$"));
```

如上所示，计算得到的解在足够多的点上并没有取值，因此图像不够平滑。我们可以指定希望输出解值的时刻。

```{code-cell}
sol = solve_ivp(f, tspan, u0, t_eval=linspace(0, 4, 200))
plot(sol.t, sol.y[0, :], "-")
xlabel("$t$"), ylabel("$u(t)$")
title(("Solution of $u' = sin((t+u)^2)$"));
```

另一种选择是启用插值，以便事后在任意位置计算解值：

```{code-cell}
sol = solve_ivp(f, tspan, u0, dense_output=True)
for t in linspace(0, 4, 6):
    print(f"u({t:.2f}) = {sol.sol(t)[0]:.4f}")
```
``````

(demo-basics-sing-python)=
``````{dropdown} @demo-basics-sing
:open:

方程 $u'=(u+t)^2$ 给我们带来了一些麻烦。
```{tip}
:class: dropdown
调用 `solve_ivp` 后，最好检查一下 `sol.success`。如果它的值为 `False`，那么解可能不可靠。
```

```{code-cell}
f = lambda t, u: (t + u) ** 2
sol = solve_ivp(f, [0.0, 1.0], [1.0])
if not sol.success:
    print(sol.message)
```

收到的警告信息可能意味着问题的表述有误。但如果各项都处理正确，这说明解可能无法延续到所示时刻之后。非线性常微分方程中确实可能出现这种情况。

```{code-cell}
semilogy(sol.t, sol.y[0, :])
xlabel("$t$")
ylabel("$u(t)$")
title(("Blowup in finite time"));
```
``````

(demo-basics-cond-python)=
``````{dropdown} @demo-basics-cond
:open:
考虑常微分方程 $u'=u$ 和 $u'=-u$。两种情况下都有 $\partial f/\partial u = \pm 1$，因此 @theorem-depIC 给出的条件数上界在两个问题中都是 $e^{b-a}$。不过，这两个问题的表现很不一样。对于指数增长的情形 $u'=u$，这个上界就是真正的条件数。

```{code-cell}
t = linspace(0, 3, 200)
u = array([exp(t) * u0 for u0 in [0.7, 1, 1.3]])
plot(t, u.T)
xlabel("$t$")
ylabel("$u(t)$")
title(("Exponential divergence of solutions"));
```

而对于 $u'=-u$，各个解实际上会随着时间推移而逐渐靠近。

```{code-cell}
t = linspace(0, 3, 200)
u = array([exp(-t) * u0 for u0 in [0.7, 1, 1.3]])
plot(t, u.T)
xlabel("$t$")
ylabel("$u(t)$")
title(("Exponential convergence of solutions"));
```

在这种情况下，实际条件数为 1，因为解之间的初始差异是整个时间区间内最大的。因此，指数增长的上界 $e^{b-a}$ 严重高估了实际条件数。
``````

### 6.2 @section-ivp-euler
(demo-euler-converge-python)=
``````{dropdown} @demo-euler-converge
:open:
我们考虑初值问题

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

```{code-cell}
f = lambda t, u: sin((t + u) ** 2)
tspan = [0.0, 4.0]
u0 = -1.0
t, u = FNC.euler(f, tspan, u0, 20)

fig, ax = subplots()
ax.plot(t, u[0, :], "-o", label="$n=20$")
xlabel("$t$"), ylabel("$u(t)$")
title("Solution by Euler's method")
legend();
```

我们可以定义另一种插值函数，让上图看起来更平滑；但欧拉方法的推导基于分段线性插值函数，因此其精度也受此限制。我们可以改为请求更多步数，让插值函数看起来更平滑。

```{code-cell}
t, u = FNC.euler(f, tspan, u0, 200)
ax.plot(t, u[0, :], label="$n=200$")
ax.legend()
fig
```

增大 $n$ 后，解发生了明显变化。我们知道，当 $h\to 0$ 时，插值函数和有限差分都会变得更精确，因此也应预期欧拉方法会有同样的表现。我们没有精确解可供比较，所以将使用 `solve_ivp` 构造一个高精度的参考解。

```{code-cell}
from scipy.integrate import solve_ivp
sol = solve_ivp(f, tspan, [u0], dense_output=True, atol=1e-8, rtol=1e-8)
ax.plot(t, sol.sol(t)[0, :], "--", label="accurate")
ax.legend()
fig
```

现在可以进行收敛性研究了。

```{code-cell}
n_ = array([int(5 * 10**k) for k in arange(0, 3, 0.5)])
err_ = zeros(6)
results = PrettyTable(["n", "error"])
for j, n in enumerate(n_):
    t, u = FNC.euler(f, tspan, u0, n)
    err_[j] = norm(sol.sol(t)[0, :] - u[0, :], inf)
    results.add_row((n, err_[j]))
print(results)
```

每当 $n$ 增大 10 倍，误差就约缩小到原来的十分之一。对数—对数图也证实了该方法是一阶收敛的。请注意，由于 $h=(b-a)/n$，因此 $O(h)=O(n^{-1})$。

```{code-cell}
loglog(n_, err_, "-o", label="results")
plot(n_, 0.5 * (n_ / n_[0])**(-1), "--", label="1st order")
xlabel("$n$"), ylabel("inf-norm error")
title("Convergence of Euler's method")
legend();
```
``````

### 6.3 @section-ivp-systems
(demo-systems-predator-python)=
``````{dropdown} @demo-systems-predator
:open:
我们用一个函数来表示捕食者—被捕食者方程。

```{code-cell}
def predprey(t, u):
    y, z = u                        # rename for convenience
    s = (y * z) / (1 + beta * y)    # appears in both equations
    return array([y * (1 - alpha * y) - s, -z + s])
```

和前面一样，ODE 函数必须接受三个输入 `u`、`p` 和 `t`，尽管这个例子中方程并不显含 `t`。第二个输入用于传递参数；在一次问题求解过程中，这些参数保持不变。

要指定初值问题（IVP），还必须给出初始条件（这里是一个二维向量）以及自变量的取值区间。这些都在调用 `solve_ivp` 时提供。

```{code-cell}
from scipy.integrate import solve_ivp
u0 = array([1, 0.01])
tspan = [0.0, 60.0]
alpha, beta = 0.1, 0.25
sol = solve_ivp(predprey, tspan, u0, dense_output=True)
print(f"solved with {sol.y.shape[1]} time steps")
```

与标量问题一样，解对象也有 `t` 和 `y` 字段，分别存放自变量和因变量的值。`y` 的每一行表示解的一个分量在所有时间步上的取值，而 `y` 的每一列则表示某个时间步上的整个解向量。由于我们使用了 `dense_output=True`，对象还包含一个 `sol` 方法，可用于计算任意时刻的解。

```{code-cell}
t = linspace(0, 60, 1200)
u = vstack([sol.sol(t[i]) for i in range(t.size)]).T    # same shape as sol.y
fig, ax = subplots()
ax.plot(t, u[0, :], label="prey")
ax.plot(t, u[1, :], label="predator")
xlabel("$t$"), ylabel("population")
title(("Predator-prey solution"));
```

我们也可以使用 {numref}`函数 {number} <function-euler>` 求解。

```{code-cell}
t_E, u_E = FNC.euler(predprey, tspan, u0, 1001)
ax.scatter(t_E, u_E[0, :], label="prey (Euler)", s=1)
ax.scatter(t_E, u_E[1, :], label="predator (Euler)", s=2)
ax.legend()
fig
```

注意，上面的欧拉法解的精度会迅速下降。

当解有两个分量时，常见的做法是在_相平面_中作图：以 $u_1$ 和 $u_2$ 为坐标轴，并以时间作为曲线的参数。

```{code-cell}
plot(u[0, :], u[1, :])
xlabel("prey, $y(t)$"), ylabel("predator, $z(xt)$")
title("Predator-prey solution in the phase plane");
```

随着时间推移，相平面上的点会向内螺旋，逐渐趋近一个称为*极限环*的闭曲线，该曲线表示一个周期解：

```{index} Python; animation
```

```{code-cell}
:tags: [hide-input, remove-output]
from matplotlib import animation
fig, ax = subplots()
curve_ = ax.plot(u[0, 0], u[1, 0])[0]
head_ = ax.plot(u[0, 0], u[1, 0], 'ro', markersize=6)[0]

ax.set_xlabel("prey, $y(t)$")
ax.set_ylabel("predator, $z(xt)$")
ax.set_xlim(0, 9)
ax.set_ylim(0, 6)
ax.set_title("Predator-prey solution in the phase plane")

predator = []
prey = []
def snapshot(t):
    y, z = sol.sol(t)
    prey.append(y)
    predator.append(z)
    head_.set_data([y], [z])
    curve_.set_data(prey, predator)

anim = animation.FuncAnimation(
    fig, snapshot, frames=linspace(0, 60, 801)
    )
anim.save("predator-prey.mp4", fps=24)
close()
```

![捕食者—被捕食者系统的解](predator-prey.mp4)
``````

(demo-systems-coupledpendula-python)=
``````{dropdown} @demo-systems-coupledpendula
:open:
我们来实现{numref}`例 {number} <example-systems-coupledpendula>`中的耦合摆。先将两个摆向相反方向拉开，再同时从静止状态释放。

```{code-cell}
def couple(t, u, params):
    gamma, L, k = params
    g = 9.8
    udot = copy(u)
    udot[:2] = u[2:4]
    udot[2] = -gamma * u[2] - (g / L) * sin(u[0]) + k * (u[1] - u[0])
    udot[3] = -gamma * u[3] - (g / L) * sin(u[1]) + k * (u[0] - u[1])
    return udot

u0 = array([1.25, -0.5, 0, 0])
tspan = [0.0, 50.0]
```

首先，考察摆之间没有耦合时系统的行为，也就是 $k=0$ 时的情形。
```{tip}
:class: dropdown
这里使用闭包将固定的参数值传入 `couple`。
```

```{code-cell}
gamma, L, k = 0.01, 0.5, 0.0
du_dt = lambda t, u: couple(t, u, (gamma, L, k))
sol = solve_ivp(du_dt, tspan, u0, t_eval=linspace(0, 50, 1001))
plot(sol.t, sol.y[:2, :].T)    # first two components of solution
xlabel("t"), ylabel("angle")
title("Uncoupled pendulums");
```

可以看到，两个摆彼此独立地摆动：

```{code-cell}
:tags: [hide-input, remove-output]
from matplotlib import animation
fig, ax = subplots(1, 2)
rod_ = [] 
bob_ = []
for k in [0, 1]:
    rod_.append(ax[k].plot([], [], linewidth=3)[0])
    bob_.append(ax[k].scatter([0], [0], color='black', s=50))
    ax[k].set_aspect('equal')
    ax[k].set_xlim([-1.1, 1.1])
    ax[k].set_ylim([-1.1, 0.4])
    ax[k].set_axis_off()
time_ = ax[0].text(-0.95, 0.25, "", fontsize=11)

def snapshot(i):
    q = sol.y[:2, i]
    for k in [0, 1]:
        rod_[k].set_data([0, sin(q[k])], [0, -cos(q[k])])
        bob_[k].set_offsets([sin(q[k]), -cos(q[k])])
    time_.set_text(f"t = {sol.t[i]:.1f} s")

anim = animation.FuncAnimation(fig, snapshot, frames=401)
anim.save("pendulums-weak.mp4", fps=24)
```

![无耦合的摆](pendulums-weak.mp4)

由于模型是非线性的，而且初始角度不小，两个摆的振荡周期略有不同，因此它们的相位会时而同步、时而不同步。

启用耦合后，系统呈现出不同的行为。

```{code-cell}
k = 0.75    # changes the value in the du_dt closure
sol = solve_ivp(du_dt, tspan, u0, t_eval=linspace(0, 50, 1001))
plot(sol.t, sol.y[:2, :].T)
xlabel("t"), ylabel("angle")
title("Coupled pendulums");
```

耦合会让两个摆来回交换能量：

```{code-cell}
:tags: [hide-input, remove-output]
anim = animation.FuncAnimation(fig, snapshot, frames=1001)
anim.save("pendulums-strong.mp4", fps=24)
```

![耦合摆](pendulums-strong.mp4)
``````

### 6.4 @section-ivp-rk
(demo-rk-converge-python)=
``````{dropdown} @demo-rk-converge
:open:
我们来求解这个初值问题。

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

我们使用 `solve_ivp` 函数构造一个高精度参考解。

```{code-cell}
from scipy.integrate import solve_ivp
du_dt = lambda t, u: sin((t + u)**2)
tspan = (0.0, 4.0)
u0 = -1.0
sol = solve_ivp(du_dt, tspan, [u0], dense_output=True, atol=1e-13, rtol=1e-13)
u_ref = sol.sol
```

现在，我们对两种龙格–库塔实现进行收敛性研究。

```{code-cell}
n = array([int(2 * 10**k) for k in linspace(0, 3, 7)])
err = {"IE2" : [], "RK4" : []}
results = PrettyTable(["n", "IE2 error", "RK4 error"])
for i in range(len(n)):
    t, u = FNC.ie2(du_dt, tspan, u0, n[i])
    err["IE2"].append( abs(u_ref(4)[0] - u[0][-1]) )
    t, u = FNC.rk4(du_dt, tspan, u0, n[i])
    err["RK4"].append( abs(u_ref(4)[0] - u[0][-1]) )
    results.add_row([n[i], err["IE2"][-1], err["RK4"][-1]])

print(results)
```

假设每个时间步的计算工作量与阶段数成正比。为了公平比较，我们用 $f$ 的计算次数作为横轴。

```{code-cell}
loglog(2 * n, err["IE2"], "-o", label="IE2")
loglog(4 * n, err["RK4"], "-o", label="RK4")
plot(2 * n, 0.5 * err["IE2"][-1] * (n / n[-1])**(-2), "--", label="2nd order")
plot(4 * n, 0.5 * err["RK4"][-1] * (n / n[-1])**(-4), "--", label="4th order")

xlabel("f-evaluations"),  ylabel("inf-norm error")
legend()
title("Convergence of RK methods");
```

在这个问题中，当精度要求处于较宽的范围时，四阶变体的效率更高。
``````

### 6.5 @section-ivp-adaptive
(demo-adapt-basic-python)=
``````{dropdown} @demo-adapt-basic
:open:
我们来对 $u'=e^{t-u\sin u}$ 使用自适应龙格–库塔方法。

```{code-cell}
f = lambda t, u: exp(t - u * sin(u))
t, u = FNC.rk23(f, [0.0, 5.0], [0.0], 1e-5)
scatter(t, u[0, :])
xlabel("$t$"), ylabel("$u(t)$")
title(("Adaptive IVP solution"));
```

解在 $t=2.4$ 附近发生了非常突然的变化。因此，时间步长的变化范围达到三个数量级。

```{code-cell}
dt = [t[i + 1] - t[i] for i in range(t.size - 1)]
semilogy(t[:-1], dt)
xlabel("$t$"), ylabel("time step")
title(("Adaptive step sizes"));
```

若要用固定步长达到这样的精度，步数就得是

```{code-cell}
print(f"min step size was {min(dt):.2e}")
```

另一方面，实际采用的平均步长为

```{code-cell}
print(f"mean step size was {mean(dt):.2e}")
```

我们少走了 1000 倍的步数！即使把每步多出的阶段以及偶尔被拒绝的步也计算在内，节省仍然显而易见。

``````

(demo-adapt-sing-python)=
``````{dropdown} @demo-adapt-sing
:open:
在 @demo-basics-sing 中，我们见过一个初值问题，它的解似乎会在有限时间内发散。解在接近发散时增长得非常快，因此必须采用自适应步长，才能让计算结果接近发散时刻。

```{code-cell}
du_dt = lambda t, u: (t + u)**2
tspan = (0.0, 2.0)
u0 = [1.0]
t, u = FNC.rk23(du_dt, tspan, u0, 1e-5)
```

事实上，自适应算法的失效反而能让我们大致判断奇点何时出现。

```{code-cell}
semilogy(t, u[0, :])
xlabel("$t$"),  ylabel("$u(t)$")
title("Finite-time blowup")

tf = t[-1]
axvline(x=tf, color='k', linestyle='--', label=f"t = {tf:.6f}")
legend();
```
``````

### 6.7 @section-ivp-multistep
(demo-implicit-ab4-python)=
``````{dropdown} @demo-implicit-ab4
:open:
我们用初值问题 $u'=\sin[(u+t)^2]$（$0\le t \le 4$，$u(0)=-1$）研究 AB4 的收敛性。照例，我们调用 `solve_ivp`，得到精确的参考解。

```{code-cell}
from scipy.integrate import solve_ivp
du_dt = lambda t, u: sin((t + u)**2)
tspan = (0.0, 4.0)
u0 = [-1.0]
u_ref = solve_ivp(du_dt, tspan, u0, dense_output=True, rtol=1e-13, atol=1e-13).sol
```

现在，我们用 AB4 代码进行收敛性研究。

```{code-cell}
n = array([int(4 * 10**k) for k in linspace(0, 3, 7)])
err = []
results = PrettyTable(["n", "AB4 error"])
for i in range(len(n)):
    t, u = FNC.ab4(du_dt, tspan, u0, n[i])
    err.append( abs(u_ref(4)[0] - u[0][-1]) )
    results.add_row([n[i], err[-1]])

print(results)
```

该方法的收敛阶应为 $O(h^4)$，因此误差适合用双对数坐标表示。

```{code-cell}
loglog(n, err, "-o", label="AB4")
loglog(n, 0.5 * err[-1] * (n / n[-1])**(-4), "--", label="4th order")

xlabel("$n$"),  ylabel("final error")
legend(), title("Convergence of AB4");
```
``````

(demo-implicit-stiff-python)=
``````{dropdown} @demo-implicit-stiff
:open:
下面这个简单的常微分方程会揭示一个意外现象。

```{code-cell}
f = lambda t, u: u**2 - u**3
u0 = array([0.005])
tspan = [0, 400]
```

我们先用隐式 AM2 方法，以 $n=200$ 个步长求解这个问题。

```{code-cell}
tI, uI = FNC.am2(f, [0.0, 400.0], u0, 200)
fig, ax = subplots()
ax.plot(tI, uI[0], label="AM2")
xlabel("$t$"), ylabel("$y(t)$");
```

目前为止一切顺利。现在，我们用显式 AB4 方法重复计算。

```{code-cell}
tE, uE = FNC.ab4(f, [0.0, 400.0], u0, 200)
ax.scatter(tE, uE[0], label="AB4")
ax.set_ylim([-4, 2]), ax.legend()
fig
```

解一旦开始迅速增长，AB4 的结果就会彻底出错。

```{code-cell}
uE[0, 104:111]
```

我们希望 AB4 在 $h\to 0$ 时收敛，所以试着增加步数。

```{code-cell}
plot(tI, uI[0], color="k", label="AM2")
tE, uE = FNC.ab4(f, [0, 400], u0, 1000)
plot(tE, uE[0], ".-", label="AM4, n=1000")
tE, uE = FNC.ab4(f, [0, 400], u0, 1600)
plot(tE, uE[0], ".-", label="AM4, n=1600")
xlabel("$t$"),  ylabel("$u(t)$")
legend();
```

因此，理论上比 AM2 更准确的 AB4，实际上需要大约多出 8 倍的步数，才能得到一个看起来合理的答案！
``````

### 6.8 @section-ivp-implicit
(demo-zs-LIAF-python)=
``````{dropdown} @demo-zs-LIAF
:open:
我们将在 $t=1$ 时测量误差。

```{code-cell}
du_dt = lambda t, u: u
u_exact = exp
a, b = (0.0, 1.0)

def LIAF(du_dt, tspan, u0, n):
    a, b = tspan
    h = (b - a) / n
    t = linspace(a, b, n+1)
    u = np.tile(np.array(u0), (n+1, 1))
    u[1] = u_exact(t[1])    # use an exact starting value
    f = copy(u)
    f[0] = du_dt(t[0], u[0])
    for i in range(n):
        f[i] = du_dt(t[i], u[i])
        u[i + 1] = -4 * u[i] + 5 * u[i-1] + h * (4 * f[i] + 2 * f[i-1])

    return t, u.T

n = [5, 10, 20, 40, 60]
results = PrettyTable(["n", "error"])
for j in range(5):
    t, u = LIAF(du_dt, [a, b], [1.0], n[j])
    err = abs(u_exact(b) - u[0, -1])
    results.add_row([n[j], err])
print(results)
```

看不到任何收敛的迹象！把最后一次数值计算的结果画成图，就能找到线索：

```{code-cell}
semilogy(t, abs(u[0]), "-o")
xlabel("$t$"), ylabel("$|u|$")
title(("LIAF solution"));
```

很明显，解随时间呈指数增长。
``````