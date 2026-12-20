---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 10 章

## 函数
(function-shoot-python)=
``````{dropdown} 两点边值问题的打靶法
:open:
```{literalinclude} fncbook/fncbook/chapter10.py
:filename: shoot.py
:start-at: def shoot
:end-at: return x, u, du_dx
:language: python
:linenos: true
```

``````

(function-diffmat2-python)=
``````{dropdown} 二阶微分矩阵
:open:
```{literalinclude} fncbook/fncbook/chapter10.py
:filename: diffmat2.py
:start-at: def diffmat2
:end-at: return x, Dx, Dxx
:language: python
:linenos: true
```
``````

(function-diffcheb-python)=
``````{dropdown} 切比雪夫微分矩阵
:open:
```{literalinclude} fncbook/fncbook/chapter10.py
:filename: diffcheb.py
:start-at: def diffcheb
:end-at: return x, Dx, Dxx
:language: python
:linenos: true
```
``````

(function-bvplin-python)=
``````{dropdown} 线性边值问题的求解
:open:
```{literalinclude} fncbook/fncbook/chapter10.py
:filename: bvplin.py
:start-at: def bvplin(
:end-at: return x, u
:language: python
:linenos: true
```

::::{admonition} 关于代码
:class: dropdown
注意，无须显式构造 {eq}`rowdeletion` 中的行删除矩阵 $\mathbf{E}$。由于它只以左乘形式作用于 $\mathbf{L}$ 或 $\mathbf{r}$，我们只需在需要时通过索引删除相应行。
::::
``````

(function-bvp-python)=
``````{dropdown} 非线性边值问题的求解
:open:
```{literalinclude} fncbook/fncbook/chapter10.py
:filename: bvp.py
:start-at: def bvp(
:end-at: return x
:language: python
:linenos: true
```
:::{admonition} 关于代码
:class: dropdown
嵌套函数 `residual` 使用在函数外部计算的微分矩阵，而不是每次调用时重新计算。与 {numref}`函数 {number} <function-bvplin>` 一样，无须显式构造行删除矩阵 $\mathbf{E}$。在第 23--24 行中，我们将 $g_1$ 和 $g_2$ 的值除以步长 $h$。这样可以使残差各分量的尺度更加均匀，并稍微提高收敛的稳健性。
:::
``````

(function-fem-python)=
``````{dropdown} 线性边值问题的分片线性有限元
:open:
```{literalinclude} fncbook/fncbook/chapter10.py
:filename: fem.py
:start-at: def fem
:end-at: return x, u
:language: python
:linenos: true
```
``````

## 例子

```{code-cell}
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 10.1 @section-bvp-tpbvp

(demo-tpbvp-mems-python)=
``````{dropdown} @demo-tpbvp-mems
:open:
要解决这个问题，我们需要定义常微分方程和边界条件对应的函数。第一个函数与求解初值问题时使用的函数类似：给定因变量和自变量的值，它返回计算得到的 $y_1'$ 和 $y_2'$。

```{code-cell}
lamb = 0.6
def ode(r, y):
    return array([
        y[1],
        lamb / y[0]**2 - y[1] / r
    ])
```

为编码边界条件 $y_2(0)=0$、$y_1(2)-1=0$，我们定义一个函数来计算它们的残差。换句话说，求解器必须让这些量为零，才能满足边界条件。

```{code-cell}
def bc(ya, yb):    # given vectors y(a), y(b)
    return array([
        ya[1],
        yb[0] - 1
    ])
```

数学问题的定义域是 $r\in [0,1]$。不过，这个常微分方程中有一项要除以 $r$，因此我们稍微截短定义域，以避开 $r=0$。

```{code-cell}
a, b = finfo(float).eps, 1
```

我们还需要最后一个数学问题本身并未规定的要素：解 $\mathbf{y}(r)$ 的初始猜测。我们将看到，它的作用与用牛顿法求根时的初始值相同。这里，我们先为每个分量试取一个常数值。

```{code-cell}
r = linspace(a, b, 50)
w = ones(r.size)         # w(r) = 1 everywhere
dw_dr = zeros(r.size)    # w'(r) = 0 everywhere
y_init = vstack([w, dw_dr])
```

现在，我们可以使用 `scipy.integrate` 中的 `solve_bvp` 求解这个问题。

```{code-cell}
from scipy.integrate import solve_bvp
sol = solve_bvp(ode, bc, r, y_init)
print(f"Solved at {sol.x.size} nodes.")
plot(sol.x, sol.y[0])
xlabel("$r$"),  ylabel("$w(r)$")
title("Solution of MEMS problem for $\\lambda=0.6$");
```

务必用图形检查边界条件是否满足。左端边界条件意味着 $r=0$ 处的切线是水平的，右端边界条件则意味着 $w(1)=1$。如果求解器未能满足这些条件，我们就得尝试不同的初始猜测。

``````

### 10.2 @section-bvp-shooting
(demo-shooting-naive-python)=
``````{dropdown} @demo-shooting-naive
:open:

我们先考察射击法如何求解 {numref}`示例 {number} <example-tpbvp-mems>` 中的 TPBVP，其中 $\lambda=0.6$。

```{code-cell}
lamb = 0.6
phi = lambda r, w, dw_dr: lamb / w**2 - dw_dr / r
```

为了应用数值方法，我们先把常微分方程化为一阶方程组。我们还得截短定义域，以避免除以零。

```{code-cell}
f = lambda r, y: hstack([y[1], phi(r, y[0], y[1])])
a, b = finfo(float).eps, 1
```

边值问题规定 $w'(0)=y_2(0)=0$。我们可以为未知的 $w(0)=y_1(0)$ 试取多个值，并绘出相应的解。

```{code-cell}
from scipy.integrate import solve_ivp
t = linspace(a, b, 400)
for w0 in arange(0.4, 1.0, 0.1):
    sol = solve_ivp(f, [a, b], [w0, 0], t_eval=t)
    plot(t, sol.y[0], label=f"$w_0$ = {w0:.1f}")

xlabel("$r$"),  ylabel("$w(r)$")
legend(),  grid(True)
title("Solutions for choices of w(0)");
```

从图上看，从 $w(0)=0.8$ 出发的曲线最接近所要求的条件 $w(1)=1$，但它还是略大了一些。
``````

(demo-shooting-mems-python)=
``````{dropdown} @demo-shooting-mems
:open:
我们重新考察 @demo-shooting-naive，不过这次让 {numref}`函数 {number} <function-shoot>` 承担繁重的计算工作。

```{code-cell}
lamb = 0.6
phi = lambda r, w, dwdr: lamb / w**2 - dwdr / r
a, b = finfo(float).eps, 1
```

我们指定已知端点值和未知端点值。

```{code-cell}
ga = lambda w, dw : dw       # w'=0 at left
gb = lambda w, dw : w - 1    # w=1 at right
```

在这种情况下，需要为 $w(a)$ 和 $w'(a)$ 提供初始猜测值。

```{code-cell}
init = array([0.8, 0])
r, w, dw_dx = FNC.shoot(phi, a, b, ga, gb, init)
plot(r, w)
title("Shooting solution")
xlabel("$r$"),  ylabel("$w(r)$");
```

在 $r=1$ 处，$w$ 的值理论上应恰好为 $1$，计算结果为

```{code-cell}
print(f"w at right end is {w[-1]}")
```

这个精度与 `shoot` 求解初值问题时采用的误差容限相符。得到该解的初值 $w(0)$ 为

```{code-cell}
print(f"w at left end is {w[0]}")
```
``````

(demo-shooting-unstable-python)=
``````{dropdown} @demo-shooting-unstable
:open:

```{code-cell}
ga = lambda u, du : u + 1    # u=-1 at left
gb = lambda u, du : u        # u= 0 at right
init = array([-1, 0])
for lamb in range(6, 22, 4):
    phi = lambda x, u, du_dx: lamb**2 * u + lamb**2
    x, u, du_dx = FNC.shoot(phi, 0.0, 1.0, ga, gb, init)
    plot(x, u, label=f"$\\lambda$ = {lamb:.1f}")

xlabel("$x$"),  ylabel("$u(x)$"),  ylim(-1.0, 0.25)
grid(True),  legend(loc="upper left")
title("Shooting instability");
```

显然，随着 $\lambda$ 增大，数值解不再满足右端的边界条件，因此这些解无效。 

``````

### 10.3 @section-bvp-diffmats
(demo-diffmats-2nd-python)=
``````{dropdown} @demo-diffmats-2nd
:open:
我们用区间 $[-1,1]$ 上的函数 $x + \exp(\sin 4x)$，测试一阶和二阶微分矩阵。

```{code-cell}
f = lambda x: x + exp( sin(4 * x) )
```

下面列出精确的一阶和二阶导数，以供参考。

```{code-cell}
df_dx = lambda x: 1 + 4 * exp(sin(4 * x)) * cos(4 * x)
d2f_dx2 = lambda x: 4 * exp(sin(4 * x)) * (4 * cos(4 * x)**2 - 4 * sin(4 * x))
```

我们在等距节点上离散，并计算 $f$ 在这些节点处的值。

```{code-cell}
t, Dx, Dxx = FNC.diffmat2(12, [-1, 1])
y = f(t)
```

然后，只需各做一次矩阵—向量乘法，就能得到 $f$ 的一阶和二阶导数。

```{code-cell}
yx = Dx @ y
yxx = Dxx @ y
```

结果表明，当 $n$ 较小时，精度较差。

```{code-cell}
x = linspace(-1, 1, 500)
subplot(2, 1, 1)
plot(x, df_dx(x))
plot(t, yx, "ko")
xlabel("$x$"),  ylabel("$f'(x)$")

subplot(2, 1, 2)
plot(x, d2f_dx2(x))
plot(t, yxx, "ko")
xlabel("$x$"),  ylabel("$f''(x)$");
```

收敛实验验证了精度阶。由于预期收敛速率为代数收敛，我们用双对数图绘制误差。

```{code-cell}
N = array([int(2**k) for k in arange(4, 11.5, 0.5)])
err1 = zeros(len(N))
err2 = zeros(len(N))
for k, n in enumerate(N):
    t, Dx, Dxx = FNC.diffmat2(n, [-1, 1])
    y = f(t)
    err1[k] = norm(df_dx(t) - Dx @ y, inf)
    err2[k] = norm(d2f_dx2(t) - Dxx @ y, inf)

loglog(N, err1, "-o", label="$f'$")
loglog(N, err2, "-o", label="$f''$")
plot(N, 10 * 10 / N**2, "k--", label="2nd order")
xlabel("$n$"),  ylabel("max error")
legend(loc="lower left")
title("Convergence of finite differences");
```
``````

(demo-diffmats-cheb-python)=
``````{dropdown} @demo-diffmats-cheb
:open:
下面给出一个 $4\times 4$ 的切比雪夫微分矩阵。

```{code-cell}
t, Dx, Dxx = FNC.diffcheb(3, [-1, 1])
print(Dx)
```

我们再次检验收敛速率。

```{code-cell}
f = lambda x: x + exp(sin(4 * x))
df_dx = lambda x: 1 + 4 * exp(sin(4 * x)) * cos(4 * x)
d2f_dx2 = lambda x: 4 * exp(sin(4 * x)) * (4 * cos(4 * x) ** 2 - 4 * sin(4 * x))

N = range(5, 75, 5)
err1 = zeros(len(N))
err2 = zeros(len(N))
err = zeros((len(N), 2))
for k, n in enumerate(N):
    t, Dx, Dxx = FNC.diffcheb(n, [-1, 1])
    y = f(t)
    err[k, 0] = norm(df_dx(t) - Dx @ y, inf)
    err[k, 1] = norm(d2f_dx2(t) - Dxx @ y, inf)
```

由于预期收敛速率为谱收敛，我们用误差的半对数图。

```{code-cell}
semilogy(N, err, "-o")
xlabel("$n$"), ylabel("max error")
legend(["$f'$", "$f''$"], loc="lower left")
title("Convergence of Chebyshev derivatives");
```
``````

### 10.4 @section-bvp-linear
(demo-linear-solve-python)=
``````{dropdown} @demo-linear-solve
:open:

```{code-cell}
exact = lambda x: exp( sin(x) )
```

上文已将问题写成标准形式，因此可以识别常微分方程中的系数函数。每个系数函数都应编写成一个函数。

```{code-cell}
p = lambda x: -cos(x)
q = sin
r = lambda x: 0 * x    # must be a function 
```

我们求解边值问题，并将结果与精确解进行比较。

```{code-cell}
x, u = FNC.bvplin(p, q, r, [0, pi/2], 1, exp(1), 25)
```

```{code-cell}
subplot(2, 1, 1)
plot(x, u)
ylabel("solution"),  title("Solution of the BVP")

subplot(2, 1, 2)
plot(x, exact(x) - u, "-o")
ylabel("error");
```
``````

(demo-linear-converge-python)=
``````{dropdown} @demo-linear-converge
:open:
```{code-cell}
lamb = 10
exact = lambda x: sinh(lamb * x) / sinh(lamb) - 1
```

下面的函数定义了常微分方程。

```{code-cell}
p = lambda x: zeros(size(x))
q = lambda x: -(lamb**2) * ones(len(x))
r = lambda x: lamb**2 * ones(len(x))
```

对于逐渐增大的 $n$，我们将计算得到的解与精确解进行比较。

```{code-cell}
N = array([int(2 * 10**d) for d in arange(1, 3.1, 0.25)])
err = zeros(len(N))
results = PrettyTable(["n", "error"])
for k, n in enumerate(N):
    x, u = FNC.bvplin(p, q, r, [0, 1], -1, 0, n)
    err[k] = norm(exact(x) - u, inf)
    results.add_row([n, err[k]])
print(results)
```

$n$ 每增加 10 倍，误差就缩小 100 倍，这表明该方法具有二阶收敛。

```{code-cell}
loglog(N, err, "-o", label="observed")
loglog(N, 1 / N**2, "--", label="2nd order")
xlabel("$n$"),  ylabel("max error")
legend(),  title("Convergence of finite differences");
```
``````

### 10.5 @section-bvp-nonlinear
(demo-nonlinear-pendulum-python)=
``````{dropdown} @demo-nonlinear-pendulum
:open:
第一步是定义函数 $\phi$，它等于 $\theta''$。

```{code-cell}
phi = lambda t, theta, omega: -0.05 * omega - sin(theta)
```

接下来定义边界条件。

```{code-cell}
ga = lambda u, du: u - 2.5
gb = lambda u, du: u + 2
```

最后还需要给出解的初始估计。这里取 $n=100$，并在两个端点值之间选取一个线性函数。

```{code-cell}
init = linspace(2.5, -2, 101)
```

我们得到一个初始斜率为负的解，也就是说，摆一开始被推向平衡位置的反方向。

```{code-cell}
t, theta = FNC.bvp(phi, [0, 5], ga, gb, init)
plot(t, theta)
xlabel("$t$")
ylabel("$\theta(t)$")
title("Pendulum over [0,5]");
```

如果保持边界值不变而延长时间区间，初始斜率就必须作相应调整。

```{code-cell}

t, theta = FNC.bvp(phi, [0, 8], ga, gb, init)
plot(t, theta)
xlabel("$t$")
ylabel("$\theta(t)$")
title("Pendulum over [0,8]");
```

这一次，摆一开始被推向竖直向上的不稳定平衡位置，随后重力将它拉回下方。
``````

(demo-nonlinear-mems-python)=
``````{dropdown} @demo-nonlinear-mems
:open:
下面给出问题的定义。为避免在 $r=0$ 处除以零，我们使用截断后的区域。

```{code-cell}
lamb = 0.5
phi = lambda r, w, dwdr: lamb / w**2 - dwdr / r
a, b = finfo(float).eps, 1
ga = lambda w, dw: dw
gb = lambda w, dw: w - 1
```

首先尝试用常函数作为初始估计。

```{code-cell}
init = ones(201)
r, w1 = FNC.bvp(phi, [a, b], ga, gb, init)
plot(r, w1)
fig, ax = gcf(), gca()
xlabel("$r$"),  ylabel("$w(r)$")
title("Solution of the MEMS problem");
```

初始函数不必满足边界条件。事实上，换用另一个常值函数作为初始猜测，我们还能得到另一个有效解。

```{code-cell}
r, w2 = FNC.bvp(phi, [a, b], ga, gb, 0.5 * init)
ax.plot(r, w2)
ax.set_title("Multiple solutions of the MEMS problem");
fig
```
``````

(demo-nonlinear-allencahn-python)=
``````{dropdown} @demo-nonlinear-allencahn
:open:

```{code-cell}
phi = lambda x, u, dudx: (u**3 - u) / epsilon
ga = lambda u, du: du
gb = lambda u, du: u - 1
```

当 $\epsilon$ 较大时，很容易找到解。

```{code-cell}
epsilon = 0.05
init = linspace(-1, 1, 141)
x, u1 = FNC.bvp(phi, [0, 1], ga, gb, init)

plot(x, u1, label="$\\epsilon = 0.05$")
fig, ax = gcf(), gca()
xlabel("$x$"),  ylabel("$u(x)$")
legend(),  title("Allen-Cahn solution");
```

当 $\epsilon$ 较小时，要找到合适的初始函数并不容易。不过，如果把较大 $\epsilon$ 时的第一个解用作较小 $\epsilon$ 时的初始函数，迭代就能成功。


```{code-cell}
epsilon = 0.002
x, u2 = FNC.bvp(phi, [0, 1], ga, gb, u1)
ax.plot(x, u2, label="$\\epsilon = 0.002$")
ax.legend()
fig
```

在这种情况下，我们还可以继续推进。

```{code-cell}
ϵ = 0.0005
x, u3 = FNC.bvp(phi, [0, 1], ga, gb, u2)
ax.plot(x, u3, label="$\\epsilon = 0.005$")
ax.legend()
fig
```
``````

### 10.6 @section-bvp-galerkin
(demo-galerkin-fem-python)=
``````{dropdown} @demo-galerkin-fem
:open:
下面定义系数函数。虽然 $s$ 是常数，但为了让 {numref}`Function {number} <function-fem>` 使用它，仍须将它定义为函数。

```{code-cell}
c = lambda x: x**2
q = lambda x: 4 * ones(len(x))
f = lambda x: sin(pi * x)
```

```{code-cell}
x, u = FNC.fem(c, q, f, 0, 1, 50)
plot(x, u)
xlabel("$x$"),  ylabel("$u$")
title("Solution by finite elements");
```
``````
