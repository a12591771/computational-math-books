---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 4 章

## 函数

(function-newton-python)=
``````{dropdown} 牛顿法
:open:
```{literalinclude} fncbook/fncbook/chapter04.py
:filename: newton.py
:start-line: 4
:end-line: 34
:language: python
:linenos: true
```
```{admonition} 关于代码
:class: dropdown
{numref}`函数 {number} <function-newton>` 接受*关键字参数*。在函数声明中，关键字参数写在分号之后；调用函数时，可以在参数列表中按 `keyword=value` 的形式提供这些参数。这里还通过函数声明中的赋值为这些参数指定了默认值。当有多个可选参数时，这种写法很实用，因为参数的顺序无关紧要。

这里在第 25 行看到的 `break` 语句会立即退出包含该语句的最内层循环。它常被用作安全阀，以跳出可能无法自行终止的迭代。
```
``````

(function-secant-python)=
``````{dropdown} 割线法
:open:
```{literalinclude} fncbook/fncbook/chapter04.py
:filename: secant.py
:start-line: 36
:end-line: 66
:language: python
:linenos: true
```
```{admonition} 关于代码
:class: dropdown
为了观察方法的收敛过程，{numref}`函数 {number} <function-secant>` 会保存并返回整个根估计值序列。不过，迭代公式只需要最近的两个估计值。代码用 `y₁` 和 `y₂` 表示最近两次得到的 $f$ 值，体现了这一点。
```
``````

(function-newtonsys-python)=
``````{dropdown} 方程组的牛顿法
:open:
```{literalinclude} fncbook/fncbook/chapter04.py
:filename: newtonsys.py
:start-line: 68
:end-line: 96
:language: python
:linenos: true
```
````{admonition} 关于代码
:class: dropdown
{numref}`函数 {number} <function-newtonsys>` 的输出是一个向量序列，记录了根估计值的完整过程。由于这些值应采用浮点数表示，迭代开始前先用 `float` 转换初始值。
````
``````

(function-fdjac-python)=
``````{dropdown} 雅可比矩阵的有限差分
:open:
```{literalinclude} fncbook/fncbook/chapter04.py
:filename: fdjac.py
:start-line: 98
:end-line: 112
:language: python
:linenos: true
```
::::{admonition} 关于代码
:class: dropdown
{numref}`函数 {number} <function-fdjac>` 也适用于 $\mathbf{f}$ 将 $n$ 个变量映射为 $m$ 个值且 $m\neq n$ 的情形；这样写是为后面的 {numref}`section-nonlineqn-nlsq` 做准备。

注意，第三个参数 `y₀` 有一个默认值，而且这个默认值引用了参数列表中更早的参数。这样设计是因为，在某些情况下，调用 `fdjac` 的程序可能已经计算出 `y₀`，可以不增加计算开销地将其传入；而在另一些情况下，则必须重新计算。这里的配置兼顾了这两种情况。
::::
``````

(function-levenberg-python)=
``````{dropdown} Levenberg 方法
:open:
```{literalinclude} fncbook/fncbook/chapter04.py
:filename: levenberg.py
:start-line: 114
:end-line: 168
:language: python
:linenos: true
```
``````

## 例子

```{code-cell} ipython3
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 4.1 @section-nonlineqn-rootproblem
(demo-rootproblem-bessel-python)=
``````{dropdown} @demo-rootproblem-bessel
:open:

```{code-cell}
import scipy.special as special
def J3(x):
    return special.jv(3.0, x)

xx = linspace(0, 20, 500)
fig, ax = subplots()
ax.plot(xx, J3(xx))
ax.grid()
xlabel("$x$"), ylabel("$J_3(x)$")
title("Bessel function");
```
从图中可以看出，零点大约位于 6、10、13、16 和 19 附近。我们使用 `scipy.optimize` 包中的 `root_scalar` 来精确求出这些零点。

```{code-cell}
from scipy.optimize import root_scalar

omega = []
for guess in [6.0, 10.0, 13.0, 16.0, 19.0]:
    s = root_scalar(J3, bracket=[guess - 0.5, guess + 0.5]).root
    omega.append(s)

results = PrettyTable()
results.add_column("root estimate", omega)
results.add_column("function value", [J3(ω) for ω in omega])
print(results)
```

```{code-cell}
ax.scatter(omega, J3(omega))
ax.set_title("Bessel function roots")
fig
```

如果我们要找的是满足 $J_3(x)=0.2$ 的点，那么就必须求函数 $J_3(x)-0.2$ 的零点。

```{code-cell}
omega = []
for guess in [3., 6., 10., 13.]:
    f = lambda x: J3(x) - 0.2
    s = root_scalar(f, x0=guess).root
    omega.append(s)

ax.scatter(omega, J3(omega))
fig
```
``````

(demo-roots-cond-python)=
``````{dropdown} @demo-roots-cond
:open:
先考虑函数

```{code-cell}
f = lambda x: (x - 1) * (x - 2)
```

在根 $r=1$ 处，有 $f'(r)=-1$。如果 $f$ 在每一点的函数值都受到少量噪声扰动，我们可以想象出一条带状粗线所描绘的函数；这条粗线给出了可能根的范围。

```{code-cell}
xx = linspace(0.8, 1.2, 400)
plot(xx, f(xx))
plot(xx, f(xx) + 0.02, "k")
plot(xx, f(xx) - 0.02, "k")
axis("equal"), grid(True)
xlabel("x"), ylabel("f(x)")
title("Well-conditioned root");
```

扰动后可能出现的根都落在这条带状区域与 $x$ 轴相交的区间内。该区间的宽度大约与带状区域的竖直厚度相同。

相比之下，再考虑函数

```{code-cell}
f = lambda x: (x - 1) * (x - 1.01)
```

现在 $f'(1)=-0.01$，所以 $f$ 的图像在 $x=1$ 附近会平缓得多。看看这对带状粗线图像有什么影响：

```{code-cell}
xx = linspace(0.8, 1.2, 400)
plot(xx, f(xx))
plot(xx, f(xx) + 0.02, "k")
plot(xx, f(xx) - 0.02, "k")
axis("equal"), grid(True)
xlabel("x"), ylabel("f(x)")
title("Poorly-conditioned root");
```

图中竖直方向的偏移量与之前完全相同，但根在水平方向上可能发生的偏移范围要宽得多。实际上，如果我们将整个函数向上平移图中所示的距离，根就会消失！
``````

### 4.2 @section-nonlineqn-fixed-point

(demo-fp-spiral-python)=
``````{dropdown} @demo-fp-spiral
:open:
我们来把二次多项式 $f(x)$ 的求根问题转化为不动点问题。

```{code-cell}
f = poly1d([1, -4, 3.5])
r = f.roots
print(r)
```

定义 $g(x)=x - f(x)$。

```{code-cell}
g = lambda x: x - f(x)
```

曲线 $y=g(x)$ 与直线 $y=x$ 的交点是不动点，也因此是 $f$ 的根。（在所选的绘图范围内只显示了一个交点。）

```{code-cell}
fig, ax = subplots()
g = lambda x: x - f(x)
xx = linspace(2, 3, 400)
ax.plot(xx, g(xx), label="y=g(x)")
ax.plot(xx, xx, label="y=x")
axis("equal"), legend()
title("Finding a fixed point");
```

计算 $g(2.1)$，得到的值约为 2.6，因此 2.1 不是不动点。

```{code-cell}
x = 2.1
y = g(x)
print(y)
```

不过，与 $x$ 相比，$y=g(x)$ 的值离约为 2.7 的不动点近得多。因此，假设我们把 $y$ 作为新的 $x$ 值。这样改变 $x$ 坐标，相当于沿水平线移动到直线 $y=x$ 上。

```{code-cell}
ax.plot([x, y], [y, y], "r:", label="")
fig
```

现在可以计算新的 $y$ 值了。这里保持 $x$ 不变，因此沿竖直线移动到曲线 $g$ 上。

```{code-cell}
x = y
y = g(x)
print("y:", y)
ax.plot([x, x], [x, y], "k:")
fig
```

可以看到，我们能够反复执行这些步骤。接下来重复几次，看看结果如何。

```{code-cell}
for k in range(5):
    ax.plot([x, y], [y, y], "r:")
    x = y       # y --> new x
    y = g(x)    # g(x) --> new y
    ax.plot([x, x], [x, y], "k:")  
fig
```

这个过程沿着螺旋轨迹漂亮地收敛到我们要找的不动点。最后一次估计已经有将近 4 位有效数字。

```{code-cell} 
print(abs(y - max(r)) / max(r))
```

现在用同样的方法试着求另一个不动点 $\approx 1.29$。我们用 1.3 作为初始近似值。

```{code-cell}
xx = linspace(1, 2, 400)
fig, ax = subplots()
ax.plot(xx, g(xx), label="y=g(x)")
ax.plot(xx, xx, label="y=x")
ax.set_aspect(1.0)
ax.legend()

x = 1.3
y = g(x)
for k in range(5):
    ax.plot([x, y], [y, y], "r:")
    x = y
    y = g(x)
    ax.plot([x, x], [x, y], "k:")
ylim(1, 2.5)
title("No convergence");
```

这一次，迭代却在把我们_推离_正确答案。
``````

(demo-fp-converge-python)=
``````{dropdown} @demo-fp-converge
:open:
我们重新考察 @demo-fp-spiral，并更仔细地研究观察到的收敛现象。回想一下，上文算得收敛不动点处 $g'(p)\approx-0.42$。

```{code-cell}
f = poly1d([1, -4, 3.5])
r = f.roots
print(r)
```

下面是不动点迭代。这一次，我们记录整个近似序列。

```{code-cell}
g = lambda x: x - f(x)
x = zeros(12)
x[0] = 2.1
for k in range(11):
    x[k + 1] = g(x[k])

print(x)
```

构造并绘制误差序列很有启发性。

```{code-cell}
err = abs(x - max(r))
semilogy(err, "-o")
xlabel("iteration number"), ylabel("error")
title("Convergence of fixed-point iteration");
```

可以清楚地看到，收敛很快就呈现出线性收敛阶。我们可以对数据做直线最小二乘拟合来估计这个收敛速率。注意，计算时应排除较小的 $k$ 值，因为它们不能反映线性趋势。

```{code-cell}
p = polyfit(arange(5, 13), log(err[4:]), 1)
print(p)
```

对斜率取指数，就能得到收敛常数 $\sigma$。

```{code-cell}
print("sigma:", exp(p[0]))
```

因此，每次迭代的误差都应缩小为原来的 $\sigma$ 倍。我们可以用观测数据轻松检验这一点。

```{code-cell}
err[8:] / err[7:-1]
```

求得的 $\sigma$ 值彼此吻合得很好。
``````

### 4.3 @section-nonlineqn-newton
(demo-newton-line-python)=
``````{dropdown} @demo-newton-line
:open:

假设我们要找出这个函数的一个根：

```{code-cell}
f = lambda x: x * exp(x) - 2
xx = linspace(0, 1.5, 400)

fig, ax = subplots()
ax.plot(xx, f(xx), label="function")
ax.grid()
ax.set_xlabel("$x$")
ax.set_ylabel("$y$");
```

从图上可以清楚地看出，$x=1$ 附近有一个根。因此，我们把它作为初始猜测，记为 $x_1$。

```{code-cell}
x1 = 1
y1 = f(x1)
ax.plot(x1, y1, "ko", label="initial point")
ax.legend()
fig
```

接下来，我们利用导数计算曲线上点 $\bigl(x_1,f(x_1)\bigr)$ 处的切线。

```{code-cell}
df_dx = lambda x: exp(x) * (x + 1)
slope1 = df_dx(x1)
tangent1 = lambda x: y1 + slope1 * (x - x1)

ax.plot(xx, tangent1(xx), "--", label="tangent line")
ax.set_ylim(-2, 4)
ax.legend()
fig
```

我们不直接求 $f$ 的根，而是求切线近似的根；这很容易做到。把这个根记为 $x_2$，作为根的下一个近似值。

```{code-cell}
x2 = x1 - y1 / slope1
ax.plot(x2, 0, "ko", label="tangent root")
ax.legend()
fig
```

```{code-cell}
y2 = f(x2)
print(y2)
```

残差（即 $f$ 的值）比之前小了，但还不为零。因此，我们以曲线上最新的点为依据，重新作一条切线，并重复这一过程。

```{code-cell}
xx = linspace(0.83, 0.88, 200)

plot(xx, f(xx))
plot(x2, y2, "ko")
grid(), xlabel("$x$"), ylabel("$y$")

slope2 = df_dx(x2)
tangent2 = lambda x: y2 + slope2 * (x - x2)
plot(xx, tangent2(xx), "--")
x3 = x2 - y2 / slope2
plot(x3, 0, "ko")
title("Second iteration");
```

```{code-cell}
y3 = f(x3)
print(y3)
```

从残差来看，我们似乎每次都更接近真正的根。
``````

(demo-newton-converge-python)=
``````{dropdown} @demo-newton-converge
:open:
我们再次考虑求解 $x e^x=2$，并寻找 $x=1$ 附近的解。要应用牛顿法，我们需要计算残差函数 $f$ 及其导数的值。

```{code-cell}
f = lambda x: x * exp(x) - 2
df_dx = lambda x: exp(x) * (x + 1)
```

我们不知道精确的根，因此用 `nlsolve` 求得一个近似值。

```{code-cell}
from scipy.optimize import root_scalar
r = root_scalar(f, bracket=[0.8, 1.0]).root
print(r)
```

我们取 $x_1=1$ 作为初始猜测，在循环中执行迭代，并将迭代值序列存入一个向量。

```{code-cell}
x = ones(5)
for k in range(4):
    x[k + 1] = x[k] - f(x[k]) / df_dx(x[k])

print(x)
```

下面是误差序列。

```{code-cell}
err = x - r
print(err)
```

科学计数法中的指数显然呈现出逐次加倍的趋势。我们可以根据 {eq}`quadratictest` 检验比值的变化。

```{code-cell}
logerr = log(abs(err))
for i in range(len(err) - 1):
    print(logerr[i+1] / logerr[i])
```

上面的结果清楚地表明，迭代收敛到 2，这为二次收敛提供了有力证据。
``````

(demo-newton-usage-python)=
``````{dropdown} @demo-newton-usage
:open:
假设我们要计算函数 $h(x)=e^x-x$ 的反函数。也就是说，给定 $y$，求解 $y=h(x)$，或等价地求解 $h(x)-y=0$，以确定 $x$。这个方程无法用初等函数表示其解。不过，如果给定一个数值 $y$，我们只需把它看作函数 $f(x)=e^x-x-y$ 的求根问题。
```{tip}
:class: dropdown
`enumerate` 函数在每次迭代时会生成一对值：位置索引及其对应的内容。
```

```{index} ! Python; enumerate
```

```{code-cell}
h = lambda x: exp(x) - x
dh_dx = lambda x: exp(x) - 1
y_ = linspace(h(0), h(2), 200)
x_ = zeros(y_.shape)
for (i, y) in enumerate(y_):
    f = lambda x: h(x) - y
    df_dx = lambda x: dh_dx(x)
    x = FNC.newton(f, df_dx, y)
    x_[i] = x[-1]

plot(x_, y_, label="$y=h(x)$")
plot(y_, x_, label="$y=h^{-1}(x)$")
plot([0, max(y_)], [0, max(y_)], 'k--', label="")
title("Function and its inverse")
xlabel("x"), ylabel("y"), axis("equal")
ax.grid()
legend();
```
``````
### 4.4 @section-nonlineqn-secant
(demo-secant-line-python)=
``````{dropdown} @demo-secant-line
:open:

```{code-cell}
f = lambda x: x * exp(x) - 2
xx = linspace(0.25, 1.25, 400)

fig, ax = subplots()
ax.plot(xx, f(xx), label="function")
ax.set_xlabel("$x$")
ax.set_ylabel("$f(x)$")
ax.grid();
```

从图上可以清楚地看出，根位于 $x=1$ 附近。更准确地说，区间 $[0.5,1]$ 内有一个根。因此，我们取这个区间的两个端点作为_两个_初始近似值。

```{code-cell}
x1 = 1
y1 = f(x1)
x2 = 0.5
y2 = f(x2)
ax.plot([x1, x2], [y1, y2], "ko", label="initial points")
ax.legend()
fig
```

我们不必通过计算导数来构造切线，而可以连接两点 $\bigl(x_1,f(x_1)\bigr)$ 和 $\bigl(x_2,f(x_2)\bigr)$，构造一个线性模型函数。这条直线称为_割线_。

```{code-cell}
slope2 = (y2 - y1) / (x2 - x1)
secant2 = lambda x: y2 + slope2 * (x - x2)
ax.plot(xx, secant2(xx), "--", label="secant line")
ax.legend()
fig
```

和前面一样，迭代中的下一个根估计值就是这个线性模型的根。

```{code-cell}
x3 = x2 - y2 / slope2
ax.plot(x3, 0, "o", label="root of secant")
y3 = f(x3)
print(y3)
ax.legend()
fig
```

构造下一个线性模型时，我们取最近两个点所确定的直线。下一个迭代值是这条割线的根，依此继续。

```{code-cell}
slope3 = (y3 - y2) / (x3 - x2)
x4 = x3 - y3 / slope3
print(f(x4))
```
``````

(demo-secant-converge-python)=
``````{dropdown} @demo-secant-converge
:open:
我们来检验 @demo-secant-line 中割线法的收敛情况。

```{code-cell}
f = lambda x: x * exp(x) - 2
x = FNC.secant(f, 1, 0.5)
print(x)
```

我们不知道精确的根，因此用 `root_scalar` 求一个替代值。

```{code-cell}
from scipy.optimize import root_scalar
r = root_scalar(f, bracket=[0.5, 1]).root
print(r)
```

下面是误差序列。

```{code-cell}
err = r - x
print(err)
```

光看这些数值，不容易判断收敛速率。我们可以利用 {eq}`superlinear-rate`，尝试显现超线性收敛速率。

```{code-cell}
logerr = log(abs(err))
for i in range(len(err) - 2):
    print(logerr[i+1] / logerr[i])
```

如预期，数值最终稳定在约 1.618。
``````

(demo-secant-iqi-python)=
``````{dropdown} @demo-secant-iqi
:open:
这里我们寻找方程 $x+\cos(10x)=0$ 的一个根，该根靠近 1。

```{code-cell}
f = lambda x: x + cos(10 * x)
xx = linspace(0.5, 1.5, 400)
fig, ax = subplots()
ax.plot(xx, f(xx), label="function")
ax.grid()
xlabel("$x$"), ylabel("$y$")
fig
```

我们选取三个值来启动迭代。

```{code-cell}
x = array([0.8, 1.2, 1])
y = f(x)
ax.plot(x, y, "ko", label="initial points")
ax.legend()
fig
```

如果采用正向插值，我们会求出以 $x$ 为自变量、以 $y$ 为函数值的插值多项式。但这条抛物线没有实根。

```{code-cell}
q = poly1d(polyfit(x, y, 2))  # interpolating polynomial
ax.plot(xx, q(xx), "--", label="interpolant")
ax.set_ylim(-0.1, 3), ax.legend()
fig
```

要进行反向插值，我们在插值中交换 $x$ 和 $y$ 的角色。

```{code-cell}
plot(xx, f(xx), label="function")
plot(x, y, "ko", label="initial points")

q = poly1d(polyfit(y, x, 2))  # inverse interpolating polynomial
yy = linspace(-0.1, 2.6, 400)
plot(q(yy), yy, "--", label="inverse interpolant")

grid(), xlabel("$x$"), ylabel("$y$")
legend();
```

我们要找出使 $y$ 等于零的 $x$ 值。这意味着在零点处计算 $q$。

```{code-cell}
x = hstack([x, q(0)])
y = hstack([y, f(x[-1])])
print("x:", x, "\ny:", y)
```

我们再重复几次这个过程。

```{code-cell}
for k in range(6):
    q = poly1d(polyfit(y[-3:], x[-3:], 2))
    x = hstack([x, q(0)])
    y = hstack([y, f(x[-1])])
print(f"final residual is {y[-1]:.2e}")
```

下面是误差序列。

```{code-cell}
from scipy.optimize import root_scalar
r = root_scalar(f, bracket=[0.9, 1]).root
err = x - r
print(err)
```

误差似乎呈超线性收敛，但收敛阶低于二次：

```{code-cell}
logerr = log(abs(err))
for i in range(len(err) - 1):
    print(logerr[i+1] / logerr[i])
```
``````

### 4.5 @section-nonlineqn-newtonsys
(demo-newtonsys-converge-python)=
``````{dropdown} @demo-newtonsys-converge
:open:
非线性方程组由其残差和雅可比矩阵定义。

```{code-cell}
def func(x):
    return array([
        exp(x[1] - x[0]) - 2, 
        x[0] * x[1] + x[2], 
        x[1] * x[2] + x[0]**2 - x[1]
    ])

def jac(x):
    return array([
            [-exp(x[1] - x[0]), exp(x[1] - x[0]), 0],
            [x[1], x[0], 1],
            [2 * x[0], x[2] - 1, x[1]],
    ])
```

我们以原点作为根的初始猜测。 

```{code-cell}
x1 = zeros(3)
x = FNC.newtonsys(func, jac, x1)
print(x)
```

输出每次迭代占一行，因此最后一行包含最终的牛顿估计。我们来计算它的残差。

```{code-cell}
r = x[-1]
f = func(r)
print("final residual:", f)
```

我们来检查收敛阶：

```{code-cell}
logerr = [log(norm(x[k] - r)) for k in range(x.shape[0] - 1)]
for k in range(len(logerr) - 1):
    print(logerr[k+1] / logerr[k])
```

如预期那样，对于二次收敛，收敛比显然趋近于 2。
``````

### 4.6 @section-nonlineqn-quasinewton
(demo-quasi-levenberg-python)=
``````{dropdown} @demo-quasi-levenberg
:open:
要解非线性方程组，我们只需编写定义该方程组的函数，无需编写它的雅可比矩阵。

```{code-cell}
def func(x):
    return array([
        exp(x[1] - x[0]) - 2, 
        x[0] * x[1] + x[2], 
        x[1] * x[2] + x[0]**2 - x[1]
    ])
```

在其他方面，用法都与 `newtonsys` 函数相同。

```{code-cell}
x1 = zeros(3)
x = FNC.levenberg(func, x1)
print(f"Took {len(x) - 1} iterations.")
```

检查根的精度总是明智的做法，可以通过测量残差（后向误差）来完成。

```{code-cell}
r = x[-1]
print("backward error:", norm(func(r)))
```
从范数意义下的收敛情况来看，收敛速度介于线性收敛与二次收敛之间，与割线法的情况类似：

```{code-cell}
logerr = [log(norm(x[k] - r)) for k in range(len(x) - 1)]
for k in range(len(logerr) - 1):
    print(logerr[k+1] / logerr[k])
```
``````
### 4.7 @section-nonlineqn-nlsq
(demo-nlsq-converge-python)=
``````{dropdown} @demo-nlsq-converge
:open:
我们将观察 {numref}`函数 {number} <function-levenberg>` 在最小二乘残差不同的情况下的收敛情况。先考虑一个从 $\real^2$ 映射到 $\real^3$ 的函数，以及一个接近最优点的点。

```{code-cell}
g = lambda x: array([sin(x[0] + x[1]), cos(x[0] - x[1]), exp(x[0] - x[1])])
p = array([1, 1])
```

函数 $\mathbf{g}(\mathbf{x}) - \mathbf{g}(\mathbf{p})$ 在 $\mathbf{p}$ 处的残差显然为零。我们将对这个函数施加不同程度的扰动，以产生非零残差。

```{code-cell}
for R in [1e-3, 1e-2, 1e-1]:
    # Define the perturbed function.
    f = lambda x: g(x) - g(p) + R * array([-1, 1, -1]) / sqrt(3)
    x = FNC.levenberg(f, [0, 0])
    r = x[-1]
    err = [norm(x[j] - r) for j in range(len(x) - 1)]
    normres = norm(f(r))
    semilogy(err, label=f"|| f || = {normres:.2g}")
title("Convergence of Gauss–Newton")
xlabel("iteration"), ylabel("error")
legend();
```

在扰动最小的情况下，最小化后的残差小于 $10^{-3}$，收敛看起来很可能是二次的。扰动稍大时，收敛起初表现相似，但随后突然停滞了很长时间。扰动最大时，二次收敛阶段几乎消失，整体形态看起来是线性的。
``````

(demo-nlsq-MM-python)=
``````{dropdown} @demo-nlsq-MM
:open:
```{code-cell}
m = 25
V, Km = 2, 0.5
s = linspace(0.05, 6, m)
model = lambda x: V * x / (Km + x)
w = model(s) + 0.15 * cos(2 * exp(s / 16) * s)    # noise added

fig, ax = subplots()
ax.scatter(s, w, label="data")
ax.plot(s, model(s), 'k--', label="unperturbed model")
xlabel("s"), ylabel("w")
legend();
```

```{index} ! Python; destructuring
```

我们的思路是假装不知道这些数据的来源，然后用非线性最小二乘法求出理论模型函数 $v(s)$ 的参数。在 {eq}`nlsq-misfit` 中，变量 $s$ 起到 $t$ 的作用，而 $v$ 起到 $g$ 的作用。
```{tip}
:class: dropdown
在赋值语句左侧用逗号分隔多个变量，可以对右侧进行**解构**，将向量的各个分量分别赋给这些变量。例如：
```

```{code-cell}
def misfit(c):
    V, Km = c  # rename components for clarity
    f = V * s / (Km + s) - w
    return f
```

雅可比矩阵中的导数是对 $\mathbf{x}$ 中的参数求得的。

```{code-cell}
def misfitjac(x):
    V, Km = x   # rename components for clarity
    J = zeros([m, 2])
    J[:, 0] = s / (Km + s)          # d/d(V)
    J[:, 1] = -V * s / (Km + s)**2  # d/d(Km)
    return J
```

```{code-cell}
x1 = [1, 0.75]
x = FNC.newtonsys(misfit, misfitjac, x1)
V, Km = x[-1]  # final values
print(f"estimates are V = {V:.3f}, Km = {Km:.3f}")
```

最终得到的参数值与我们用来生成无噪声数据的 $V=2$、$K_m=0.5$ 相当接近。从图形上看，模型也与原始数据吻合得很好。

```{code-cell}
# since V and Km have been updated, model() is too
ax.plot(s, model(s), label="nonlinear fit")
fig
```

对于这个特定模型，我们还可以把拟合过程线性化。将模型改写为 

```{math}
:enumerated: false
\frac{1}{w} = \frac{\alpha}{s} + \beta = \alpha \cdot s^{-1} + \beta
```

其中新的拟合参数为 $\alpha=K_m/V$ 和 $\beta=1/V$。这对应的失配函数各分量为

$$f_i([\alpha,\beta]) = \left(\alpha \cdot \frac{1}{s_i} + \beta\right) - \frac{1}{w_i}$$
其中 $i=1,\ldots,m$。虽然这个失配函数关于 $s$ 和 $w$ 是非线性的，但关于未知参数 $\alpha$ 和 $\beta$ 是线性的。因此，我们可以将它表述为一个线性最小二乘问题并求解。

```{code-cell}
from numpy.linalg import lstsq
A = array( [[1 / s[i], 1.0] for i in range(len(s))] )
z = lstsq(A, 1 / w, rcond=None)[0]
alpha, beta = z
print("alpha:", alpha, "beta:", beta)
```

这两种拟合的结果不同；它们优化的量并不相同。

```{code-cell}
linmodel = lambda x: 1 / (beta + alpha / x)
ax.plot(s, linmodel(s), label="linear fit")
ax.legend()
fig
```

在这个例子中，真正的非线性拟合显然效果更好。它优化的是原始测量量对应的残差，而不是为了算法方便而选取的某个变换后量所对应的残差。
``````