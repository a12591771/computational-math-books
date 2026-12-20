---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第13章

## 函数

(function-tensorgrid-python)=
``````{dropdown} 创建张量积网格
:open:
```{literalinclude} fncbook/fncbook/chapter13.py
:filename: tensorgrid.py
:linenos: true
:language: python
:start-at: def tensorgrid
:end-at: return mtx
```
``````

(function-poissonfd-python)=
``````{dropdown} 用有限差分法求解泊松方程
:open:
```{literalinclude} fncbook/fncbook/chapter13.py
:filename: poissonfd.py
:linenos: true
:language: python
:start-at: def poissonfd
:end-at: return U
```
``````

(function-elliptic-python)=
``````{dropdown} 用切比雪夫配置法求解椭圆型偏微分方程
:open:
```{literalinclude} fncbook/fncbook/chapter13.py
:filename: elliptic.py
:linenos: true
:language: python
:start-at: def elliptic
:end-at: return np.vectorize(evaluate)
```
``````

## 例子

```{code-cell}
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 13.1 @section-twodim-tensorprod

(demo-tensorprod-gridfun-python)=
``````{dropdown} @demo-tensorprod-gridfun
:open:
下面是{numref}`例 {number} <example-tensorprod-smallgrid>`中的网格。

```{code-cell}
m = 4
x = linspace(0, 2, m+1)
n = 2
y = linspace(1, 3, n+1)
```

给定 $f(x,y)$，我们可以用推导式语法求出 $\operatorname{mtx}(f)$。

```{code-cell}
f = lambda x, y: cos(pi * x * y - y)
F = array( [ [f(xi, yj) for yj in y] for xi in x ] )
print(F)
```

我们可以先选取更细的网格，再绘制函数的精美图像。不过，等高线图和曲面图绘制函数要求传入 *mtx($f$) 的转置矩阵*。
```{tip}
:class: dropdown
若要突出显示函数值偏离零的情况，可使用 `RdBu` 之类的色图，并将颜色范围设为关于零对称。
```

::::{warning}
`matplotlib` 中的等高线图和曲面图绘制函数要求传入 `mtx` 输出结果的 *转置矩阵*。如果忘记转置，$x$ 轴和 $y$ 轴就会互换。
::::

```{code-cell}
m, n = 80, 70
x = linspace(0, 2, m+1)
y = linspace(1, 3, n+1)
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)
F = mtx(f)

pcolormesh(X.T, Y.T, F.T, cmap="RdBu", vmin=-1, vmax=1, shading="gouraud")
axis("equal"),  colorbar()
xlabel("$x$"),  ylabel("$y$");
```
``````

(demo-tensorprod-disksphere-python)=
``````{dropdown} @demo-tensorprod-disksphere
:open:
对于极坐标形式给出的函数，例如 $f(r,\theta)=1-r^4$，只需在 $(r,\theta)$ 空间中建立网格，就能轻松构造定义在单位圆盘上的函数。

```{code-cell}
r = linspace(0, 1, 41)
theta = linspace(0, 2*pi, 121)
mtx, R, Theta, _, _, _ = FNC.tensorgrid(r, theta)

F = mtx(lambda r, theta: 1 - r**4)    

contourf(R.T, Theta.T, F.T, levels=20)
colorbar()
xlabel("$r$"),  ylabel("$\\theta$");
```

当然，我们更习惯在 $(x,y)$ 平面而不是 $(r,\theta)$ 平面上看这类图像。为此，我们建立坐标函数 $x$ 和 $y$ 对应的矩阵。

```{code-cell}
X, Y = R * cos(Theta), R * sin(Theta)
contourf(X.T, Y.T, F.T, levels=20)
colorbar(),  axis("equal")
xlabel("$x$"),  ylabel("$y$");
```

对于这类函数，$r=0$ 这条线上的函数值必须相同；$\theta=0$ 这条线上的函数值也应与 $\theta=2\pi$ 这条线上的函数值相同。否则，将定义域解释为单位圆盘就毫无意义。如果函数是用 $x$ 和 $y$ 定义的，那么可以利用 {eq}`unitdiskparam` 根据 $r$ 和 $\theta$ 来定义 $x$ 和 $y$。

``````

(demo-tensorprod-diff-python)=
``````{dropdown} @demo-tensorprod-diff
:open:
我们定义一个函数，并列出它的两个精确偏导数以供参考。

```{code-cell}
u = lambda x, y: sin(pi * x * y - y)
du_dx = lambda x, y: pi * y * cos(pi * x * y - y)
du_dy = lambda x, y: (pi * x - 1) * cos(pi * x * y - y)
```

我们将使用等距网格和 `diffmat2` 实现的二阶有限差分。首先，来看精确偏导数的图像。

```{code-cell}
m, n = 80, 70
x, Dx, Dxx = FNC.diffmat2(m, [0, 2])
y, Dy, Dyy = FNC.diffmat2(n, [1, 3])
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)

U = mtx(u)
dU_dX = mtx(du_dx)
dU_dY = mtx(du_dy)

subplot(1, 2, 1)
contourf(X, Y, dU_dX)
title("$u$"),  axis("equal")
subplot(1, 2, 2)
contourf(X, Y, dU_dY)
title("$\\partial u/\\partial y$"),  axis("equal");
```

现在比较精确偏导数与有限差分近似。由于这里比较的是带符号误差，我们使用关于零对称的颜色映射。

```{code-cell}
subplot(1, 2, 1)
err_x = Dx @ U - dU_dX
M = max(abs(err_x))
pcolormesh(X, Y, err_x, shading="gouraud", cmap="RdBu", vmin=-M, vmax=M)
colorbar()
title("error in $\\partial u/\\partial x$"),  axis("equal")

subplot(1, 2, 2)
err_y = U @ Dy.T - dU_dY
M = max(abs(err_y))
pcolormesh(X, Y, err_y, shading="gouraud", cmap="RdBu", vmin=-M, vmax=M)
colorbar()
title("error in $\\partial u/\\partial y$"),  axis("equal");
```

误差最大的地方恰好也是导数本身最大的地方，这并不令人意外。
``````

### 13.2 @section-twodim-diffadv

(demo-diffadv-vec-python)=
``````{dropdown} @demo-diffadv-vec
:open:

```{code-cell}
m, n = 4, 3
x = linspace(0, 2, m+1)
y = linspace(-3, 0, n+1)

f = lambda x, y: cos(0.75 * pi * x * y - 0.5 * pi * y)
mtx, X, Y, vec, unvec, _ = FNC.tensorgrid(x, y)
F = mtx(f)
print(f"function on a {m}x{n} grid:")
with printoptions(precision=4, suppress=True):
    print(F)

print("vec(F):")
with printoptions(precision=4, suppress=True):
    print(vec(F))
```

`unvec` 操作是 `vec` 的逆操作。

```{code-cell}
print("unvec(vec(F)):")
with printoptions(precision=4, suppress=True):
    print(unvec(vec(F)))
```
``````

(demo-diffadv-heat-python)=
``````{dropdown} @demo-diffadv-heat
:open:

我们先定义矩形区域的离散化。

```{code-cell}
m, n = 60, 40
x, Dx, Dxx = FNC.diffper(m, [-1, 1])
y, Dy, Dyy = FNC.diffper(n, [-1, 1])
mtx, X, Y, vec, unvec, _ = FNC.tensorgrid(x, y)
```

下面是在网格上取值的初始条件。

```{code-cell}
u_init = lambda x, y: sin(4 * pi * x) * exp(cos(pi * y))
U0 = mtx(u_init)
mx = max(abs(U0))
pcolormesh(X, Y, U0, vmin=-mx, vmax=mx, cmap="RdBu", shading="gouraud")
axis("equal"),  colorbar()
xlabel("$x$"),  ylabel("$y$")
title("Initial condition");
```

下面的函数计算未知量的时间导数。未知量的形状是向量，但实际计算使用的是矩阵形状。

```{code-cell}
alpha = 0.1
def du_dt(t, u):
    U = unvec(u)
    Uyy = Dxx @ U
    Uxx = U @ Dyy.T
    dU_dt = alpha * (Uxx + Uyy)  # PDE
    return vec(dU_dt)
```

由于这个问题是抛物型问题，适合使用刚性时间积分器。

```{code-cell}
from scipy.integrate import solve_ivp
sol = solve_ivp(du_dt, (0, 0.2), vec(U0), method="BDF", dense_output=True)
U = lambda t: unvec(sol.sol(t))
```

我们可以使用上面定义的函数 `U`，求出任意时刻的解。它返回一个由网格上的数值组成的矩阵。

```{tip}
:class: dropdown
为了绘制任意时刻的解，我们采用与初始条件相同的颜色尺度，这样更便于比较图像。
```

```{code-cell}
pcolormesh(X.T, Y.T, U(0.02).T, 
    vmin=-mx, vmax=mx, cmap="RdBu", shading="gouraud")
axis("equal"),  colorbar()
xlabel("$x$"),  ylabel("$y$")
title("Heat equation, t=0.02");
```

动画展示了解如何趋近于一个均匀值。

```{code-cell}
from matplotlib import animation
fig, ax = subplots()
obj = ax.pcolormesh(X, Y, U(0), vmin=-mx, vmax=mx, cmap="RdBu", shading="gouraud")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$"),  ax.set_ylabel("$y$")
ax.set_aspect("equal")
ax.set_title("Heat equation on a periodic domain")
def snapshot(t):
    global obj
    obj.remove()
    obj = ax.pcolormesh(X, Y, U(t), vmin=-mx, vmax=mx, cmap="RdBu", shading="gouraud")
    time_text.set_text(f"t = {t:.2f}")

anim = animation.FuncAnimation(fig, snapshot, frames=linspace(0, 0.2, 41))
anim.save("heat-2d.mp4", fps=30)
close()
```

![二维热方程](heat-2d.mp4)

``````

(demo-diffadv-advdiff-python)=
``````{dropdown} @demo-diffadv-advdiff
:open:

第一步是定义区域的离散化。

```{code-cell}
m, n = 50, 36
x, Dx, Dxx = FNC.diffcheb(m, [-1, 1])
y, Dy, Dyy = FNC.diffcheb(n, [-1, 1])
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)
u_init = lambda x, y: (1 + y) * (1 - x)**4 * (1 + x)**2 * (1 - y**4)
```

我们定义 `extend` 和 `chop` 函数来处理狄利克雷边界条件。

```{code-cell}
def chop(U):
    return U[1:-1, 1:-1]

def extend(W):
    U = zeros((m+1, n+1))
    U[1:-1, 1:-1] = W
    return U
```

现在，我们再调用一次 @function-tensorgrid，得到内部点的重排函数，并据此定义 `pack` 和 `unpack` 函数。

```{code-cell}
_, _, _, vec, unvec, _ = FNC.tensorgrid(x[1:-1], y[1:-1])
pack = lambda U: vec(chop(U))          # restrict to interior, then vectorize
unpack = lambda w: extend(unvec(w))    # reshape, then extend to boundary
```

现在可以定义初值问题，并用刚性求解器求解。

```{code-cell}
ep = 0.05
def dw_dt(t, w):
    U = unpack(w)
    Uyy = Dxx @ U
    Uxx = U @ Dyy.T 
    dU_dt = 1 - Dx @ U + ep * (Uxx + Uyy)
    return pack(dU_dt)

U0 = mtx(u_init)
sol = solve_ivp(dw_dt, (0, 2), pack(U0), method="BDF", dense_output=True)
```

在某个特定的 $t$ 值处计算解时，会得到一个包含内部网格点值的向量。`unpack` 将其转换为包含所有网格点值的完整矩阵。

```{code-cell}
U = lambda t: unpack(sol.sol(t))    # matrix-valued function of time

pcolormesh(X.T, Y.T, U(0.5).T, cmap="Blues", shading="gouraud")
colorbar()
xlabel("$x$"),  ylabel("$y$")
axis("equal"),  title("Solution at t=0.5");
```

```{code-cell}
mx = max([max(U(t)) for t in linspace(0, 2, 21)])
fig, ax = subplots()
obj = ax.pcolormesh(X.T, Y.T, U(0).T, vmin=0, vmax=2, cmap="Blues", shading="gouraud")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$"),  ax.set_ylabel("$y$")
ax.set_aspect("equal")
ax.set_title("Advection-diffusion in 2d")
def snapshot(t):
    global obj
    obj.remove()
    obj = ax.pcolormesh(X.T, Y.T, U(t).T, vmin=0, vmax=mx, cmap="Blues", shading="gouraud")
    time_text.set_text(f"t = {t:.2f}")

anim = animation.FuncAnimation(fig, snapshot, frames=linspace(0, 2, 81))
anim.save("advdiff-2d.mp4", fps=30)
close()
```

![二维对流扩散方程](advdiff-2d.mp4)
``````

(demo-diffadv-wave-python)=
``````{dropdown} @demo-diffadv-wave
:open:
我们从离散化和初始条件开始。

```{code-cell}
m, n = 40, 42
x, Dx, Dxx = FNC.diffcheb(m, [-2, 2])
y, Dy, Dyy = FNC.diffcheb(n, [-2, 2])
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)

U0 = mtx(lambda x, y: (x + 0.2) * exp(-12 * (x**2 + y**2)))
V0 = zeros(U0.shape)
```

我们需要为 $u$ 分量定义截取和延拓操作。这与 @demo-diffadv-advdiff 中的做法相同。

```{code-cell}
def extend(U):
    UU = zeros((m+1, n+1))
    UU[1:-1, 1:-1] = U
    return UU

def chop(U):
    return U[1:-1, 1:-1]
```

```{code-cell}
_, _, _, vec_v, unvec_v, _ = FNC.tensorgrid(x, y)
_, _, _, vec_u, unvec_u, _ = FNC.tensorgrid(x[1:-1], y[1:-1])
N = (m-1) * (n-1)    # number of interior points

def pack(U, V): 
    return hstack([vec_u(chop(U)), vec_v(V)])

def unpack(w):
    U = extend(unvec_u(w[:N]))
    V = unvec_v(w[N:])
    return U, V
```

现在可以定义初值问题并求解。由于这个问题是双曲型的，使用非刚性积分器比使用刚性积分器更快。

```{code-cell}
def dw_dt(t, w):
    U, V = unpack(w)
    dU_dt = V
    dV_dt = Dxx @ U + U @ Dyy.T
    return pack(dU_dt, dV_dt)

from scipy.integrate import solve_ivp
sol = solve_ivp(dw_dt, (0, 4), pack(U0, V0), method="RK45", dense_output=True)
U = lambda t: unpack(sol.sol(t))[0]
```

```{code-cell}
fig, ax = subplots()
obj = ax.pcolormesh(X, Y, U(0), vmin=-0.1, vmax=0.1, cmap="RdBu", shading="gouraud")
time_text = ax.text(0.05, 0.9, '', transform=ax.transAxes)
ax.set_xlabel("$x$"),  ax.set_ylabel("$y$")
ax.set_aspect("equal")
ax.set_title("Wave equation in 2d")

def snapshot(t):
    global obj
    obj.remove()
    obj = ax.pcolormesh(X, Y, U(t), vmin=-0.1, vmax=0.1, cmap="RdBu", shading="gouraud")
    time_text.set_text(f"t = {t:.2f}")

anim = animation.FuncAnimation(fig, snapshot, frames=linspace(0, 4, 91))
anim.save("wave-2d.mp4", fps=30);
close()
```

![二维波动方程](wave-2d.mp4)
``````

### 13.3 @section-twodim-laplace

(demo-laplace-kron-python)=
``````{dropdown} @demo-laplace-kron
:open:

```{code-cell}
A = array([[1, 2], [-2, 0]])
B = array([[1, 10, 100], [-5, 5, 3]])
print("A:")
print(A)
print("B:")
print(B)
```

直接应用定义，可得

```{code-cell}
A_kron_B = vstack([ hstack([A[0, 0] * B, A[0, 1] * B]), hstack([A[1, 0] * B, A[1, 1] * B]) ])
print(A_kron_B)
```

```{index} ! Python; kron
```

不过，更合适的做法是使用 NumPy 的 `kron`；如果需要保留稀疏性，则使用 `scipy.sparse` 中的版本。

```{code-cell}
kron(A, B)
```
``````

(demo-laplace-fd-python)=
``````{dropdown} @demo-laplace-fd
:open:
这里采用一种粗略的离散化方法作示例。

```{code-cell}
m, n = 5, 6
x, Dx, Dxx = FNC.diffmat2(m, [0, 3])
y, Dy, Dyy = FNC.diffmat2(n, [-1, 1])
mtx, X, Y, vec, unvec, is_boundary = FNC.tensorgrid(x, y)
```

下面看看我们称为 $\mathbf{L}$ 的矩阵（离散拉普拉斯算子），此时还没有针对边界条件作任何修改。克罗内克积与有限差分的组合会产生一种典型的稀疏模式。

```{code-cell}
import scipy.sparse as sp
Dxx = sp.lil_matrix(Dxx)
Dyy = sp.lil_matrix(Dyy)
Ix = sp.eye(m+1)
Iy = sp.eye(n+1)
A = sp.kron(Iy, Dxx) + sp.kron(Dyy, Ix)

spy(A)
title("Matrix before imposing BC");
```

方程的数量为 $(m+1)(n+1)$，也就是网格上的点总数。

```{code-cell}
N = (m+1) * (n+1)
```

现在使用 @function-tensorgrid 的最终输出。它是一个布尔数组，指示网格上的哪些点位于边界上。

```{code-cell}
spy(is_boundary)
title("Boundary points");
```

为了施加狄利克雷边界条件，我们用边界指示数组索引系统矩阵的行。

```{tip}
:class: dropdown
修改稀疏数组的行时，操作数必须采用一种特定的稀疏存储格式，称为 `lil`。转换不会自动进行，因为转换可能很慢；因此，我们建议尽可能避免转换。这里为了让概念更简单，才这样处理。
```

```{code-cell}
I = sp.eye(N, format="lil")
idx = vec(is_boundary)
A = A.tolil()
A[idx, :] = I[idx, :];    # Dirichlet conditions

spy(A)
title("Matrix with Dirichlet BC imposed");
```

接下来，在网格上计算 $\phi$，得到线性系统的右端向量；然后修改边界行，使其取边界值——本例中边界值为零。

```{code-cell}
f = lambda x, y: x**2 - y + 2
b = vec(mtx(f))
b[idx] = 0
```

现在可以求解 $\mathbf{u}$，再将其重新解释为矩阵形状的 $\mathbf{U}$，也就是网格上的解。

```{code-cell}
from scipy.sparse.linalg import spsolve
u = spsolve(A.tocsr(), b)
U = unvec(u)
with printoptions(precision=4, suppress=True):
    print(U)
```
``````

(demo-laplace-poisson-python)=
``````{dropdown} @demo-laplace-poisson
:open:

首先，在 $[0,1]\times[0,2]$ 上定义问题。

```{code-cell}
f = lambda x, y: -sin(3 * x * y - 4 * y) * (9 * y**2 + (3 * x - 4) ** 2)
g = lambda x, y: sin(3 * x * y - 4 * y)
xspan = [0, 1]
yspan = [0, 2]
```

下面是有限差分解。

```{code-cell}
U, X, Y = FNC.poissonfd(f, g, 50, xspan, 80, yspan)
```

```{code-cell}
:tags: hide-input
pcolormesh(X.T, Y.T, U.T, cmap="viridis")
xlabel("$x$"),  ylabel("$y$"),  axis("equal")
colorbar(), title("Solution of Poisson's equation");
```

由于这是一个解已知的人工问题，我们可以绘制误差图。误差是关于 $x$ 和 $y$ 的光滑函数，并且边界上的误差必须为零；否则，就说明边界条件的实现有误。

```{code-cell}
error = g(X, Y) - U    # because we set up g as the exact solution
M = max(abs(error))

pcolormesh(X.T, Y.T, error.T, vmin=-M, vmax=M, cmap="RdBu")
xlabel("$x$"),  ylabel("$y$"),  axis("equal")
colorbar(),  title("Error");
```
``````

### 13.4 @section-twodim-nonlinear

(demo-nonlinear2d-mems-python)=
``````{dropdown} @demo-nonlinear2d-mems
:open:
我们只需为偏微分方程定义 {eq}`nonlinpdepde` 中的 $\phi$，并为边界条件定义一个恒为零的函数。

```{code-cell}
lamb = 1.5
phi = lambda x, y, u, ux, uxx, uy, uyy: uxx + uyy - lamb / (u + 1)**2
g = lambda x, y: 0
```

下面给出 $m=15$、$n=8$ 时的解。

```{code-cell}
u = FNC.elliptic(phi, g, 15, [0, 2.5], 8, [0, 1])

print(f"solution at (2, 0.6) is {u(2, 0.6):.7f}")
```

```{code-cell}
:tags: hide-input
x = linspace(0, 2.5, 90)
y = linspace(0, 1, 60)
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)
U = mtx(u)

pcolormesh(X.T, Y.T, U.T, cmap="viridis")
xlabel("$x$"),  ylabel("$y$"),  axis("equal")
colorbar()
title("Solution of the MEMS equation in 2d");
```

没有精确解时，我们怎样才能确信数值解是准确的？首先，Levenberg 迭代在没有发出警告的情况下收敛了，因此我们可以相信离散方程已经得到求解。边界值也很容易检查。例如，

```{code-cell}
err = norm(u(x, 0) - g(x, 0), inf)
print(f"max error on bottom edge: {err:.2e}")
```

假设我们正确地编码了偏微分方程，那么剩下的误差来源就是离散化产生的截断误差。我们可以稍微加密网格，观察数值解的变化幅度，以此估计截断误差。

```{code-cell}
x_test = linspace(0, 2.5, 6)
y_test = linspace(0, 1, 6)
mtx_test, X_test, Y_test, _, _, _ = FNC.tensorgrid(x_test, y_test)

with printoptions(precision=7, suppress=True):
    print(mtx_test(u))
```

```{code-cell}
u = FNC.elliptic(phi, g, 25, [0, 2.5], 14, [0, 1])
with printoptions(precision=7, suppress=True):
    print(mtx_test(u))
```

原来的数值解似乎准确到约四位有效数字。

``````

(demo-nonlinear-advdiff-python)=
``````{dropdown} @demo-nonlinear-advdiff
:open:

```{code-cell}
phi = lambda x, y, u, ux, uxx, uy, uyy: 1 - ux - 2*uy + 0.05 * (uxx + uyy)
g = lambda x, y: 0
u = FNC.elliptic(phi, g, 32, [-1, 1], 32, [-1, 1])
```

```{code-cell}
x = y = linspace(-1, 1, 70)
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)
U = mtx(u)

pcolormesh(X.T, Y.T, U.T, cmap="viridis")
xlabel("$x$"),  ylabel("$y$"),  axis("equal")
colorbar()
title("Steady advection–diffusion");
```

``````

(demo-nonlinear2d-allencahn-python)=
``````{dropdown} @demo-nonlinear2d-allencahn
:open:

下面定义了单位正方形 $[0,1]^2$ 上的偏微分方程，以及一个非平凡的 Dirichlet 边界条件。

```{code-cell}
phi = lambda x, y, u, ux, uxx, uy, uyy: u * (1 - u**2) + 0.05 * (uxx + uyy)
g = lambda x, y: tanh(5 * (x + 2*y - 1))
```

我们求解这个偏微分方程，然后绘制数值解。

```{code-cell}
u = FNC.elliptic(phi, g, 36, [0, 1], 36, [0, 1])
```

```{code-cell}
:tags: hide-input
x = y = linspace(0, 1, 70)
mtx, X, Y, _, _, _ = FNC.tensorgrid(x, y)
U = mtx(u)
pcolormesh(X.T, Y.T, U.T, cmap="viridis")
xlabel("$x$"),  ylabel("$y$"),  axis("equal")
colorbar(),  title("Steady Allen–Cahn equation");
```
``````