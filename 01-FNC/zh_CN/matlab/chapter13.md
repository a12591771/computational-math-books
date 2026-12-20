---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 13 章

## 函数

(function-tensorgrid-matlab)=
``````{dropdown} 创建张量积网格
:open:
```{literalinclude} FNC-matlab/tensorgrid.m
:language: matlab
:linenos: true
```
``````

(function-poissonfd-matlab)=
``````{dropdown} 用有限差分法求解泊松方程
:open:
```{literalinclude} FNC-matlab/poissonfd.m
:language: matlab
:linenos: true
```
``````

(function-elliptic-matlab)=
``````{dropdown} 用切比雪夫配点法求解椭圆型偏微分方程
:open:
```{literalinclude} FNC-matlab/elliptic.m
:language: matlab
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+1;
```

### 13.1 @section-twodim-tensorprod

(demo-tensorprod-gridfun-matlab)=
``````{dropdown} @demo-tensorprod-gridfun
:open:
下面是 {numref}`示例 {number} <example-tensorprod-smallgrid>` 中的网格。

```{code-cell}
m = 4;   
x = linspace(0, 2, m+1);
n = 2;   
y = linspace(1, 3, n+1);
```

给定 $f(x,y)$，我们可以使用推导式语法求出 $\operatorname{mtx}(f)$。

```{code-cell}
[mtx, X, Y] = tensorgrid(x, y);
f = @(x, y) cos(pi * x .* y - y);
F = mtx(f)
```

我们可以先选取更细的网格，再绘制函数的精美图像。不过，等高线图和曲面图绘图函数要求传入 *mtx($f$) 的转置*。
```{tip}
:class: dropdown
若要突出函数偏离零水平面的部分，可使用 `redsblues` 之类的色图，并将颜色范围设为关于零对称。
```

::::{warning}
等高线图和曲面图绘图函数要求传入 `mtx` 输出结果的 *转置*。如果忘记转置，$x$ 轴和 $y$ 轴就会互换。
::::

```{code-cell}
m = 80;  x = linspace(0, 2, m+1);
n = 60;  y = linspace(1, 3, n+1);
[mtx, X, Y] = tensorgrid(x, y);
F = mtx(f);

pcolor(X', Y', F')
shading interp
colormap(redsblues),  colorbar
axis equal
xlabel("x"),  ylabel("y")
```
``````

(demo-tensorprod-disksphere-matlab)=
``````{dropdown} @demo-tensorprod-disksphere
:open:
对于用极坐标形式给出的函数，例如 $f(r,\theta)=1-r^4$，只需在 $(r,\theta)$ 空间中建立网格，就可以轻松构造单位圆盘上的函数。

```{code-cell}
r = linspace(0, 1, 41);
theta = linspace(0, 2*pi, 121);
[mtx, R, Theta] = tensorgrid(r, theta);
F = mtx(@(r, theta) 1 - r.^4);
clf,  colormap(parula)
contourf(R', Theta', F', 20)
shading flat
xlabel("r"),  ylabel("\theta"), 
title("A polar function")   
```

当然，我们通常习惯在 $(x,y)$ 平面上观察这类图像，而不是在 $(r,\theta)$ 平面上。为此，我们构造坐标函数 $x$ 和 $y$ 对应的矩阵。

```{code-cell}
X = R .* cos(Theta);  Y = R .* sin(Theta);
contourf(X', Y', F', 20)
axis equal,  shading interp  
xlabel('x'),  ylabel('y')
title('Function over the unit disk')  
```

对于这类函数，$r=0$ 线上的函数值必须相同，$\theta=0$ 线上的函数值也应与 $\theta=2\pi$ 线上的函数值相同。否则，把定义域看作单位圆盘就毫无意义。如果函数用 $x$ 和 $y$ 表示，则可利用 {eq}`unitdiskparam` 将它们写成 $r$ 和 $\theta$ 的函数。

``````

(demo-tensorprod-diff-matlab)=
``````{dropdown} @demo-tensorprod-diff
:open:
我们先定义一个函数，并列出它的两个精确偏导数以供参考。

```{code-cell}
u = @(x, y) sin(pi * x .* y - y);
du_dx = @(x, y) pi * y .* cos(pi * x .* y - y);
du_dy = @(x, y) (pi * x - 1) .* cos(pi * x .* y - y);
```

我们将使用等距网格，并采用 `diffmat2` 实现的二阶有限差分。

```{code-cell}
m = 80;  [x, Dx] = diffmat2(m, [0, 2]);
n = 70;  [y, Dy] = diffmat2(n, [1, 3]);
[mtx, X, Y] = tensorgrid(x, y);
U = mtx(u);
dU_dX = mtx(du_dx);
dU_dY = mtx(du_dy);
```

首先，我们来看精确偏导数的图像。

```{code-cell}
clf,  subplot(1, 2, 1)
pcolor(X', Y', dU_dX')
axis equal,  shading interp
title('∂u/∂x')
subplot(1, 2, 2)
pcolor(X', Y', dU_dY')
axis equal,  shading interp
title('∂u/∂y')
```

现在，我们将精确偏导数与有限差分近似进行比较。由于误差有正有负，我们采用关于零对称的颜色映射。

```{code-cell}
err = dU_dX - Dx * U;
subplot(1, 2, 1)
M = max(abs(err(:)));
pcolor(X', Y', err')
colorbar,  clim([-M, M])
axis equal,  shading interp
title('error in ∂u/∂x')

err = dU_dY - U * Dy';
subplot(1,2,2)
M = max(abs(err(:)));
pcolor(X', Y', err')
colorbar,  clim([-M, M])
axis equal,  shading interp
colormap(redsblues)
title('error in ∂u/∂y')
```

不出所料，导数本身较大的地方，误差也最大。
``````

### 13.2 @section-twodim-diffadv

(demo-diffadv-vec-matlab)=
``````{dropdown} @demo-diffadv-vec
:open:

```{code-cell}
m = 4;  n = 3;
x = linspace(0, 2, m+1);
y = linspace(-3, 0, n+1);

f = @(x, y) cos(0.75*pi * x .* y - 0.5*pi * y);
[mtx, X, Y, vec, unvec] = tensorgrid(x, y);
F = mtx(f);
disp("function on a 4x3 grid:")
disp(F)
```

```{code-cell}
disp("vec(F):")
disp(vec(F))
```

`unvec` 操作是 `vec` 的逆操作。

```{code-cell}
disp("unvec(vec(F)):")
disp(unvec(vec(F)))
```
``````

(demo-diffadv-heat-matlab)=
``````{dropdown} @demo-diffadv-heat
:open:

我们先定义矩形区域的离散化。

```{code-cell}
m = 60;  n = 40;
[x, Dx, Dxx] = diffper(m, [-1, 1]);
[y, Dy, Dyy] = diffper(n, [-1, 1]);
[mtx, X, Y, vec, unvec] = tensorgrid(x, y);
```

下面是在网格上取值的初始条件。

```{code-cell}
U0 = sin(4*pi*X) .* exp( cos(pi*Y) );
clf,  surf(X', Y', U0')
mx = max(abs(vec(U0)));
clim([-mx, mx]),  shading interp
colormap(redsblues)
xlabel('x'),  ylabel('y')  
title('Initial condition')  
```

下面的函数计算形状为向量的未知量的时间导数。不过，实际计算采用矩阵形状进行。

```{literalinclude} f13_2_heat.m
:language: matlab
```

由于这是一个抛物型问题，因此适合采用刚性时间积分方法。

```{code-cell}
odefun = @(t, u) f13_2_heat(t, u, {0.1, Dxx, Dyy, vec, unvec});
sol = ode15s(odefun, [0, 0.2], vec(U0));
U = @(t) unvec(deval(sol, t));
```

我们可以使用上面定义的函数 `U`，求出任意时刻的解。该函数输出一个由网格上各点的值组成的矩阵。

```{tip}
:class: dropdown
要绘制任意时刻的解，我们采用与初始条件相同的颜色尺度，这样更便于比较图像。
```

```{code-cell}
:tags: hide-input
surf(X', Y', U(0.05)')
clim([-mx, mx]),  shading interp
colormap(redsblues)
xlabel('x'),  ylabel('y')  
title('Solution at t = 0.05') 
```

动画展示了解如何趋于一个常数值。

```{code-cell}
:tags: hide-input, remove-output
title('Heat equation on a periodic domain')
vid = VideoWriter("figures/2d-heat.mp4","MPEG-4");
vid.Quality = 85;
open(vid);
for t = linspace(0, 0.2, 61)
    cla, surf(X', Y', U(t)')
    zlim([-3, 3]),  clim([-mx, mx])
    shading interp
    str = sprintf("t = %.2f", t);
    text(-0.9, 0.75, 2, str, fontsize=14);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![二维热方程](figures/2d-heat.mp4)

``````

(demo-diffadv-advdiff-matlab)=
``````{dropdown} @demo-diffadv-advdiff
:open:

第一步是定义区域的离散化和初始状态。

```{code-cell}
m = 50;  n = 40;
[x, Dx, Dxx] = diffcheb(m, [-1, 1]);
[y, Dy, Dyy] = diffcheb(n, [-1, 1]);
[mtx, X, Y] = tensorgrid(x, y);
u_init = @(x, y) (1+y) .* (1-x).^4 .* (1+x).^2 .* (1-y.^4);
```

我们定义函数 `extend` 和 `chop` 来处理狄利克雷边界条件。

```{code-cell}
chop = @(U) U(2:m, 2:n);
z = zeros(1, n-1);
extend = @(W) [ zeros(m+1, 1) [z; W; z] zeros(m+1, 1)];
```

现在，我们再调用一次 @function-tensorgrid，获取内部点的重塑函数，并据此定义 `pack` 和 `unpack` 函数。

```{code-cell}
[~, ~, ~, vec, unvec] = tensorgrid(x(2:m), y(2:n));
pack = @(U) vec(chop(U));
unpack = @(w) extend(unvec(w));
```

现在可以定义并求解初值问题了，这里使用刚性求解器。

```{literalinclude} f13_2_advdiff.m
:language: matlab
```

```{code-cell}
odefun = @(t, u) f13_2_advdiff(t, u, {0.05, Dx, Dxx, Dy, Dyy, pack, unpack});
u_init = pack(mtx(u_init));
sol = ode15s(odefun, [0, 2], u_init);
```

在某个特定的 $t$ 值处计算解时，我们得到一个由内部网格点的值组成的向量。`unpack` 会将其转换为包含所有网格点值的完整矩阵。

```{code-cell}
U = @(t) unpack(deval(sol, t));

clf,  pcolor(X', Y', U(0.5)')
clim([0, 2.3]), shading interp
axis equal,  colormap(sky), colorbar
title('Advection-diffusion at t = 0.5')  
xlabel('x'),  ylabel('y')  
```

```{code-cell}
:tags: hide-input, remove-output
hold on
vid = VideoWriter("figures/2d-advdiff.mp4","MPEG-4");
vid.Quality = 85;
open(vid);
title("Advection-diffusion in 2d")
for t = linspace(0, 2, 81)
    cla, pcolor(X', Y', U(t)')
    shading interp
    str = sprintf("t = %.2f", t);
    text(-1.5, 0.75, str, fontsize=14);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![二维对流扩散方程](figures/2d-advdiff.mp4)
``````

(demo-diffadv-wave-matlab)=
``````{dropdown} @demo-diffadv-wave
:open:
我们从离散化和初始条件开始。

```{code-cell}
m = 40; n = 42;
[x, Dx, Dxx] = diffcheb(m, [-2, 2]);
[y, Dy, Dyy] = diffcheb(n, [-2, 2]);
[mtx, X, Y] = tensorgrid(x, y);

u_init = @(x, y) (x+0.2) .* exp(-12*(x.^2 + y.^2));
U0 = mtx(u_init);
V0 = zeros(size(U0));
```

我们需要为 $u$ 分量定义截取和延拓操作。这与 @demo-diffadv-advdiff 中的做法相同。

```{code-cell}
chop = @(U) U(2:m, 2:n);
z = zeros(1, n-1);
extend = @(U) [ zeros(m+1, 1) [z; U; z] zeros(m+1, 1)];
```

对于仅含内部点的网格和完整网格，`vec` 和 `unvec` 操作有所不同。

```{code-cell}
[~, ~, ~, vec_v, unvec_v] = tensorgrid(x, y);
[~, ~, ~, vec_u, unvec_u] = tensorgrid(x(2:m), y(2:n));
N = (m-1) * (n-1);

pack = @(U, V) [vec_u(chop(U)); vec_v(V)];
unpack = @(u) f13_2_wave_unpack(u, N, unvec_u, unvec_v, extend);
```

```{literalinclude} f13_2_wave_unpack.m
:language: matlab
```

现在可以定义并求解初值问题了。由于这是一个双曲型问题，使用非刚性积分器比使用刚性积分器更快。

```{literalinclude} f13_2_wave.m
:language: matlab
```

```{code-cell}
odefun = @(t, u) f13_2_wave(t, u, {Dxx, Dyy, pack, unpack});
ivp.InitialTime = 0;
z_init = pack(U0, V0);
ivp_sol = ode45(odefun, [0, 4], z_init);
sol = @(t) deval(ivp_sol, t);
```

```{code-cell}
clf
[U, V] = unpack(sol(0.5));
pcolor(X', Y', U')
axis equal,  clim([-0.1, 0.1])
colormap(redsblues),  shading interp
xlabel("x"),  ylabel("y")
title("Wave equation at t = 0.5")
```

```{code-cell}
:tags: hide-input, remove-output
hold on
vid = VideoWriter("figures/2d-wave.mp4","MPEG-4");
vid.Quality = 85;
open(vid);
title("Wave equation in 2d")
for t = linspace(0, 4, 121)
    [U, V] = unpack(sol(t));
    cla, pcolor(X, Y, U)
    shading interp
    str = sprintf("t = %.2f", t);
    text(-3, 1.75, str, fontsize=14);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
  
```

![二维波动方程](figures/2d-wave.mp4)
``````

### 13.3 @section-twodim-laplace

(demo-laplace-kron-matlab)=
``````{dropdown} @demo-laplace-kron
:open:

```{code-cell}
A = [1, 2; -2, 0];
B = [1, 10, 100; -5, 5, 3];
disp("A:")
disp(A)
disp("B:")
disp(B)
```

按定义手动计算，得到

```{code-cell}
A_kron_B = [
    A(1,1)*B  A(1,2)*B;
    A(2,1)*B  A(2,2)*B
    ]
```

```{index} ! MATLAB; kron
```

不过，用 `kron` 更合适。

```{code-cell}
kron(A, B)
```
``````

(demo-laplace-fd-matlab)=
``````{dropdown} @demo-laplace-fd
:open:
这里采用一种粗略的离散化方法作说明。

```{code-cell}
m = 6;  n = 5;
[x, Dx, Dxx] = diffmat2(m, [0, 3]);
[y, Dy, Dyy] = diffmat2(n, [-1, 1]);
[mtx, X, Y, vec, unvec, is_boundary] = tensorgrid(x, y);
````

Here is a look at the matrix we called $\mathbf{L}$ (the discrete Laplacian), before any modifications are made for the boundary conditions. The combination of Kronecker products and finite differences produces a characteristic sparsity pattern.

```{code-cell}
A = kron(speye(n+1), sparse(Dxx)) + kron(sparse(Dyy), speye(m+1));
clf,  spy(A)
title("System matrix before boundary conditions")
```

方程的个数为 $(m+1)(n+1)$，也就是网格上的点数。

```{code-cell}
N = (m+1) * (n+1)
```

现在使用 @function-tensorgrid 的最终输出。它是一个布尔数组，标记网格上的边界点。

```{code-cell}
spy(is_boundary)
title("Boundary points")
```

为施加狄利克雷边界条件，我们用边界指示数组索引系统矩阵的各行。

```{code-cell}
I = speye(N);
idx = vec(is_boundary);
A(idx, :) = I(idx, :);

spy(A)
title("System matrix with boundary conditions")
```

接下来，在网格上计算 $\phi$，得到线性系统的右端向量，然后修改边界对应的各行，使其取边界值——此处为零。

```{code-cell}
phi = @(x, y) x.^2 - y + 2;
b = vec(mtx(phi));
b(idx) = 0;
```

现在可以求解线性系统 $\mathbf{A}\mathbf{u}=\mathbf{b}$，得到 $\mathbf{u}$，再将其重排为矩阵 $\mathbf{U}$，表示网格上的解。


```{code-cell}
u = A \ b;
U = unvec(u)
```
``````

(demo-laplace-poisson-matlab)=
``````{dropdown} @demo-laplace-poisson
:open:

首先，在 $[0,1]\times[0,2]$ 上定义问题。

```{code-cell}
f = @(x, y) -sin(3*x .* y - 4*y) .* (9*y.^2 + (3*x - 4).^2);
g = @(x, y) sin(3*x .* y - 4*y);
xspan = [0, 1];
yspan = [0, 2];
```

下面是有限差分解。

```{code-cell}
[X, Y, U] = poissonfd(f, g, 40, xspan, 60, yspan);

clf, surf(X', Y', U')
colormap(parula),  shading interp
colorbar
title("Solution of Poisson's equation")
xlabel("x"),  ylabel("y"),  zlabel("u(x,y)")
```

这是一个已知精确解的人工问题，因此我们可以绘制误差图。误差是关于 $x$ 和 $y$ 的光滑函数，并且在边界上必须为零；否则，就说明边界条件的实现有误。

```{code-cell}
err = g(X, Y) - U;
mx = max(abs(vec(err)));
pcolor(X', Y', err')
colormap(redsblues),  shading interp
clim([-mx, mx]),  colorbar
axis equal,  xlabel("x"),  ylabel("y")
title("Error")
```
``````

### 13.4 @section-twodim-nonlinear

(demo-nonlinear2d-mems-matlab)=
``````{dropdown} @demo-nonlinear2d-mems
:open:
我们只需为偏微分方程定义 {eq}`nonlinpdepde` 中的 $\phi$，并为边界条件定义一个恒为零的函数。

```{code-cell}
lambda = 1.5;
phi = @(X, Y, U, Ux, Uxx, Uy, Uyy) Uxx + Uyy - lambda ./ (U + 1).^2;
g = @(x, y) zeros(size(x));
```

当 $m=15$、$n=8$ 时，解如下。

```{code-cell}
u = elliptic(phi, g, 15, [0, 2.5], 8, [0, 1]);
disp(sprintf("solution at (2, 0.6) is %.7f", u(2, 0.6)))
```

```{code-cell}
:tags: hide-input
x = linspace(0, 2.5, 91);
y = linspace(0, 1, 51);
[mtx, X, Y] = tensorgrid(x, y);
clf,  pcolor(x, y, mtx(u)')
colormap(flipud(sky)),  shading interp,  colorbar
axis equal
xlabel("x"),  ylabel("y")
title("Deflection of a MEMS membrane")
```

没有精确解时，我们如何确信数值解是准确的？首先，Levenberg 迭代收敛了，而且没有发出警告，因此我们可以相信离散方程已经求解。假设我们正确地编码了偏微分方程，剩下的误差来源就是离散化造成的截断误差。我们可以稍微加密网格，观察数值解的变化，以此估计截断误差。

```{code-cell}
x_test = linspace(0, 2.5, 6);
y_test = linspace(0, 1 , 5);
mtx_test = tensorgrid(x_test, y_test);
format long
mtx_test(u)
```

```{code-cell}
u = elliptic(phi, g, 25, [0, 2.5], 14, [0, 1]);
mtx_test(u)
```

原来的数值解看起来至少有四位数字是准确的。

``````

```{code-cell}
:tags: remove-cell
format
```

(demo-nonlinear-advdiff-matlab)=
``````{dropdown} @demo-nonlinear-advdiff
:open:

```{code-cell}
phi = @(X, Y, U, Ux, Uxx, Uy, Uyy) 1 - Ux - 2*Uy + 0.05*(Uxx + Uyy);
g = @(x, y) zeros(size(x));
u = elliptic(phi, g, 32, [-1, 1], 32, [-1, 1]);
```

```{code-cell}
:tags: hide-input
x = linspace(-1, 1, 80);
y = x;
mtx = tensorgrid(x, y);
clf,  pcolor(x, y, mtx(u)')
colormap(parula),  shading interp,  colorbar
axis equal,  xlabel("x"),  ylabel("y")
title("Steady advection–diffusion")
```

``````

(demo-nonlinear2d-allencahn-matlab)=
``````{dropdown} @demo-nonlinear2d-allencahn
:open:

下面定义了偏微分方程，以及正方形 $[0,1]^2$ 上一个非平凡的 Dirichlet 边界条件。

```{code-cell}
phi = @(X, Y, U, Ux, Uxx, Uy, Uyy) U .* (1-U.^2) + 0.05*(Uxx + Uyy);
g = @(x, y) tanh(5*(x + 2*y - 1));
```

我们求解这个偏微分方程，然后绘制结果。

```{code-cell}
u = elliptic(phi, g, 36, [0, 1], 36, [0, 1]);
```

```{code-cell}
:tags: hide-input
x = linspace(0, 1, 80);
y = x;
mtx = tensorgrid(x, y);
clf,  pcolor(x, y, mtx(u)')
colormap(parula),  shading interp,  colorbar
axis equal,  xlabel("x"),  ylabel("y")
title("Steady Allen–Cahn")
```
``````