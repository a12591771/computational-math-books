---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 12 章

## 示例

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+1;
```

### 12.1 @section-advection-traffic

(demo-traffic-advection-matlab)=
``````{dropdown} @demo-traffic-advection
:open:

在下面的定义中，我们允许将速度 $c$ 指定为参数。

```{code-cell}
[x, Dx, Dxx] = diffper(300, [-4, 4]);
c = 2;
f = @(t, u) -c * (Dx*u);
t = linspace(0, 3, 201);
```

下面的初始条件在数学上并非周期的，但偏差小于机器精度。我们指定 `rk23` 作为求解器。

```{code-cell}
u_init = 1 + exp(-3*x.^2);
[t, U] = rk23(f, [0, 3], u_init, 1e-6);
U = U';   % each column is one time step
```

```{code-cell}
:tags: hide-input
waterfall(x, t(1:5:end), U(:, 1:5:end)')
view(-13, 65)
xlabel('x'), ylabel('t'), zlabel('u(x,t)')
title('Advection equation') 
```

动画很好地展示了解的变化。凸起以速度 2 向右移动；由于采用了周期边界条件，它从右侧离开时会从左侧重新进入。

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, U(:, 1))
hold on,  grid on
axis([-4, 4, 0.9, 2.1])
title('Advection equation with periodic boundary') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/advection-periodic.mp4","MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:2:length(t)
    cla, plot(x, U(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(-3.5, 1.9, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![具有周期边界条件的对流方程](figures/advection-periodic.mp4)

``````

(demo-traffic-solve-matlab)=
``````{dropdown} @demo-traffic-solve
:open:
下面给出定义该问题所需的参数和函数。

```{code-cell}
rho_c = 1080;  rho_m = 380;  q_m = 10000;
Q0prime = @(rho) 4*q_m*rho_c^2 * (rho_c - rho_m) * rho_m ...
    *(rho_m - rho) ./ ((rho_c - 2*rho_m) * rho + rho_c * rho_m).^3;
ep = 0.02;
```

这里，我们在 $m=800$ 个点上构造离散化。

```{code-cell}
[x, Dx, Dxx] = diffper(800, [0, 4]);
```

接下来，我们定义由线法得到的常微分方程。

```{code-cell}
odefun = @(t, rho) -Q0prime(rho) .* (Dx*rho) + ep * (Dxx*rho);
```

第一个初始条件对应中等密度，并带有一个较小的凸起。由于存在扩散，我们对这个初值问题使用刚性求解器。

```{code-cell}
rho_init = 400 + 10 * exp(-20*(x-3).^2);
t = linspace(0, 1, 101);
[t, RHO] = ode15s(odefun, t, rho_init);
RHO = RHO';   % each column is one time step
```

```{code-cell}
:tags: hide-input
clf
for plot_idx = 1:20:101
    str = sprintf("t = %.2f", t(plot_idx));
    plot(x, RHO(:, plot_idx), displayname=str)
    hold on
end
xlabel('x'),  ylabel('car density')
title('Traffic flow') 
legend(location="northwest")
```

由于扩散的作用，凸起沿道路缓慢向后移动，同时逐渐扩散并减弱。

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, RHO(:, 1))
hold on,  grid on
axis([0, 4, 398, 410])
title('Traffic flow') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/traffic-small.mp4","MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:length(t)
    cla, plot(x, RHO(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(0.2, 409, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![交通流](figures/traffic-small.mp4)

现在，我们采用一个凸起更大的初始条件。注意，这个解的 $y$ 轴刻度与前一个解大不相同。

```{code-cell}
rho_init = 400 + 80 * exp( -16*(x - 3).^2 );
t = linspace(0, 0.5, 81);
[t, RHO] = ode15s(odefun, t, rho_init);
RHO = RHO';   % each column is one time step
```

```{code-cell}
:tags: hide-input
clf
for plot_idx = 1:16:81
    str = sprintf("t = %.2f", t(plot_idx));
    plot(x, RHO(:, plot_idx), displayname=str)
    hold on
end
xlabel('x'),  ylabel('car density')
title('Traffic jam') 
legend(location="northwest")
```

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, RHO(:, 1))
hold on,  grid on
axis([0, 4, 395, 480])
title('Traffic jam') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/traffic-jam.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:length(t)
    cla, plot(x, RHO(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(0.2, 470, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![交通拥堵](figures/traffic-jam.mp4)

在这种情况下，密度凸起沿道路向后传播。它在迎向来车的一侧变得更陡，而在另一侧下降得慢得多。驾车者会感受到密度突然升高，随后密度缓慢下降，车速也随之逐渐提高。（还可以看到一些暂态高频振荡。正如本章后面在较简单的情形中将要讨论的，这些振荡由不稳定性引起。）

``````

### 12.2 @section-advection-upwind
(demo-upwind-cfl-matlab)=
``````{dropdown} @demo-upwind-cfl
:open:

```{code-cell}
[x, Dx] = diffper(400, [0, 1]);
c = 2;
odefun = @(t, u) -c * (Dx*u);
u_init = exp( -80*(x - 0.5).^2 );
sol = ode45(odefun, [0, 2], u_init);
u = @(t) deval(sol, t);
```

```{code-cell}
:tags: hide-input
clf
t = linspace(0, 2, 81);
contour(x, t, u(t)', 12)
xlabel('x'),  ylabel('t')
title('Linear advection')
```

在上面的时空图中，可以看到初始波峰以恒定速度向右传播。每当 $t$ 增加 $1/2$ 的整数倍，它就恰好穿过整个计算区域一次。 

如果将 $h$ 缩小为原来的一半（即将 $m$ 加倍），那么根据 CFL 条件，时间步长也应缩小为原来的一半。

```{code-cell}
num_steps_400 = length(sol.x) - 1

[x, Dx] = diffper(800, [0, 1]);
odefun = @(t, u) -c * (Dx*u);
u_init = exp( -80*(x - 0.5).^2 );
sol = ode45(odefun, [0, 2], u_init);

num_steps_800 = length(sol.x) - 1
ratio = num_steps_800 / num_steps_400
```
``````

(demo-upwind-direction-matlab)=
``````{dropdown} @demo-upwind-direction
:open:
如果我们在区间 $[0,1]$ 上以速度 $c=-1$ 求解平流方程，那么右边界处于迎风／流入方向。因此，适定的边界条件是 $u(1,t)=0$。

我们将仿照{numref}`函数 {number} <function-parabolic>`构造解。由于 $u(x_m,t)=0$，我们对 $\mathbf{v}$ 定义不包含 $u_m$ 的常微分方程内部问题 {eq}`mol-interior`。每次计算 $\mathbf{v}'$ 时，都必须先将数据延拓到 $x_m$。

```{code-cell}
m = 100;  c = -1;
[x, Dx] = diffmat2(m, [0, 1]);
chop = @(u) u(1:m);
extend = @(v) [v; 0];
odefun = @(t, v) chop( -c * Dx * extend(v) );
```

现在，我们求解一个具有单个波峰的初始条件。

```{code-cell}
u_init = exp( -80*(x - 0.5).^2 );
sol = ode45(odefun, [0, 1], chop(u_init));
u = @(t) [deval(sol, t); zeros(1, length(t))];    % extend to zero at right
```

```{code-cell}
t = linspace(0, 1, 81);
clf,  contour(x, t, u(t)', 0.15:0.2:1)
xlabel x,  ylabel t
title('Advection with inflow BC') 
```

可以看到，波峰平稳地从顺风端离开计算区域。

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, u(0))
hold on
axis([0, 1, -0.05, 1.05])
title('Advection with inflow BC') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/advection-inflow.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:length(t)
    cla, plot(x, u(t(frame)))
    str = sprintf("t = %.2f", t(frame));
    text(0.08, 0.85, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![带流入边界条件的平流方程](figures/advection-inflow.mp4)

如果不施加 $u(1,t)=0$，而改为尝试施加顺风方向的边界条件 $u(0,t)=0$，那么只需更改内部节点的索引，并调整零值的追加位置。

```{code-cell}
chop = @(u) u(2:m+1);  
extend = @(v) [0; v];
odefun = @(t, v) chop( -c * Dx * extend(v) );
sol = ode45(odefun, [0, 1], chop(u_init));
u = @(t) [zeros(1, length(t)); deval(sol, t)];    % extend to zero at left
```

```{code-cell}
:tags: hide-input
contour(x, t, u(t)', 0.15:0.2:1)
xlabel x,  ylabel t
title('Advection with outflow BC')
```

这一次，波峰一碰到边界，解就会立刻爆炸，因为边界处的要求彼此冲突。

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, u(0))
hold on
axis([0, 1, -0.05, 1.05])
title('Advection with outflow BC') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/advection-outflow.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:45
    cla, plot(x, u(t(frame)))
    str = sprintf("t = %.2f", t(frame));
    text(0.08, 0.85, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![具有流出边界条件的平流](figures/advection-outflow.mp4)
``````

### 12.3 @section-advection-absstab

(demo-absstab-advection-matlab)=
``````{dropdown} @demo-absstab-advection
:open:
当 $c=1$ 时，我们得到纯虚特征值。

```{code-cell}
:tags: hide-input
[x, Dx] = diffper(40, [0, 1]);
lambda = eig(Dx);
clf
scatter(real(lambda), imag(lambda))
axis equal,  grid on
title('Eigenvalues for pure advection')
```

我们取时间步长 $\tau=0.1$，并将结果与欧拉法和后向欧拉法的稳定区域进行比较（图中以阴影区域表示）：

```{code-cell}
:tags: hide-input
zc = exp( 1i * linspace(0,2*pi,361)' );    % points on |z|=1
z = zc - 1;    % shift circle left by 1
clf,  fill(real(z), imag(z), [.8, .8, 1])
hold on,  scatter(real(0.1*lambda), imag(0.1*lambda))
axis equal,  axis square
axis([-5, 5, -5, 5]),  grid on
title('Euler')
```

对于欧拉法，显然无论取哪个正实数 $\tau$，都无法让 $\zeta$ 值落入稳定区域。任何稳定区域不包含虚轴上任何点的方法，都不适合用于平流问题。

```{code-cell}
:tags: hide-input
clf,  fill([-6, 6, 6, -6],[-6, -6, 6, 6], [.8, .8, 1])
z = zc + 1;   % shift circle right by 1
hold on,  scatter(real(0.1*lambda), imag(0.1*lambda))
fill(real(z), imag(z), 'w')
axis equal,  axis square
axis([-5 5 -5 5]),  grid on
title('backward Euler')
```

A 稳定的后向欧拉法则给出了截然相反的结论：无论时间步长 $\tau$ 取何值，该方法都绝对稳定。
``````

(demo-absstab-advdiff-matlab)=
``````{dropdown} @demo-absstab-advdiff
:open:
当 $\epsilon\approx 0$ 时，平流-扩散问题的特征值接近纯虚数；随着 $\epsilon$ 增大，特征值逐渐靠近负实轴。

```{code-cell}
:tags: hide-input
[x, Dx, Dxx] = diffper(40, [0, 1]);
clf
for ep = [0.001 0.01 0.05]
  lambda = eig(-Dx + ep*Dxx);
  str = sprintf("\\epsilon = %.3f", ep);
  scatter(real(lambda), imag(lambda), displayname=str)
  hold on
end
axis equal,  grid on
legend(location='northwest')
title('Eigenvalues for advection-diffusion')
```
``````

(demo-absstab-inflow-matlab)=
``````{dropdown} @demo-absstab-inflow
:open:
删除最后一行和最后一列后，离散化的所有特征值都落在复平面的左半平面内。 

```{code-cell}
[x, Dx, Dxx] = diffcheb(40, [0, 1]);
A = -Dx(2:end, 2:end);    % leave out first row and column
lambda = eig(A);
```

```{code-cell}
:tags: hide-input
clf
scatter(real(lambda), imag(lambda))
axis equal,  grid on 
title('Eigenvalues of advection with zero inflow')
```

注意，最右侧特征值的实部至多为

```{code-cell}
max(real(lambda))
```

因此，当 $t\to\infty$ 时，所有解都指数衰减至零。这与我们对解的观察一致：最终，所有东西都会流出计算区域。

``````

### 12.4 @section-advection-wave

(demo-wave-boundaries-matlab)=
``````{dropdown} @demo-wave-boundaries
:open:

```{code-cell}
c = 2;  m = 200;
[x, Dx] = diffcheb(m, [-1, 1]);
```

$u$ 的边界值已给定为零，因此它们不是常微分方程中的未知量。我们只需根据需要将它们加入或移除。

```{code-cell}
chop = @(u) u(2:m);
extend = @(v) [0; v; 0];
```

下面的函数计算系统在内部点处的时间导数。

```{literalinclude} f124wave.m
```

初始条件取为 $u$ 的一个单峰。

```{code-cell}
u_init = exp( -100*x.^2 );
z_init = -u_init;
w_init = [ chop(u_init); z_init ];  
```

由于波动方程是双曲型方程，我们可以使用非刚性显式求解器。

```{code-cell}
odefun = @(t, w) f124wave(t, w, {c, m, Dx, chop, extend});
t = linspace(0, 2, 101);
[t, W] = ode45(odefun, t, w_init);
W = W';
```

我们只绘制原变量 $u$ 的结果。它在内部点处的值对应复合变量 $\mathbf{w}$ 的索引 `1:m-1`。

```{code-cell}
n = length(t)-1;
U = [ zeros(1, n+1); W(1:m-1, :); zeros(1, n+1) ];

cmap = zeros(256, 3);
cmap(129:end, 1) = 2/3;
cmap(1:128, 2) = linspace(1, 0, 128);
cmap(129:256, 2) = linspace(0, 1, 128);
cmap(1:128, 3) = linspace(1, 0.5, 128);
cmap(129:256, 3) = linspace(0.5, 1, 128);
cmap = hsv2rgb(cmap);

clf,  contour(x, t, U', 24, linewidth=2)
colormap(cmap),  clim([-1, 1])
xlabel x,  ylabel t
title("Wave equation with boundaries")
```

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, U(:, 1))
hold on
axis([-1, 1, -1.05, 1.05])
title("Wave equation with boundaries") 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/wave-boundaries.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:length(t)
    cla, plot(x, U(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(-0.92, 0.85, str, fontsize=16);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![带边界的波动方程](figures/wave-boundaries.mp4)

原来的单峰分裂成两个振幅不同的波峰，二者都以速度 $c=2$ 传播。它们彼此穿过，互不干扰。波峰遇到边界时会完全反射，但形状上下颠倒。在时刻 $t=2$，解看起来与初始条件完全相同。

``````

(demo-wave-speed-matlab)=
``````{dropdown} @demo-wave-speed
:open:

现在我们取波速，使其在 $x=0$ 处不连续。

```{code-cell}
m = 120;
[x, Dx] = diffcheb(m, [-1, 1]);
c = 1 + (sign(x) + 1) / 2;
chop = @(u) u(2:m);
extend = @(v) [0; v; 0];

u_init = exp( -100*(x + 0.5).^2 );
z_init = -u_init;
w_init = [ chop(u_init); z_init ];  
odefun = @(t, w) f124wave(t, w, {c, m, Dx, chop, extend});
t = linspace(0, 2, 101);
[t, W] = ode45(odefun, t, w_init);
W = W';
U = [ zeros(1, n+1); W(1:m-1, :); zeros(1, n+1) ];
```

```{code-cell}
clf,  contour(x, t, U', 24, linewidth=2)
colormap(cmap),  clim([-1, 1])
xlabel x,  ylabel t
title("Wave equation with variable speed")
```

```{code-cell}
:tags: [hide-input, remove-output]
clf
plot(x, U(:, 1))
hold on
axis([-1, 1, -1.05, 1.05])
title("Wave equation with variable speed") 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/wave-speed.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:length(t)
    cla, plot(x, U(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(-0.92, 0.85, str, fontsize=16);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![变速波动方程](figures/wave-speed.mp4)

每次波穿过 $x=0$ 处的界面时，都会产生一个反射波和一个透射波。根据能量守恒，这两个波的振幅都小于入射波。
``````