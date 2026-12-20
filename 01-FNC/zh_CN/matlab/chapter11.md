---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第11章

## 函数

(function-diffper-matlab)=
``````{dropdown} 周期边界条件下的微分矩阵
:open:
```{literalinclude} FNC-matlab/diffper.m
:language:matlab
:linenos: true
```
``````

(function-parabolic-matlab)=
``````{dropdown} 用线法求解抛物型偏微分方程
:open:
```{literalinclude} FNC-matlab/parabolic.m
:language:matlab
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

### 11.1 @section-diffusion-blackscholes

(demo-blackscholes-solve-matlab)=
``````{dropdown} @demo-blackscholes-solve
:open:
考虑如下参数取值下的 Black–Scholes 问题：

```{code-cell}
Smax = 8;  T = 6;
K = 3;  sigma = 0.06;  r = 0.08;
```

对空间和时间进行离散。

```{code-cell}
m = 200;  h = Smax / m;
x = h * (0:m)';
n = 1000;  tau = T / n;
t = tau * (0:n)';
lambda = tau / h^2;  mu = tau / h;
```

设定初始条件，然后向前推进时间。

```{code-cell}
V = zeros(m+1, n+1);
V(:, 1) = max(0, x-K);
for j = 1:n
    % Fictitious value from Neumann condition.
    Vfict = 2*h + V(m, j);
    Vj = [ V(:, j); Vfict ];
    % First row is zero by the Dirichlet condition.
    for i = 2:m+1 
        diff1 = (Vj(i+1) - Vj(i-1));
        diff2 = (Vj(i+1) - 2*Vj(i) + Vj(i-1));
        V(i, j+1) = Vj(i) ...
            + (lambda * sigma^2* x(i)^2/2) * diff2  ...
            + (r*mu * x(i))/2 * diff1 - r*tau * Vj(i);
    end 
end
```

下图展示了每隔 250 个时间步的解。

```{code-cell}
index_times = 1:250:n+1;
show_times = t(index_times);
clf
for j = index_times
    str = sprintf("t = %.2f", t(j));
    plot(x, V(:, j), displayname=str) 
    hold on
end
title('Black-Scholes solution')
xlabel('stock price'),  ylabel('option value')
axis tight,  grid on
legend(location="northwest")
```

```{index} MATLAB; animation
```

或者，也可以观看解的动画。

```{code-cell}
:tag: remove-output
clf
plot(x, V(:,1))
hold on,  grid on
axis([0, 8, 0, 6])
title('Black-Scholes solution') 
xlabel('stock price'),  ylabel('option value')
vid = VideoWriter("figures/black-scholes-6.mp4","MPEG-4");
vid.Quality = 85;
open(vid)
for frame = 1:10:n+1
    cla, plot(x, V(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(0.4, 5.2, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![Black–Scholes 解](figures/black-scholes-6.mp4)

回想一下，时间变量实际上表示“距离执行价格的时间”，就不难理解这些结果了。假设你离期权的执行时刻很近。如果当前股价是 $S=2$，那么股价最终超过执行价格 $K=3$ 的可能性不大，因此期权价值很低。另一方面，如果当前 $S=3$，那么期权很有可能在执行时刻被行权；为了从中获利，你需要支付相当于股价相当大一部分的金额。随着距离执行时刻的时间增加，人们预期股价更有可能有所上涨，因此在每个固定的 $S$ 处，期权价值都会更高。
``````

(demo-blackscholes-unstable-matlab)=
``````{dropdown} @demo-blackscholes-unstable
:open:
试着完全按照 @demo-blackscholes-solve 中的做法，将模拟时间延长到 $T=8$。

```{code-cell}
Smax = 8;  T = 8;
K = 3;  sigma = 0.06;  r = 0.08;
m = 200;  h = Smax / m;
x = h * (0:m)';
n = 1000;  tau = T / n;
t = tau*(0:n)';
lambda = tau / h^2;  mu = tau / h;
for j = 1:n
    % Fictitious value from Neumann condition.
    Vfict = 2*h + V(m,j);
    Vj = [ V(:,j); Vfict ];
    % First row is zero by the Dirichlet condition.
    for i = 2:m+1 
        diff1 = (Vj(i+1) - Vj(i-1));
        diff2 = (Vj(i+1) - 2*Vj(i) + Vj(i-1));
        V(i,j+1) = Vj(i) ...
             + (lambda*sigma^2 * x(i)^2/2) * diff2  ...
             + (r*mu * x(i))/2 * diff1 - r*tau * Vj(i);
    end   
end
clf
for j = index_times
    str = sprintf("t = %.2f", t(j));
    plot(x, V(:, j), displayname=str) 
    hold on
end
title('Black-Scholes instability')
xlabel('stock price'),  ylabel('option value')
axis tight,  grid on
legend(location="northwest")
```

```{code-cell}
:tags: remove-output
clf
plot(x, V(:,1))
hold on,  grid on
axis([0, 8, 0, 6])
title('Black-Scholes solution...?') 
xlabel('stock price'),  ylabel('option value')
vid = VideoWriter("figures/black-scholes-8.mp4","MPEG-4");
vid.Quality = 85;
open(vid);
for frame = 1:10:n+1
    cla, plot(x, V(:, frame))
    str = sprintf("t = %.2f", t(frame));
    text(0.4, 5.2, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![Black–Scholes 解出现问题](figures/black-scholes-8.mp4)

这种所谓的解简直毫无道理！
``````

### 11.2 @section-diffusion-methodlines

(demo-methodlines-heatFE-matlab)=
``````{dropdown} @demo-methodlines-heatFE
:open:
我们来实现{numref}`例 {number} <example-methodlines-heatFE>`中的方法，并对空间采用二阶半离散。

```{code-cell}
m = 100;  
[x, Dx, Dxx] = diffper(m, [0, 1]);
Ix = eye(m);
```

接下来设置初始条件。它在数学上并非周期函数，但端点处的函数值和导数都很小，因此在数值计算中可以把它视为周期函数。

```{code-cell}
tfinal = 0.15;  n = 2400;  
tau = tfinal / n;  t = tau * (0:n)';
U = zeros(m, n+1);
U(:, 1) = exp( -60*(x - 0.5).^2 );
```

欧拉时间步进在每个时间步都用{eq}`Eulerxx`中的常矩阵乘以解向量。由于该矩阵是稀疏矩阵，我们会将它声明为稀疏矩阵，尽管当 $m$ 这么小时，运行时间的节省可能并不明显。

```{code-cell}
A = sparse(Ix + tau * Dxx);
for j = 1:n
    U(:, j+1) = A * U(:,j);
end

index_times = 1:10:31;
show_times = t(index_times);
clf
for j = index_times
    str = sprintf("t = %.2e", t(j));
    plot(x, U(:, j), displayname=str) 
    hold on
end
legend(location="northwest")
xlabel('x'), ylabel('u(x,t)')
title('Heat equation by forward Euler')
```

从上面的结果可以看出，一开始似乎进展顺利：初始峰值逐渐展宽并降低。但随后解出现了非物理的增长。

```{code-cell}
:tags: [remove-output, hide-input]
clf
index_times = 1:101;
plot(x, U(:, 1))
hold on,  grid on
axis([0, 1, -1, 2])
title('Heat equation by forward Euler') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/diffusionFE.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = index_times
    cla, plot(x, U(:, frame))
    str = sprintf("t = %.3f", t(frame));
    text(0.05, 0.92, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![欧拉解的不稳定性](figures/diffusionFE.mp4)

范数随时间呈指数增长。

```{code-cell}
M = max(abs(U), [], 1);     % max in each column
clf,  semilogy(t, M)
xlabel('t'), ylabel('max_x |u(x,t)|') 
title('Nonphysical growth')
```
``````

(demo-methodlines-heatBE-matlab)=
``````{dropdown} @demo-methodlines-heatBE
:open:
现在我们对热方程采用后向欧拉法。从数学上说，这相当于乘以一个矩阵的*逆矩阵*；但在数值计算中，我们把它理解为求解一个线性方程组。我们将沿用 @demo-methodlines-heatFE 中的设置。

```{code-cell}
B = sparse(Ix - tau * Dxx);
[l, u] = lu(B);
for j = 1:n
    U(:, j+1) = u \ (l \ U(:, j));
end

index_times = 1:600:n+1;
show_times = t(index_times);
clf
for j = index_times
    str = sprintf("t = %.2e", t(j));
    plot(x, U(:, j), displayname=str) 
    hold on
end
legend(location="northwest")
xlabel('x'), ylabel('u(x,t)')
title('Heat equation by backward Euler')
```

```{code-cell}
:tags: [hide-input, remove-output]
clf
index_times = 1:24:n+1;
plot(x, U(:, 1))
hold on,  grid on
axis([0, 1, -0.25, 1])
title('Heat equation by backward Euler') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/diffusionBE.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for frame = index_times
    cla, plot(x, U(:, frame))
    str = sprintf("t = %.3f", t(frame));
    text(0.05, 0.92, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid) 
```

![稳定的后向欧拉解](figures/diffusionBE.mp4)

这个解看起来符合物理规律：中心处的高浓度向外扩散，直到解基本变为常数。注意，解在整个演化过程中始终保持空间周期性。
``````
(demo-methodlines-auto-matlab)=
``````{dropdown} @demo-methodlines-auto
:open:
我们像之前一样设置空间半离散和初始条件。

```{code-cell}
m = 100;  
[x, Dx, Dxx] = diffper(m, [0, 1]);
Ix = eye(m);
u0 = exp( -60 * (x - 0.5).^2 );
```

不过，这次我们对初值问题 $\mathbf{u}'=\mathbf{D}_{xx}\mathbf{u}$ 使用一个名为 `ode45` 的标准求解器。

```{code-cell}
tfinal = 0.05;
f = @(t, u) Dxx * u;
sol = ode45(f, [0, tfinal], u0);
u = @(t) deval(sol, t);

clf
for t = linspace(0, 0.05, 5)
    str = sprintf("t = %.3f", t);
    plot(x, u(t), displayname=str)
    hold on
end
xlabel("x"),  ylabel("u(x,t)")
legend()
title("Heat equation by ode45")
```

解看起来正确。不过，自动选取的时间步数意外地多，因为解的变化相当平缓。

```{code-cell}
time_steps_ode45 = length(sol.x) - 1
```

现在我们改用另一个求解器 `ode15s`。

```{code-cell}
sol = ode15s(f, [0, tfinal], u0);
u = @(t) deval(sol, t);
time_steps_ode15s = length(sol.x) - 1
```

所选步数减少到了原来的 1/15！
``````

### 11.3 @section-diffusion-absstab
(demo-absstab-regions-matlab)=
``````{dropdown} @demo-absstab-regions
:open:
我们用 Euler 法和后向 Euler 法求解 $\mathbf{u}'=\mathbf{D}_{xx}\mathbf{u}$。

```{code-cell}
m = 40;  
[x, Dx, Dxx] = diffper(m, [0, 1]);
```

这个矩阵的特征值都是实数且为负：

```{code-cell}
lambda = eig(Dxx);
clf
plot(real(lambda), imag(lambda), 'o')
axis equal, grid on
xlabel('Re \lambda'),  ylabel('Im \lambda')
title('Eigenvalues')
```

Euler 法在复平面上的绝对稳定区域为 $|\zeta+1| \le 1$：

```{code-cell}
:tags: hide-input
phi = linspace(0, 2*pi, 361);
z = exp(1i*phi) - 1;   % unit circle shifted to the left by 1
fill(real(z), imag(z), [.8, .8, 1])
axis equal,  grid on
xlabel('Re \lambda'),  ylabel('Im \lambda')
title('Stability region')
```

要使所有特征值都落入这个区域，我们必须找到一个 $\tau$，使得对所有特征值 $\lambda$ 都有 $\lambda \tau > -2$。这是对 $\tau$ 的一个上界。 

```{code-cell}
lambda_min = min(lambda)
max_tau = -2 / lambda_min
```

这里我们绘出由此得到的 $\zeta=\lambda \tau$ 的取值。 

```{code-cell}
zeta = lambda * max_tau;
hold on
plot(real(zeta), imag(zeta), 'o')
title('Stability region and \zeta values')
```

对于后向 Euler 法，其稳定区域为 $|\zeta-1|\ge 1$。由于这些特征值都位于负实轴上，因此无论选取什么 $\tau$，所有 $\zeta$ 值都会落在该区域内。

```{code-cell}
:tags: hide-input
clf,  fill([-6, 6, 6, -6],[-6, -6, 6, 6],[.8, .8, 1])
hold on
z = exp(1i*phi) + 1;   % unit circle shifted right by 1
fill(real(z), imag(z), 'w')
plot(real(zeta), imag(zeta), 'o')
axis equal,  axis([-4, 2, -3, 3]), grid on
xlabel('Re \lambda'),  ylabel('Im \lambda')
title('Stability region and \zeta values')
```
``````


### 11.4 @section-diffusion-stiffness
(demo-stiffness-oregon-matlab)=
``````{dropdown} @demo-stiffness-oregon
:open:
在 {numref}`例 {number} <example-stiffness-oregon>` 中，我们推导了 Oregonator 模型的雅可比矩阵。下面给出该常微分方程的一个数值解。

```{code-cell}
:tags: hide-input
q = 8.375e-6;  s = 77.27;  w = 0.161;
f = @(t, u, p) [ s*(u(2)- u(1) * u(2) + u(1) - q * u(1)^2);...
    (-u(2) - u(1) * u(2) + u(3)) / s; ...
    w*(u(1) - u(3)) ];

sol = ode15s(f, [0, 500], [1; 2; 3]);
clf,  semilogy(sol.x, sol.y)
xlabel("t"),  ylabel("u(t)")
title("Oregonator solution")
```

对于数值解的每一个取值，我们都可以计算雅可比矩阵的特征值。这里我们在复平面上绘出所有这些特征值。

```{code-cell}
:tags: hide-input
J = @(u) [ -s*(u(2)+1-2*q*u(1)), s*(1-u(1)), 0; ...
    -u(2)/s, (-1-u(1))/s, 1/s; ...
    w,0,-w];

t = sol.x;
u = sol.y;
lambda = zeros(length(t) - 1, 3);
for j = 1:length(t)-1
    lambda(j, :) = eig(J(u(:, j)));
end
plot3(real(lambda), imag(lambda), t(1:end-1), 'o')
xlabel("Re \lambda"),  ylabel("Im \lambda"),  zlabel("t")
title("Oregonator eigenvalues")
```

可以看到，有一个特征值沿负实轴分布在很宽的范围内，并在稳定性考量中占主导地位。
``````

(demo-stiffness-explicit-matlab)=
``````{dropdown} @demo-stiffness-explicit
:open:
`ode15s` 求解器适用于刚性问题，用很少的时间步就能求解 @demo-stiffness-oregon 中的 Oregonator 模型。

```{code-cell}
tic,  sol = ode15s(f, [0, 26], [1; 2; 3]); 
time_ode15s = toc
num_steps_ode15s = length(sol.x) - 1
```

但如果我们将{numref}`函数 {number} <function-rk23>`应用于这个问题，步长就会缩小到足以应对较大的负特征值。

```{code-cell}
tic, [t, u] = rk23(f, [0, 26], [1; 2; 3], 1e-5);
time_rk23 = toc
num_steps_rk23 = length(t) - 1
```

从雅可比矩阵的特征值出发，将它们乘以局部时间步长，就能得到有效的 $\zeta(t)$。下图给出了各个时间层上的 $\zeta(t)$，并按对角化系统的分量着色。

```{code-cell}
:tags: hide-input
zeta = zeros(length(t) - 1, 3);
for j = 1:length(t)-1
    lambda = eig(J(u(j, :)));
    zeta(j, :) = (t(j+1) - t(j)) * lambda;
end
plot(zeta, 'o')
axis equal, grid on
xlabel('Re \zeta'),  ylabel('Im \zeta')
title("Oregonator stability")
```

粗略地说，$\zeta$ 值都处于 {numref}`figure-stabreg_bd_rk` 中的 RK2 稳定域内或其附近。它们可能会短暂地偏离稳定域，但如果反复在这种情况下推进时间步，就会导致不稳定。
``````

### 11.5 @section-diffusion-boundaries
(demo-boundaries-heat-matlab)=
``````{dropdown} @demo-boundaries-heat
:open:
首先，我们定义 PDE 和各个边界条件对应的函数。

```{code-cell}
phi = @(t, x, u, ux, uxx) uxx;
ga = @(u, ux) u;
gb = @(u, ux) u - 2;
```

接下来，我们编写一个函数来定义初始条件。这个初始条件严格满足边界条件。

```{code-cell}
init = @(x) 1 + sin(pi * x/2) + 3 * (1 - x.^2) .* exp(-4*x.^2);
```

现在，我们可以用{numref}`函数 {number} <function-parabolic>`来求解这个问题。

```{code-cell}
[x, u] = parabolic(phi, [-1, 1], 60, ga, gb, [0, 0.75], init);

clf
for t = 0:0.1:0.5
    str = sprintf("t = %.2f", t);
    plot(x, u(t), displayname=str)
    hold on
end
xlabel("x"),  ylabel("u(x,t)")
legend()
title("Heat equation with Dirichlet boundaries")
```

```{code-cell}
:tags: remove-output
clf
plot(x, u(0))
hold on,  grid on
axis([-1, 1, 0, 4.2])
title('Heat equation with Dirichlet boundaries') 
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/boundaries-heat.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for t = linspace(0, 0.75, 201)
    cla, plot(x, u(t))
    str = sprintf("t = %.3f", t);
    text(-0.9, 3.8, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid) 
```
![具有狄利克雷边界条件的热方程](figures/boundaries-heat.mp4)

``````


(demo-boundaries-bratu-matlab)=
``````{dropdown} @demo-boundaries-bratu
:open:

```{code-cell}
phi = @(t, x, u, ux, uxx) u.^2 + uxx;
ga = @(u, ux) u;
gb = @(u, ux) ux;

init = @(x) 400 * x.^4 .* (1 - x).^2;
[x, u] = parabolic(phi, [0, 1], 60, ga, gb, [0, 0.1], init);
```

```{code-cell}
:tags: remove-output
clf
plot(x, u(0))
hold on,  grid on
axis([0, 1, 0, 10])
title("Heat equation with source")
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/boundaries-source.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for t = linspace(0, 0.1, 101)
    cla, plot(x, u(t))
    str = sprintf("t = %.3f", t);
    text(0.05, 9.2, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid) 
```

![带源项的热方程](figures/boundaries-source.mp4)
``````

(demo-boundaries-bs-matlab)=
``````{dropdown} @demo-boundaries-bs
:open:

```{code-cell}
K = 3;  sigma = 0.06;  r = 0.08;  Smax = 8;
phi = @(t, x, u, ux, uxx) sigma.^2/2 * (x.^2 .* uxx) + r * x.*ux - r*u;
ga = @(u, ux) u;
gb = @(u, ux) ux - 1;
```

```{code-cell}
init = @(x) max(0, x - K);
[x, u] = parabolic(phi, [0, Smax], 80, ga, gb, [0, 15], init);
```

```{code-cell}
:tags: remove-output
clf
plot(x, u(0))
hold on,  grid on
axis([0, Smax, -0.1, 8])
title("Black–Scholes equation with boundaries")
xlabel('x'),  ylabel('u(x,t)')
vid = VideoWriter("figures/boundaries-bs.mp4", "MPEG-4");
vid.Quality = 85;
open(vid);
for t = linspace(0, 15, 151)
    cla, plot(x, u(t))
    str = sprintf("t = %.1f", t);
    text(0.5, 7.1, str);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```
![带边界条件的 Black–Scholes 方程](figures/boundaries-bs.mp4)

回顾一下，$u$ 表示看涨期权的价值，时间从执行时刻向后倒退。期限越长，由于预期股价上涨，期权的价值就越高。
``````