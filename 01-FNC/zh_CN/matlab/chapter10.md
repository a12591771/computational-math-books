---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 10 章

## 函数

(function-shoot-matlab)=
``````{dropdown} 两点边值问题的打靶法
:open:
```{literalinclude} FNC-matlab/shoot.m
:language: matlab
:linenos: true
```
``````

(function-diffmat2-matlab)=
``````{dropdown} 二阶微分矩阵
:open:
```{literalinclude} FNC-matlab/diffmat2.m
:language: matlab
:linenos: true
```
``````

(function-diffcheb-matlab)=
``````{dropdown} 切比雪夫微分矩阵
:open:
```{literalinclude} FNC-matlab/diffcheb.m
:language: matlab
:linenos: true
```
``````

(function-bvplin-matlab)=
``````{dropdown} 线性边值问题的求解
:open:
```{literalinclude} FNC-matlab/bvplin.m
:language: matlab
:linenos: true
```
``````

(function-bvp-matlab)=
``````{dropdown} 非线性边值问题的求解
:open:
```{literalinclude} FNC-matlab/bvp.m
:language: matlab
:linenos: true
```
``````

(function-fem-matlab)=
``````{dropdown} 线性边值问题的分片线性有限元法
:open:
```{literalinclude} FNC-matlab/fem.m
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

### 10.1 @section-bvp-tpbvp

(demo-tpbvp-mems-matlab)=
``````{dropdown} @demo-tpbvp-mems
:open:
```{index} ! Julia; in-place function
```

要定义边值问题（BVP），我们需要为常微分方程（ODE）和边界条件定义一些函数。（对于这个简单的问题，我们使用匿名函数；但对于更复杂的问题，最好使用具名函数。）第一个函数的作用与求解初值问题（IVP）时类似：给定因变量和自变量的值，返回计算得到的 $y_1'$ 和 $y_2'$。

```{code-cell}
lambda = 0.6;
bvpfcn = @(r, y) [ y(2); lambda / y(1)^2 - y(2) / r  ];    % column vector [y1'(r); y2'(r)]
```

为了表示边界条件 $y_2(0)=0$、$y_1(2)-1=0$，我们定义一个函数来计算它们的残差。换句话说，这些量必须由求解器置为零，边界条件才能得到满足。 

```{code-cell}
bcfcn = @(ya, yb) [ ya(2); yb(1) - 1 ];    % y_2(a) = 0;  y_1(b) = 1
```

接下来定义定义域。由于常微分方程中要除以 $r$，我们将定义域稍微截短，以避开 $r=0$。这里使用等距节点。

```{code-cell}
nodes = linspace(eps, 1, 61);
```

我们还需要作一项不属于数学问题本身的定义：为解提供一个初始猜测。后面会看到，它的作用与求解非线性方程时牛顿法的初值相同。这里我们将两个分量都取为常数。

```{code-cell}
y_init = @(r) [ 1; 0 ];
sol_init = bvpinit(nodes, y_init);    % create the initial guess
``` 

现在可以使用 `bvp4c` 函数求解这个边值问题。

```{code-cell}
sol = bvp4c(bvpfcn, bcfcn, sol_init);

plot(sol.x, sol.y, '-o')
xlabel('r'), ylabel('y(r)')
title('Solution of the membrane problem')
legend("w(r)", "w'(r)", location="east");
```

最好先直观检查边界条件是否满足。左端边界条件意味着 $r=0$ 处的切线是水平的，右端边界条件意味着 $w(1)=1$。如果求解器没有满足这些条件，我们就得换一个初始猜测。
``````

### 10.2 @section-bvp-shooting
(demo-shooting-naive-matlab)=
``````{dropdown} @demo-shooting-naive
:open:
先来考察射击法如何求解 {numref}`例 {number} <example-tpbvp-mems>` 中的两点边值问题，其中 $\lambda=0.6$。

```{code-cell}
lambda = 0.6;
phi = @(r, w, dwdr) lambda ./ w.^2 - dwdr ./ r;
```

为了应用数值方法，我们先把微分方程改写成一阶系统。还必须截去一小段定义域，以避免除以零。

```{code-cell}
f = @(r, w) [ w(2); phi(r, w(1), w(2)) ];
a = eps;  b = 1;
```

边值问题给定 $w'(0)=y_2(0)=0$。我们可以尝试多个未知初值 $w(0)=y_1(0)$，并绘出对应的解。

```{code-cell}
clf
ivp = ode;
ivp.ODEFcn = f;
ivp.InitialTime = a;
for w0 = 0.4:0.1:0.9
    ivp.InitialValue = [w0; 0];
    sol = solve(ivp, a, b);
    plot(sol.Time, sol.Solution(1, :))
    hold on
end
xlabel('r'),  ylabel('w(r)')
title('Solutions for multiple choices of w(0)')
```

从图上看，从 $w(0)=0.8$ 出发的曲线最接近所需条件 $w(1)=1$，但结果略大了一些。
``````

(demo-shooting-mems-matlab)=
``````{dropdown} @demo-shooting-mems
:open:
我们再次求解 @demo-shooting-naive 中的问题，不过这次让 {numref}`函数 {number} <function-shoot>` 代劳。

```{code-cell}
lambda = 0.6;
phi = @(r, w, dwdr) lambda ./ w.^2 - dwdr ./ r;   
a = eps;  b = 1;    % avoid r=0 in denominator
```

我们指定已知端点值和未知端点值。

```{code-cell}
ga = @(u, du) du;
gb = @(u, du) u - 1;
```

```{code-cell}
init = [0.8; 0];    % initial guess for u(a) and u'(a)
[r, w, dwdx] = shoot(phi, a, b, ga, gb, init, 1e-5);
clf,  plot(r, w)
title('Correct solution')
xlabel('r'),  ylabel('w(r)')
```

我们希望 $w$ 在 $r=1$ 处的值恰好为一，实际计算结果为

```{code-cell}
format long
w(end)
```

这个精度与求解初值问题时采用的误差容限相符。得到该解的初值 $w(0)$ 为

```{code-cell}
w(1)
```
``````

(demo-shooting-unstable-matlab)=
``````{dropdown} @demo-shooting-unstable
:open:

```{code-cell}
:tags: raises-exception
ga = @(u, du) u + 1;
gb = @(u, du) u;
clf
warning off
for lambda = 16:4:24
    phi = @(x, u, du_dx) lambda^2 * (u + 1);
    [x, u, du_dx] = shoot(phi, 0.0, 1.0, ga, gb, [-1; 0], 1e-8);
    plot(x, u, displayname=sprintf("lambda=%d", lambda))
    hold on
    xlabel('x'),  ylabel('u(x)')
    title('Shooting instability')
    legend(location="northwest");
    fprintf('u(1) = %.5e\n', u(end))
end
```

随着 $\lambda$ 增大，上面的数值解不再满足 $x=1$ 处的边界条件。

``````

### 10.3 @section-bvp-diffmats
(demo-diffmats-2nd-matlab)=
``````{dropdown} @demo-diffmats-2nd
:open:
我们用一阶和二阶微分矩阵，对区间 $[-1,1]$ 上的函数 $x + \exp(\sin 4x)$ 进行测试。

```{code-cell}
f = @(x) x + exp(sin(4*x));
```

作为参考，下面给出一阶和二阶导数的精确表达式。

```{code-cell}
df_dx = @(x) 1 + 4 * exp(sin(4*x)) .* cos(4*x);
d2f_dx2 = @(x) 4 * exp(sin(4*x)) .* (4*cos(4*x).^2 - 4*sin(4*x));
```

我们在等距节点上离散，并计算 $f$ 在这些节点处的值。

```{code-cell}
[t, Dx, Dxx] = diffmat2(12, [-1 1]);
y = f(t);
```

于是，计算 $f$ 的前两阶导数各需要进行一次矩阵-向量乘法。

```{code-cell}
yx = Dx * y;
yxx = Dxx * y;
```

结果表明，当 $n$ 这么小时，精度较差。

```{code-cell}
clf,  subplot(2, 1, 1)
fplot(df_dx, [-1, 1]),  hold on
plot(t, yx, 'ko')
xlabel('x'),  ylabel('f''(x)')
subplot(2, 1, 2)
fplot(d2f_dx2, [-1, 1]),  hold on
plot(t, yxx, 'ko')
xlabel('x'),  ylabel('f''''(x)')
```

收敛实验验证了精度阶。由于预期收敛率为代数收敛率，我们用双对数图绘制误差。

```{code-cell}
n = round( 2 .^ (4:.5:11)' );
err = zeros(length(n), 2);
for k = 1:length(n)
    [t, Dx, Dxx] = diffmat2(n(k), [-1, 1]);
    y = f(t);
    err(k, 1) = norm(df_dx(t) - Dx * y, Inf);
    err(k, 2) = norm(d2f_dx2(t) - Dxx * y, Inf);
end
clf
loglog(n, err, 'o-'), hold on
loglog(n, 100 * n.^(-2), 'k--')
legend("f'", "f''", '2nd order')
xlabel('n'),  ylabel('max error')
title('Convergence of finite differences')
```
``````

(demo-diffmats-cheb-matlab)=
``````{dropdown} @demo-diffmats-cheb
:open:
下面给出一个 $4\times 4$ 的切比雪夫微分矩阵。

```{code-cell}
[t, Dx] = diffcheb(3, [-1, 1]);
format rat
Dx
```

我们再次检验收敛率。

```{code-cell}
f = @(x) x + exp(sin(4*x));
df_dx = @(x) 1 + 4 * exp(sin(4*x)) .* cos(4*x);
d2f_dx2 = @(x) 4 * exp(sin(4*x)) .* (4*cos(4*x).^2 - 4*sin(4*x));

```

```{code-cell}
n = 5:5:70;
err = zeros(length(n), 2);
for k = 1:length(n)
    [t, Dx, Dxx] = diffcheb(n(k), [-1, 1]);
    y = f(t);
    err(k, 1) = norm(df_dx(t) - Dx * y, Inf);
    err(k, 2) = norm(d2f_dx2(t) - Dxx * y, Inf);
end
```

由于预期收敛率为谱收敛率，我们用半对数图绘制误差。

```{code-cell}
clf,  format
semilogy(n, err, 'o-'), hold on
legend("f'", "f''")
xlabel('n'),  ylabel('max error')
title('Convergence of finite differences')
```
``````

### 10.4 @section-bvp-linear
(demo-linear-solve-matlab)=
``````{dropdown} @demo-linear-solve
:open:

```{code-cell}
exact = @(x) exp(sin(x));
```

上文已将问题写成标准形式，因此可以识别常微分方程中的系数函数。每个系数函数都应编写为一个函数。

```{code-cell}
p = @(x) -cos(x);
q = @(x) sin(x);
r = @(x) 0*x;      % not a scalar 
```

我们求解该边值问题，并将结果与精确解进行比较。

```{code-cell}
[x, u] = bvplin(p, q, r, 0, 3*pi/2, 1, exp(-1), 30);
```

```{code-cell}
clf,  subplot(2, 1, 1)
plot(x, u)
ylabel('solution')
title('Solution of a linear BVP')
subplot(2, 1, 2)
plot(x, exact(x) - u, 'o-')
ylabel('error')
```
``````

(demo-linear-converge-matlab)=
``````{dropdown} @demo-linear-converge
:open:


```{code-cell}
lambda = 10;
exact = @(x) sinh(lambda * x) / sinh(lambda) - 1;
```

下面的函数定义了常微分方程。

```{code-cell}
p = @(x) zeros(size(x));            
q = @(x) -lambda^2 * ones(size(x));
r = @(x) lambda^2 * ones(size(x));
```

我们比较不同 $n$ 值下的计算解与精确解。

```{code-cell}
p = @(x) zeros(size(x));            
q = @(x) -lambda^2 * ones(size(x));
r = @(x) lambda^2 * ones(size(x));
n = 2 * round(10.^(1:0.25:3)');
err = zeros(size(n));
for k = 1:length(n)
    [x, u] = bvplin(p, q, r, 0, 1, -1, 0, n(k));
    err(k) = norm(exact(x) - u, Inf);
end
table(n, err, variableNames = ["n", "inf-norm error"])
```

$n$ 每增加 10 倍，误差就缩小 100 倍，这表明该方法具有二阶收敛性。

```{code-cell}
clf,  loglog(n, err, 'o-')
hold on, loglog(n, n.^(-2), 'k--')
xlabel('n'),  ylabel('max error')
title('Convergence for a linear BVP') 
legend('obs. error', '2nd order')
```
``````

### 10.5 @section-bvp-nonlinear
(demo-nonlinear-pendulum-matlab)=
``````{dropdown} @demo-nonlinear-pendulum
:open:
假设一个阻尼摆满足非线性方程 $\theta'' + 0.05\theta'+\sin \theta =0$。我们希望摆从 $\theta=2.5$ 处出发，并赋予它恰当的初速度，使它恰好在 $t=5$ 时到达 $\theta=-2$。这是一个边值问题，其狄利克雷条件为 $\theta(0)=2.5$ 和 $\theta(5)=-2$。

第一步是定义函数 $\phi$，使其等于 $\theta''$。

```{code-cell}
phi = @(t,theta,omega) -0.05 * omega - sin(theta);
```

接下来，定义边界条件。

```{code-cell}
ga = @(u, du) u - 2.5;
gb = @(u, du) u + 2;
```

最后还需要给出解的初始估计。这里我们取 $n=100$，并在端点值之间选取一个线性函数。 

```{code-cell}
init = linspace(2.5, -2, 101)';
```

我们找到一个初始斜率为负的解，也就是说，摆最初被推向平衡位置的反方向。

```{code-cell}
[t, theta] = bvp(phi, 0, 5, ga, gb, init);
clf,  plot(t, theta)
xlabel('t'),  ylabel('\theta(t)')
title('Pendulum over [0,5]')
```

如果在边界值不变的情况下延长时间区间，那么初始斜率就必须相应调整。

```{code-cell}
[t, theta] = bvp(phi, 0, 8, ga, gb, init);
plot(t,theta)
xlabel('t'),  ylabel('\theta(t)')
title('Pendulum over [0,8]')
```

这一次，摆最初被推向竖直向上的不稳定平衡位置，随后重力将它拉回。
``````

(demo-nonlinear-mems-matlab)=
``````{dropdown} @demo-nonlinear-mems
:open:

下面给出问题的定义。我们使用截断区域，以避免在 $r=0$ 处除以零。

```{code-cell}
lambda = 0.5;
phi = @(r,w,dwdr) lambda./w.^2 - dwdr./r;
ga = @(w, dw) dw;
gb = @(w, dw) w - 1;
a = eps;  b = 1;
```

首先，我们尝试用常数函数作为初始猜测。

```{code-cell}
init = ones(301, 1);
[r, w1] = bvp(phi, a, b, ga, gb, init);

clf,  plot(r, w1)
xlabel('r'),  ylabel('w(r)')
title('Solution of the MEMS BVP')
```

初始猜测不必满足边界条件。事实上，换用另一个常数函数作为初始猜测，我们会得到另一个有效解。

```{code-cell}
init = 0.5 * ones(301, 1);
[r, w2] = bvp(phi, a, b, ga, gb, init);
hold on,  plot(r, w2)
title("Two solutions of the MEMS BVP")
```
``````

(demo-nonlinear-allencahn-matlab)=
``````{dropdown} @demo-nonlinear-allencahn
:open:

```{code-cell}
epsilon = 0.05;
phi = @(x, u, du_dx) (u.^3 - u) / epsilon;
ga = @(u, du) du;
gb = @(u, du) u - 1;
```

当 $\epsilon$ 较大时，很容易找到一个解。

```{code-cell}
init = linspace(-1, 1, 141)';
[x, u1] = bvp(phi, 0, 1, ga, gb, init);
clf,  plot(x, u1, displayname="\epsilon = 0.05")
xlabel('x'),  ylabel('u(x)')
title('Allen-Cahn solution') 
legend(location="northwest") 
```

然而，当 $\epsilon$ 较小时，要找到合适的初始猜测并不容易。注意，下面的迭代在尚未收敛到解时就停止了。

```{code-cell}
epsilon = 0.002;
phi = @(x, u, du_dx) (u.^3 - u) / epsilon;
[x, z] = bvp(phi, 0, 1, ga, gb, init);
```

如果在这里改用第一个解作为初始值，迭代就能成功。

```{code-cell}
[x, u2] = bvp(phi, 0, 1, ga, gb, u1);
hold on,  plot(x, u2, displayname="\epsilon = 0.002")
```

这种情况下，我们可以继续迭代。

```{code-cell}
epsilon = 0.0005;
phi = @(x, u, du_dx) (u.^3 - u) / epsilon;
[x, u3] = bvp(phi, 0, 1, ga, gb, u2);
plot(x, u3, displayname="\epsilon = 0.0005")

```
``````

### 10.6 @section-bvp-galerkin
(demo-galerkin-fem-matlab)=
``````{dropdown} @demo-galerkin-fem
:open:

下面定义系数函数。虽然 $s$ 是常数，但为了让 {numref}`函数 {number} <function-fem>` 能使用它，仍须将其定义为函数。

```{code-cell}
c = @(x) x.^2;
q = @(x) 4 * ones(size(x));
f = @(x) sin(pi * x);
```

```{code-cell}
[x,u] = fem(c, q, f, 0, 1, 50);
clf,  plot(x, u)
xlabel('x'),  ylabel('u')
title('Solution by finite elements')
```
``````