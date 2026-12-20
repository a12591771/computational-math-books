---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 6 章

## 函数

(function-euler-matlab)=

``````{dropdown} 初值问题的欧拉法
:open:
```{literalinclude} FNC-matlab/eulersys.m
:language: matlab
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
虽然 `u` 的各项可以简写为 `u(1)`、`u(i)` 等形式，但我们选择了按列访问的语法 `u(:, i)`，因为本章接下来会用到这种写法。
::::
``````

(function-ie2-matlab)=

``````{dropdown} 初值问题的改进欧拉法
:open:
```{literalinclude} FNC-matlab/ie2.m
:language: matlab
:linenos: true
```
``````

(function-rk4-matlab)=

``````{dropdown} 初值问题的四阶龙格–库塔法
:open:
```{literalinclude} FNC-matlab/rk4.m
:language: matlab
:linenos: true
```
``````

(function-rk23-matlab)=

``````{dropdown} 基于嵌入式 RK 公式的自适应初值问题求解器
:open:
```{literalinclude} FNC-matlab/rk23.m
:language: matlab
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
第 24 行的判断 `t(i) + h == t(i)` 用于检测 $h$ 是否已经小到无法改变 $t_i$ 的浮点数值。这可能表明底层精确解在 $t=t_i$ 附近有奇点；但无论如何，求解器都必须通过 `break` 语句退出循环并停止运行。

第 36 行结合绝对容差和相对容差来判断解的取值是否可接受，与{eq}`absreltolerance`中的做法相同。第 47--49 行略微低估步长因子 $q$，以避免步长大幅增加，因为拒绝一个步长的代价很高；随后，我们确保最后一步不会越过定义域的终点。

最后，第 43 行利用了 BS23 公式的一个微妙性质，称为*首末阶段相同*（FSAL）。
虽然{eq}`bs23`需要四个阶段来计算配对的二阶和三阶估计，但从 $t_i$ 走到 $t_{i+1}$ 时计算出的最后一个阶段，与从 $t_{i+1}$ 走到 $t_{i+2}$ 时所需的第一个阶段完全相同。将 `s4` 重新用作下一轮的 `s1`，就可以省去一次阶段计算；每个成功的步长只需计算三次 $f$。
::::

``````

(function-ab4-matlab)=

``````{dropdown} 初值问题的四阶 Adams–Bashforth 公式
:open:
```{literalinclude} FNC-matlab/ab4.m
:language: matlab
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
第 21 行将 `sigma` 设为 AB4 生成多项式 $\sigma(z)$ 的系数。第 24--26 行在时间区间 $a \le t \le a+3 h$ 上设置初值问题，调用 `rk4`，以步长 $h$ 求解，并用结果填入解的前四个值。随后，第 29--32 行计算向量 $[f_2,f_1,f_0]$。

第 36 行根据最近得到的解值和时间计算 $f_i$。该值被放入 `f` 的第一列，后面依次接上此前最近的三个值。这四个值正是 {eq}`ab4` 中出现的值。每个 $f_i$ 值都从 `f` 的开头开始，经过三次迭代后依次移过向量中的各个位置，随后便被丢弃。
::::
``````

(function-am2-matlab)=

``````{dropdown} 初值问题的二阶 Adams–Moulton（梯形）公式
:open:
```{literalinclude} FNC-matlab/am2.m
:language: matlab
:linenos: true
```
::::{admonition} 代码说明
:class: dropdown
第 32--34 行定义函数 $\mathbf{g}$。第 27 行将它传给 `levenberg`，并以 Euler 半步的结果作为初始值，求出新的解值。健壮的代码还应处理 `levenberg` 未能收敛的情况；为简洁起见，我们忽略了这一问题。
::::
``````

## 例子

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+1;
```

### 6.1 @section-ivp-basics

(demo-basics-first-matlab)=

``````{dropdown} @demo-basics-first
:open:

我们来用一个内置方法定义并求解下面的初值问题。

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

我们需要创建一个计算 $u'$ 的函数，给定 $u$ 的初值，并提供一个描述时间区间的向量。

```{index} ! MATLAB; ode, ! MATLAB; solve
```

```{code-cell}
f = @(t, u) sin((t + u)^2);
u0 = -1;
tspan = [0, 4];
```

将这些要素传给求解器函数。通常首先会选择名为 `ode45` 的求解器。

```{code-cell}
[t, u] = ode45(f, [0, 4], u0);
fprintf("length(t) = %d, length(u) = %d\n", length(t), length(u))
```

解由两个向量 `t` 和 `u` 表示：`t` 包含计算解时所用的时间，`u` 则包含相应的 $u(t)$ 值。

```{code-cell}
clf
plot(t, u, '-o')
xlabel("t")
ylabel("u(t)")
title(("Solution of an IVP"));
```

你可能想知道求解器选定的那些时刻以外，某些特定时刻处的解。这需要进行插值。若要自动完成这件事，只需调用求解器并只接收一个输出参数，然后将该参数传给 `deval`，即可求出任意时刻处的解。

```{code-cell}
sol = ode45(f, [0, 4], u0);
u = @(t) deval(sol, t)';    % return a column vector
u(0:0.5:2)
```
``````

(demo-basics-sing-matlab)=

``````{dropdown} @demo-basics-sing
:open:

方程 $u'=(u+t)^2$ 给我们带来了一些麻烦。

```{code-cell}
f = @(t, u) (t + u)^2;
u0 = 1;
tspan = [0, 1];
[t, u] = ode45(f, tspan, u0);
```

我们收到的警告信息可能意味着问题的表述中存在错误。但如果一切都正确，它就说明解可能无法延伸到所指示的时刻之后。这是非线性常微分方程的一种可能情况。

```{code-cell}
clf
semilogy(t, u)
xlabel("t")
ylabel("u(t)")
title(("Finite-time blowup"));
```
``````

(demo-basics-cond-matlab)=

``````{dropdown} @demo-basics-cond
:open:
考虑常微分方程 $u'=u$ 和 $u'=-u$。在这两种情况下，我们都有 $\partial f/\partial u = \pm 1$，因此由 @theorem-depIC 给出的条件数上界在两个问题中都是 $e^{b-a}$。然而，它们的表现大不相同。对于指数增长的情形 $u'=u$，这个上界就是真正的条件数。

```{code-cell}
:tags: hide-input
clf
for u0 = [0.7, 1, 1.3]    % initial values
    fplot(@(t) exp(t) * u0, [0, 3]), hold on
end
xlabel('t')
ylabel('u(t)')
title(('Exponential divergence of solutions'));
```

但对于 $u'=-u$，各个解实际上会随着时间推移而彼此靠近。

```{code-cell}
:tags: hide-input
clf
for u0 = [0.7, 1, 1.3]    % initial values
    fplot(@(t) exp(-t) * u0, [0, 3]), hold on
end
xlabel('t')
ylabel('u(t)')
title(('Exponential convergence of solutions'));
```

在这种情况下，真正的条件数是 1，因为解之间的初始差异在整个时间范围内最大。因此，指数增长的上界 $e^{b-a}$ 严重高估了条件数。
``````

### 6.2 @section-ivp-euler

(demo-euler-converge-matlab)=

``````{dropdown} @demo-euler-converge
:open:
我们考虑如下初值问题

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

和往常一样，我们需要定义常微分方程右端的函数、自变量的区间以及初值。

```{code-cell}
f = @(t, u) sin((t + u)^2);
u0 = -1;
tspan = [0, 4];
```

下面是对 {numref}`函数 {number} <function-euler>` 的调用。

```{code-cell}
[t, u] = eulersys(f, tspan, u0, 20);
clf, plot(t, u, '.-', displayname='20 steps')
xlabel('t')
ylabel('u(t)')
title(('Solution by Euler''s method'));
```

我们可以定义另一个插值函数，让上图看起来更平滑；但欧拉方法的推导假定使用分段线性插值函数，这决定了它的精度上限。我们可以改为要求求解器采用更多步，从而让插值函数看起来更平滑。

```{code-cell}
[t, u] = eulersys(f, tspan, u0, 50);
hold on, plot(t, u, '.-',  displayname='50 steps')
legend();
```

增大 $n$ 后，解发生了明显变化。我们知道，随着 $h\to 0$，插值函数和有限差分会变得更准确，因此可以预期欧拉方法也有类似的表现。我们没有精确解可供比较，所以将使用内置求解器构造一个高精度的参考解。

```{code-cell}
opt = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
sol = ode45(f, tspan, u0, opt);
u_ref = @(t) deval(sol, t)';
```

现在可以进行收敛性研究了。

```{code-cell}
n = round(5 * 10.^(0:0.5:3));
err = [];
for k = 1:length(n)
    [t, u] = eulersys(f, tspan, u0, n(k));
    err(k) = norm(u_ref(t) - u, Inf);
end
table(n', err', VariableNames=["n", "inf-norm error"])
```

$n$ 每增大 10 倍，误差大约就缩小为原来的十分之一。双对数图也证实了该方法具有一阶收敛性。请记住，由于 $h=(b-a)/n$，因此 $O(h)=O(n^{-1})$。

```{code-cell}
clf
loglog(n, err, 'o-')
hold on, loglog(n, 0.5 * err(end) * (n / n(end)).^(-1), '--')
xlabel('n')
ylabel('inf-norm error')
title('Convergence of Euler''s method')
legend('error', 'O(n^{-1})', 'location', 'southwest');
```
``````

### 6.3 @section-ivp-systems

(demo-systems-predator-matlab)=

``````{dropdown} @demo-systems-predator
:open:
我们通过一个函数来表示捕食者—猎物方程组，该函数在此处定义为外部函数。

```{literalinclude} f63_predprey.m
:language: matlab
```

`alpha` 和 `beta` 的取值是影响初值问题（IVP）解的参数，因此上面的函数签名包含一个用于传入这两个参数的第三个参数。但我们使用的求解器要求接收的函数只依赖于 $t$ 和 $\mathbf{u}$。为此，我们创建函数句柄 `f`，并在其定义中捕获参数值。

```{code-cell}
params = [0.1, 0.25];
f = @(t, u) f63_predprey(t, u, params);
```

```{tip}
:class: dropdown
上面的技巧称为*柯里化*或*偏应用*。以后如果要更改参数值，就必须用新值重新定义 `f`。
```

这里调用 `ode45` 时使用了新的语法。将向量作为 `tspan` 参数传入，表示要求它返回该向量中各个时刻的解。

```{code-cell}
u0 = [1; 0.01];    % column vector
a = 0; b = 60;     % time interval

[t, u] = ode45(f, linspace(a, b, 1001), u0);
size(u)
```

输出 `u` 的每一行都是某个时刻的解向量 $\mathbf{u}$；每一列则表示 $\mathbf{u}$ 的一个分量随时间的变化。

```{code-cell}
clf
plot(t, u)
xlabel("t")
ylabel("u(t)")
title('Predator-prey solution')
legend('prey', 'predator');
```

我们也可以使用 {numref}`Function {number} <function-euler>` 求解（不过它不允许我们选择不同的输出时间节点）。

```{code-cell}
[t_e, u_e] = eulersys(f, [a, b], u0, 1200);
```

```{code-cell}
hold on
plot(t_e, u_e, '.', displayname='Euler')
```

请注意，上面的欧拉法解的精度迅速变差。

当系统只有两个分量时，通常会在_相平面_中绘制解：以 $u_1$ 和 $u_2$ 为坐标轴，并以时间作为曲线的参数。

```{code-cell}
clf
plot(u(:, 1), u(:, 2))
title("Predator-prey solution in the phase plane")
xlabel("prey, y(t)")
ylabel("predator, z(t)");
```

随着时间推移，相平面中的点逐渐向内盘旋，趋近于一个称为*极限环*的闭合曲线，它代表一个周期解：

```{index} MATLAB; animation
```

```{code-cell}
:tags: [hide-input, remove-output]
axis(axis)
cla,  hold on
grid on
curve_ = plot(u(1, 1), u(1, 2))
head_ = plot(u(1, 1), u(1, 2), 'o', 'markersize', 10, 'markerfacecolor', 'r');
title('Predator–prey solution in the phase plane') 
xlabel("prey, y(t)")
ylabel("predator, z(t)");
vid = VideoWriter("figures/predator-prey.mp4","MPEG-4");
vid.Quality = 85;
open(vid)
for frame = 1:2:length(t)
    curve_.XData = u(1:frame, 1);
    curve_.YData = u(1:frame, 2);
    head_.XData = u(frame, 1);
    head_.YData = u(frame, 2);
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![捕食者—猎物模型的解](figures/predator-prey.mp4)

``````

(demo-systems-coupledpendula-matlab)=

``````{dropdown} @demo-systems-coupledpendula
:open:
我们来实现 @example-systems-coupledpendula 中的耦合摆。将两个摆向相反方向拉开，然后同时从静止状态释放。

```{literalinclude} f63_pendulums.m
:language: matlab
```

```{code-cell}
u0 = [1.25; -0.3; 0; 0];
tspan = [0, 50];
```

首先，考察摆彼此不耦合时系统的行为，即 $k=0$ 时的情形。

```{tip}
:class: dropdown
下面在 `deval` 中使用第三个参数，将输出限制为 $u_1$ 和 $u_2$。
```

```{code-cell}
params =[0.01, 0.5, 0];    % gamma, L, k
f = @(t, u) f63_pendulums(t, u, params);
sol = ode45(f, tspan, u0);
theta = @(t) deval(sol, t, 1:2)';
t = linspace(tspan(1), tspan(2), 901);
clf, plot(t, theta(t))
xlabel("t");  ylabel("angle")
title("Uncoupled pendulums")
legend("\theta_1", "\theta_2");
```

可以看到，两个摆各自独立地摆动：

```{code-cell}
:tags: [hide-input, remove-output]
clf
rod_ = [];  bob_ = [];
for k = 1:2
    subplot(1, 2, k)
    axis equal, axis([-1.1, 1.1, -1.1, 1.1])
    hold on, axis off
    rod_ = [rod_; plot(0, 0, 'linewidth', 3)];
    bob_= [bob_; plot(0, 0, 'ko', 'markersize', 20, 'markerfacecolor', 'k')];
end
text_ = text(-0.9, 0.85, "t = 0", 'fontsize', 20);
vid = VideoWriter("figures/pendulums-weak.mp4","MPEG-4");
vid.FrameRate = 24;
open(vid)
for frame = 1:401
    q = theta(t(frame));
    for k = 1:2
        rod_(k).XData = [0, sin(q(k))];
        rod_(k).YData = [0, -cos(q(k))];
        bob_(k).XData = sin(q(k));
        bob_(k).YData = -cos(q(k));
    end
    text_.String = sprintf("t = %.2f", t(frame));
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![未耦合的摆](figures/pendulums-weak.mp4)


由于模型是非线性的，且初始角度不小，它们的振荡周期略有不同，因此会时而同步、时而不同步。

启用耦合后，系统会表现出不同的行为。

```{code-cell}
params(3) = 1;
f = @(t, u) f63_pendulums(t, u, params);
sol = ode45(f, tspan, u0);
theta = @(t) deval(sol, t, 1:2)';
clf, plot(t, theta(t))
xlabel("t");  ylabel("angle")
title("Coupled pendulums")
legend("\theta_1", "\theta_2");
```

耦合使两个摆的能量来回交换：

```{code-cell}
:tags: [hide-input, remove-output]
clf
rod_ = [];  bob_ = [];
for k = 1:2
    subplot(1, 2, k)
    axis equal, axis([-1.1, 1.1, -1.1, 1.1])
    hold on, axis off
    rod_ = [rod_; plot(0, 0, 'linewidth', 3)];
    bob_= [bob_; plot(0, 0, 'ko', 'markersize', 20, 'markerfacecolor', 'k')];
end
text_ = text(-0.9, 0.85, "t = 0", 'fontsize', 20);
vid = VideoWriter("figures/pendulums-strong.mp4","MPEG-4");
vid.FrameRate = 24;
open(vid)
for frame = 1:length(t)
    q = theta(t(frame));
    for k = 1:2
        rod_(k).XData = [0, sin(q(k))];
        rod_(k).YData = [0, -cos(q(k))];
        bob_(k).XData = sin(q(k));
        bob_(k).YData = -cos(q(k));
    end
    text_.String = sprintf("t = %.2f", t(frame));
    writeVideo(vid, frame2im(getframe(gcf)));
end
close(vid)
```

![耦合摆](figures/pendulums-strong.mp4)
``````

### 6.4 @section-ivp-rk

(demo-rk-converge-matlab)=

``````{dropdown} @demo-rk-converge
:open:
我们求解初值问题

```{math}
:numbered: false
u'=\sin[(u+t)^2], \quad t \in [0,4], \quad u(0)=-1.
```

```{code-cell}
f = @(t, u) sin((t + u)^2);
u0 = -1;
a = 0;  b = 4;
```

我们使用内置求解器构造精确解的高精度近似。

```{code-cell}
opt = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
sol_ref = ode45(f, [a, b], u0, opt);
u_ref = @(t) deval(sol_ref, t)';
```

现在，我们对两种龙格–库塔实现进行收敛性研究。

```{code-cell}
n = round(2 * 10.^(0:0.5:3)');
err = zeros(length(n), 2);
for i = 1:length(n)
    [t, u] = ie2(f, [a, b], u0, n(i));
    err(i, 1) = norm(u_ref(t) - u, Inf);
    [t, u] = rk4(f, [a, b], u0, n(i));
    err(i, 2) = norm(u_ref(t) - u, Inf);
end

table(n, err(:, 1), err(:, 2), variableNames=["n", "IE2 error", "RK4 error"])
```

假设每个时间步的计算工作量与阶段数成正比。为了公平比较，我们以 $f$ 的求值次数为横轴。

```{code-cell}
clf, loglog([2*n 4*n], err, '-o')
hold on
loglog(2*n, 1e-5 * (n / n(end)) .^ (-2), '--')
loglog(4*n, 1e-10 * (n / n(end)) .^ (-4), '--')
xlabel("f-evaluations");  ylabel("inf-norm error")
title("Convergence of RK methods")
legend("IE2", "RK4", "O(n^{-2})", "O(n^{-4})", "location", "southwest");
```

在这个问题中，四阶变体在很宽的精度范围内效率更高。
``````

### 6.5 @section-ivp-adaptive

(demo-adapt-basic-matlab)=

``````{dropdown} @demo-adapt-basic
:open:
我们来对 $u'=e^{t-u\sin u}$ 使用自适应龙格–库塔方法。

```{code-cell}
f = @(t, u) exp(t - u * sin(u));
u0 = 0;
a = 0;  b = 5;

[t, u] = rk23(f, [a, b], u0, 1e-5);
clf, plot(t, u)
xlabel("t");  ylabel("u(t)")
title(("Adaptive IVP solution"));
```

解在 $t=2.4$ 附近发生了非常急剧的变化。因此，时间步长跨越了三个数量级。

```{code-cell}
Delta_t = diff(t);
semilogy(t(1:end-1), Delta_t) 
xlabel("t");  ylabel("step size")
title(("Adaptive step sizes"));
```

如果要用统一步长达到这样的精度，步长就必须是

```{code-cell}
fprintf("minimum step size = %.2e", min(Delta_t))
```

另一方面，实际采用的平均步长是

```{code-cell}
fprintf("average step size = %.2e", mean(Delta_t))
```

我们少用了将近 1000 倍的步数！即使考虑到每步多出的一个阶段以及偶尔被拒绝的步长，节省的计算量也显而易见。

``````

(demo-adapt-sing-matlab)=

``````{dropdown} @demo-adapt-sing
:open:
在 @demo-basics-sing 中，我们看到了一个似乎会在有限时间内发散的初值问题。解在趋近发散时增长得非常快，因此必须采用自适应步长，才能接近发散时刻。

```{code-cell}
f = @(t, u) (t + u)^2;
u0 = 1;
[t, u] = rk23(f, [0, 1], u0, 1e-5);
```

事实上，自适应步长失败的位置相当准确地提示了奇点出现的时刻。

```{code-cell}
clf, semilogy(t, u)
xlabel("t");  ylabel("u(t)")
title("Adaptive solution near a singularity")

tf = t(end);
xline(tf, "linestyle", "--")
text(tf, 1e5, sprintf(" t = %.6f ", tf))
```
``````

### 6.7 @section-ivp-multistep

(demo-implicit-ab4-matlab)=
``````{dropdown} @demo-implicit-ab4
:open:
我们用初值问题 $u'=\sin[(u+t)^2]$（$0\le t \le 4$，$u(0)=-1$）研究 AB4 的收敛性。和往常一样，我们调用内置求解器，计算精确的参考解。

``````

```{code-cell}
f = @(t, u) sin((t + u)^2);
u0 = -1;
a = 0;  b = 4;
opt = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
sol_ref = ode45(f, [a, b], u0, opt);
u_ref = @(t) deval(sol_ref, t)';
```

现在我们用 AB4 代码进行收敛性研究。

```{code-cell}
n = round(4 * 10.^(0:0.5:3)');
err = zeros(size(n));
for i = 1:length(n)
    [t, u] = ab4(f, [a, b], u0, n(i));
    err(i) = norm(u_ref(t) - u, Inf);
end
table(n, err, variableNames=["n", "inf-norm error"])
```

该方法的收敛阶应为 $O(h^4)$，因此误差图适合采用双对数坐标。

```{code-cell}
clf, loglog(n, err, '-o')
hold on
loglog(n, 0.5 * err(end) * (n / n(end)) .^ (-4), '--')
xlabel("n");  ylabel("inf-norm error")
title("Convergence of AB4")
legend("AB4", "O(n^{-4})", location="southwest");
```
``````

(demo-implicit-stiff-matlab)=
``````{dropdown} @demo-implicit-stiff
:open:
下面这个简单的常微分方程会带来一个意外。

我们先用隐式 AM2 方法求解这个问题，取 $n=200$ 步。

```{code-cell}
f = @(t, u) u^2 - u^3;
u0 = 0.005;
```

现在我们用显式 AB4 方法重复这一过程。

```{code-cell}
[tI, uI] = am2(f, [0, 400], u0, 200);
clf
plot(tI, uI)
xlabel("t");  ylabel(("u(t)"));
```

解一旦开始迅速增长，AB4 的结果就会彻底失准。

```{code-cell}
[tE, uE] = ab4(f, [0, 400], u0, 200);
hold on
plot(tE, uE, '.', 'markersize', 8)
ylim([-5, 3])
legend("AM2", "AB4");
```

我们希望 AB4 在 $h\to 0$ 时收敛，所以试着增加步数。

```{code-cell}
format short e
uE(105:111)
```

因此，按理说比 AM2 *更*精确的 AB4，实际上需要大约多 8 倍的步数，才能得到看起来合理的结果！
``````

```{code-cell}
clf,  plot(tI, uI, '.', 'markersize', 10)
hold on
[tE, uE] = ab4(f, [0, 400], u0, 1000);
plot(tE, uE)
[tE, uE] = ab4(f, [0, 400], u0, 1600);
plot(tE, uE)
legend("AM2, n=200", "AB4, n=1000", "AB4, n=1600", location="northwest");
```

### 6.8 @section-ivp-implicit

(demo-zs-LIAF-matlab)=

(demo-zs-LIAF-matlab)=

``````{dropdown} @demo-zs-LIAF
:open:
我们将在 $t=1$ 时测量误差。

```{code-cell}
du_dt = @(t, u) u;
u_exact = @exp;
a = 0;  b = 1;
n = [5, 10, 20, 40, 60]';
err = zeros(size(n));
for j = 1:length(n)
    h = (b - a) / n(j);
    t = a + h *(0:n(j));
    u = [1, u_exact(h), zeros(1, n(j) - 1)];
    f = [du_dt(t(1), u(1)), zeros(1, n(j) - 2)];
    for i = 2:n(j)
        f(i) = du_dt(t(i), u(i));
        u(i+1) = -4*u(i) + 5*u(i-1) + h * (4*f(i) + 2*f(i-1));
    end
    err(j) = abs(u_exact(b) - u(end));
end

h = (b-a) ./ n;
table(n, h, err)
```

误差一开始看起来颇有希望，但随后情况急转直下。最后一次数值计算结果的图像给出了一条线索。

```{code-cell}
clf
semilogy(t, abs(u))
xlabel("t");  ylabel("|u(t)|")
title(("LIAF solution"));
```

显然，解随时间呈指数增长。
``````