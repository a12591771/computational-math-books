---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 5 章

## 函数

(function-hatfun-matlab)=
``````{dropdown} 帽函数
:open:
```{literalinclude} FNC-matlab/hatfun.m
:language: matlab
:linenos: true
```
``````

(function-plinterp-matlab)=
``````{dropdown} 分段线性插值
:open:
```{literalinclude} FNC-matlab/plinterp.m
:language: matlab
:linenos: true
```
``````

(function-spinterp-matlab)=
``````{dropdown} 三次样条插值
:open:
```{literalinclude} FNC-matlab/spinterp.m
:language: matlab
:linenos: true
```
``````

(function-fdweights-matlab)=
``````{dropdown} Fornberg 有限差分权重算法
:open:
```{literalinclude} FNC-matlab/fdweights.m
:language: matlab
:linenos: true
```
``````

(function-trapezoid-matlab)=
``````{dropdown} 数值积分的梯形公式
:open:
```{literalinclude} FNC-matlab/trapezoid.m
:language: matlab
:linenos: true
```
``````

(function-intadapt-matlab)=
``````{dropdown} 自适应积分
:open:
```{literalinclude} FNC-matlab/intadapt.m
:language: matlab
:linenos: true
```
:::{admonition} 代码说明
:class: dropdown
用户调用 {numref}`Function {number} <function-intadapt>` 时，通常只需提供 `f`、`a`、`b` 和 `tol`。其余参数则使用默认值，以计算区间端点处的函数值、区间中点以及中点处的函数值。函数内部的递归调用会提供这些信息，因为此前的计算过程中已经求出了它们。
:::
``````

## 例子

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
```

### 5.1 @section-localapprox-interpolation

(demo-interpolation-global-matlab)=
``````{dropdown} @demo-interpolation-global
:open:
下面这些点可以看作未知函数在 $[-1,1]$ 上的观测值。

```{code-cell}
n = 5;
t = linspace(-1,1,n+1)';  
y = t.^2 + t + 0.05 * sin(20 * t);
clf, scatter(t,y)
```

```{index} ! Julia; fit
```

用 `polyfit` 计算得到的多项式插值函数看起来很合理，简直像是你愿意带回家介绍给父母认识的那种函数。

```{code-cell}
c = polyfit(t, y, n);     % polynomial coefficients
p = @(x) polyval(c, x);
hold on
fplot(p, [-1 1])
legend('data', 'interpolant', 'location', 'north');
```

现在再看另一组点，它们几乎完全用相同的方式生成。

```{code-cell}
n = 18;
t = linspace(-1, 1, n+1);
y = t.^2 + t + 0.05 * sin(20 * t);
clf, scatter(t, y)
```

这些点本身并没有什么特别之处。但看看多项式插值函数会变成什么样。

```{code-cell}
c = polyfit(t, y, n);     % polynomial coefficients
p = @(x) polyval(c, x);
hold on, fplot(p, [-1 1])
legend('data', 'interpolant', 'location', 'north');
```

这些点肯定还有更符合直觉的函数来表示吧！
``````

(demo-interpolation-pwise-matlab)=
``````{dropdown} @demo-interpolation-pwise
:open:
回顾一下 @demo-interpolation-global 中的数据。

```{code-cell}
n = 18;
t = linspace(-1, 1, n+1);
y = t.^2 + t + 0.05 * sin(20 * t);
clf, scatter(t, y)
```

下面使用 MATLAB 的 `interp1`，构造一个在每对相邻节点之间为线性的插值函数。

```{code-cell}
x = linspace(-1, 1, 400)';
hold on, plot(x, interp1(t, y, x))
title('Piecewise linear interpolant') 
```

我们也可以选择更光滑的分段三次插值函数，它由 `Dierckx` 包中的 `Spline1D` 生成。

```{code-cell}
cla
scatter(t, y)
plot(x, interp1(t, y, x, 'spline'))
title('Piecewise cubic interpolant')  
```
``````

(demo-interp-cond-matlab)=
``````{dropdown} @demo-interp-cond
:open:
在 @demo-interpolation-pwise 中，我们看到，对一些任意选取的数据，采用多项式插值和分段多项式插值会产生很大差异。基函数与条件数密切相关；从基函数中也能清楚地看到同样的现象。

```{code-cell}
n = 18;
t = linspace(-1, 1, n+1)';
y = [zeros(9, 1); 1; zeros(n - 9, 1)];    % 10th cardinal function
clf, scatter(t, y)
hold on
x = linspace(-1, 1, 400)';
plot(x, interp1(t, y, x, 'spline'))
title('Piecewise cubic cardinal function') 
xlabel('x'), ylabel('p(x)') 
```

分段三次插值的基函数的绝对值处处不超过 1。事实上，所有这些基函数都具有这一性质，因此用它们进行插值时，条件数总是良好的。但全局多项式的情况就大不相同了。

```{code-cell}
clf, scatter(t, y)
c = polyfit(t, y, n);
hold on, plot(x, polyval(c, x))
title('Polynomial cardinal function')
xlabel('x'), ylabel(('p(x)'));
```

从图中可以看出，在这些节点上进行多项式插值时，条件数至少为 500。
``````

### 5.2 @section-localapprox-pwlin 分段线性局部逼近

(demo-pwlin-hat-matlab)=
``````{dropdown} @demo-pwlin-hat
:open:
我们来定义四个节点（也就是说，在公式中 $n=3$）。

```{index} ! Julia; annotate!
```

```{code-cell}
t = [0, 0.55, 0.7, 1];
```

我们绘出帽函数 $H_0,\ldots,H_3$。

```{code-cell}
clf
for k = 0:3
    subplot(4, 1, k+1)
    Hk = hatfun(t, k);
    fplot(Hk, [0, 1])
    hold on
    scatter(t, Hk(t))
    text(t(k+1), 0.6, sprintf("H_%d", k))
end
```
``````

(demo-pwlin-usage-matlab)=
``````{dropdown} @demo-pwlin-usage
:open:
我们对 $f(x)=e^{\sin 7x}$ 构造分段线性插值函数。

```{code-cell}
f = @(x) exp(sin(7 * x));
clf
fplot(f, [0, 1], displayname="function")
xlabel("x");  ylabel(("y"));
```

首先对该函数进行采样，生成数据。

```{code-cell}
t = [0, 0.075, 0.25, 0.55, 0.7, 1];    % nodes
y = f(t);                              % function values
```

现在，我们创建一个可调用函数，用来计算任意 $x$ 处的分段线性插值函数值，然后将其绘出。

```{code-cell}
p = plinterp(t, y);
hold on
fplot(p, [0, 1], displayname="interpolant")
scatter(t, y, displayname="values at nodes")
title("PL interpolation")
legend();
```
``````

(demo-pwlin-converge-matlab)=
``````{dropdown} @demo-pwlin-converge
:open:
我们测量在 $x \in [0,1]$ 上对 $e^{\sin 7x}$ 进行分段线性插值时的收敛速率。

```{code-cell}
f = @(x) exp(sin(7 * x));
x = linspace(0, 1, 10001)';    % sample the difference at many points
n = round(10.^(1:0.25:3.5))';
maxerr = zeros(size(n));
for i = 1:length(n)
    t = (0:n(i)) / n(i);       % interpolation nodes
    p = plinterp(t, f(t));
    maxerr(i) = norm(f(x) - p(x), Inf);
end
table(n(1:4:end), maxerr(1:4:end), variableNames=["n", "inf-norm error"])
```

如预期，$n$ 增大 10 倍，误差就会减小到原来的 $1/100$。绘制收敛图时，通常让 $h$ 从左向右*减小*，因此在双对数图上，我们预期会看到斜率为 $-2$ 的直线。

```{code-cell}
clf
loglog(n, maxerr, "-o", displayname="error")
order2 = 0.5 * maxerr(end) * (n / n(end)) .^ (-2);
hold on
loglog(n, order2, "k--", displayname="O(n^{-2})")
xlabel("n");  ylabel("|| f-p ||_{\infty}")
title("Convergence of PL interpolation")
legend();
```
``````

### 5.3 @section-localapprox-splines 

(demo-splines-splines-matlab)=
``````{dropdown} @demo-splines-splines
:open:
下面用几个节点给出一个样条插值函数。

```{code-cell}
clf
f = @(x) exp(sin(7 * x));
fplot(f, [0, 1], displayname="function")

t = [0, 0.075, 0.25, 0.55, 0.7, 1];    % nodes
y = f(t);                              % values at nodes
hold on, scatter(t, y, displayname="values at nodes")

S = spinterp(t, y);
fplot(S, [0, 1], displayname="spline")

xlabel("x");  ylabel("y")
legend();
```

现在来考察节点数增加时的收敛阶。

```{code-cell}
x = (0:10000)' / 1e4;              % sample the difference at many points
n = round(2 .^ (3:0.5:7))';        % numbers of nodes
maxerr = zeros(size(n));
for i = 1:length(n)
    t = (0:n(i))' / n(i);
    S = spinterp(t, f(t));
    err = f(x) - S(x);
    maxerr(i) = norm(err, Inf);
end
table(n(1:2:end), maxerr(1:2:end), variableNames=["n", "inf-norm error"])
```

我们预期收敛误差为 $O(h^4)=O(n^{-4})$，因此绘制误差的双对数图时，预期会看到斜率为 $-4$ 的直线。

```{code-cell}
clf
loglog(n, maxerr, "-o", displayname="error")
order4 = 0.5 * maxerr(end) * (n / n(end)) .^ (-4);
hold on
loglog(n, order4, "k--", displayname="O(n^{-4})")
xlabel("n");  ylabel("|| f-S ||_{\infty}")
title(("Convergence of spline interpolation"));
```
``````

### 5.4 @section-localapprox-finitediffs

(demo-finitediffs-fd1-matlab)=
``````{dropdown} @demo-finitediffs-fd1
:open:
若 $f(x)=e^{\,\sin(x)}$，则 $f'(0)=1$。

```{code-cell}
f = @(x) exp(sin(x));
```

下面给出 {numref}`table-FDcenter` 中的前两种中心差分。

```{code-cell}
h = 0.05;
format long
CD2 = (-f(-h) + f(h)) / (2*h)
CD4 = (f(-2*h) - 8*f(-h) + 8*f(h) - f(2*h)) / (12*h)
```

下面给出 {numref}`table-FDforward` 中的前两种前向差分。

```{code-cell}
FD1 = (-f(0) + f(h)) / h
FD2 = (-3*f(0) + 4*f(h) - f(2*h)) / (2*h)
```

最后，反转前向差分的顺序并取负号，就得到下面的后向差分。

```{code-cell}
BD1 = (-f(-h) + f(0)) / h
BD2 = (f(-2*h) - 4*f(-h) + 3*f(0)) / (2*h)
```
``````

(demo-finitediffs-fd2-matlab)=
``````{dropdown} @demo-finitediffs-fd2
:open:
若 $f(x)=e^{\,\sin(x)}$，则 $f''(0)=1$。

```{code-cell}
f = @(x) exp(sin(x));
```

下面给出由 {eq}`centerFD22` 得到的一个中心差分估计。

```{code-cell}
h = 0.05;
format long
CD2 = (f(-h) - 2*f(0) + f(h)) / h^2
```

取相同的 $h$，下面给出由 {eq}`forwardFD21` 和 {eq}`forwardFD22` 得到的前向差分估计。

```{code-cell}
FD1 = (f(0) - 2*f(h) + f(2*h)) / h^2
FD2 = (2*f(0) - 5*f(h) + 4*f(2*h) - f(3*h)) / h^2
```

最后，反转 {eq}`forwardFD21` 和 {eq}`forwardFD22` 中的差分顺序并取负号，就得到下面的后向差分估计。

```{code-cell}
BD1 = (f(-2*h) - 2*f(-h) + f(0)) / h^2
BD2 = (-f(-3*h) + 4*f(-2*h) - 5*f(-h) + 2*f(0)) / h^2
```
``````

(demo-finitediffs-fd-weights-matlab)=
``````{dropdown} @demo-finitediffs-fd-weights
:open:
我们将用五个节点估计 $\cos(x^2)$ 在 $x=0.5$ 处的导数。

```{code-cell}
t = [0.35, 0.5, 0.57, 0.6, 0.75];    % nodes
f = @(x) cos(x.^2);
dfdx = @(x) -2 * x * sin(x^2);
exact_value = dfdx(0.5)
```

我们必须平移节点，使导数的估计点位于 $x=0$。（要从向量中减去标量，必须使用 `.-` 运算符。）

```{code-cell}
format short
w = fdweights(t - 0.5, 1)
```

有限差分公式是权重向量与节点处函数值向量的点积（即内积）。

```{code-cell}
fd_value = w * f(t)'
```

取 $h=1$ 的等距节点，就能重现有限差分表中的权重。例如，下面给出一个包含四个节点的单边公式。

```{code-cell}
fdweights(0:3, 1)
```

``````

### 5.5 @section-localapprox-fd-converge

(demo-fdconverge-order12-matlab)=
``````{dropdown} @demo-fdconverge-order12
:open:
我们来观察将 {numref}`例 {number} <example-fd-converge-FD11>` 和 {numref}`例 {number} <example-fd-converge-FD12>` 中的公式用于函数 $\sin(e^{x+1})$ 在 $x=0$ 处时的收敛情况。

```{code-cell}
f = @(x) sin(exp(x + 1));
exact_value = exp(1) * cos(exp(1))
```

我们将对一系列 $h$ 值并行计算这些公式。

```{code-cell}
h = 5 ./ 10.^(1:6)';
FD1 = zeros(size(h));
FD2 = zeros(size(h));
for i = 1:length(h)
    h_i = h(i);
    FD1(i) = (f(h_i) - f(0)    ) / h_i;
    FD2(i) = (f(h_i) - f(-h_i)) / (2*h_i);
end
table(h, FD1, FD2)
```

从这张表中容易看出的只有：FD2 似乎收敛到与 FD1 相同的结果，但速度更快。误差表能提供更多信息。

```{code-cell}
err1 = abs(exact_value - FD1);
err2 = abs(exact_value - FD2);
table(h, err1, err2, variableNames=["h", "error in FD1", "error in FD2"])
```

每一行中的 $h$ 都缩小了 10 倍，因此，一阶方法的误差缩小 10 倍，二阶方法的误差缩小 100 倍。

图示比较也很有用。在双对数坐标下，当 $h\to 0$ 时，误差曲线应当是一条直线，其斜率就是精度阶数。不过，在收敛图中，通常让 $h$ 从左向右_递减_，这会使斜率变号。

```{code-cell}
clf
loglog(h, abs([err1 err2]), "o-")
set(gca, "xdir", "reverse")
order1 = 0.1 * err1(end) * (h / h(end)) .^ 1;
order2 = 0.1 * err2(end) * (h / h(end)) .^ 2;
hold on
loglog(h, order1, "--", h, order2, "--")
xlabel("h");  ylabel("error")
title("Convergence of finite differences")
legend("FD1", "FD2", "O(h)", "O(h^2)");
```
``````

(demo-fdconverge-round-matlab)=
``````{dropdown} @demo-fdconverge-round
:open:
令 $f(x)=e^{-1.3x}$。我们用一阶、二阶和四阶有限差分公式估计 $f'(0)=-1.3$。

```{code-cell}
f = @(x) exp(-1.3 * x);
exact = -1.3;

h = 10 .^ (-(1:12))';
FD = zeros(length(h), 3);
for i = 1:length(h)
    h_i = h(i);
    nodes = h_i * (-2:2);
    vals = f(nodes);
    FD(i, 1) = dot([0      0 -1   1    0] / h_i, vals);
    FD(i, 2) = dot([0    -1/2 0 1/2    0] / h_i, vals);
    FD(i, 3) = dot([1/12 -2/3 0 2/3 -1/12] / h_i, vals);
end
format long
table(h, FD(:, 1), FD(:, 2), FD(:, 3), variableNames=["h", "FD1", "FD2", "FD4"])
```

它们似乎都收敛到 $-1.3$。不过，收敛图揭示了误差中一些有趣的结构。

```{code-cell}
err = abs(FD - exact);
clf
loglog(h, err, "o-")
set(gca, "xdir", "reverse")
order1 = 0.1 * err(end, 1) * (h / h(end)) .^ (-1);
hold on
loglog(h, order1, "k--")
xlabel("h");  ylabel("error")
title("FD error with roundoff")
legend("FD1", "FD2", "FD4", "O(1/h)", "location", "northeast");
```

同样，图中 $h$ 从左向右递减。误差起初主要由截断误差决定；截断误差在四阶公式中下降得最快。但随着 $h$ 继续减小，舍入误差不断增大，最终与截断误差相当并占据主导地位。精度阶数越高，二者的交叉点就越向左（效率更高）、向下（精度更高）。
``````

### 5.6 @section-localapprox-integration
(demo-int-antideriv-matlab)=
``````{dropdown} @demo-int-antideriv
:open:
$e^x$ 的反导函数当然还是它本身。因此，用微积分基本定理计算 $\int_0^1 e^x\,dx$ 轻而易举。

```{code-cell}
format long
exact = exp(1) - 1
```

```{index} ! MATLAB; integral
```

MATLAB 提供了数值积分函数 `integral`，无需先求反导函数，就能估算积分值。如下所示，它的精度可以达到浮点数精度所允许的极限。

```{code-cell}
integral(@(x) exp(x), 0, 1)
```

数值方法也稳健得多。例如，$e^{\,\sin x}$ 没有实用的反导函数。但用数值方法计算它并不困难。

```{code-cell}
integral(@(x) exp(sin(x)), 0, 1)
```

观察这些函数的图像时，令人惊讶的是，其中一个积分是微积分中的基础内容，另一个在解析上却几乎无从下手。从数值计算的角度看，它们几乎是同一个问题。

```{code-cell}
:tags: hide-input
x = linspace(0, 1, 201)';
subplot(2,1,1), fill([x; 1; 0], [exp(x); 0;0 ], [1, 0.9, 0.9])
title('exp(x)')
ylabel('f(x)')
subplot(2, 1, 2), fill([x; 1; 0], [exp(sin(x)); 0; 0], [1, 0.9, 0.9])
title('exp(sin(x))')
xlabel('x'), ylabel(('f(x)'));
```
``````

(demo-int-trap-matlab)=
``````{dropdown} @demo-int-trap
:open:
我们将用梯形公式近似计算函数 $f(x)=e^{\sin 7x}$ 在区间 $[0,2]$ 上的积分。

```{code-cell}
f = @(x) exp(sin(7 * x));
a = 0;  b = 2;
```

由于没有精确值，我们使用 `integral` 函数求出一个高精度结果。

```{code-cell}
I = integral(f, a, b, abstol=1e-14, reltol=1e-14);
fprintf("Integral = %.15f", I)
```

下面给出 $n=40$ 时的梯形公式计算结果及其误差。

```{code-cell}
T = trapezoid(f, a, b, 40);
fprintf("Trapezoid error = %.2e", I - T)
```

为了检验精度阶，我们将 $n$ 增大若干个数量级，并观察误差如何减小。

```{code-cell}
n = 10 .^ (1:5)';
err = zeros(size(n));
for i = 1:length(n)
    T = trapezoid(f, a, b, n(i));
    err(i) = I - T;
end
table(n, err, variableNames=["n", "Trapezoid error"])
```

每当 $n$ 增大 10 倍，误差就大约缩小 100 倍，这与二阶收敛相符。另一种检验方法是观察双对数图：当 $n\to\infty$ 时，图像应趋近于斜率为 $-2$ 的直线。

```{code-cell}
clf
loglog(n, abs(err), "-o", displayname="trapezoid")
hold on
loglog(n, 0.1 * abs(err(end)) * (n / n(end)).^(-2), "k--", displayname="O(n^{-2})")
xlabel("n");  ylabel("error")
title("Convergence of trapezoidal integration")
legend();
```
``````

(demo-int-extrap-matlab)=
``````{dropdown} @demo-int-extrap
:open:
我们用外推法估算 $\displaystyle\int_0^2 x^2 e^{-2x}\, dx$。首先用 `quadgk` 得到一个精确值。

```{code-cell}
f = @(x) x.^2 .* exp(-2 * x);
a = 0;  b = 2;
format long
I = integral(f, a, b, abstol=1e-14, reltol=1e-14)
```

先用 $n=N$ 个节点计算梯形公式。

```{code-cell}
N = 20;       % the coarsest formula
n = N;  h = (b - a) / n;
t = h * (0:n)';
y = f(t);
```

现在可以应用权重，得到估计值 $T_f(N)$。

```{code-cell}
T = h * ( sum(y(2:n)) + y(1) / 2 + y(n+1) / 2 )
```

接着将节点数加倍至 $n=2N$。不过，我们只需在每隔一个内点处计算 $f$，并应用 {eq}`nc-doubling`。

```{code-cell}
n = 2*n;  h = h / 2;
t = h * (0:n)';
T(2) = T(1) / 2 + h * sum( f(t(2:2:n)) )
```

我们可以重复同样的代码，再次将 $n$ 加倍。

```{code-cell}
n = 2*n;  h = h / 2;
t = h * (0:n)';
T(3) = T(2) / 2 + h * sum( f(t(2:2:n)) )
```

现在进行第一层外推，得到辛普森公式的结果。对 $i=1$ 和 $i=2$，我们都用同样的方式组合 `T[i]` 和 `T[i+1]`。

```{code-cell}
S = (4 * T(2:3) - T(1:2)) / 3
```

有了两个辛普森公式的结果 $S_f(N)$ 和 $S_f(2N)$，我们还可以再做一层外推，得到六阶精度的结果。

```{code-cell}
R = (16*S(2) - S(1)) / 15
```

我们可以列出误差的三角表：

```{code-cell}
err2 = T(:) - I;
err4 = [NaN; S(:) - I];
err6 = [NaN; NaN; R - I];
format short e
table(err2, err4, err6, variablenames=["order 2", "order 4", "order 6"])
```

如果计算时间主要取决于对 $f$ 的求值次数，那么几乎不增加计算成本，我们就得到了一个结果，其准确数字的位数约为最佳梯形公式结果的两倍。
``````

### 5.7 @section-localapprox-adaptive

(demo-adapt-motive-matlab)=
``````{dropdown} @demo-adapt-motive
:open:
这个函数随 $x$ 增大而变得越来越振荡。

```{code-cell}
f = @(x) (x + 1).^2 .* cos((2 * x + 1) ./ (x - 4.3));
clf
fplot(f, [0, 4], 2000)
xlabel('x'), ylabel(('f(x)'));
```

因此，梯形公式在区间左半部分的精度高于右半部分。

```{code-cell}
left_val = integral(f, 0, 2, abstol=1e-14, reltol=1e-14);
right_val = integral(f, 2, 4, abstol=1e-14, reltol=1e-14);

n = round(50 * 2 .^ (0:3)');
err = zeros(length(n), 2);
for i = 1:length(n)
    T = trapezoid(f, 0, 2, n(i));
    err(i, 1) = T - left_val;
    T = trapezoid(f, 2, 4, n(i));
    err(i, 2) = T - right_val;
end
table(n, err(:, 1), err(:, 2), variableNames=["n", "left error", "right error"])
```

图像和数值结果都表明，区间右半部分应比左半部分使用更多节点。
``````

(demo-adapt-usage-matlab)=
``````{dropdown} @demo-adapt-usage
:open:
我们将对 @demo-adapt-motive 中的函数进行积分。

```{code-cell}
f = @(x) (x + 1).^2 .* cos((2 * x + 1) ./ (x - 4.3));
```

我们计算积分，并在曲线下方标出选取的节点。

```{code-cell}
[Q, t] = intadapt(f, 0, 4, 0.001);
clf, fplot(f, [0, 4], 2000)
hold on
stem(t, f(t), '.-')
title('Adaptive node selection')
xlabel('x'), ylabel('f(x)')
fprintf("number of nodes = %d", length(t))
```

结果发现，实际误差略大于我们要求的误差。这只是一个估计，并非保证。

```{code-cell}
I = integral(f, 0, 4, abstol=1e-14, reltol=1e-14);    % 'exact' value
fprintf("error = %.2e", abs(Q - I))
```

我们来看看，被积函数的求值次数和误差如何随所要求的容差而变化。

```{code-cell}
tol = 1 ./ 10.^(4:14)';
err = zeros(size(tol));
n = zeros(size(tol));
for k = 1:length(tol)
    [A, t] = intadapt(f, 0, 4, tol(k));
    err(k) =  I - A;
    n(k) = length(t);
end
table(tol, err, n, variableNames=["tolerance", "error", "number of nodes"])
```

可以看到，尽管实际误差并未小于误差估计值，但两列数据是同步减小的。此时，$h$ 的定义不太明确，因此我们不再考察误差随 $h$ 的收敛，而改为考察误差随实际选取的节点数的变化；这样得到的收敛阶接近底层辛普森格式的四阶精度。

```{code-cell}
clf
loglog(n, abs(err), "-o", displayname="results")
xlabel("number of nodes"), ylabel("error")
title("Convergence of adaptive integration")
order4 = 0.1 * abs(err(end)) * (n / n(end)).^(-4);
hold on
loglog(n, order4, "k--", displayname="O(n^{-4})")
legend();
```
``````