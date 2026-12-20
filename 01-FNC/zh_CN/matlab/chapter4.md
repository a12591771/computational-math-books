---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
    headings: false
---
# 第 4 章

## 函数

(function-newton-matlab)=
``````{dropdown} 牛顿法
:open:
```{literalinclude} FNC-matlab/newton.m
:language: matlab
:linenos: true
```
``````

(function-secant-matlab)=
``````{dropdown} 割线法
:open:
```{literalinclude} FNC-matlab/secant.m
:language: matlab
:linenos: true
```
``````

(function-newtonsys-matlab)=
``````{dropdown} 求解方程组的牛顿法
:open:
```{literalinclude} FNC-matlab/newtonsys.m
:language: matlab
:linenos: true
```
``````

(function-fdjac-matlab)=
``````{dropdown} 雅可比矩阵的有限差分
:open:
```{literalinclude} FNC-matlab/fdjac.m
:language: matlab
:linenos: true
```
``````

(function-levenberg-matlab)=
``````{dropdown} Levenberg 法
:open:
```{literalinclude} FNC-matlab/levenberg.m
:language: matlab
:linenos: true
```
``````

## 例子

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+1;
```

### 4.1 @section-nonlineqn-rootproblem

(demo-rootproblem-bessel-matlab)=
``````{dropdown} @demo-rootproblem-bessel
:open:

```{code-cell}
J3 = @(x) besselj(3,x);
fplot(J3, [0, 20])
grid on
xlabel('x'), ylabel('J_3(x)')  
title('Bessel function') 
```
从图中可以看出，根大约位于 6、10、13、16 和 19 附近。我们使用 `NLsolve` 软件包中的 `nlsolve` 来精确求出这些根。这个函数使用向量变量，因此代码也必须相应地编写。
```{tip}
:class: dropdown
输入 `\omega` 后按 <kbd>Tab</kbd>，即可得到字符 `ω`。
下面的参数 `ftol=1e-14` 称为**关键字参数**。这里它设定了 $|f(x)|$ 最大值的目标。
```

```{code-cell}
omega = [];
for guess = [6, 10, 13, 16, 19]
    omega = [omega; fzero(J3, guess)];
end
omega
```

```{code-cell}
table(omega, J3(omega), 'VariableNames', {'root estimate', 'function value'})
```

```{code-cell}
hold on
scatter(omega, J3(omega))
title('Bessel roots')    
```

如果我们要找的是满足 $J_3(x)=0.2$ 的点，那么必须求函数 $J_3(x)-0.2$ 的根。

```{code-cell}
omega = [];
for guess = [3, 6, 10, 13]
    f = @(x) J3(x) - 0.2;
    omega = [omega; fzero(f, guess)];
end
scatter(omega, J3(omega), '<')
```
``````

(demo-roots-cond-matlab)=
``````{dropdown} @demo-roots-cond
:open:
先考虑函数

```{code-cell}
f  = @(x) (x - 1) .* (x - 2);
```

在根 $r=1$ 处，$f'(r)=-1$。如果 $f$ 在每一点的函数值都受到少量噪声扰动，我们可以想象去求图中粗带状曲线所表示函数的根，从而得到一段可能的根的范围。


```{code-cell}
clf
interval = [0.8, 1.2];
fplot(f, interval)
grid on, hold on
fplot(@(x) f(x) + 0.02, interval, 'k')
fplot(@(x) f(x) - 0.02, interval, 'k')
axis equal,  yticks([0])
ylim([-0.1, 0.1])
xlabel('x'), ylabel('f(x)')
title('Well-conditioned root')
```

扰动后根的所有可能取值都落在带状区域与 $x$ 轴相交的区间内。该区间的宽度大约等于带状区域的竖直厚度。

相比之下，考虑函数

```{code-cell}
f = @(x) (x - 1) .* (x - 1.01);
```

现在，$f'(1)=-0.01$，因此 $f$ 的图像在 $x=1$ 附近会平缓得多。看看这对我们画出的粗带状图像有什么影响：

```{code-cell}
axis(axis), cla
fplot(f, interval)
fplot(@(x) f(x) + 0.02, interval, 'k')
fplot(@(x) f(x) - 0.02, interval, 'k')
ylim([-0.1, 0.1]), yticks([0])
title('Poorly conditioned root') 
```

图中的竖直位移与之前完全相同。但根可能发生的_水平_位移范围要宽得多。事实上，如果我们把整个函数向上扰动图示的幅度，根就会消失！
``````

### 4.2 @section-nonlineqn-fixed-point
(demo-fp-spiral-matlab)=
``````{dropdown} @demo-fp-spiral
:open:
让我们把二次多项式 $f(x)$ 的求根问题转化为不动点问题。

```{code-cell}
f = @(x) x.^2 - 4*x + 3.5;
r = roots([1, -4, 3.5])
```

我们定义 $g(x)=x-p(x)$。 

```{code-cell}
g = @(x) x - f(x);
```

$y=g(x)$ 的图像与直线 $y=x$ 的交点是不动点，也就是 $f$ 的根。（在所选的绘图范围内只显示了一个交点。）

```{code-cell}
clf
fplot(g, [2, 3])
hold on,  plot([2, 3], [2, 3], 'k')
title('Finding a fixed point'),  axis equal  
xlabel('x'),  ylabel('y')  
```

如果计算 $g(2.1)$，得到的值约为 2.6，所以这不是一个不动点。

```{code-cell}
x = 2.1;
y = g(x)
```

不过，与 $x$ 相比，$y=g(x)$ 离约为 2.7 的不动点近得多。那么，我们就把 $y$ 作为新的 $x$ 值。这样改变 $x$ 坐标，相当于沿水平方向移动到直线 $y=x$ 的图像上。

```{code-cell}
plot([x, y], [y, y], '-')
x = y;
```

现在可以计算新的 $y$ 值了。这里我们保持 $x$ 不变，因此沿竖直方向移动到 $g$ 的图像上。

```{code-cell}
y = g(x)
plot([x, x],[x, y], '-')
```

可以看到，我们能随心所欲地重复这些步骤。让我们重复几次，看看结果。

```{code-cell}
for k = 1:5
    plot([x, y], [y, y], '-')
    x = y;       % y --> new x
    y = g(x);    % g(x) --> new y
    plot([x, x], [x, y], '-')  
end
```

迭代过程漂亮地螺旋收敛到我们要找的不动点。最后一次估计已经有近 4 位有效数字。

```{code-cell} 
abs(y - r(1)) / r(1)
```

现在，我们用同样的方法来求另一个不动点 $\approx 1.29$。取 1.3 作为初始近似值。

```{code-cell}
cla
fplot(g, [1, 2])
hold on, plot([1, 2], [1, 2], 'k')
ylim([1, 2])
x = 1.3;  y = g(x);
for k = 1:5
    plot([x, y], [y, y], '-'),  
    x = y;       % y --> new x
    y = g(x);    % g(x) --> new y
    plot([x, x], [x, y], '-') 
end
title('No convergence') 
```

这一次，迭代却把我们推得_远离_正确答案。
``````

(demo-fp-converge-matlab)=
``````{dropdown} @demo-fp-converge
:open:
我们重新考察 @demo-fp-spiral，并更仔细地研究观察到的收敛现象。回想一下，上文计算得到，在收敛的不动点处，$g'(p)\approx-0.42$。

```{code-cell}
f = @(x) x.^2 - 4*x + 3.5;
r = roots([1, -4, 3.5]);
```

下面给出不动点迭代。这次我们记录整个近似序列。

:::{index} Julia; push!
:::

```{code-cell}
g = @(x) x - f(x);
x = 2.1; 
for k = 1:12
    x(k+1) = g(x(k));
end
```

构造并绘制误差序列很有启发性。

```{code-cell}
err = abs(x - r(1));
clf
semilogy(err, 'o-'), axis tight
xlabel('iteration'),  ylabel('error')
title('Convergence of fixed-point iteration')
```

可以清楚地看出，收敛很快就呈现出线性收敛的趋势。我们可以用直线的最小二乘拟合来估计收敛速率。请注意，计算时应排除较小的 $k$ 值，因为它们并不体现线性趋势。

```{code-cell}
y = log(err(5:12));
p = polyfit(5:12, y, 1);
```

对斜率取指数，就能得到收敛常数 $\sigma$。

```{code-cell}
sigma = exp(p(1))
```

因此，每次迭代后误差都应缩小为原来的 $\sigma$ 倍。我们可以根据观测数据轻松检验这一点。

```{code-cell}
err(9:12) ./ err(8:11)
```

两种求取 $\sigma$ 的方法给出的结果吻合得很好。
``````
### 4.3 @section-nonlineqn-newton
(demo-newton-line-matlab)=
``````{dropdown} @demo-newton-line
:open:

假设我们要寻找函数的一个根

```{code-cell}
f = @(x) x .* exp(x) - 2;
clf, fplot(f, [0, 1.5])
xlabel('x'), ylabel('y')    
set(gca, 'ygrid', 'on')  
title('Objective function')    

```

从图像可以清楚地看出，$x=1$ 附近有一个根。因此，我们把它作为初始猜测，记为 $x_1$。

```{code-cell}
x1 = 1;
y1 = f(x1)
hold on, scatter(x1, y1, 'k')
```

接下来，我们可以利用导数，求出点 $\bigl(x_1,f(x_1)\bigr)$ 处的切线。

```{code-cell}
df_dx = @(x) exp(x) .* (x + 1);
slope1 = df_dx(x1);
tangent1 = @(x) y1 + slope1 * (x - x1);
axis(axis)
fplot(tangent1, [0, 1.5], 'k--')
title('Function and tangent line')    

```

我们不直接求 $f$ 的根，而是改为求切线近似的根；这很容易。将这个根记为 $x_2$，作为根的下一个近似值。

```{code-cell}
x2 = x1 - y1 / slope1
scatter(x2, 0, 'r')
title('Root of the tangent')    
```

```{code-cell}
y2 = f(x2)
```

残差（即 $f$ 的函数值）比之前小了，但还没有变成零。因此，我们根据曲线上最新的点构造一条新的切线，重复这一过程。

```{code-cell}
cla,  axis auto
fplot(f, [0.83, 0.88])
scatter(x2, y2, 'k')
slope2 = df_dx(x2);
tangent2 = @(x) y2 + slope2 * (x - x2);
axis(axis)
fplot(tangent2, [0.8, 0.9], 'k--')
x3 = x2 - y2 / slope2;
scatter(x3, 0, 'r')
title('Next iteration')    
```

```{code-cell}
y3 = f(x3)
```

从残差来看，我们似乎每次都离真正的根更近一些。
``````

(demo-newton-converge-matlab)=
``````{dropdown} @demo-newton-converge
:open:
我们再来看如何求 $x e^x=2$ 在 $x=1$ 附近的解。要应用牛顿法，我们需要计算残差函数 $f$ 及其导数的值。

```{code-cell}
f = @(x) x.*exp(x) - 2;
df_dx = @(x) exp(x).*(x+1);
```

我们不知道精确的根，因此使用 `nlsolve` 求出一个近似值。

```{code-cell}
format long,  r = fzero(f,1)
```

我们取 $x_1=1$ 作为初始猜测，并用循环执行迭代，把迭代值序列存入一个向量。

```{code-cell}
x = 1;
for k = 1:6
    x(k+1) = x(k) - f(x(k)) / df_dx(x(k));
end
x
```

下面是误差序列。

```{code-cell}
format short e
err = x' - r
```

科学记数法中的指数显然呈现出平方序列的特征。我们可以根据 {eq}`quadratictest` 检查比值的变化。

```{code-cell}
format short
logerr = log(abs(err))
```

上面的结果清楚地显示迭代收敛到 2，这充分表明它是二次收敛的。
``````

(demo-newton-usage-matlab)=
``````{dropdown} @demo-newton-usage
:open:
```{index} ! Julia; enumerate
```

假设我们想求函数 $h(x)=e^x-x$ 的反函数。这意味着给定 $y$ 时，要解方程 $y=e^x-x$ 求出 $x$；这个方程没有初等形式的解。不过，如果数值上给定了 $y$，我们只需对 $f(x)=e^x-x-y$ 求根即可。
```{tip}
:class: dropdown
创建函数时，它可以引用当时作用域内的任何变量。这些变量的值会固定在函数定义中，这种函数称为_闭包_。即使后来被闭包捕获的变量改变了取值，函数仍会使用创建时的值。
```

```{code-cell}
h = @(x) exp(x) - x;
dh_dx = @(x) exp(x) - 1;
y_ = linspace(h(0), h(2), 200);
x_ = zeros(size(y_));
for i = 1:length(y_)
    f = @(x) h(x) - y_(i);
    df_dx = @(x) dh_dx(x);
    x = newton(f, df_dx, 1);  x_(i) = x(end);
end
```

```{code-cell}
:tags: [hide-input]
clf, fplot(h, [0, 2])
hold on, axis equal
plot(y_, x_)
plot([0, max(y_)], [0, max(y_)], 'k--')
xlabel('x'), ylabel('y')
legend('h(x)', 'inverse', 'y=x');
```
``````

### 4.4 @section-nonlineqn-secant

(demo-secant-line-matlab)=
``````{dropdown} @demo-secant-line
:open:


我们回到求方程 $x e^x=2$ 的根这个问题。

```{code-cell}
f = @(x) x .* exp(x) - 2;
clf, fplot(f, [0.25, 1.25])
set(gca, 'ygrid', 'on')  
xlabel('x'), ylabel('y')    
title('Objective function')    
```

从图上可以清楚看出，$x=1$ 附近有一个根。更准确地说，区间 $[0.5,1]$ 内有一个根。因此，我们取这个区间的两个端点作为_两个_初始近似值。

```{code-cell}
x1 = 1;    y1 = f(x1);
x2 = 0.5;  y2 = f(x2);
hold on, scatter([x1, x2], [y1, y2])
title('Two initial values')    
```

我们不必通过求导数来构造切线，而可以连接两点 $\bigl(x_1,f(x_1)\bigr)$ 和 $\bigl(x_2,f(x_2)\bigr)$，构造一个线性模型函数。这条直线称为_割线_。

```{code-cell}
slope2 = (y2 - y1) / (x2 - x1);
secant2 = @(x) y2 + slope2 * (x - x2);
```

和前面一样，迭代中的下一个根近似值就是这个线性模型的根。

```{code-cell}
fplot(secant2,[0.25, 1.25],'k--')
x3 = x2 - y2 / slope2;
y3 = f(x3)
scatter(x3, 0)
title('Next value') 
```

构造下一个线性模型时，我们使用最近两个点所确定的直线。下一个迭代值就是这条割线的根，如此继续。

```{code-cell}
slope2 = (y3 - y2) / (x3 - x2);
x4 = x3 - y3 / slope2;
y4 = f(x4)
```
``````

(demo-secant-converge-matlab)=
``````{dropdown} @demo-secant-converge
:open:
我们检查 @demo-secant-line 中割线法的收敛性。 

```{code-cell}
f = @(x) x .* exp(x) - 2;
x = secant(f, 1, 0.5);
```

我们不知道精确根，因此用 `fzero` 求一个足够准确的近似值。

```{code-cell}
r = fzero(f, 1);
```

下面是误差序列。

```{code-cell}
format short e
err = r - x(1:end-1)'
```

光看这些数字，很难看出收敛率。我们可以用 {eq}`superlinear-rate` 来试着显现超线性收敛率。

```{code-cell}
logerr = log(abs(err));
ratios = logerr(2:end) ./ logerr(1:end-1)
```

正如预期，数值最终稳定在约 1.618。
``````

(demo-secant-iqi-matlab)=
``````{dropdown} @demo-secant-iqi
:open:
这里，我们要寻找 $x+\cos(10x)$ 的一个根，它的位置接近 1。

```{code-cell}
f = @(x) x + cos(10 * x);
interval = [0.5, 1.5];
clf, fplot(f, interval)
set(gca, 'ygrid', 'on'), axis(axis)   
title('Objective function')    
xlabel('x'), ylabel('y')    
r = fzero(f, 1)
```

我们选取三个值来启动迭代。

```{code-cell}
x = [0.8, 1.2, 1]';
y = f(x);
hold on, scatter(x, y)
title('Three initial points')    
```

如果采用正向插值，我们会求出以 $x$ 为自变量、$y$ 为因变量的多项式插值函数。但这条抛物线没有实根。

```{code-cell}
c = polyfit(x, y, 2);    % coefficients of interpolant
q = @(x) polyval(c, x);
fplot(q, interval, '--')
title('Parabola model')     
```

要进行反向插值，我们在插值中交换 $x$ 和 $y$ 的角色。

```{tip}
:class: dropdown
在 `fplot` 调用中给出两个函数，就会得到以 $y$ 为参数的参数曲线 $(q(y),y)$。
```

```{code-cell}
cla, fplot(f, interval)
scatter(x, y)     
c = polyfit(y, x, 2);    % coefficients of interpolating polynomial
q = @(y) polyval(c, y);
fplot(q, @(y) y, ylim,'--')    % plot x=q(y), y=y
title('Sideways parabola')    
```

我们要找出使 $y$ 等于零的 $x$ 值。这意味着要计算 $q$ 在零点处的值。

```{code-cell}
x = [x; q(0)];
y = [y; f(x(end))]
```

我们再重复这个过程几次。

```{code-cell}
for k = 4:8
    c = polyfit(y(k-2:k), x(k-2:k), 2);
    x(k+1) = polyval(c, 0);
    y(k+1) = f(x(k+1));
end
disp('final residual:')
y(end)
```

下面是误差序列。

```{code-cell}
format short e
err = x - r
```

收敛很可能是超线性的：

```{code-cell}
logerr = log(abs(err));
ratios = logerr(2:end) ./ logerr(1:end-1)
```

``````
### 4.5 @section-nonlineqn-newtonsys
(demo-newtonsys-converge-matlab)=
``````{dropdown} @demo-newtonsys-converge
:open:
非线性方程组由其残差和雅可比矩阵定义。
```{tip}
:class: dropdown
此函数需要定义在脚本文件中，或者定义在一个单独的 `.m` 文件中。
```

```{literalinclude} f45_nlsystem.m
:language: matlab
```

由于这里的系统函数定义在外部文件中，我们需要用 `@` 将它作为函数参数传入。

```{code-cell}
nlsystem = @f45_nlsystem;
x1 = [0; 0; 0];    % column vector!
x = newtonsys(nlsystem, x1);
num_iter = size(x, 2)
```

我们来计算最后一个结果的残差，以检查其精度。

```{code-cell}
r = x(:, end)
back_err = norm(nlsystem(r))
```

我们取解的第一个分量的误差序列，并对其取对数，以便观察指数。

```{code-cell}
log10( abs(x(1, 1:end-1) - r(1)) )'
```

这个序列看起来几乎在每次迭代时都翻倍，这是二次收敛的良好迹象。
``````

### 4.6 @section-nonlineqn-quasinewton

(demo-quasi-levenberg-matlab)=
``````{dropdown} @demo-quasi-levenberg
:open:

要解非线性方程组，我们只需编写定义该方程组的函数，无须编写其雅可比矩阵。
```{tip}
:class: dropdown
一条经验法则是：如果把一个函数作为另一个函数的输入参数，那么需要且只需要使用一次 `@`：要么用于定义匿名函数，要么用于引用在其他位置定义的函数。
```{literalinclude} f45_nlsystem.m
:language: matlab
```
除此之外，用法与 `newtonsys` 函数相同。
```{code-cell}
f = @f46_nlsystem;
x1 = [0; 0; 0];   
x = levenberg(f, x1);
```
检查根的精度总是明智之举，可以通过测量残差（后向误差）来进行。
```{code-cell}
r = x(:, end)
backward_err = norm(f(r))
```
观察第一个分量的收敛情况，我们发现其收敛阶介于线性与二次之间，与割线法类似。
```{code-cell}
log10( abs(x(1, 1:end-1) - r(1)) )'
```
``````

### 4.7 @section-nonlineqn-nlsq

(demo-nlsq-converge-matlab)=
``````{dropdown} @demo-nlsq-converge
:open:
我们将观察 {numref}`函数 {number} <function-levenberg>` 在最小二乘残差取不同值时的收敛情况。先考虑一个从 $\real^2$ 映射到 $\real^3$ 的函数，以及一个靠近最优点的点。

```{code-cell}
g = @(x) [sin(x(1) + x(2)); cos(x(1) - x(2)); exp(x(1) - x(2))];
p = [1; 1];
```
```{index} ! Julia; @sprintf
```

```{code-cell}
:tags: [remove-cell]
warning off
```

函数 $\mathbf{g}(\mathbf{x}) - \mathbf{g}(\mathbf{p})$ 在 $\mathbf{p}$ 处显然有零残差。我们将对该函数作不同的扰动，以构造非零残差。

```{tip}
:class: dropdown
`@sprintf` 是一种将数值格式化为字符串的方法，其格式参照 C 函数 `printf`。
```

```{code-cell}
clf
labels = [];
for R = [1e-3, 1e-2, 1e-1]
    % Define the perturbed function.
    f = @(x) g(x) - g(p) + R * [-1; 1; -1] / sqrt(3);
    x = levenberg(f, [0; 0]);
    r = x(:, end);
    err = abs(x(1, 1:end-1) - r(1));
    normres = norm(f(r));
    semilogy(err), hold on
    labels = [labels; sprintf("|| f || =% .2g", normres)];
end
xlabel("iteration"), ylabel("error")
legend(labels);
```

在扰动最小的情形下，最小化后的残差小于 $10^{-3}$，收敛看起来很可能是二次的。扰动增大一级后，收敛起初表现相似，却突然长时间停滞。在扰动最大的情形下，二次收敛阶段几乎消失，整体走势看起来是线性的。
``````

(demo-nlsq-MM-matlab)=
``````{dropdown} @demo-nlsq-MM
:open:
```{code-cell}
m = 25; V = 2; Km = 0.5;
s = linspace(0.05, 6, m)';
w = V * s ./ (Km + s);                      % exactly on the curve
w = w + 0.15 * cos(2 * exp(s / 16) .* s);   % noise added
clf, fplot(@(s) V * s ./ (Km + s), [0, 6], '--')
hold on, scatter(s, w)
xlabel('concentration'), ylabel('reaction rate')    
labels = ["ideal", "noisy data"];    
legend(labels, 'location', 'east');
```

我们的想法是假装不知道这些数据是如何产生的，然后用非线性最小二乘法求出理论模型函数 $v(s)$ 中的参数。在 {eq}`nlsq-misfit` 中，变量 $s$ 扮演 $t$ 的角色，$v$ 扮演 $g$ 的角色。雅可比矩阵中的导数是对参数向量 $\mathbf{x}$ 求的。

```{literalinclude} f47_misfit.m
:language: matlab
```

上面的失配函数既要知道正在优化的参数 `x`，也要知道保持固定的数据 `s` 和 `w`。我们用闭包传递数据值。

```{code-cell}
f = @(x) f47_misfit(x, s, w);
```

现在，我们有了一个函数：它接受一个二维向量作为输入，并返回一个 25 维向量作为输出。可以把这个函数传给 `levenberg`，以求出最佳拟合参数。

```{code-cell}
x1 = [1; 0.75];
x = newtonsys(f, x1);
V = x(1, end),  Km = x(2, end)     % final values
model = @(s) V * s ./ (Km + s);    % best-fit model
```

最终得到的数值与生成无噪声数据时使用的 $V=2$、$K_m=0.5$ 相当接近。从图形上看，该模型与原始数据也很接近：

```{code-cell}
final_misfit_norm = norm(model(s) - w) 
hold on, fplot(model, [0, 6])
title('Michaelis-Menten fitting')    
labels = [labels, "nonlinear fit"];    
legend(labels, 'location', 'east');
```

对于这个特定模型，我们还可以把拟合过程线性化。将模型改写为

```{math}
:enumerated: false
\frac{1}{w} = \frac{\alpha}{s} + \beta = \alpha \cdot s^{-1} + \beta
```

其中新的拟合参数为 $\alpha=K_m/V$ 和 $\beta=1/V$。这对应的失配函数各分量为

$$f_i([\alpha,\beta]) = \left(\alpha \cdot \frac{1}{s_i} + \beta\right) - \frac{1}{w_i}$$

其中 $i=1,\ldots,m$。虽然这个失配函数关于 $s$ 和 $w$ 是非线性的，但关于未知参数 $\alpha$ 和 $\beta$ 是线性的。因此，我们可以将其表述为线性最小二乘问题并求解。

```{code-cell}
u = 1 ./ w;
A = [s.^(-1), s.^0];  
z = A \ u;
alpha = z(1);  beta = z(2);
```

这两种拟合之所以不同，是因为它们优化的量并不相同。

```{code-cell}
linmodel = @(s) 1 ./ (beta + alpha ./ s);
final_misfit_linearized = norm(linmodel(s) - w)
fplot(linmodel, [0, 6])
labels = [labels, "linearized fit"];    
legend(labels, 'location', 'east');
```

在这个例子中，真正的非线性拟合显然更好。它针对原始测量量的残差进行优化，而不是针对我们为了算法方便而选取的某个变换量的残差进行优化。
``````