---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 9 章

## 函数

(function-polyinterp-matlab)=
``````{dropdown} 重心多项式插值
:open:
```{literalinclude} FNC-matlab/polyinterp.m
:language: matlab
:linenos: true
```
``````

(function-triginterp-matlab)=
``````{dropdown} 三角插值
:open:
```{literalinclude} FNC-matlab/triginterp.m
:language: matlab
:linenos: true
```
``````

(function-ccint-matlab)=
``````{dropdown} Clenshaw–Curtis 积分
:open:
```{literalinclude} FNC-matlab/ccint.m
:language: matlab
:linenos: true
```
``````

(function-glint-matlab)=
``````{dropdown} Gauss–Legendre 积分
:open:
```{literalinclude} FNC-matlab/glint.m
:language: matlab
:linenos: true
```
``````

(function-intinf-matlab)=
``````{dropdown} 在 $(-\infty,\infty)$ 上积分
:open:
```{literalinclude} FNC-matlab/intinf.m
:language: matlab
:linenos: true
```
``````

(function-intsing-matlab)=
``````{dropdown} 端点有奇性的积分
:open:
```{literalinclude} FNC-matlab/intsing.m
:language: matlab
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+10;
```

### 9.1 @section-globalapprox-polynomial

(demo-polynomial-lagrange-matlab)=
``````{dropdown} @demo-polynomial-lagrange
:open:
下面给出一个节点向量。

```{code-cell}
t = [ 1, 1.5, 2, 2.25, 2.75, 3 ];
n = 5;  k = 2;
not_k = [0:k-1 k+1:n];   % all except the kth node
```

我们来根据定义构造 $k=2$ 时的 Lagrange 基多项式。首先定义多项式 $q$，使它在除 $i=k$ 以外的所有节点处都为零。然后将 $q$ 除以 $q(t_k)$ 进行归一化，得到 $\ell_2$。
```{tip}
:class: dropdown
每次用索引访问节点向量 `t` 时，都要加 1，因为数学中的索引从零开始。
```

```{code-cell}
q = @(x) prod(x - t(not_k + 1));
ell_k = @(x) q(x) ./ q(t(k + 1));

```

作图可以验证所得结果满足基函数的性质。

```{code-cell}
clf
fplot(ell_k, [1, 3])
hold on, grid on
plot(t(not_k + 1), 0 * t(not_k + 1), 'o')
plot(t(k + 1), 1, 'o')
xlabel('x'),  ylabel('\ell_2(x)')    
title('Lagrange cardinal function')   
```

注意，与帽函数不同，$\ell_k$ 并非处处都介于零和一之间。
``````

(demo-polynomial-error-matlab)=
``````{dropdown} @demo-polynomial-error
:open:

```{code-cell}
t =  [ 1, 1.6, 1.9, 2.7, 3 ];
n = length(t) - 1;
Phi = @(x) prod(x - t);
clf,  fplot(@(x) abs(Phi(x)) / 5, [1, 3], displayname="error upper bound")

p = polyfit(t, log(t), n);
hold on, fplot(@(x) abs(log(x) - polyval(p, x)), [1, 3], displayname="|f(x) - p(x)|")
scatter(t, 0*t, 'k', displayname="nodes")
xlabel('x'),  ylabel('error')   
title('Interpolation error and bound') 
legend(location="northeast")  
```

根据插值的定义，误差在节点处为零。误差本身和误差界都在每对相邻节点之间各有一个局部最大值。
``````

### 9.2 @section-globalapprox-barycentric

(demo-barycentric-example-matlab)=
``````{dropdown} @demo-barycentric-example
:open:
```{code-cell}
f = @(x) sin( exp(2 * x) );
clf,  fplot(f, [0, 1], displayname="function")
xlabel('x'),  ylabel('f(x)')   
legend(location="southwest");
```

我们从 4 个等距节点（$n=3$）开始。

```{code-cell}
t = linspace(0, 1, 4)'; 
y = f(t);
p = polyinterp(t, y);
hold on,  fplot(p, [0, 1], displayname="interpolant on 4 nodes")
scatter(t, y, 'k', displayname="nodes")
```

这些曲线总是在插值节点处相交。当 $n=6$ 时，插值函数明显更好。

```{code-cell}
cla,  fplot(f, [0, 1], displayname="function")
t = linspace(0, 1, 7)'; 
y = f(t);
p = polyinterp(t, y);
hold on,  fplot(p, [0, 1], displayname="interpolant on 7 nodes")
scatter(t, y, 'k', displayname="nodes")
```
``````

### 9.3 @section-globalapprox-stability

(demo-stability-equispaced-matlab)=
``````{dropdown} @demo-stability-equispaced
:open:
我们在区间 $[0,1]$ 上选取一个函数。使用 7 个等距节点时，插值效果看起来不错。

```{code-cell} 
f = @(x) sin(exp(2*x));
clf,  fplot(f, [0, 1], displayname="function")
t = linspace(0, 1, 7);
y = f(t);
hold on,  scatter(t, y, displayname="nodes")
p = polyinterp(t, y)
fplot(p, [0, 1], displayname="interpolant")
xlabel('x'),  ylabel('f(x)') 
title('Test function')    
```

我们要跟踪误差随 $n$ 增大的变化。我们将在大量点上对连续插值函数取样，并计算最大范数，以此估计它的误差。

```{code-cell} 
:tags: hide-input
n = (5:5:60)';   
err = zeros(size(n));
x = linspace(0, 1, 1001)';         % for measuring error
for k = 1:length(n) 
  t = linspace(0, 1, n(k) + 1)';     % equally spaced nodes
  y = f(t);                      % interpolation data
  p = polyinterp(t, y);
  err(k) = norm(f(x) - p(x), Inf);
end
clf,  semilogy(n, err, 'o-')
xlabel('n'),  ylabel('max error')   
title('Equispaced polynomial interpolation error')   
```

误差起初如预期般减小，但随后开始增大。这两个阶段的变化速率都关于 $n$ 呈指数级，即为 $O(K^n$，其中 $K$ 是常数；在半对数图上，这些变化看起来是线性的。
``````

(demo-stability-errfun-matlab)=
``````{dropdown} @demo-stability-errfun
:open:
我们绘制不同 $n$ 值下、等距节点对应的区间 $[-1,1]$ 上的 $|\Phi(x)|$。 

```{code-cell} 
:tags: hide-input
clf
x = linspace(-1, 1, 1601)';
Phi = zeros(size(x));
for n = 10:10:50
    t = linspace(-1, 1, n+1)';
    for k = 1:length(x)
        Phi(k) = prod(x(k) - t);
    end
    semilogy(x, abs(Phi)),  hold on
end
title('Error indicator on equispaced nodes')    
xlabel('x'),  ylabel('|\Phi(x)|')   
```

每当 $\Phi$ 在某个插值节点处过零时，对数尺度下的函数值就应趋于 $-\infty$，这解释了曲线上为何有许多尖点。
``````

(demo-stability-runge-matlab)=
``````{dropdown} @demo-stability-runge
:open:
这个函数在整个实数轴上有无穷阶连续导数，在 $[-1,1]$ 上看起来很容易逼近。

```{code-cell} 
f = @(x) 1 ./ (x.^2 + 16);
clf,  fplot(f, [-1, 1])
xlabel('x'),  ylabel('f(x)')    
title('Test function')    
```

我们先对几个较小的 $n$ 值进行等距节点多项式插值。

```{code-cell} 
:tags: hide-input
x = linspace(-1, 1, 1601)';
n = (4:4:12)';
for k = 1:length(n)
    t = linspace(-1, 1, n(k) + 1)';        % equally spaced nodes
    p = polyinterp(t, f(t));
    semilogy(x, abs(f(x) - p(x)));  hold on
end
title('Error for degrees 4, 8, 12')   
xlabel('x'), ylabel('|f(x) - p(x)|')   
```

目前看来，收敛效果相当不错，不过并非一致收敛。不过，请注意当我们继续提高次数时会发生什么。

```{code-cell} 
:tags: hide-input
n = 12 + 15 * (1:3);
clf
for k = 1:length(n)
    t = linspace(-1, 1, n(k) + 1)';        % equally spaced nodes
    p = polyinterp(t, f(t));
    semilogy(x, abs(f(x) - p(x)));  hold on
end
title('Error for degrees 27, 42, 57')   
xlabel('x'), ylabel('|f(x) - p(x)|')   
```

中点处的收敛已经无法优于相对于函数值的机器精度。为了维持中心与两端之间不断扩大的差距，误差曲线在两端便会以指数速度向上攀升，从而破坏收敛性。
``````

(demo-stability-errcheb-matlab)=
``````{dropdown} @demo-stability-errcheb
:open:
现在我们考察切比雪夫节点集对应的误差指示函数 $\Phi$。

```{code-cell} 
:tags: hide-input
clf
x = linspace(-1, 1, 1601)';
Phi = zeros(size(x));
for n = 10:10:50
    theta = linspace(0, pi, n+1)';
    t = -cos(theta);                    
    for k = 1:length(x)
        Phi(k) = prod(x(k) - t);
    end
    semilogy(x, abs(Phi));  hold on
end
axis tight, title('Effect of Chebyshev nodes')    
xlabel('x'), ylabel('|\Phi(x)|')   
ylim([1e-18, 1e-2])   
```

与等距节点的情形相反，$|\Phi|$ 随 $n$ 增大而指数下降，并且在区间上几乎处处如此。
``````

(demo-stability-rungefix-matlab)=
``````{dropdown} @demo-stability-rungefix
:open:
这里再次给出 @demo-stability-runge 中的函数；使用等距节点时，正是这个函数引发了龙格现象。

```{code-cell} 
f = @(x) 1 ./ (x.^2 + 16);
```

```{code-cell} 
:tags: hide-input
clf
x = linspace(-1, 1, 1601)';
n = [4, 10, 16, 40];
for k = 1:length(n) 
    theta = linspace(0, pi, n(k) + 1)';
    t = -cos(theta);
    p = polyinterp(t, f(t));
    semilogy( x, abs(f(x) - p(x)) );  hold on
end
title('Error for degrees 4, 10, 16, 40')   
xlabel('x'), ylabel('|f(x)-p(x)|')   

```

当次数达到 16 时，整个区间上的误差都已不超过机器精度；更重要的是，随着 $n$ 增大，误差仍保持在这一水平。注意，正如误差指示函数所预测的那样，对于每个 $n$，误差在整个区间上都是均匀的。
``````

(demo-stability-spectral-matlab)=
``````{dropdown} @demo-stability-spectral
:open:

```{code-cell} 
:tags: hide-input
n = (20:20:400)';
algebraic = 100 ./ n.^4;
spectral = 10 * 0.85.^n;
clf, subplot(2, 1, 1)
loglog(n, algebraic, 'o-', displayname="algebraic")
hold on;  loglog(n, spectral, 'o-', displayname="spectral")
xlabel('n'),  ylabel('error')   
title('log–log')   
axis tight,  ylim([1e-16, 1]);  legend(location="southwest")   

subplot(2, 1, 2)
semilogy(n, algebraic, 'o-', displayname="algebraic")
hold on;  semilogy(n, spectral, 'o-', displayname="spectral")
xlabel('n'), ylabel('error'),  ylim([1e-16, 1])   
title('log–linear')   
axis tight,  ylim([1e-16, 1]);  legend(location="southwest")   
```
``````

### 9.4 @section-globalapprox-orthogonal

(demo-orthogonal-approx-matlab)=
``````{dropdown} @demo-orthogonal-approx
:open:
我们来逼近区间 $[−1,1]$ 上的 $e^x$。例如，可以在 15 个点上对它取样，再求出与这些数据拟合得最好的直线。

```{code-cell}
clf;  fplot(@exp, [-1, 1], displayname="function")
t = linspace(-1, 1, 15)';
y = exp(t);
V = [t.^0, t];
c = V \ y;
p = @(t) c(1) + c(2)*t;

hold on,  fplot(p, [-1, 1], displayname="LS fit at 15 points")
title('Least-squares fit to samples of exp(x)')    
xlabel('x'),  ylabel('f(x)')    
legend(location="northwest")    
```

15 个点并没有什么特别之处。增加点数也不会显著改变结果。

```{code-cell}
t = linspace(-1, 1, 150)';
y = exp(t);
V = [t.^0, t];
c = V \ y;
p = @(t) c(1) + c(2)*t;
fplot(p, [-1, 1], displayname="LS fit at 150 points")
```

这与插值不同：插值函数的次数会随节点数增加而提高。这里，线性拟合显然正趋近于一个极限，我们可以把它看作连续最小二乘拟合。

```{code-cell}
n = (40:60:400)';
slope = zeros(size(n));
intercept = zeros(size(n));

for k = 1:length(n)
    t = linspace(-1, 1, n(k))';
    V = [t.^0, t];
    c = V \ exp(t);
    intercept(k) = c(1);
    slope(k) = c(2);
end
table(n, intercept, slope)
```
``````

### 9.5 @section-globalapprox-trig

(demo-trig-interp-matlab)=
``````{dropdown} @demo-trig-interp
:open:

我们不使用显式公式，而是直接传入一组数据：在一个节点处取值为 1，在其余节点处取值为 0。这样就能得到一个基数函数。

```{code-cell}
N = 7;  n = (N-1) / 2;
t = 2 * (-n:n)' / N;
y = zeros(N, 1);  y(n+1) = 1;
clf,  scatter(t, y, 'k'),  hold on

p = triginterp(t, y);
fplot(p, [-1, 1])
xlabel('x'),  ylabel('p(x)')   
title('Trig cardinal function')  
```

这里给出一个 2 周期函数及其一个插值函数。

```{code-cell}
clf
f = @(x) exp( sin(pi*x) - 2 * cos(pi*x) );
fplot(f, [-1, 1], displayname="periodic function"),  hold on
fplot(triginterp(t, f(t)), [-1, 1], displayname="trig interpolant")
y = f(t);  scatter(t, f(t), 'k')
xlabel('x'),  ylabel('f(x)')   
title('Trig interpolation');  legend()    
```

插值函数呈谱收敛。这里我们让 $N$ 不必要地大，目的是说明：与多项式插值不同，在等距节点上进行三角插值是稳定的。注意，当 $N$ 为偶数时，$n$ 不是整数，但仍可用于定义节点。

```{code-cell}
:tags: hide-input
N = 2:2:60;
err = zeros(size(N));
x = linspace(-1, 1, 1601)';  % for measuring error
for k = 1:length(N)
    n = (N(k) - 1) / 2;
    t = 2 * (-n:n)' / N(k);
    p = triginterp(t, f(t));
    err(k) = norm(f(x) - p(x), Inf);
end
clf,  semilogy(N, err, 'o-')
axis tight, title('Convergence of trig interpolation')   
xlabel('N'),  ylabel('max error')   
```
``````

(demo-trig-fft-matlab)=
``````{dropdown} @demo-trig-fft
:open:
这个函数包含频率 $2\pi$、$-2\pi$ 和 $\pi$。 

```{code-cell}
f = @(x) 3 * cos(2*pi * x) - exp(1i*pi * x);
```

使用 `fft` 时，我们在区间 $[0,2)$ 上设置节点。 

```{code-cell}
n = 4;
N = 2*n + 1;
t = 2 * (0:N-1)' / N;      % nodes in $[0,2)$
y = f(t);
```

我们用 `fft` 进行傅里叶分析，然后查看所得系数。

```{code-cell}
c = fft(y) / N;
freq = [0:n, -n:-1]';
format short
table(freq, c, variableNames=["k", "coefficient"])
```

注意，$1.5 e^{2i\pi x}+1.5 e^{-2i\pi x} = 3 \cos(2\pi x)$，所以这个结果是合理的。

傅里叶对数学最大的贡献，是指出*每个*周期函数都只是若干频率的组合——一般来说，频率有无穷多个，但在计算中会截断。这里我们考察 $f(x) = \exp( \sin(\pi x) )$ 的傅里叶系数的大小。

```{code-cell}
:tags: hide-input
f = @(x) exp( sin(pi*x) );    % content at all frequencies
n = 9;  N = 2*n + 1;
t = 2 * (0:N-1)' / N;         % nodes in $[0,2)$
y = f(t);
c = fft(y) / N;
freq = [0:n, -n:-1]';

clf
semilogy(freq, abs(c), 'o')
xlabel('k'),  ylabel('|c_k|')   
title('Fourier coefficients')    
```

光滑函数的傅里叶系数大小会随频率增加而指数衰减。这种衰减速率决定了插值误差的收敛速度。
``````

### 9.6 @section-globalapprox-integration

(demo-integration-ellipse-matlab)=
``````{dropdown} @demo-integration-ellipse
:open:
```{code-cell}
f = @(t) pi * sqrt( cos(pi*t).^2 + sin(pi*t).^2 / 4 );
N = (4:4:48)';
perim = zeros(size(N));
for k = 1:length(N)
    h = 2 / N(k);
    t = h * (0:N(k)-1);
    perim(k) = h * sum(f(t));
end
err = abs(perim - perim(end));    % use last value as "exact"
format long
table(N, perim, err, variableNames=["number of nodes", "perimeter", "error"])
```
$n$ 每增加一个固定量，近似结果的精度大约提高一位有效数字，这与谱收敛相符。
``````

(demo-integration-compare-matlab)=
``````{dropdown} @demo-integration-compare
:open:
先考虑积分 

$$
\int_{-1}^1 \frac{1}{1+4x^2} \, dx = \arctan(2).
$$

```{code-cell}
f = @(x) 1 ./ (1 + 4*x.^2);
exact = atan(2);
```

我们比较两种谱积分方法在一系列 $n$ 值下的表现。

```{code-cell}
:tags: hide-input
n = (8:4:96)';
errCC = zeros(size(n));
errGL = zeros(size(n));
for k = 1:length(n)
  errCC(k) = exact - ccint(f, n(k));
  errGL(k) = exact - glint(f, n(k));
end
clf,  semilogy(n, abs([errCC errGL]), 'o-')
xlabel('number of nodes'),  ylabel('error')
title('Spectral integration')   
legend('Clenshaw–Curtis', 'Gauss–Legendre')   
```

（缺失的点对应误差恰好为零的情形。）这里，高斯–勒让德方法的确收敛得更快，但其速度还不到另一种方法的两倍。

现在我们尝试一个峰更尖锐的被积函数：
 
 $$\int_{-1}^1 \frac{1}{1+16x^2} \, dx = \frac{1}{2}\arctan(4).$$ 

```{code-cell}
f = @(x) 1 ./ (1 + 16*x.^2);
exact = atan(4) / 2;
```

```{code-cell}
:tags: hide-input
n = (8:4:96)';
errCC = zeros(size(n));
errGL = zeros(size(n));
for k = 1:length(n)
  errCC(k) = exact - ccint(f, n(k));
  errGL(k) = exact - glint(f, n(k));
end
clf,  semilogy(n, abs([errCC errGL]), 'o-')
xlabel('number of nodes'),  ylabel('error')
title('Spectral integration')   
legend('Clenshaw–Curtis', 'Gauss–Legendre')   
```

两种方法的表现都很接近，直到约 $n=40$ 时，Clenshaw–Curtis 方法开始变慢。

现在，我们把谱方法的表现与之前在 `intadapt` 中使用的自适应方法作比较。我们将指定不同的误差容限，并记录误差以及对 $f$ 的总求值次数。

```{code-cell}
:tags: hide-input
tol = 10 .^ (-2:-2:-14)';
n = zeros(size(tol));  
errAdapt = zeros(size(tol));
for k = 1:length(n)
  [Q, t] = intadapt(f, -1, 1, tol(k));
  errAdapt(k) = exact - Q;
  n(k) = length(t);
end
hold on;  semilogy(n, abs(errAdapt), 'o-')
plot(n, n.^(-4), 'k--')        % 4th order error
set(gca, 'xscale', 'log')     
legend('ccint', 'glint', 'intadapt', '4th order')  
title(('Spectral vs 4th order'));
```

`intadapt` 的核心是一个四阶求积公式，计算结果也与这一收敛阶吻合得很好。除误差容限最宽松的情况外，两种谱方法的效率都远高于这个低阶方法。对于其他被积函数，尤其是函数在区间上的变化不均匀时，自适应方法可能更有竞争力。
``````

### 9.7 @section-globalapprox-improper

(demo-improper-decay-matlab)=
``````{dropdown} @demo-improper-decay
:open:
```{code-cell}
:tags: hide-input
f = @(x) 1 ./ (1 + x.^2);
clf,  subplot(2, 1, 1)
fplot(f, [-4, 4]);  set(gca, 'yscale', 'log') 
xlabel('x'),  ylabel('f(x)'),  ylim([1e-20, 1])  
title('Original integrand')   

x = @(t) sinh( pi * sinh(t) / 2 );
chain = @(t) pi/2 * cosh(t) .* cosh( pi * sinh(t) / 2 );
integrand = @(t) f(x(t)) .* chain(t);
subplot(2, 1, 2)
fplot(integrand, [-4, 4]);  set(gca, 'yscale', 'log') 
xlabel('t'), ylabel('f(x(t))'),  ylim([1e-20, 1])  
title('Transformed integrand')  
```

这幅图表明，只要对 $t$ 从 $-4$ 到 $4$ 积分，就能捕捉到所有大于机器精度的被积函数值。
``````

(demo-improper-intinf-matlab)=
``````{dropdown} @demo-improper-intinf
:open:
```{code-cell}
:tags: hide-input
f = @(x) 1 ./ (1 + x.^2);
tol = 1 ./ 10.^(5:0.5:14);
err = zeros(length(tol), 2);
len = zeros(length(tol), 2);
for k = 1:length(tol)
    [I1, x1] = intadapt(f, -2/tol(k), 2/tol(k), tol(k));
    [I2, x2] = intinf(f, tol(k));
    err(k, :) = abs(pi - [I1, I2]);
    len(k, :) = [length(x1), length(x2)];
end
clf,  loglog(len, err, 'o-')   
n = [100, 10000];
hold on,  loglog(n, 1000 * n.^(-4), 'k--')  % 4th order error
legend("direct", "double exponential", "4th order", location="southwest")
title(("Comparison of integration methods"));
```

由于底层自适应积分方法采用辛普森公式，两种方法的收敛阶都大致为四阶。不过，在求值节点数相同的情况下，双指数方法的精度始终高出 2–3 个数量级。
``````

(demo-improper-intsing-matlab)=
``````{dropdown} @demo-improper-intsing
:open:

```{code-cell}
:tags: hide-input
f = @(x) 1 ./ (10 * sqrt(x));
tol = 1 ./ 10.^(5:0.5:14);
err = zeros(length(tol), 2);
len = zeros(length(tol), 2);
for k = 1:length(tol)
    [I1, x1] = intadapt(f, (5 * tol(k))^2, 1, tol(k));
    [I2, x2] = intsing(f, tol(k));
    err(k, :) = abs(0.2 - [I1, I2]);
    len(k, :) = [length(x1), length(x2)];
end
clf,  loglog(len, err, 'o-')   
n = [30, 3000];
hold on,  loglog(n, 30 * n.^(-4), 'k--')  % 4th order error
legend("direct", "double exponential", "4th order", location="southwest")
title(("Comparison of integration methods"));
```

与 @demo-improper-intinf 中的情况一样，双指数方法比直接积分精确几个数量级。换句话说，要达到相同的精度，双指数方法所需的节点少得多。
``````
