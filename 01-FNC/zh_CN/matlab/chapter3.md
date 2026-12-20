---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 3 章

## 函数

(function-lsnormal-matlab)=
``````{dropdown} 用正规方程求解最小二乘问题
:open:
```{literalinclude} FNC-matlab/lsnormal.m
:language: matlab
:linenos: true
```
``````

(function-lsqrfact-matlab)=
``````{dropdown} 用 QR 分解求解最小二乘问题
:open:
```{literalinclude} FNC-matlab/lsqrfact.m
:language: matlab
:linenos: true
```
``````

(function-qrfact-matlab)=
``````{dropdown} 用 Householder 反射进行 QR 分解
:open:
```{literalinclude} FNC-matlab/qrfact.m
:language: matlab
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;;
1+1;
```

### 3.1 @section-leastsq-fitting
(demo-fitting-tempinterp-matlab)=
``````{dropdown} @demo-fitting-tempinterp
:open:
以下是全球温度异常相对于 1951–1980 年平均值的五年平均数据（来源：NASA）。
    
```{code-cell} matlab
year = (1955:5:2000)';
y = [ -0.0480; -0.0180; -0.0360; -0.0120; -0.0040;
    0.1180; 0.2100; 0.3320; 0.3340; 0.4560 ];
scatter(year, y), axis tight
xlabel('year')
ylabel(('anomaly ({\circ}C)'));
```

可以用多项式插值函数拟合这些数据。这里我们用 Vandermonde 矩阵构造一个多项式。不过，首先将时间表示为自 1950 年起经过的十年数，这样可以改善矩阵的条件数。

```{code-cell} matlab
t = (year - 1950) / 10;  
n = length(t);
V = ones(n, 1);    % t^0
for j = 1:n-1
    V(:, j+1) = t .* V(:,j);
end
c = V \ y;    % solve for coefficients
```

我们按次数从低到高的顺序构造了 Vandermonde 矩阵的列。因此，`c` 中的系数也按这个顺序排列，与 MATLAB 使用的顺序相反。使用 `polyval` 前，我们需要将系数顺序翻转。

```{index} ! MATLAB; fplot, MATLAB; polyval
```

```{code-cell} matlab
p = @(year) polyval(c(end:-1:1), (year - 1950) / 10);
hold on
fplot(p, [1955, 2000])    % plot the interpolating function
```
``````

(demo-fitting-tempfit-matlab)=
``````{dropdown} @demo-fitting-tempfit
:open:
以下再次给出五年平均气温数据。

```{code-cell}
year = (1955:5:2000)';
y = [ -0.0480; -0.0180; -0.0360; -0.0120; -0.0040;
    0.1180; 0.2100; 0.3320; 0.3340; 0.4560 ];
```

```{index} ! MATLAB; \\
```

标准的最佳拟合直线，是满足最小二乘准则的线性多项式。
```{tip}
:class: dropdown
反斜杠运算符以最小二乘意义求解超定线性系统。
```

```{code-cell}
t = (year - 1950) / 10;    % better matrix conditioning later
V = [ t.^0 t ];            % Vandermonde-ish matrix
size(V)
```

```{code-cell}
c = V \ y;
f = @(year) polyval(c(end:-1:1), (year - 1950) / 10);
```

```{code-cell}
clf
scatter(year, y), axis tight
xlabel('year'), ylabel('anomaly ({\circ}C)')
hold on
fplot(f, [1955, 2000]) 
```

如果使用全局三次多项式，拟合结果会更贴近这些数据点。

```{code-cell}
V = [t.^0, t.^1, t.^2, t.^3];    % Vandermonde-ish matrix  
size(V)
```

现在，我们求解新的最小二乘问题，重新确定拟合多项式。
```{tip}
:class: dropdown
上面给出的 `f` 是用 `c` 定义的。更改 `c` 后，必须重新定义 `f`。
```

```{code-cell}
c = V \ y;
f = @(year) polyval(c(end:-1:1), (year - 1950) / 10);
fplot(f, [1955, 2000]) 
legend('data', 'linear', 'cubic', 'Location', 'northwest');
```

如果继续提高多项式的次数，数据点处的残差会变小，但过拟合也会加重。
``````

(demo-fitting-pirate-matlab)=
``````{dropdown} @demo-fitting-pirate
:open:
```{code-cell}
k = (1:100)';
a = 1./k.^2;      % sequence
s = cumsum(a);    % cumulative summation
p = sqrt(6*s);
clf
plot(k, p, 'o-')
xlabel('k'), ylabel('p_k')
title('Sequence converging to \pi')
```

这张图似乎表明 $p_k\to \pi$，但数列究竟能逼近到什么程度还不清楚。把误差数列 $\epsilon_k= |\pi-p_k|$ 画出来，会更有参考价值。将误差数列绘制在双对数坐标系中，可以看到近似线性的关系。

```{code-cell}
ep = abs(pi - p);    % error sequence
loglog(k, ep, 'o')
title('Convergence')
xlabel('k'), ylabel('|p_k - \pi|'), axis tight    
```

双对数坐标系中的直线表明，误差可能满足幂律关系：$\epsilon_k\approx a k^b$，也就是 $\log \epsilon_k \approx b (\log k) + \log a$。

```{code-cell}
V = [ k.^0, log(k) ];    % fitting matrix
c = V \ log(ep)          % coefficients of linear fit
```

用上面使用的参数 $a$ 和 $b$ 表示，我们有

```{code-cell}
a = exp(c(1)),  b = c(2)
```

我们很容易猜想斜率 $b$ 在渐近意义下趋于 $-1$。下面比较数值拟合结果与原始收敛曲线。

```{code-cell}
hold on
loglog(k, a * k.^b)
legend('sequence', 'power-law fit');
```
``````

### 3.2 @section-leastsq-normaleqns
(demo-normaleqns-instab-matlab)=
``````{dropdown} @demo-normaleqns-instab
:open:

由于函数 $\sin^2(t)$、$\cos^2(t)$ 和 $1$ 线性相关，我们预计下面的矩阵会有些病态。
```{tip}
:class: dropdown
循环的局部变量作用域规则同样适用于推导式。
```

```{code-cell}
t = linspace(0, 3, 400)';
A = [ sin(t).^2, cos((1+1e-7)*t).^2, t.^0 ];
kappa = cond(A)
```

现在，我们构造一个人为的线性最小二乘问题。它的精确解已知，而且该解确实使残差为零。

```{code-cell}
x = [1; 2; 1];
b = A * x;
```

用反斜杠求最小二乘解，得到的相对误差远小于 $\kappa$ 乘以机器精度。

```{code-cell}
x_BS = A \ b;
observed_err = norm(x_BS - x) / norm(x)
max_err = kappa * eps
```

若用正规方程来构造并求解问题，相对误差就会大得多。由于 $\kappa^2\approx 10^{14}$，最终可能只剩下约 2 位有效数字。

```{code-cell}
N = A'*A;
x_NE = N\(A'*b);
observed_err = norm(x_NE - x) / norm(x)
digits = -log10(observed_err)
```
``````

### 3.3 @section-leastsq-qr
(demo-qr-qrfact-matlab)=
``````{dropdown} @demo-qr-qrfact
:open:

MATLAB 提供了薄型和完整型 QR 分解。

```{code-cell}
A = magic(5);
A = A(:, 1:4);
[m, n] = size(A)
```

下面是完整型 QR 分解：

```{code-cell}
[Q, R] = qr(A);
szQ = size(Q), szR = size(R)
```

我们可以检验 $\mathbf{Q}$ 是否为正交矩阵：

```{code-cell}
QTQ = Q' * Q
norm(QTQ - eye(m))
```

给 `qr` 函数提供第二个输入参数，就会返回薄型分解。（实际应用中通常需要这种形式。）

```{code-cell}
[Q_hat, R_hat] = qr(A, 0);
szQ_hat = size(Q_hat), szR_hat = size(R_hat)
```

现在，$\hat{\mathbf{Q}}$ 不可能是正交矩阵，因为它不是方阵，但它仍然具有正交归一列（ONC）。从数学上说，$\hat{\mathbf{Q}}^T \hat{\mathbf{Q}}$ 是一个 $4\times 4$ 单位矩阵。

```{code-cell}
Q_hat' * Q_hat - eye(n)
```
``````

(demo-qr-stable-matlab)=
``````{dropdown} @demo-qr-stable
:open:
我们重复 @demo-normaleqns-instab 中的实验；该实验揭示了正规方程的不稳定性。

```{code-cell}
t = linspace(0, 3, 400)';
A = [ sin(t).^2, cos((1+1e-7)*t).^2, t.^0 ];
x = [1; 2; 1];
b = A * x;
```

通过 {numref}`函数 {number} <function-lsqrfact>` 求得的解，其误差与条件数给出的界相近。

```{code-cell}
observed_error = norm(lsqrfact(A, b) - x) / norm(x)
error_bound = cond(A) * eps
```
``````

### 3.4 @section-leastsq-house

(demo-house-qr-matlab)=
``````{dropdown} @demo-house-qr
:open:

我们将使用 Householder 反射来构造矩阵的 QR 分解。

```{code-cell}
A = magic(6);
A = A(:, 1:4);
[m, n] = size(A)
```

```{index} ! MATLAB; eye
```

首先，利用 {eq}`hhvector` 和 {eq}`hhreflect` 将第 1 列对角线下方的元素变为零。

```{code-cell}
z = A(:, 1);
v = z - norm(z) * eye(m,1);
P_1 = eye(m) - 2 / (v' * v) * (v * v'); 
```

我们检查这个反射是否如预期那样引入了零：

```{code-cell}
P_1 * z
```

现在用 $\mathbf{P}_1\mathbf{A}$ 替换 $\mathbf{A}$。

```{code-cell}
A = P_1 * A
```

接下来，我们要将第 2 列中的元素变为零。我们不能以任何方式使用第 1 行，否则会破坏刚刚引入的零。因此，构造下一个反射时要排除第 1 行。

```{code-cell}
z = A(2:m, 2);
v = z - norm(z) * eye(m-1, 1);
P_2 = eye(m-1) - 2 / (v' * v) * (v * v');
```

现在，我们只对第 2 行及其下方的各行应用这个反射。

```{code-cell}
A(2:m, 2:n) = P_2 * A(2:m, 2:n)
```

我们需要对最后两列重复这一过程。

```{code-cell}
for j = 3:n
    z = A(j:m,j);
    k = m-j+1;
    v = z - norm(z) * eye(k, 1);
    P = eye(k) - 2 / (v' * v) * (v * v');
    A(j:m, j:n) = P * A(j:m, j:n);
end
```

现在，我们已经通过四次正交的 Householder 反射，将原矩阵化为上三角矩阵：

```{code-cell}
R = A
```
``````