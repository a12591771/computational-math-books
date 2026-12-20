---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 3 章

## 函数

(function-lsnormal-python)=
``````{dropdown} 用正规方程求解最小二乘问题
:open:
```{literalinclude} fncbook/fncbook/chapter03.py
:filename: lsnormal.py
:language: python
:start-at: def lsnormal(A, b)
:end-at: return
:linenos: true
```
:::{admonition} 关于代码
:class: dropdown
从 `scipy.linalg` 导入 `cholesky`。
::: 
``````

(function-lsqrfact-python)=
``````{dropdown} 用 QR 分解求解最小二乘问题
:open:
```{literalinclude} fncbook/fncbook/chapter03.py
:filename: lsqrfact.py
:start-at: def lsqrfact
:end-at: return
:linenos: true
```
``````

(function-qrfact-python)=
``````{dropdown} 用 Householder 反射进行 QR 分解
:open:
```{literalinclude} fncbook/fncbook/chapter03.py
:filename: qrfact.py
:start-at: def qrfact
:end-at: return
:linenos: true
```
``````

## 示例

```{code-cell} ipython3
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

### 3.1 @section-leastsq-fitting
(demo-fitting-tempinterp-python)=
``````{dropdown} @demo-fitting-tempinterp
:open:
以下是全球温度异常值的 5 年平均值，与 1951—1980 年平均值相比（来源：NASA）。

```{code-cell}
year = arange(1955,2005,5)
y = array([ -0.0480, -0.0180, -0.0360, -0.0120, -0.0040,
    0.1180, 0.2100, 0.3320, 0.3340, 0.4560 ])

fig, ax = subplots()
ax.scatter(year, y, color="k", label="data")
xlabel("year")
ylabel("anomaly (degrees C)")
title("World temperature anomaly");
```

可以用多项式插值函数拟合这些数据。这里我们用 Vandermonde 矩阵构造插值函数。不过，首先把时间表示为自 1950 年以来经过的十年数，这样可以改善矩阵的条件数。

```{code-cell}
from scipy import linalg
t = (year - 1950) / 10
V = vander(t)
c = linalg.solve(V, y)
print(c)
```

```{index} Python; plotting functions
```

向量 `c` 中的系数用来构造一个多项式。接着，我们创建一个函数，在像构造 Vandermonde 矩阵时那样变换时间变量后，计算该多项式的值。

```{code-cell}
p = poly1d(c)    # convert to a polynomial
tt = linspace(1955, 2000, 500)
ax.plot(tt, p((tt - 1950) / 10), label="interpolant")
ax.legend();
fig
```

可以看出，从某种意义上说，插值函数确实表示了这些数据。不过，对于这个应用来说，这条曲线看起来很不自然。过分追求精确重现所有数据，称为 _过拟合_。

``````

(demo-fitting-tempfit-python)=
``````{dropdown} @demo-fitting-tempfit
:open:
这里再次给出温度的 5 年平均值。

```{code-cell}
year = arange(1955, 2005, 5)
y = array([-0.0480, -0.0180, -0.0360, -0.0120, -0.0040,
    0.1180, 0.2100, 0.3320, 0.3340, 0.4560])
t = (year - 1950) / 10
```

标准的最佳拟合直线，是通过使用满足最小二乘准则的一次多项式得到的。
```{tip}
:class: dropdown
反斜杠运算符以最小二乘意义求解超定线性系统。
```

```{code-cell}
V = array([ [t[i], 1] for i in range(t.size) ])    # Vandermonde-ish matrix
print(V.shape)
```

```{index} ! Python; lstsq
```

```{code-cell}
from scipy.linalg import lstsq
c, res, rank, sv = lstsq(V, y)
p = poly1d(c)
f = lambda year: p((year - 1950) / 10)
```

```{code-cell}
fig, ax = subplots()
ax.scatter(year, y, color="k", label="data")
yr = linspace(1955, 2000, 500)
ax.plot(yr, f(yr), label="linear fit")

xlabel("year")
ylabel("anomaly (degrees C)")
title("World temperature anomaly");
ax.legend();
```

如果使用全局三次多项式，拟合点会更加贴近数据。

```{code-cell}
V = array([ [t[i]**3,t[i]**2,t[i],1] for i in range(t.size) ])    # Vandermonde-ish matrix
print(V.shape)
```

现在，我们求解新的最小二乘问题，以重新定义拟合多项式。
```{tip}
:class: dropdown
上面定义的 `f` 由 `c` 决定。改变 `c` 时，`f` 也会随之更新。
```

```{code-cell}
c, res, rank, sv = lstsq(V, y)
p = poly1d(c)
yr = linspace(1955, 2000, 500)
ax.plot(yr, f(yr), label="cubic fit")
fig
```

如果继续提高多项式的次数，数据点处的残差会变小，但过拟合会加重。
``````

(demo-fitting-pirate-python)=
``````{dropdown} @demo-fitting-pirate
:open:
```{code-cell}
a = array([1 / (k+1)**2 for k in range(100)])
s = cumsum(a)        # cumulative summation
p = sqrt(6*s)

plot(range(100), p, "o")
xlabel("$k$") 
ylabel("$p_k$") 
title("Sequence convergence");
```

从这张图来看，似乎可能有 $p_k\to \pi$，但很难看出这个序列能逼近到什么程度。画出误差序列 $\epsilon_k= |\pi-p_k|$ 会更有帮助。将误差序列画在双对数坐标下，可以看到二者近似呈线性关系。

```{code-cell}
ep = abs(pi - p)    # error sequence
loglog(range(100), ep, "o")
xlabel("$k$") 
ylabel("error") 
title("Sequence convergence");  
```

双对数坐标下的直线表明，二者可能满足幂律关系：$\epsilon_k\approx a k^b$，或者说 $\log \epsilon_k \approx b (\log k) + \log a$。

```{code-cell}
V = array([ [1, log(k+1)] for k in range(100) ])     # fitting matrix
c = lstsq(V, log(ep))[0]           # coefficients of linear fit
print(c)
```

用上面所用的参数 $a$ 和 $b$ 表示，有

```{code-cell}
a, b = exp(c[0]), c[1]
print(f"b: {b:.3f}")
```

我们很容易猜想，斜率 $b$ 渐近趋于 $-1$。下面比较数值拟合结果与原始收敛曲线。

```{code-cell}
loglog(range(100), ep, "o", label="sequence")
k = arange(1,100)
plot(k, a*k**b, "--", label="power fit")
xlabel("$k$");  ylabel("$\epsilon_k$"); 
legend(); title("Sequence convergence");
```
``````

### 3.2 @section-leastsq-normaleqns

(demo-normaleqns-instab-python)=
``````{dropdown} @demo-normaleqns-instab
:open:

由于函数 $\sin^2(t)$、$\cos^2(t)$ 和 $1$ 线性相关，我们预计下面的矩阵会有些病态。

```{code-cell}
from numpy.linalg import cond
t = linspace(0, 3, 400)
A = array([ [sin(t)**2, cos((1+1e-7)*t)**2, 1] for t in t ])
kappa = cond(A)
print(f"cond(A) is {kappa:.3e}")
```

现在，我们构造一个人为的线性最小二乘问题。这个问题的精确解已知，而且该解能使残差恰好为零。

```{code-cell}
x = array([1, 2, 1])
b = A @ x
```

用反斜杠求最小二乘解，得到的相对误差远小于 $\kappa$ 乘以机器精度。

```{code-cell}
from scipy.linalg import lstsq
x_BS = lstsq(A, b)[0]
print(f"observed error: {norm(x_BS - x) / norm(x):.3e}")
print(f"conditioning bound: {kappa * finfo(float).eps:.3e}")
```

如果通过正规方程来构造并求解问题，相对误差会大得多。由于 $\kappa^2\approx 10^{14}$，我们最终可能连约 2 位有效数字都保不住。

```{code-cell}
from scipy import linalg
N = A.T @ A
x_NE = linalg.solve(N, A.T @ b)
relative_err = norm(x_NE - x) / norm(x)
print(f"observed error: {relative_err:.3e}")
print(f"accurate digits: {-log10(relative_err):.2f}")
```
``````

### 3.3 @section-leastsq-qr
(demo-qr-qrfact-python)=
``````{dropdown} @demo-qr-qrfact
:open:

NumPy 提供了薄型和完整形式的 QR 分解。

```{code-cell}
A = 1.0 + floor(9 * random.rand(6,4))
A.shape
```

下面是完整形式：

```{code-cell}
from numpy.linalg import qr
Q, R = qr(A, "complete")
print(f"size of Q is {Q.shape}")
print("R:")
print(R)
```

我们可以检验 $\mathbf{Q}$ 是否为正交矩阵：

```{code-cell}
print(f"norm of (Q^T Q - I) is {norm(Q.T @ Q - eye(6)):.3e}")
```

`qr` 默认采用薄型分解，这通常也是你需要的形式。

```{code-cell}
Q_hat, R_hat = qr(A)
print(f"size of Q_hat is {Q_hat.shape}")
print("R_hat:")
print(R_hat)
```

现在，$\hat{\mathbf{Q}}$ 不可能是正交矩阵，因为它不是方阵；不过它仍然是列正交矩阵（ONC）。从数学上看，$\hat{\mathbf{Q}}^T \hat{\mathbf{Q}}$ 是一个 $4\times 4$ 单位矩阵。

```{code-cell}
print(f"norm of (Q_hat^T Q_hat - I) is {norm(Q_hat.T @ Q_hat - eye(4)):.3e}")
```
``````

(demo-qr-stable-python)=
``````{dropdown} @demo-qr-stable
:open:
我们将重复 @demo-normaleqns-instab 中的实验，该实验揭示了正规方程的不稳定性。 

```{code-cell}
t = linspace(0, 3, 400)
A = array([ [sin(t)**2, cos((1+1e-7)*t)**2, 1] for t in t ])
x = array([1, 2, 1])
b = A @ x
```

通过 {numref}`函数 {number} <function-lsqrfact>` 得到的解，其误差与条件数给出的界相近。

```{code-cell}
from numpy.linalg import cond
print(f"observed error: {norm(FNC.lsqrfact(A, b) - x) / norm(x):.3e}")
print(f"conditioning bound: {cond(A) * finfo(float).eps:.3e}")
```
``````

### 3.4 @section-leastsq-house
(demo-house-qr-python)=
``````{dropdown} @demo-house-qr
:open:

我们将使用 Householder 反射来求矩阵的 QR 分解。

```{code-cell}
A = 1.0 + floor(9 * random.rand(6,4))
m, n = A.shape
print(A)
```

第一步是利用 {eq}`hhvector` 和 {eq}`hhreflect`，将第 1 列对角线下方的元素化为零。 

```{code-cell}
z = A[:, 0]
v = z - norm(z) * hstack([1, zeros(m-1)])
P_1 = eye(m) - (2 / dot(v, v)) * outer(v, v)   # reflector
```

我们检验这个反射是否按预期将元素化为零：

```{code-cell}
print(P_1 @ z)
```

现在用 $\mathbf{P}_1\mathbf{A}$ 替换 $\mathbf{A}$。

```{code-cell}
A = P_1 @ A
print(A)
```

接下来要将第 2 列中的元素化为零。我们不能以任何方式使用第 1 行，否则会破坏刚刚得到的零。因此，下一个反射不包含第 1 行。

```{code-cell}
z = A[1:, 1]
v = z - norm(z) * hstack([1, zeros(m-2)])
P_2 = eye(m-1) - (2 / dot(v, v)) * outer(v, v) 
```

现在，我们只对第 2 行及其下方的行应用这个反射。

```{code-cell}
A[1:, 1:] = P_2 @ A[1:, 1:]
print(A)
```

我们还需要对最后两列重复这一过程。

```{code-cell}
for j in [2, 3]:
    z = A[j:, j]
    v = z - norm(z) * hstack([1, zeros(m-j-1)])
    P = eye(m-j) - (2 / dot(v, v)) * outer(v, v)
    A[j:, j:] = P @ A[j:, j:]
```

现在，我们已经通过四次正交 Householder 反射，将原矩阵化为上三角矩阵：

```{index} Python; triu
```

```{code-cell}
R = triu(A)
print(R)
```
``````