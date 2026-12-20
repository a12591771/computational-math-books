---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 8 章

## 函数

(function-poweriter-python)=
``````{dropdown} 幂迭代
:open:
```{literalinclude} fncbook/fncbook/chapter08.py
:filename: poweriter.py
:start-at: def poweriter
:end-at: return beta, x
:language: python
:linenos: true
```
``````

(function-inviter-python)=
``````{dropdown} 反幂迭代
:open:
```{literalinclude} fncbook/fncbook/chapter08.py
:filename: inviter.py
:start-at: def inviter
:end-at: return beta, x
:language: python
:linenos: true
```
``````

(function-arnoldi-python)=
``````{dropdown} Arnoldi 迭代
:open:
```{literalinclude} fncbook/fncbook/chapter08.py
:filename: arnoldi.py
:start-at: def arnoldi
:end-at: return Q, H
:language: python
:linenos: true
```
``````

(function-gmres-python)=
``````{dropdown} GMRES
:open:
```{literalinclude} fncbook/fncbook/chapter08.py
:filename: gmres.py
:start-at: def gmres
:end-at: return x, residual
:language: python
:linenos: true
```
``````

## 示例

```{code-cell} ipython3
:tags: remove-cell
1+2
exec(open("FNC_init.py").read())
```

### 8.1 @section-krylov-structure

(demo-structure-sparse-python)=
``````{dropdown} @demo-structure-sparse
:open:
```{tip}
用于处理稀疏矩阵的函数位于 `scipy.sparse` 模块中。
```

这里，我们从一个[数据文件](https://raw.github.com/fncbook/fnc/master/python/roswelladj.mat)中载入一个含有 2790 个节点的图的邻接矩阵。每个节点代表一个与新墨西哥州罗斯韦尔市有关的网页，边则表示网页之间的链接。（感谢 Panayiotis Tsaparas 和多伦多大学公开这些数据。）

```{code-cell}
import scipy.sparse as sp
from scipy.io import loadmat

vars = loadmat("roswelladj.mat")    # get from the book's website
A = sp.csr_matrix(vars["A"])
```

我们可以把 $\mathbf{A}$ 的非零元素个数除以元素总数，作为其密度的定义。

```{index} ! Python; nnz
```

```{code-cell}
m, n = A.shape
print(f"density is {A.nnz / (m * n):.3%}")
```

我们可以比较存储稀疏矩阵 $\mathbf{A}$ 所需的空间与存储其稠密（完整）形式所需的空间。


```{code-cell}
F = A.todense()
print(f"{A.data.nbytes/1e6:.3f} MB for sparse form, {F.nbytes/1e6:.3f} MB for dense form")
```

使用稀疏形式计算矩阵-向量乘积也快得多，因为计算会跳过结构零元素。

```{code-cell}
from timeit import default_timer as timer
x = random.randn(n)
start = timer()
for i in range(1000):
    A @ x
print(f"sparse time: {timer() - start:.4g} sec")
```

```{code-cell}
start = timer()
for i in range(1000):
    F @ x
print(f"dense time: {timer() - start:.4g} sec")
```
``````

(demo-structure-fill-python)=
``````{dropdown} @demo-structure-fill
:open:

下面给出一个表示小世界网络的图的邻接矩阵。该网络既包含与邻近节点的连接，也包含少量与远处节点的连接。

```{code-cell}
import networkx as nx
wsg = nx.watts_strogatz_graph(200, 4, 0.02)
```

由于每个节点只与相对较少的其他节点相连，因此邻接矩阵相当稀疏。

```{code-cell}
A = nx.adjacency_matrix(wsg)
spy(A)
title("Adjacency matrix $A$");
```

根据 {numref}`定理 {number} <theorem-insight-adjmat>`，与社交网络中的“*k* 度分隔”类似，$\mathbf{A}^k$ 的各个元素给出节点对之间长度为 $k$ 的游走数量。随着 $k$ 增大，$\mathbf{A}^k$ 的稠密程度也会增加。
```{tip}
:class: dropdown
这里的 `A**6` 虽然是有效语法，但表示逐元素乘方，而不是矩阵乘方。
```

```{index} ! Python; matrix_power
```

```{code-cell}
from scipy.sparse.linalg import matrix_power
spy(matrix_power(A, 6))
title(("$A^6$"));
```
``````

(demo-structure-sparseband-python)=
``````{dropdown} @demo-structure-sparseband
:open:
```{index} ! Python; diags
```

`scipi.sparse.diags` 函数根据给定的对角线元素及其所在的对角线编号创建稀疏矩阵。主对角线（即中心对角线）的编号为零；其右上方的对角线编号为正，左下方的对角线编号为负。

```{code-cell}
n = 50
data = [n * ones(n-3), ones(n), linspace(-1, 1-n, n-1)]
offsets = [-3, 0, 1]    # 3rd below, main, 1st above
A = sp.diags(data, offsets, format="lil")
print(A[:7, :7].todense())
```

不进行选主元时，LU 分解因子的下带宽和上带宽与原矩阵相同。

```{code-cell}
L, U = FNC.lufact(A.todense())
subplot(1, 2, 1), spy(L)
subplot(1, 2, 2), spy(U);
```

但是，如果引入行选主元，带状结构可能会扩大，也可能被破坏。

```{code-cell}
L, U, p = FNC.plufact(A.todense())
subplot(1, 2, 1), spy(L[p, :])
subplot(1, 2, 2), spy(U)
```
``````

(demo-structure-linalg-python)=

``````{dropdown} @demo-structure-linalg
:open:

下面生成一个具有指定特征值的随机稀疏矩阵。

```{code-cell}
n = 4000
density = 4e-4
ev = 1 / arange(1, n + 1)
A = FNC.sprandsym(n, density, eigvals=ev)
print(f"density is {A.nnz / prod(A.shape):.3%}")
```

```{index} ! Python; eigs
```

`eigs` 函数可以按指定条件求出少数几个特征值。首先，我们使用 `which="LM"`，求模最大的 5 个（复）特征值。

```{code-cell}
from scipy.sparse.linalg import eigs
ev, V = eigs(A, k=5, which="LM")    # largest magnitude
print(1 / ev)
```

现在，我们通过 `sigma=1` 求复平面上距离 1 最近的 4 个特征值。

```{code-cell}
from scipy.sparse.linalg import eigs
ev, V = eigs(A, k=4, sigma=0.03)    # closest to sigma
print(ev)
```

如果对矩阵没有更多了解，就很难预测求解稀疏线性系统所需的时间。不过，与同一问题的稠密版本相比，求解通常会快几个数量级。

```{code-cell}
from scipy.sparse.linalg import spsolve
x = 1 / arange(1, n + 1)
b = A @ x
start = timer()
xx = spsolve(A, b)
print(f"sparse time: {timer() - start:.3g} sec")
print(f"residual: {norm(b - A @ xx, 2):.1e}")
```

```{code-cell}
from scipy.linalg import solve
F = A.todense()
start = timer()
xx = solve(F, b)
print(f"dense time: {timer() - start:.3g} sec")
print(f"residual: {norm(b - A @ xx, 2):.1e}")
```
``````

### 8.2 @section-krylov-power

(demo-power-one-python)=
``````{dropdown} @demo-power-one
:open:
这里选取一个随机的 $5\times5$ 矩阵和一个随机的 5 维向量。

```{code-cell}
A = random.choice(range(10), (5, 5))
A = A / sum(A, 0)
x = random.randn(5)
print(x)
```

进行一次矩阵-向量乘法，看不出什么明显的效果。

```{code-cell}
y = A @ x
print(y)
```

继续重复乘法，仍然看不出什么明显规律。

```{code-cell}
z = A @ y
print(z)
```

但如果不断重复矩阵与向量的乘法，就会出现一个非同寻常的现象：$\mathbf{A} \mathbf{x} \approx \mathbf{x}$。

```{code-cell}
x = random.randn(5)
for j in range(6):
    x = A @ x
print(x)
print(A @ x)
```

这不太可能只是巧合！

``````

(demo-power-iter-python)=
``````{dropdown} @demo-power-iter
:open:
我们将在一个 $5\times 5$ 矩阵上试验幂迭代。该矩阵的特征值预先给定，且主特征值为 1。

```{code-cell}
ev = [1, -0.75, 0.6, -0.4, 0]
A = triu(ones([5, 5]), 1) + diag(ev)    # triangular matrix, eigs on diagonal
```

我们运行幂迭代 60 次。第一个输出应该是一列逐渐收敛到主特征值的估计值；在这个例子中，我们预先设定主特征值为 1。

```{code-cell}
beta, x = FNC.poweriter(A, 60)
print(beta)
```

我们用误差的对数—线性图来检验线性收敛。

```{code-cell}
err = 1 - beta
semilogy(arange(60), abs(err), "-o")
ylim(1e-10, 1)
xlabel("$k$")
ylabel("$|\\lambda_1 - \\beta_k|$")
title("Convergence of power iteration");
```

渐近趋势似乎是一条直线，这与线性收敛相符。为了估计收敛率，我们考察收敛曲线线性部分中相邻两次迭代的误差之比。前两个特征值之比应当与观察到的收敛率一致。

```{code-cell}
print(f"theory: {ev[1] / ev[0]:.5f}")
print(f"observed: {err[40] / err[39]:.5f}")
```

注意，误差应当在每次迭代时改变符号。这种符号交替会让估计值在精确值两侧来回振荡。

```{code-cell}
print(beta[26:30])
```

在实际问题中，我们不知道算法要找的精确特征值。遇到这种情况，我们可以像下面的图那样，用最终得到的 $\beta$ 作为基准来计算误差。

```{code-cell}
err = beta[-1] - beta
semilogy(arange(60), abs(err), "-o")
ylim(1e-10, 1), xlabel("$k$")
ylabel("$|\\lambda_1 - \\beta_k|$")
title("Convergence of power iteration");
```

在最后几次迭代之前，结果都非常相似；此时参考值精度有限的问题开始显现。也就是说，虽然它是 $\lambda_1$ 的一个良好估计，但用它来估计邻近迭代所得数值的误差，准确性就差一些。

``````

### 8.3 @section-krylov-inviter

(demo-inviter-conv-python)=
``````{dropdown} @demo-inviter-conv
:open:
我们构造一个 $5\times 5$ 的三角矩阵，并预先指定其对角线上的特征值。

```{code-cell}
ev = array([1, -0.75, 0.6, -0.4, 0])
A = triu(ones([5, 5]), 1) + diag(ev)    # triangular matrix, eigs on diagonal
```

我们取位移 $s=0.7$，运行反幂迭代。迭代应当收敛到最接近该位移的特征值；在这里，我们知道这个特征值是 $0.6$。

```{code-cell}
beta, x = FNC.inviter(A, 0.7, 30)
print(beta)
```

不出所料，找到的特征值正是最接近 0.7 的那个。收敛仍是线性的。

```{code-cell}
err = beta[-1] - beta    # last estimate is our best
semilogy(arange(30), abs(err), "-o")
ylim(1e-16, 1)
xlabel("$k$"),  ylabel("$|\\lambda_3 - \\beta_k|$")
title(("Convergence of inverse iteration"));
```

```{index} ! Python; argsort
```

我们重新排列特征值，以满足 {eq}`shiftorder`。
```{tip}
:class: dropdown
`argsort` 函数返回对给定向量排序所需的索引排列，而不是排序后的向量本身。
```

```{code-cell}
ev = ev[argsort(abs(ev - 0.7))]
print(ev)
```

现在可以轻松比较理论线性收敛率与观测到的线性收敛率。

```{code-cell}
print(f"theory: {(ev[0] - 0.7) / (ev[1] - 0.7):.5f}")
print(f"observed: {err[21] / err[20]:.5f}")
```
``````

(demo-inviter-accel-python)=
``````{dropdown} @demo-inviter-accel
:open:
```{code-cell}
ev = array([1, -0.75, 0.6, -0.4, 0])
A = triu(ones([5, 5]), 1) + diag(ev)    # triangular matrix, eigs on diagonal
```

我们从移位 $s=0.7$ 开始，它最接近特征值 0.6。

```{code-cell}
from scipy.linalg import solve
s = 0.7
x = ones(5)
y = solve(A - s * eye(5), x)
beta = x[0] / y[0] + s
print(f"latest estimate: {beta:.8f}")
```

注意，结果还没有更接近目标值 0.6。不过我们继续迭代（这里不必太在意归一化）。

```{code-cell}
s = beta
x = y / y[0]
y = solve(A - s * eye(5), x)
beta = x[0] / y[0] + s
print(f"latest estimate: {beta:.8f}")
```

目前仍看不出明显进展。不过再迭代几次，结果就会显著改善。

```{code-cell}
for k in range(4):
    s = beta
    x = y / y[0]
    y = solve(A - s * eye(5), x)
    beta = x[0] / y[0] + s
    print(f"latest estimate: {beta:.12f}")
```
``````

### 8.4 @section-krylov-subspace

(demo-subspace-unstable-python)=
``````{dropdown} @demo-subspace-unstable
:open:
首先，定义一个特征值已知的三角矩阵和一个随机向量 $b$。

```{code-cell}
ev = 10 + arange(1, 101)
A = triu(random.rand(100, 100), 1) + diag(ev)
b = random.rand(100)
```

接下来，我们逐步构造前十个 Krylov 矩阵，并在每次矩阵向量乘法后重新归一化。

```{code-cell}
Km = zeros([100, 30])
Km[:, 0] = b
for m in range(29):
    v = A @ Km[:, m]
    Km[:, m + 1] = v / norm(v)
```

现在，我们对维数逐渐增大的 Krylov 矩阵求解最小二乘问题，并记录每种情形下的残差。

```{code-cell}
from numpy.linalg import lstsq
resid = zeros(30)
resid[0] = norm(b)
for m in range(1, 30):
    z = lstsq(A @ Km[:, :m], b, rcond=None)[0]
    x = Km[:, :m] @ z
    resid[m] = norm(b - A @ x)
```

线性方程组的近似解起初呈现平滑的线性收敛，但找到几位有效数字后，收敛便停滞了。

```{code-cell}
semilogy(range(30), resid, "-o")
xlabel("$m$"),  ylabel("$\\| b-Ax_m \\|$")
title(("Residual for linear systems"));
```
``````

(demo-subspace-arnoldi-python)=
``````{dropdown} @demo-subspace-arnoldi
:open:
这里再次给出 @demo-subspace-unstable 中的线性方程组。

```{code-cell}
ev = 10 + arange(1, 101)
A = triu(random.rand(100, 100), 1) + diag(ev)
b = random.rand(100);
```

我们可以用 $\mathbf{b}$ 作为 Arnoldi 迭代的初始向量。

```{code-cell}
Q, H = FNC.arnoldi(A, b, 30)
print("Q has size", Q.shape)
print("H has size", H.shape)
```

下面验证恒等式 @arnoldimat。

```{code-cell}
from numpy.linalg import norm
should_be_near_zero = norm(A @ Q[:, :20] - Q[:, :21] @ H[:21, :20])
print(should_be_near_zero)
```
在 @demo-subspace-unstable 中，我们用 Krylov 矩阵把线性方程组投影到 Krylov 子空间，但残差始终无法降到约 $10^{-4}$ 以下。Arnoldi 基则为我们提供了一种在该子空间中稳定计算的方法，从而得到更好的结果。

```{code-cell}
z, _, _, _ = linalg.lstsq(A @ Q, b)
x = Q @ z
resid_norm = norm(b - A @ x)
print(f"residual norm: {resid_norm:.2e}")
```
``````

### 8.5 @section-krylov-gmres

(demo-gmres-intro-python)=
``````{dropdown} @demo-gmres-intro
:open:
我们定义一个特征值已知的三角矩阵，并取一个随机向量 $\mathbf{b}$。

```{code-cell}
ev = 10 + arange(1, 101)
A = triu(random.rand(100, 100), 1) + diag(ev)
b = random.rand(100)
```

我们不再构造 Krylov 矩阵，而是用 Arnoldi 迭代生成与之等价的正交归一向量。

```{code-cell}
Q, H = FNC.arnoldi(A, b, 60)
print(H[:5, :5])
```

我们用 Arnoldi 基求解定义 GMRES 迭代近似的最小二乘问题。

```{code-cell}
from numpy.linalg import lstsq
resid = zeros(61)
resid[0] = norm(b)
for m in range(1, 61):
    s = hstack([norm(b), zeros(m)])
    z = lstsq(H[: m + 1, :m], s, rcond=None)[0]
    x = Q[:, :m] @ z
    resid[m] = norm(b - A @ x)
```

这些近似平稳收敛，几乎一直达到机器精度。

```{code-cell}
semilogy(range(61), resid, "-o")
xlabel("$m$"),  ylabel("$\| b-Ax_m \|$")
title("Residual for GMRES");
```
``````

(demo-gmres-restart-python)=
``````{dropdown} @demo-gmres-restart
:open:
下面的实验基于一个由偏微分方程离散化得到的矩阵。

```{code-cell}
d = 50;  n = d**2
A = FNC.poisson2d(d)
b = ones(n)
spy(A);
```

```{index} ! Python; gmres
```

我们比较不重启的 GMRES 与采用三种不同重启阈值的 GMRES。这里使用 `scipy.sparse.linalg` 中的 `gmres`，因为我们的简单实现不支持重启。此外，我们还用了一个技巧，在算法运行时累积残差范数向量。

```{code-cell}
from scipy.sparse.linalg import gmres
ctr = lambda rvec: resid.append(norm(rvec))
resid = [1.]
x, flag = gmres(A, b, restart=None, rtol=1e-8, atol=1e-14, maxiter=120, callback=ctr)
semilogy(resid); 
xlabel("$m$"), ylabel("residual norm")
title(("Convergence of unrestarted GMRES"));
```

```{code-cell}
maxit = 120
rtol = 1e-8
restarts = [maxit, 20, 40, 60]
hist = lambda rvec: resid.append(norm(rvec))
for r in restarts:
    resid = [1.]
    x, flag = gmres(A, b, restart=r, rtol=rtol, atol=1e-14, maxiter=maxit, callback=hist)
    semilogy(resid)

ylim(1e-8, 2)
legend(["none", "20", "40", "60"])
title(("Convergence of restarted GMRES"));
```

“纯”GMRES 曲线最低。其他所有曲线在第一次重启之前都与它重合。减小重启值通常会使每次迭代的收敛效果变差，但每次迭代所需的时间也会缩短。

``````
### 8.6 @section-krylov-minrescg

(demo-minrescg-indefinite-python)=
``````{dropdown} @demo-minrescg-indefinite
:open:
下面的矩阵是不定的。

```{code-cell}
from numpy.linalg import eig
import scipy.sparse as sp
A = FNC.poisson2d(10) - 20*sp.eye(100)
ev, _ = eig(A.todense())
num_negative_ev = sum(ev < 0)
print(f"There are {sum(ev < 0)} negative and {sum(ev > 0)} positive eigenvalues")
```

我们可以根据 {numref}`定理 {number} <theorem-minrescg-indefinite>` 计算相关量。

```{code-cell}
m, M = min(-ev[ev < 0]), max(-ev[ev < 0])
kappa_minus = M / m
m, M = min(ev[ev > 0]), max(ev[ev > 0])
kappa_plus = M / m
S = sqrt(kappa_plus * kappa_minus)
rho = sqrt((S - 1) / (S + 1))
print(f"Condition numbers: {kappa_minus:.2e}, {kappa_plus:.2e}")
print(f"Convergence rate: {rho:.3f}")
```

由于 {eq}`minres-conv` 中的迭代次数 $m$ 被减半，线性收敛的收敛率常数就是该数的平方根，因此它会更接近 1。

现在，我们用 MINRES 求解以该矩阵为系数矩阵的线性方程组，并将观察到的收敛情况与定理给出的上界进行比较。

```{index} ! Python; minres
```

```{code-cell}
from scipy.sparse.linalg import minres
b = random.rand(100)
resid = [norm(b)]
hist = lambda x: resid.append(norm(b - A @ x))
x, flag = minres(A, b, rtol=1e-8, maxiter=1000, callback=hist)
```

```{code-cell}
:tags: [hide-input]
semilogy(resid, ".-");
upper = norm(b) * rho**arange(len(resid))
semilogy(upper, "k--")
xlabel("$m$"),  ylabel("residual norm")
legend(["MINRES", "upper bound"], loc="lower left")
title("Convergence of MINRES");
```

这里的上界显得比较保守，尤其是在后几步迭代中。不过，可以看到收敛过程有一段缓慢的线性收敛阶段，与该上界十分接近。
``````

(demo-minrescg-converge-python)=
``````{dropdown} @demo-minrescg-converge
:open:
我们将在一些准随机的对称正定问题上比较 MINRES 和 CG。第一个矩阵的条件数为 100。

```{code-cell}
n = 5000
density = 0.001
A = FNC.sprandsym(n, density, rcond=1e-2)
x = arange(1, n+1) / n
b = A @ x 
```

```{index} ! Python; cg, Python; minres
```

现在，我们分别应用这两种方法，并比较系统残差的收敛情况。这里使用的是从 `scipy.sparse.linalg` 导入的实现。

```{code-cell}
from scipy.sparse.linalg import cg, minres
hist = lambda x: resid.append(norm(b - A @ x))

resid = [norm(b)]
xMR, flag = minres(A, b, rtol=1e-12, maxiter=100, callback=hist)
semilogy(array(resid) / norm(b), label="MINRES")

resid = [norm(b)]
xCG, flag = cg(A, b, rtol=1e-12, maxiter=100, callback=hist)
semilogy(array(resid) / norm(b), label="CG")
xlabel("Krylov dimension $m$"), ylabel("$\\|r_m\\| / \\|b\\|$")
grid(),  legend(),  title("Convergence of MINRES and CG");
```

在这个例子中，两种方法几乎没有差别。例如，两者都在约 60 步迭代内将相对残差降至 $10^{-6}$。最终误差也相近。

```{code-cell}
print(f"MINRES error: {norm(xMR - x) / norm(x):.2e}")
print(f"CG error: {norm(xCG - x) / norm(x):.2e}")
```

接下来，我们将矩阵的条件数增大 25 倍。经验法则预测，所需迭代步数应增加约 5 倍；也就是说，达到 $10^{-6}$ 大约需要 300 步迭代。

```{code-cell}
A = FNC.sprandsym(n, density, rcond=1e-2 / 25)
x = arange(1, n+1) / n
b = A @ x 
```

```{code-cell}
:tags: [hide-input]
from scipy.sparse.linalg import cg, minres
hist = lambda x: resid.append(norm(b - A @ x))

resid = [norm(b)]
xMR, flag = minres(A, b, rtol=1e-12, maxiter=400, callback=hist)
semilogy(array(resid) / norm(b), label="MINRES")

resid = [norm(b)]
xCG, flag = cg(A, b, rtol=1e-12, maxiter=400, callback=hist)
semilogy(array(resid) / norm(b), label="CG")
xlabel("Krylov dimension $m$"), ylabel("$\\|r_m\\| / \\|b\\|$")
grid(),  legend(),  title("Convergence of MINRES and CG")

print(f"MINRES error: {norm(xMR - x) / norm(x):.2e}")
print(f"CG error: {norm(xCG - x) / norm(x):.2e}")
```

两种方法在初期都有一段超线性收敛阶段，因此实际完成迭代所需的步数略少于按 5 倍估算的结果：{numref}`Theorem {number} <theorem-minrescg-converge>` 给出的是上界，不一定能准确估计实际情况。
``````

### 8.7 @section-krylov-matrixfree

(demo-matrixfree-blur-python)=
``````{dropdown} @demo-matrixfree-blur
:open:
我们使用一张现成的测试图像。

```{code-cell}
from skimage import data as testimages
from skimage.color import rgb2gray
img = getattr(testimages, "coffee")()
X = rgb2gray(img)
imshow(X, cmap="gray");
```

我们定义一维三对角模糊矩阵。

```{code-cell}
import scipy.sparse as sp
def blurmatrix(d):
    data = [[0.25] * (d-1), [0.5] * d, [0.25] * (d-1)]
    return sp.diags(data, [-1, 0, 1], shape=(d, d))

m, n = X.shape
B = blurmatrix(m)
C = blurmatrix(n)
```

最后，我们展示在每个方向上重复模糊 $k=12$ 次后的结果。

```{code-cell}
from scipy.sparse.linalg import matrix_power
blur = lambda X: matrix_power(B, 12) @ X @ matrix_power(C, 12)

imshow(blur(X), cmap="gray")
title("Blurred image");
```
``````

(demo-matrixfree-deblur-python)=
``````{dropdown} @demo-matrixfree-deblur
:open:
我们重复前面的过程，将原始图像 $\mathbf{X}$ 模糊处理，得到 $\mathbf{Z}$。

```{code-cell}
:tags: [hide-cell]

img = getattr(testimages, "coffee")()
X = rgb2gray(img)
m, n = X.shape

import scipy.sparse as sp
def blurmatrix(d):
    data = [[0.25] * (d-1), [0.5] * d, [0.25] * (d-1)]
    return sp.diags(data, [-1, 0, 1], shape=(d, d))
B = blurmatrix(m)
C = blurmatrix(n)

from scipy.sparse.linalg import matrix_power
blur = lambda X: matrix_power(B, 12) @ X @ matrix_power(C, 12)
```

```{code-cell}
Z = blur(X)
imshow(Z, cmap="gray")
title("Blurred image");
```

现在，假设 $\mathbf{X}$ 未知，而我们希望根据 $\mathbf{Z}$ 将其恢复出来。首先需要构造在向量表示与矩阵表示之间转换的函数。

```{code-cell}
from scipy.sparse.linalg import LinearOperator
vec = lambda Z: Z.reshape(m * n)
unvec = lambda z: z.reshape(m, n)
xform = lambda x: vec(blur(unvec(x)))
```

```{index} ! Python; LinearOperator
```

现在，我们把这个三步模糊变换声明为一个 `LinearOperator`，并同时提供图像向量形式的大小。

```{code-cell}
T = LinearOperator((m * n, m * n), matvec=xform)
```

模糊算子都是对称的，因此我们对复合模糊变换 `T` 使用 `minres`。

```{code-cell}
from scipy.sparse.linalg import gmres
y, flag = gmres(T, vec(Z), rtol=1e-5, maxiter=50)
Y = unvec(maximum(0, minimum(1, y)))


subplot(1, 2, 1),  imshow(X, cmap="gray")
axis("off"),  title("Original")
subplot(1, 2, 2),  imshow(Y, cmap="gray")
axis("off"),  title("Deblurred");
```
``````

### 8.8 @section-krylov-precond

(demo-precond-diagonal-python)=
``````{dropdown} @demo-precond-diagonal
:open:
下面给出一个求解偏微分方程时得到的对称正定矩阵。

```{code-cell}
from scipy.sparse import sparray
import rogues
A = rogues.wathen(60, 60)
n = A.shape[0]
print(f"Matrix is {n} x {n} with {A.nnz} nonzeros")
```

有一种简便方法，可以将 $\mathbf{A}$ 的对角元素或任意其他向量用作对角预条件器。

```{code-cell}
import scipy.sparse as sp
prec = sp.diags(1 / A.diagonal(), 0)
```

现在，我们比较使用和不使用预条件器时的 CG。

```{code-cell}
:tags: [hide-input]

from scipy.sparse.linalg import cg
b = ones(n)
hist = lambda x: resid.append(norm(b - A @ x))
resid = [norm(b)]
start = timer()
x, _ = cg(A, b, rtol=1e-4, maxiter=200, callback=hist)
print(f"No preconditioner: Finished in {timer() - start:.2f} sec")
resid_plain = resid.copy()
resid = [norm(b)]
start = timer()
x, _ = cg(A, b, rtol=1e-4, maxiter=200, M=prec, callback=hist)
print(f"Diagonal preconditioner: Finished in {timer() - start:.2f} sec")
resid_prec = resid.copy()

semilogy(resid_plain, label="no preconditioner")
semilogy(resid_prec, label="diagonal preconditioner")
xlabel("iteration"), ylabel("residual norm")
legend(),  title("Convergence of CG with and without preconditioning");
```

对角预条件器显著减少了迭代次数和运行时间。
``````

(demo-precond-gmres-python)=
``````{dropdown} @demo-precond-gmres
:open:
下面给出一个随机非对称矩阵。

```{code-cell}
import scipy.sparse as sp
n = 8000
A = 2.8 * sp.eye(n) + sp.rand(n, n, 0.002)
```

不使用预条件器，GMRES 也能求解以该矩阵为系数矩阵的线性系统。

```{code-cell}
from scipy.sparse.linalg import gmres

b = random.rand(n)
hist = lambda rvec: resid.append(norm(rvec))
resid = [1.]

start = timer()
x, flag = gmres(A, b, maxiter=300, rtol=1e-10, restart=50, callback=hist)
print(f"time for plain GMRES: {timer() - start:.3f} sec")
resid_plain = resid.copy()
```

```{index} ! Python; spilu
```

下面这个不完全 LU 分解版本会丢弃所有足够小的数值（即将它们置为零），从而控制分解因子中非零元素的数量。

```{code-cell}
from scipy.sparse.linalg import spilu
iLU = spilu(A, drop_tol=0.2)
print(f"Factors have {iLU.nnz} nonzeros, while A has {A.nnz}")
```

得到的结果并不是原矩阵的精确分解。不过，它足以作为预条件器中的近似逆矩阵。

```{code-cell}
from scipy.sparse.linalg import LinearOperator
prec = LinearOperator((n, n), matvec=lambda y: iLU.solve(y))

resid = [1.];  start = timer()
x, flag = gmres(A, b, M=prec, maxiter=300, rtol=1e-10, restart=50, callback=hist)
print(f"time for preconditioned GMRES: {timer() - start:.3f} sec")
resid_prec = resid
```

```{code-cell}
:tags: [hide-input]
semilogy(resid_plain, label="no prec.")
semilogy(resid_prec, label="iLU prec.")
xlabel("iteration number"),  ylabel("residual norm")
legend()
title("GMRES convergence compared");
``` 
``````