---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 8 章

## 函数

(function-poweriter-matlab)=
``````{dropdown} 幂迭代
:open:
```{literalinclude} FNC-matlab/poweriter.m
:language: matlab
:linenos: true
```
``````

(function-inviter-matlab)=
``````{dropdown} 反幂迭代
:open:
```{literalinclude} FNC-matlab/inviter.m
:language: matlab
:linenos: true
```
``````

(function-arnoldi-matlab)=
``````{dropdown} 阿诺尔迪迭代
:open:
```{literalinclude} FNC-matlab/arnoldi.m
:language: matlab
:linenos: true
```
``````

(function-gmres-matlab)=
``````{dropdown} GMRES
:open:
```{literalinclude} FNC-matlab/arngmres.m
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

### 8.1 @section-krylov-structure

(demo-structure-sparse-matlab)=
``````{dropdown} @demo-structure-sparse
:open:
这里，我们从[数据文件](https://raw.github.com/fncbook/fnc/master/matlab/roswelladj.mat)中载入一个含有 2790 个节点的图的邻接矩阵。每个节点代表一个提及新墨西哥州罗斯威尔市的网页，边则代表网页之间的链接。（感谢帕纳约蒂斯·察帕拉斯和多伦多大学公开这份数据。）

```{code-cell}
load roswelladj
a = whos('A')
```

```{index} ! MATLAB; nnz
```
我们可以将 $\mathbf{A}$ 的非零元个数除以元素总数，定义为它的稠密度。
```{tip}
:class: dropdown
使用 `nnz` 统计稀疏矩阵中的非零元个数。
```

```{code-cell}
sz = size(A);  n = sz(1);
density = nnz(A) / prod(sz)
```

使用 `whos` 可以查看任意变量占用的计算机内存。我们可以借此比较稀疏表示与对应的稠密表示所需的存储空间；稠密表示需要存储所有元素，无论元素是否为零。

```{code-cell}
F = full(A);
f = whos('F');
storage_ratio = f.bytes / a.bytes
```

使用稀疏形式计算矩阵-向量乘积也快得多，因为运算会跳过结构零元。

```{code-cell}
x = randn(n,1);
tic, for i = 1:200, A*x; end
sparse_time = toc
```

```{code-cell}
tic, for i = 1:200, F*x; end
dense_time = toc
```

不过，MATLAB 的稀疏存储格式按列组织。对行进行操作，可能比对列进行类似操作耗时得多。

```{code-cell}
v = A(:, 1000);
tic, for i = 1:n, A(:, i) = v; end
column_time = toc
r = v';
tic, for i = 1:n, A(i, :) = r; end
row_time = toc
``````

(demo-structure-fill-matlab)=
``````{dropdown} @demo-structure-fill
:open:

Here is the adjacency matrix of a graph representing a small-world network, featuring connections to neighbors and a small number of distant contacts.

```{code-cell}
load smallworld.mat
G = graph(A);
plot(G, nodecolor='r')
```

由于每个节点只与相对较少的其他节点相连，邻接矩阵相当稀疏。

```{code-cell}
spy(A)
```

根据 {numref}`定理 {number} <theorem-insight-adjmat>`，$\mathbf{A}^k$ 的元素表示节点对之间长度为 $k$ 的游走条数，这类似于社交网络中的“相隔 *k* 度”。随着 $k$ 增大，$\mathbf{A}^k$ 的稠密度也会增大。

```{code-cell}
clf
tiledlayout(2, 2)
for k = [2, 3, 4, 6]
    nexttile
    spy(A^k)
    title(sprintf("A^{%d}", k))
end
```
``````

(demo-structure-sparseband-matlab)=
``````{dropdown} @demo-structure-sparseband 
:open:

```{index} ! MATLAB; spdiags
```

`spdiags` 函数根据各条对角线上的元素创建稀疏矩阵。主对角线编号为 0；其右上方的对角线编号为正数，左下方的对角线编号为负数。

```{code-cell}
n = 50;
n = 50;
% Put constant values on 3 diagonals
A = spdiags([n, 1, 0.1], [-3, 0, 5], n, n);
% Put other values on 1st superdiagonal
A = spdiags(-(0:n-1)', 1, A);
full(A(1:7, 1:7))
```

```{index} ! MATLAB; sparse
```

不选主元时，LU 分解因子的下带宽和上带宽与原矩阵相同。
```{tip}
:class: dropdown
`sparse` 函数可以将任意矩阵转换为稀疏形式。不过，通常直接构造稀疏矩阵更好，因为标准形式的矩阵可能无法装入内存。
```

```{code-cell}
[L, U] = lufact(A);
clf
subplot(1, 2, 1), spy(L), title('L')
subplot(1, 2, 2), spy(U), title(('U'));
```

但是，如果引入行主元选取，带状结构可能会扩展，也可能被破坏。

```{code-cell}
[L, U, p] = plufact(A);
subplot(1, 2, 1), spy(L(p, :)), title('L')
subplot(1, 2, 2), spy(U), title(('U'));
```
``````

(demo-structure-linalg-matlab)=

``````{dropdown} @demo-structure-linalg
:open:

下面的代码生成一个特征值预先指定的随机稀疏矩阵。

```{code-cell}
n = 4000;
density = 4e-4;
lambda = 1 ./ (1:n);
A = sprandsym(n, density, lambda);
clf,  spy(A)
title('Sparse symmetric matrix')  
```

```{index} ! MATLAB; eigs
```

`eigs` 函数用于求满足某种条件的少数几个特征值。首先，我们求模最大的 5 个特征值（模可以是复数模）。

```{code-cell}
[V, D] = eigs(A, 5);    % largest magnitude
1 ./ diag(D)            % should be 1, 2, 3, 4, 5
```

现在，我们求复平面上距离 0.03 最近的 4 个特征值。

```{code-cell}
[V, D] = eigs(A, 4, 0.03);    % closest to 0.03
diag(D)
```

```{index} MATLAB; \\
```

如果对矩阵没有更多了解，就很难预测求解稀疏线性方程组所需的时间。不过，求解时间通常会比同一问题的稠密版本快几个数量级。

```{code-cell}
x = 1 ./ (1:n)';  
b = A * x;
tic, sparse_err = norm(x - A\b), sparse_time = toc
```

```{code-cell}
F = full(A);
tic, dense_err = norm(x - F\b), dense_time = toc
```
``````

### 8.2 @section-krylov-power

(demo-power-one-matlab)=
``````{dropdown} @demo-power-one
:open:
这里选取一个 5×5 的幻方矩阵和一个随机 5 维向量。

```{code-cell}
A = magic(5) / 65;
x = randn(5, 1);
```

进行一次矩阵—向量乘法，看不出什么规律。

```{code-cell}
y = A * x
```

重复进行乘法，仍然看不出什么明显的规律。

```{code-cell}
z = A * y
```

但是，如果我们不断重复矩阵—向量乘法，就会出现一个奇妙的现象：$\mathbf{A} \mathbf{x} \approx \mathbf{x}$。

```{code-cell}
for j = 1:8
    x = A * x;
end
[x, A * x]
```

无论初始向量是什么，似乎都会出现这种现象。

```{code-cell}
x = randn(5, 1);
for j = 1:8
    x = A * x;
end
[x, A * x]
```
``````

(demo-power-iter-matlab)=
``````{dropdown} @demo-power-iter
:open:
我们将在一个 $5\times 5$ 矩阵上试验幂迭代。这个矩阵的特征值已指定，且主特征值为 1。

```{code-cell}
ev = [1, -0.75, 0.6, -0.4, 0];
% Make a triangular matrix with eigenvalues on the diagonal.
A = triu(ones(5, 5), 1) + diag(ev);
```

我们运行幂迭代 60 次。主特征值的最佳估计是第一个输出的最后一项。

```{code-cell}
[beta, x] = poweriter(A, 60);
format long
beta(1:12)
```

我们用误差的对数—线性图来检查是否线性收敛。

```{code-cell}
err = 1 - beta;
clf,  semilogy(abs(err), '.-')
title('Convergence of power iteration')
xlabel('k'),  ylabel(('|\lambda_1 - \beta_k|'));
```

渐近趋势似乎是一条直线，这与线性收敛相符。为了估计收敛速率，我们考察收敛曲线线性部分中相邻两次误差的比值。前两个特征值的比值应当与观测到的收敛速率一致。

```{code-cell}
theory = ev(2) / ev(1)
observed = err(40) / err(39)
```

注意，误差在每次迭代中都应改变符号。这些符号交替变化，会使估计值在精确值附近振荡。

```{code-cell}
beta(26:29)
```

在实际问题中，我们不知道算法应当求出的精确特征值。这时，我们会像下面的图那样，根据最终得到的 $\beta$ 来计算误差。

```{code-cell}
err = beta(end) - beta(1:end-1);
semilogy(abs(err), '.-')
title('Convergence of power iteration')
xlabel('k'),  ylabel(('|\beta_{60} - \beta_k|'));
```

直到最后几次迭代，结果都非常相似；这时参考值精度有限的问题开始显现。也就是说，虽然它能很好地估计 $\lambda_1$，但用它来估计与之接近的近似值的误差，效果就没那么好了。
``````


### 8.3 @section-krylov-inviter

(demo-inviter-conv-matlab)=
``````{dropdown} @demo-inviter-conv
:open:
我们构造一个 $5\times 5$ 的三角矩阵，并在对角线上指定特征值。

```{code-cell}
ev = [1, -0.75, 0.6, -0.4, 0];
A = triu(ones(5, 5), 1) + diag(ev);
```

我们取位移 $s=0.7$，运行反幂迭代。结果应当收敛到最接近 0.7 的特征值；在这里，我们知道它是 0.6。

```{code-cell}
s = 0.7;
[beta, x] = inviter(A, s, 30);
format short
beta(1:10)
```

收敛速度仍然是线性的。

```{code-cell}
err = 0.6 - beta;
semilogy(abs(err),'.-')
title('Convergence of inverse iteration')
xlabel('k'), ylabel(('|\lambda_j - \beta_k|'));
```

我们重新排列特征值，以满足 {eq}`shiftorder`。
```{tip}
:class: dropdown
`sort` 的第二个输出给出索引排列，可用于对给定向量排序。
```

```{code-cell}
[~, idx] = sort(abs(ev - s));
ev = ev(idx)
```

现在可以很容易地比较理论收敛率与观测到的线性收敛率。

```{code-cell}
theoretical_rate = (ev(1) - s) / (ev(2) - s)
observed_rate = err(26) / err(25)
```
``````

(demo-inviter-accel-matlab)=
``````{dropdown} @demo-inviter-accel
:open:
```{code-cell}
ev = [1, -0.75, 0.6, -0.4, 0];
A = triu(ones(5, 5), 1) + diag(ev);
```

我们从移位量 $s=0.7$ 开始，它最接近特征值 0.6。

```{code-cell}
s = 0.7;
x = ones(5, 1);
y = (A - s * eye(5)) \ x;
beta = 1 / (x' * y) + s
```

注意，结果还没有更接近目标值 0.6。不过我们继续迭代（这里不必过分计较归一化）。

```{code-cell}
s = beta;
x = y / norm(y);
y = (A - s * eye(5)) \ x;
beta = 1 / (x' * y) + s
```

看起来仍然没有多大进展。不过再迭代几次，结果就会显著改善。

```{code-cell}
format long
for k = 1:4
    s = beta;
    x = y / norm(y);
    y = (A - s * eye(5)) \ x;
    beta = 1 / (x' * y) + s
end
```
``````

### 8.4 @section-krylov-subspace

(demo-subspace-unstable-matlab)=
``````{dropdown} @demo-subspace-unstable
:open:
首先，我们定义一个已知特征值的上三角矩阵 $\mathbf{A}$，以及一个随机向量 $\mathbf{b}$。

```{code-cell}
lambda = 10 + (1:100);
A = diag(lambda) + triu(rand(100), 1); 
b = rand(100, 1);
```

接下来，我们迭代构造前十个 Krylov 矩阵。为避免各列的范数呈指数增长，我们在构造过程中对它们进行归一化。至少从理论上说，这不会影响 Krylov 矩阵的列空间。

```{code-cell}
Km = b;
for m = 1:29      
    v = A * Km(:, m);
    Km(:, m+1) = v / norm(v);
end
```

现在，我们针对维数逐渐增加的 Krylov 矩阵求解最小二乘问题，并记录每种情况下的残差。

```{code-cell}
warning off  
resid = zeros(30, 1);
for m = 1:30  
    z = (A * Km(:, 1:m)) \ b;
    x = Km(:, 1:m) * z;
    resid(m) = norm(b - A * x);
end
```

线性方程组的近似解起初呈现平滑的线性收敛，但找到几位有效数字后，收敛就停滞了。

```{code-cell}
clf
semilogy(resid, '.-')
xlabel('m'),  ylabel('|| b-Ax_m ||')
set(gca,'ytick',10.^(-6:2:0))
axis tight, title('Residual for linear systems') 
```
``````

(demo-subspace-arnoldi-matlab)=
``````{dropdown} @demo-subspace-arnoldi
:open:
这里再次给出 @demo-subspace-unstable 中的线性方程组。

```{code-cell}
lambda = 10 + (1:100);
A = diag(lambda) + triu(rand(100), 1); 
b = rand(100, 1);
```

我们可以用 $\mathbf{b}$ 作为 Arnoldi 迭代的初始向量。 

```{code-cell}
[Q, H] = arnoldi(A, b, 30);
disp(sprintf("Q is %d by %d", size(Q)))
disp(sprintf("H is %d by %d", size(H)))
```

下面验证恒等式 @arnoldimat。

```{code-cell}
should_be_near_zero = norm(A * Q(:, 1:20) - Q(:, 1:21) * H(1:21, 1:20))
```
在 @demo-subspace-unstable 中，我们利用 Krylov 矩阵将线性方程组投影到 Krylov 子空间，但残差始终难以降到约 $10^{-4}$ 以下。Arnoldi 基则为我们提供了在该子空间中稳定计算的方法，从而得到更好的结果。

```{code-cell}
z = (A * Q) \ b;
x = Q * z;
resid_norm = norm(b - A * x)
```
``````

### 8.5 @section-krylov-gmres

(demo-gmres-intro-matlab)=
``````{dropdown} @demo-gmres-intro
:open:
我们定义一个特征值已知的三角矩阵，并取一个随机向量 $\mathbf{b}$。

```{code-cell}
lambda = 10 + (1:100);
A = diag(lambda) + triu(rand(100), 1); 
b = rand(100, 1);
```

我们不构造 Krylov 矩阵，而是用 Arnoldi 迭代生成等价的标准正交向量。

```{code-cell}
[Q, H] = arnoldi(A, b, 60);
```

我们用 Arnoldi 基来求解定义 GMRES 迭代值的最小二乘问题。

```{code-cell}
resid = norm(b);
for m = 1:60
    s = [norm(b); zeros(m, 1)];
    z = H(1:m+1, 1:m) \ s;
    x = Q(:, 1:m) * z;
    resid = [resid, norm(b - A * x)];
end
```

近似解平滑收敛，几乎一直达到机器精度。

```{code-cell}
clf
semilogy(resid,'.-')
xlabel('m'),  ylabel('|| b - Ax_m ||')
axis tight, title(('Residual for GMRES'));
```
``````

(demo-gmres-restart-matlab)=
``````{dropdown} @demo-gmres-restart
:open:
下面的实验基于一个由偏微分方程离散化得到的矩阵。

```{code-cell}
d = 50;
A = d^2 * gallery('poisson', d);
n = size(A, 1)
b = ones(n, 1);
clf,  spy(A)
```

```{index} ! MATLAB; gmres
```

我们比较不重启的 GMRES 与采用三种不同重启阈值的 GMRES。这里使用内置的 `gmres`，因为我们的简单实现不支持重启。

```{code-cell}
clf
restart = [120, 20, 40, 60];
for j = 1:4
    [~,~,~,~,rv] = gmres(A, b, restart(j), 1e-9,120 / restart(j));
    semilogy(0:length(rv) - 1, rv),  hold on
end
title('Convergence of restarted GMRES')
xlabel('m'),  ylabel('residual norm')
legend('no restart','every 20','every 40','every 60','location','southwest');
```

“纯” GMRES 对应的曲线最低。其他曲线在第一次重启之前都与它重合。减小重启值通常会使每次迭代的收敛效果变差，但每次迭代所需的时间也会缩短。

``````
### 8.6 @section-krylov-minrescg

(demo-minrescg-indefinite-matlab)=
``````{dropdown} @demo-minrescg-indefinite
:open:
下面的矩阵是不定矩阵。

```{code-cell}
A = (11 / pi)^2 * gallery('poisson', 10);
A = A - 20 * eye(100);
lambda = eig(full(A));
isneg = lambda < 0;
disp(sprintf("%d negative and %d positive eigenvalues", sum(isneg), sum(~isneg)))
```

我们可以根据 {numref}`定理 {number} <theorem-minrescg-indefinite>` 计算相关量。

```{code-cell}
m = min(-lambda(isneg));
M = max(-lambda(isneg));
kappa_minus = M / m;
m = min(lambda(~isneg));
M = max(lambda(~isneg));
kappa_plus = M / m;
S = sqrt(kappa_minus * kappa_plus);
rho = sqrt((S - 1) / (S + 1));
fprintf("convergence rate: %.3f", rho)
```

由于 {eq}`minres-conv` 中的迭代次数 $m$ 减半，线性收敛率常数就是这个数的平方根，因此它会更加接近 1。

现在，我们用这个矩阵求解一个线性系统，并将观察到的收敛情况与定理给出的上界进行比较。

```{index} ! MATLAB; minres
```

```{code-cell}
b = rand(100, 1);
[xMR, ~,~ , ~, residMR] = minres(A, b, 1e-10, 100);
relres = residMR / norm(b);
m = 0:length(relres) - 1;
clf,  semilogy(m, relres, '.-')
hold on
semilogy(m, rho .^ m, 'k--')
xlabel('m'),  ylabel('relative residual') 
title('Convergence of MINRES') 
legend('MINRES', 'upper bound', 'location', 'southwest');
```

这里的上界显得过于保守，尤其是在后期迭代中。不过，可以看到收敛过程中有一段缓慢的线性收敛阶段，并且与该上界非常接近。
``````

(demo-minrescg-converge-matlab)=
``````{dropdown} @demo-minrescg-converge
:open:
我们将在一些准随机对称正定（SPD）问题上比较 MINRES 和 CG。第一个矩阵的条件数为 100。

```{code-cell}
n = 5000;
density = 0.001;
A = sprandsym(n, density, 1e-2, 2);
```

我们生成一个解已知的线性系统。

```{code-cell}
x = (1:n)' / n;
b = A * x;
```

```{index} ! MATLAB; pcg
```

现在，我们分别应用这两种方法，并比较系统残差的收敛情况。

```{code-cell}
[xMR, ~, ~, ~, residMR] = minres(A, b, 1e-7, 100);
[xCG, ~, ~, ~, residCG] = pcg(A, b, 1e-7, 100);
M = length(residMR) - 1;
clf,  semilogy(0:M, residMR / norm(b), '.-')
M = length(residCG) - 1;
hold on,  semilogy(0:M, residCG / norm(b), '.-')
title('Convergence of MINRES and CG')
xlabel('Krylov dimension m')
ylabel('||r_m|| / ||b||')
legend('MINRES', 'CG');
```

这里两种方法的差别很小。接下来，我们将矩阵的条件数增大 25 倍。经验法则预测，所需迭代次数应增加约 5 倍。

```{code-cell}
A = sprandsym(n, density, 1e-2 / 25, 2);
b = A * x;
```

```{code-cell}
:tags: [hide-input]

[xMR, ~, ~, ~, residMR] = minres(A, b, 1e-7, 400);
[xCG, ~, ~, ~, residCG] = pcg(A, b, 1e-7, 400);
M = length(residMR) - 1;
clf,  semilogy(0:M, residMR / norm(b), '.-')
M = length(residCG) - 1;
hold on,  semilogy(0:M, residCG / norm(b), '.-')
title('Convergence of MINRES and CG')
xlabel('Krylov dimension m')
ylabel('||r_m|| / ||b||')
legend('MINRES', 'CG');
```

两种方法在初期都经历了超线性收敛阶段，因此完成计算所需的迭代次数略少于预测的 5 倍：{numref}`定理 {number} <theorem-minrescg-converge>` 给出的是上界，不一定是近似值。最终，两种方法都使残差减少到相同程度；MINRES 停止得更早，但误差略大。

``````

### 8.7 @section-krylov-matrixfree

(demo-matrixfree-blur-matlab)=
``````{dropdown} @demo-matrixfree-blur
:open:
我们使用一幅现成的测试图像。

```{code-cell}
load mandrill
[m, n] = size(X);
clf
imshow(X, [0, 255])
title('Original image')    % ignore this 
```

我们定义一维三对角模糊矩阵。

```{code-cell}
v = [1/4, 1/2, 1/4];
B = spdiags(v, -1:1, m, m);
C = spdiags(v, -1:1, n, n);
```

最后，我们展示在两个方向上分别重复模糊 $k=12$ 次的结果。

```{code-cell}
blur = @(X) B^12 * X * C^12;
imshow(blur(X), [0, 255])
title(('Blurred image'));
```
``````

(demo-matrixfree-deblur-matlab)=
``````{dropdown} @demo-matrixfree-deblur
:open:
我们重复前面的过程，将原始图像 $\mathbf{X}$ 模糊处理，得到 $\mathbf{Z}$。

```{code-cell}
:tags: hide-input
load mandrill
[m, n] = size(X);
v = [1/4, 1/2, 1/4];
B = spdiags(v, -1:1, m, m);
C = spdiags(v, -1:1, n, n);
blur = @(X) B^12 * X * C^12;
```

```{code-cell}
Z = blur(X);
clf,  imshow(Z, [0, 255])
title(("Blurred image"));
```

现在假设 $\mathbf{X}$ 未知，而我们希望从 $\mathbf{Z}$ 中恢复它。首先需要能够在向量表示和矩阵表示之间转换的函数。

```{code-cell}
vec = @(X) reshape(X,m*n,1);
unvec = @(x) reshape(x,m,n);
T = @(x) vec( blur(unvec(x)) );
```
模糊算子是对称的，因此我们对复合模糊变换 `T` 应用 `minres`。

```{code-cell}
y = gmres(T, vec(Z), 50, 1e-5);
Y = unvec(y);

subplot(121)
imshow(X, [0, 255])
title("Original")
subplot(122)
imshow(Y, [0, 255])
title(("Deblurred"));
```
``````

### 8.8 @section-krylov-precond

(demo-precond-diagonal-matlab)=
``````{dropdown} @demo-precond-diagonal
:open:
下面给出一个由求解偏微分方程得到的对称正定（SPD）矩阵。

```{code-cell}
A = gallery("wathen", 60, 60);
n = size(A, 1);
clf,  spy(A)
```

一种简便的方法是将 $\mathbf{A}$ 的对角元素或其他任意向量用作对角预条件器。

```{code-cell}
M = spdiags(diag(A), 0, n, n);
```

现在，我们比较使用预条件器和不使用预条件器时的 MINRES。

```{code-cell}
:tags: hide-input

b = ones(n, 1);
[x, ~, ~, ~, resid_plain] = minres(A, b, 1e-10, 400);
clf,  semilogy(resid_plain)
xlabel('iteration number'), ylabel('residual norm')
title('Unpreconditioned MINRES')

[x, ~, ~, ~, resid_prec] = minres(A, b, 1e-10, 400, M);
hold on,  semilogy(resid_prec)
title('Precondtioned MINRES')
legend('no prec.', 'with prec.');
```

对角预条件器显著减少了迭代次数。它对总耗时的影响则没有那么明显，不过这里的问题规模不大。

``````

(demo-precond-gmres-matlab)=
``````{dropdown} @demo-precond-gmres
:open:
这里给出一个随机非对称矩阵。

```{code-cell}
n = 8000;
A = speye(n) + sprand(n, n, 0.00035);
```

不使用预条件器时，重启 GMRES 的进展很慢。

```{code-cell}
b = rand(n, 1);
[x, ~, ~, ~, resid_plain] = gmres(A, b, 50, 1e-10, 3);  % restart at 50
format short e
resid_plain(1:30:end)
```

```{index} ! MATLAB; ilu
```

这个版本的不完全 LU 分解直接禁止因子中出现填充，因此近似因子的稀疏模式与原矩阵保持一致。

```{code-cell}
[L, U] = ilu(A);
clf
subplot(121), spy(L)
title('L')
subplot(122), spy(U)
title('U')
disp(sprintf("There are %d nonzeros in A", nnz(A)))
```

它并不会得到 $\mathbf{A}$ 的精确分解。

```{code-cell}
norm( full(A - L * U) )  
```

实际使用的预条件矩阵是 $\mathbf{M}=\mathbf{L}\mathbf{U}$。不过，`gmres` 函数允许分别给出这两个因子来设置预条件器。

```{code-cell}
[x, ~, ~, ~, resid_prec] = gmres(A, b, [], 1e-10, 300, L, U);
```

预条件器显著减少了所需的迭代次数。

```{code-cell}
clf, semilogy(resid_plain)
hold on, semilogy(resid_prec)
xlabel('iteration number'), ylabel('residual norm')
title('Precondtioned GMRES ')
legend('no preconditioner', 'with preconditioner');
```
``````
