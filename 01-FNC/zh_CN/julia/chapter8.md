---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 8 章

## 函数

(function-poweriter-julia)=
``````{dropdown} 幂迭代
:open:
```{literalinclude} FNCFunctions/src/chapter08.jl
:filename: poweriter.jl
:start-after: # begin poweriter
:end-before: # end poweriter
:language: julia
:linenos: true
```
``````

(function-inviter-julia)=
``````{dropdown} 逆迭代
:open:
```{literalinclude} FNCFunctions/src/chapter08.jl
:filename: inviter.jl
:start-after: # begin inviter
:end-before: # end inviter
:language: julia
:linenos: true
```
``````

(function-arnoldi-julia)=
``````{dropdown} Arnoldi 迭代
:open:
```{literalinclude} FNCFunctions/src/chapter08.jl
:filename: arnoldi.jl
:start-after: # begin arnoldi
:end-before: # end arnoldi
:language: julia
:linenos: true
```
``````

(function-gmres-julia)=
``````{dropdown} GMRES
:open:
```{literalinclude} FNCFunctions/src/chapter08.jl
:filename: gmres.jl
:start-after: # begin gmres
:end-before: # end gmres
:language: julia
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: remove-cell
1+10
include("FNC_init.jl")
```

### 8.1 @section-krylov-structure

(demo-structure-sparse-julia)=
``````{dropdown} @demo-structure-sparse
:open:

```{tip}
标准库中的 `SparseArrays` 包提供了处理稀疏矩阵的 Julia 函数。
```

这里，我们载入一个图的邻接矩阵。该图有 2790 个节点，数据来自一个[数据文件](https://raw.github.com/fncbook/fnc/master/julia/roswell.jld2)。每个节点代表一个提及新墨西哥州罗斯韦尔市的网页，边则表示网页之间的链接。（感谢 Panayiotis Tsaparas 和多伦多大学公开这些数据。）

```{code-cell}
using SparseArrays, JLD2
@load "roswell.jld2" A;      # file is on the book's website
```

```{index} ! Julia; nnz
```
我们可以将 $\mathbf{A}$ 的密度定义为非零元素的个数除以元素总数。
```{tip}
:class: dropdown
使用 `SparseArrays` 中的 `nnz` 统计稀疏矩阵的非零元素个数。
```

```{code-cell}
m, n = size(A)
@show density = nnz(A) / (m * n);
```

```{index} ! Julia; summarysize
```

可以使用 `summarysize` 查看任意变量占用的计算机内存。我们可以用它比较稀疏表示与对应稠密表示所需的空间；稠密表示需要存储所有元素，无论元素是否为零。

```{code-cell}
F = Matrix(A)
Base.summarysize(F) / Base.summarysize(A)
```

如你所见，稀疏表示节省的存储空间非常可观。使用稀疏形式计算矩阵-向量乘积也快得多，因为涉及结构零的运算会被跳过。

```{code-cell}
x = randn(n)
A * x;   # make sure * is loaded and compiled
@elapsed for i in 1:300
    A * x
end
```

```{code-cell}
F * x;
@elapsed for i in 1:300
    F * x
end
```
``````

(demo-structure-fill-julia)=
``````{dropdown} @demo-structure-fill
:open:
```{index} ! Julia; sprandsym
```

下面给出一个小世界网络的图的邻接矩阵。图中每个节点都与邻近节点相连，另外还有少量连接通向远处节点。

```{code-cell}
using GraphRecipes
@load "smallworld.jld2" A
graphplot(A, linealpha=0.5)
```

由于每个节点只与相对较少的其他节点相连，邻接矩阵相当稀疏。

```{code-cell}
spy(A, title="Nonzero locations", m=2, color=:blues)
```

根据 {numref}`定理 {number} <theorem-insight-adjmat>`，$\mathbf{A}^k$ 的元素给出各节点对之间长度为 $k$ 的游走数，这类似于社交网络中的“*k* 度分隔”。随着 $k$ 增大，$\mathbf{A}^k$ 的稠密程度也会提高。

```{code-cell}
plt = plot(layout=(1, 3), legend=:none, size=(600, 240))
for k in 2:4
    spy!(A^k;
        subplot=k - 1, color=:blues,
        title=latexstring("\\mathbf{A}^$k"))
end
plt
```
``````

(demo-structure-sparseband-julia)=
``````{dropdown} @demo-structure-sparseband
:open:

```{index} ! Julia; spdiagm
```

`spdiagm` 函数根据给定的对角线元素创建稀疏矩阵。主对角线或中央对角线的编号为零；其右上方的对角线编号为正，其左下方的对角线编号为负。

```{code-cell}
n = 50;
A = spdiagm(-3 => fill(n, n - 3),
    0 => ones(n),
    1 => -(1:n-1),
    5 => fill(0.1, n - 5))
Matrix(A[1:7, 1:7])
```

```{index} ! Julia; sparse
```

不进行主元选取时，LU 分解因子的下带宽和上带宽与原矩阵相同。

```{tip}
:class: dropdown
`sparse` 函数可以将任意矩阵转换为稀疏形式。但通常最好直接构造稀疏矩阵，因为标准形式可能会超出内存容量。
```

```{code-cell}
L, U = FNC.lufact(A)
plot(layout=2)
spy!(sparse(L), m=2, subplot=1, title=L"\mathbf{L}", color=:blues)
spy!(sparse(U), m=2, subplot=2, title=L"\mathbf{U}", color=:blues)
```

但是，如果引入行主元选取，带状结构可能会扩展，甚至遭到破坏。

```{code-cell}
fact = lu(A)
plot(layout=2)
spy!(sparse(fact.L), m=2, subplot=1, title=L"\mathbf{L}", color=:blues)
spy!(sparse(fact.U), m=2, subplot=2, title=L"\mathbf{U}", color=:blues)
```
``````

(demo-structure-linalg-julia)=

``````{dropdown} @demo-structure-linalg
:open:
下面生成一个具有指定特征值的随机稀疏矩阵。

```{code-cell}
n = 4000
density = 4e-4
λ = @. 1 + 1 / (1:n)   # exact eigenvalues
A = FNC.sprandsym(n, density, λ);
```

```{index} ! Julia; eigs
```

`Arpack` 中的 `eigs` 函数可以根据某种准则求出少数几个特征值。首先，我们用 `which=:LM` 指定求复模最大的 5 个特征值。

```{code-cell}
using Arpack
λmax, V = eigs(A, nev=5, which=:LM)    # Largest Magnitude
formatters = [fmt__printf("%20.15f")]
column_labels=["found", "exact"]
pretty_table([λmax λ[1:5]];
    column_labels, formatters, backend=:html)
```

现在，我们通过 `sigma=1` 求复平面上离 1 最近的 5 个特征值。

```{code-cell}
λ1, V = eigs(A, nev=5, sigma=1)    # closest to sigma
data = [λ1 λ[end:-1:end-4]]
pretty_table(data; column_labels, formatters, backend=:html)
```

```{index} Julia; \\
```

除非对矩阵有更多了解，否则很难预测求解稀疏线性方程组所需的时间。但通常，这种求解会比同一问题的稠密版本快几个数量级。

```{code-cell}
x = @. 1 / (1:n);
b = A * x;
```

```{code-cell}
norm(x - A \ b);  # force compilation
t = @elapsed sparse_err = norm(x - A \ b)
println("Time for sparse solve: $t")
```

```{code-cell}
D = Matrix(A)  # convert to regular matrix
norm(x - D \ b);
t = @elapsed dense_err = norm(x - D \ b)
println("Time for dense solve: $t")
```

```{code-cell}
@show sparse_err;
@show dense_err;
```
``````

### 8.2 @section-krylov-power

(demo-power-one-julia)=
``````{dropdown} @demo-power-one
:open:
这里我们选取一个随机的 $5\times 5$ 矩阵和一个随机的 5 维向量。

```{code-cell}
A = rand(1.0:9.0, 5, 5)
A = A ./ sum(A, dims=1)
x = randn(5)
```

只进行一次矩阵—向量乘法，看不出什么明显的规律。

```{code-cell}
y = A * x
```

重复进行乘法，仍然看不出什么明显的规律。

```{code-cell}
z = A * y
```

但如果不断重复矩阵—向量乘法，就会出现一个奇妙的现象：$\mathbf{A} \mathbf{x} \approx \mathbf{x}$。

```{code-cell}
for j in 1:8
    x = A * x
end
[x A * x]
```

无论从哪个向量开始，似乎都会出现这种现象。

```{code-cell}
x = randn(5)
for j in 1:8
    x = A * x
end
[x A * x]
```
``````

(demo-power-iter-julia)=
``````{dropdown} @demo-power-iter
:open:
我们将在一个 $5\times 5$ 矩阵上试验幂迭代。这个矩阵的特征值已指定，且支配特征值为 1。

```{code-cell}
λ = [1, -0.75, 0.6, -0.4, 0]
# Make a triangular matrix with eigenvalues on the diagonal.
A = triu(ones(5, 5), 1) + diagm(λ)
```

我们运行幂迭代 60 次。第一个输出的最后一项给出了支配特征值的最佳估计。

```{code-cell}
β, x = FNC.poweriter(A, 60)
eigval = β[end]
```

我们用误差的对数—线性图检查线性收敛。

```{code-cell}
using Plots
err = @. 1 - β
plot(0:59, abs.(err); m=:o, 
    xlabel=L"k",  
    yaxis=(L"|\lambda_1-\beta_k|", :log10, [1e-10, 1]),
    title="Convergence of power iteration")
```

渐近趋势似乎是一条直线，这与线性收敛相符。要估计收敛速率，我们考察收敛曲线线性部分中两个连续误差的比值。前两个特征值之比应当与观测到的收敛速率一致。

```{code-cell}
@show theory = λ[2] / λ[1];
@show observed = err[40] / err[39];
```

注意，误差应当在每次迭代时改变符号。由于符号交替，估计值会在精确值两侧来回振荡。

```{code-cell}
β[26:30]
```

在实际问题中，我们并不知道算法要找的精确特征值。这时，我们可以像下图那样，以最终得到的 $\beta$ 为基准计算误差。

```{code-cell}
err = @. β[end] - β[1:end-1]
plot(0:58, abs.(err), m=:o, 
    xlabel=L"k", 
    yaxis=(L"|\beta_{60}-\beta_k|", :log10, [1e-10, 1]),
    title="Convergence of power iteration")
```

直到最后几次迭代，结果都非常相似；此时参考值的精度有限，影响开始显现。也就是说，虽然它是 $\lambda_1$ 的良好估计，却不太适合用来估计邻近迭代所得估计值的误差。

``````

### 8.3 @section-krylov-inviter

(demo-inviter-conv-julia)=
``````{dropdown} @demo-inviter-conv
:open:
我们构造一个 $5\times 5$ 的上三角矩阵，并预先指定其对角线上的特征值。

```{code-cell}
λ = [1, -0.75, 0.6, -0.4, 0]
# Make a triangular matrix with eigenvalues on the diagonal.
A = triu(ones(5, 5), 1) + diagm(λ)
```

我们取位移 $s=0.7$ 运行逆迭代，并将最后一次估计作为“精确”答案来观察收敛情况。

```{code-cell}
s = 0.7
β, x = FNC.inviter(A, s, 30)
eigval = β[end]
```

不出所料，求得的特征值是最接近 0.7 的那个。收敛仍然是线性的。

```{code-cell}
using Plots
err = @. eigval - β
plot(0:28, abs.(err[1:end-1]);
    m=:o,  xlabel=L"k", 
    yaxis=(L"|\lambda_3-\beta_k|", :log10, [1e-16, 1]),
    title="Convergence of inverse iteration")
```

我们根据数据求出观测到的线性收敛速率。

```{code-cell}
@show observed_rate = err[22] / err[21];
```

```{index} ! Julia; sortperm
```

我们重新排列特征值，以满足 {eq}`shiftorder`。
```{tip}
:class: dropdown
`sortperm` 函数返回的是对给定向量排序所需的索引排列，而不是排序后的向量本身。
```

```{code-cell}
dist = @. abs(λ - s)
λ = λ[sortperm(dist)]
```

因此，理论收敛速率为

```{code-cell}
@show theoretical_rate = (λ[1] - s) / (λ[2] - s);
```
``````

(demo-inviter-accel-julia)=
``````{dropdown} @demo-inviter-accel
:open:
```{code-cell}
λ = [1, -0.75, 0.6, -0.4, 0]
# Make a triangular matrix with eigenvalues on the diagonal.
A = triu(ones(5, 5), 1) + diagm(λ)
```

我们从位移 $s=0.7$ 开始，它最接近特征值 0.6。

```{code-cell}
s = 0.7
x = ones(5)
y = (A - s * I) \ x
β = x[1] / y[1] + s
```

注意，结果离目标值 0.6 还没有更近。不过我们继续迭代（这里不必过分计较归一化）。

```{code-cell}
s = β
x = y / y[1]
y = (A - s * I) \ x
β = x[1] / y[1] + s
```

看起来仍然没有太大进展。不过再迭代几次，结果就会显著改善。

```{code-cell}
for k in 1:4
    s = β
    x = y / y[1]
    y = (A - s * I) \ x
    @show β = x[1] / y[1] + s
end
```
``````

### 8.4 @section-krylov-subspace

(demo-subspace-unstable-julia)=
``````{dropdown} @demo-subspace-unstable
:open:
首先，我们定义一个已知特征值的上三角矩阵，以及一个随机向量 $b$。

```{code-cell}
λ = @. 10 + (1:100)
A = triu(rand(100, 100), 1) + diagm(λ)
b = rand(100);
```

接下来，我们逐步构造前十个 Krylov 矩阵，每次进行矩阵—向量乘法后都重新归一化。

```{code-cell}
Km = [b zeros(100, 29)]
for m in 1:29
    v = A * Km[:, m]
    Km[:, m+1] = v / norm(v)
end
```

现在，我们对维数逐渐增大的 Krylov 矩阵求解最小二乘问题，并记录每种情形下的残差。

```{code-cell}
resid = zeros(30)
for m in 1:30
    z = (A * Km[:, 1:m]) \ b
    x = Km[:, 1:m] * z
    resid[m] = norm(b - A * x)
end
```

线性方程组的近似解起初呈现平滑的线性收敛，但找到几位有效数字后，收敛很快就停滞了。

```{code-cell}
using Plots
plot(0:29, resid; m=:o,
    xaxis=(L"m"), yaxis=(:log10, L"\| b-Ax_m \|"),
    title="Residual for linear systems", legend=:none)
```
``````

(demo-subspace-arnoldi-julia)=
``````{dropdown} @demo-subspace-arnoldi
:open:
这里再次给出 @demo-subspace-unstable 中的线性方程组。

```{code-cell}
λ = @. 10 + (1:100)
A = triu(rand(100, 100), 1) + diagm(λ)
b = rand(100);
```

我们可以用 $\mathbf{b}$ 作为 Arnoldi 迭代的种子向量。 

```{code-cell}
Q, H = FNC.arnoldi(A, b, 30)
println("Q has size $(size(Q))")
println("H has size $(size(H))")
```

下面验证关键恒等式 @arnoldimat。

```{code-cell}
should_be_near_zero = opnorm(A * Q[:, 1:20] - Q[:, 1:21] * H[1:21, 1:20])
```
在 @demo-subspace-unstable 中，我们用 Krylov 矩阵将线性方程组投影到 Krylov 子空间，但残差无法降到约 $10^{-4}$ 以下。Arnoldi 基则为我们提供了在该子空间中稳定计算并获得更好结果的方法。

```{code-cell}
z = (A * Q) \ b
x = Q * z
@show resid_norm = norm(b - A * x);
```
``````

### 8.5 @section-krylov-gmres

(demo-gmres-intro-julia)=
``````{dropdown} @demo-gmres-intro
:open:
我们定义一个特征值已知的三角矩阵和一个随机向量 $\mathbf{b}$。

```{code-cell}
λ = @. 10 + (1:100)
A = triu(rand(100, 100), 1) + diagm(λ)
b = rand(100);
```

我们不构造 Krylov 矩阵，而是使用 Arnoldi 迭代生成与之等价的正交规范向量。

```{code-cell}
Q, H = FNC.arnoldi(A, b, 60);
```

我们用 Arnoldi 基求解定义 GMRES 迭代的最小二乘问题。

```{code-cell}
resid = [norm(b); zeros(60)]
for m in 1:60
    s = [norm(b); zeros(m)]
    z = H[1:m+1, 1:m] \ s
    x = Q[:, 1:m] * z
    resid[m+1] = norm(b - A * x)
end
```

近似解平稳收敛，几乎一直收敛到机器精度。

```{code-cell}
using Plots
plot(0:60, resid, m=:o,
    xaxis=(L"m"),  yaxis=(:log10, "norm of mth residual"),
    title="Residual for GMRES",  legend=:none)
```
``````

(demo-gmres-restart-julia)=
``````{dropdown} @demo-gmres-restart
:open:
以下实验基于一个由偏微分方程离散化得到的矩阵。

```{index} Julia; keyword function arguments
```

```{code-cell}
A = FNC.poisson(50)
n = size(A, 1)
b = ones(n);
spy(A, color=:blues)
```

```{index} ! Julia; gmres
```

我们比较不重启的 GMRES 与采用三种不同重启阈值的 GMRES。这里使用 `IterativeSolvers` 包中的 `gmres`，因为我们简单的实现不支持重启。
```{tip}
:class: dropdown
语法 `f(x;foo)` 是 `f(x,foo=foo)` 的简写。
```

```{code-cell}
using IterativeSolvers
reltol = 1e-12;
plt = plot(title="Convergence of restarted GMRES", legend=:bottomleft,
    xaxis=(L"m"),  yaxis=(:log10, "residual norm", [1e-8, 100]))

for restart in [n, 20, 40, 60]
    x, hist = IterativeSolvers.gmres(A, b; restart, reltol,
        maxiter=100, log=true)
    plot!(hist[:resnorm], label="restart = $restart")
end

plt
```

“纯” GMRES 曲线最低。其他所有曲线在第一次重启之前都与它重合。减小重启值通常会使每次迭代的收敛效果变差，但每次迭代所需的时间也会缩短。

``````

### 8.6 @section-krylov-minrescg

(demo-minrescg-indefinite-julia)=
``````{dropdown} @demo-minrescg-indefinite
:open:
下面的矩阵是不定矩阵。

```{code-cell}
A = FNC.poisson(10) - 20I
λ = eigvals(Matrix(A))
isneg = @. λ < 0
@show sum(isneg), sum(.!isneg);
```

我们可以利用 {numref}`定理 {number} <theorem-minrescg-indefinite>` 计算相关量。

```{code-cell}
mn, mx = extrema(-λ[isneg])
κ₋ = mx / mn
mn, mx = extrema(λ[.!isneg])
κ₊ = mx / mn
ρ = (sqrt(κ₋ * κ₊) - 1) / (sqrt(κ₋ * κ₊) + 1)
```

由于 {eq}`minres-conv` 中的迭代次数 $m$ 减半，线性收敛的收敛因子就是这个数的平方根，因此它更接近 1。

现在，我们用这个矩阵构造一个线性系统，应用 MINRES 求解，并将观察到的收敛情况与定理给出的上界进行比较。

```{index} ! Julia; minres
```

```{code-cell}
using IterativeSolvers, Plots
b = rand(100)
x, hist = minres(A, b, reltol=1e-10, maxiter=51, log=true);
relres = hist[:resnorm] / norm(b)
m = 0:length(relres)-1
plot(m, relres;
    label="observed", legend=:left,
    xaxis=L"m",  yaxis=(:log10, "relative residual"),
    title=("Convergence of MINRES"))
plot!(m, ρ .^ (m / 2), l=:dash, label="upper bound")
```

这里的上界显得过于保守，尤其是在后面的迭代中。不过，可以看到收敛过程中有一个缓慢的线性收敛阶段，它与上界非常吻合。
``````

(demo-minrescg-converge-julia)=
``````{dropdown} @demo-minrescg-converge
:open:
我们将用一些准随机的 SPD 问题比较 MINRES 和 CG。第一个矩阵的条件数为 100。

```{code-cell}
n = 5000
density = 0.001
A = FNC.sprandsym(n, density, 1 / 100)
x = (1:n) / n
b = A * x;
```

```{index} ! Julia; cg
```

现在，我们应用这两种方法，并比较系统残差的收敛情况；两种方法的实现均从 `IterativeSolvers` 导入。

```{code-cell}
plt = plot(title="Convergence of MINRES and CG",
    xaxis=("Krylov dimension"),  yaxis=(:log10, "relative residual norm"))
for method in [minres, cg]
    x̃, history = method(A, b, reltol=1e-6, maxiter=1000, log=true)
    relres = history[:resnorm] / norm(b)
    plot!(0:length(relres)-1, relres, label="$method")
    err = round(norm(x̃ - x) / norm(x), sigdigits=4)
    println("$method error: $err")
end
plt
```

在这里，这两种方法差别不大。接下来，我们将矩阵的条件数增大 25 倍。经验法则预测，所需迭代次数应增加约 5 倍。

```{code-cell}
A = FNC.sprandsym(n, density, 1 / 2500)
b = A * x;
```

```{code-cell}
:tags: hide-input

plt = plot(title="Convergence of MINRES and CG",
    xaxis=("Krylov dimension"), yaxis=(:log10, "relative residual norm"))
for method in [minres, cg]
    x̃, history = method(A, b, reltol=1e-6, maxiter=1000, log=true)
    relres = history[:resnorm] / norm(b)
    plot!(0:length(relres)-1, relres, label="$method")
    err = round(norm(x̃ - x) / norm(x), sigdigits=4)
    println("$method error: $err")
end
plt
```

两种方法在初期都有一个超线性收敛阶段，因此完成计算所需的迭代次数略少于预测的 5 倍：{numref}`定理 {number} <theorem-minrescg-converge>` 给出的是上界，不一定是近似值。最终，两种方法都使残差降低到相同程度；MINRES 较早停止，但误差略大。
``````

``````

### 8.7 @section-krylov-matrixfree

(demo-matrixfree-blur-julia)=
``````{dropdown} @demo-matrixfree-blur
:open:
我们使用一幅容易获得的测试图像。

```{code-cell}
using Images, TestImages
img = testimage("mandrill")
m, n = size(img)
X = @. Float64(Gray(img))
plot(Gray.(X), title="Original image", aspect_ratio=1)
```

我们定义一维三对角模糊矩阵。

```{code-cell}
using SparseArrays
function blurmatrix(d)
    v1 = fill(0.25, d - 1)
    return spdiagm(0 => fill(0.5, d), 1 => v1, -1 => v1)
end
B, C = blurmatrix(m), blurmatrix(n);
```

最后，我们展示在每个方向上重复模糊 $k=12$ 次后的结果。

```{code-cell}
using Plots
blur = X -> B^12 * X * C^12;
Z = blur(X)
plot(Gray.(Z), title="Blurred image")
```
``````

(demo-matrixfree-deblur-julia)=
``````{dropdown} @demo-matrixfree-deblur
:open:
我们重复前面的过程，将原始图像 $\mathbf{X}$ 模糊处理，得到 $\mathbf{Z}$。

```{code-cell}
:tags: hide-input

img = testimage("lighthouse")
m, n = size(img)
X = @. Float64(Gray(img))

B = spdiagm(0 => fill(0.5, m),
    1 => fill(0.25, m - 1), -1 => fill(0.25, m - 1))
C = spdiagm(0 => fill(0.5, n),
    1 => fill(0.25, n - 1), -1 => fill(0.25, n - 1))
blur = X -> B^12 * X * C^12
Z = blur(X)
plot(Gray.(Z), title="Blurred image")
```

现在假设我们不知道 $\mathbf{X}$，并且希望从 $\mathbf{Z}$ 中恢复它。首先，我们需要能够在向量表示和矩阵表示之间相互转换的函数。

```{code-cell}
# vec (built-in) converts matrix to vector
unvec = z -> reshape(z, m, n);  # convert vector to matrix
```

```{index} ! Julia; LinearMap
```

现在，我们将三步模糊变换声明为一个 `LinearMap`，并同时提供图像向量形式的大小。

```{code-cell}
using LinearMaps
T = LinearMap(x -> vec(blur(unvec(x))), m * n);
```

模糊算子是对称的，因此我们对复合模糊变换 `T` 应用 `minres`。
```{tip}
:class: dropdown
`Images` 中的函数 `clamp01` 会将数值限制在区间 $[0,1]$ 内。
```

```{code-cell}
using IterativeSolvers
y = minres(T, vec(Z), maxiter=50, reltol=1e-5);
Y = unvec(clamp01.(y))

plot(Gray.(X), layout=2, title="Original")
plot!(Gray.(Y), subplot=2, title="Deblurred")
```
``````

### 8.8 @section-krylov-precond

(demo-precond-diagonal-julia)=
``````{dropdown} @demo-precond-diagonal
:open:
下面给出一个由求解偏微分方程得到的对称正定矩阵。

```{code-cell}
using MatrixDepot, SparseArrays
A = matrixdepot("wathen", 60)
n = size(A, 1)
@show n, nnz(A);
```

```{index} ! Julia; DiagonalPreconditioner
```

有一种简单的方法，可以将 $\mathbf{A}$ 的对角元素或任意其他向量用作对角预条件器。

```{code-cell}
using Preconditioners
b = ones(n)
M = DiagonalPreconditioner(diag(A));
```

现在比较使用预条件器和不使用预条件器时 CG 的表现。

```{code-cell}
:tags: hide-input
using IterativeSolvers, Plots
plain(b) = cg(A, b, maxiter=200, reltol=1e-4, log=true)
time_plain = @elapsed x, hist1 = plain(b)
prec(b) = cg(A, b, Pl=M, maxiter=200, reltol=1e-4, log=true)
time_prec = @elapsed x, hist2 = prec(b)
@show time_plain, time_prec

rr = hist1[:resnorm]
plot(0:length(rr)-1, rr / rr[1], yscale=:log10, label="plain")
rr = hist2[:resnorm]
plot!(0:length(rr)-1, rr / rr[1], yscale=:log10, label="preconditioned")
title!("Diagonal preconditioning in CG")
```

对角预条件器显著减少了迭代次数。它对总耗时的影响没那么明显，不过这里的问题规模不大。

``````

(demo-precond-gmres-julia)=
``````{dropdown} @demo-precond-gmres
:open:
下面这个非对称矩阵来自计算化学中的一个概率模型。

```{code-cell}
using SparseArrays
A = sparse(matrixdepot("Watson/chem_master1"))
n = size(A, 1)
@show n, nnz(A), issymmetric(A)
```

不使用预条件器时，GMRES 迭代 100 次后几乎没有任何进展。

```{code-cell}
b = rand(40000)
const GMRES = IterativeSolvers.gmres
x, history = GMRES(A, b, maxiter=100, reltol=1e-5, log=true)
resnorm = history[:resnorm]
@show resnorm[end] / resnorm[1];
```

```{index} ! Julia; ilu
```

下面这种不完全 LU 分解会舍弃所有足够小的数值（也就是将它们置为零）。这样可以控制分解因子中非零元素的数量。

```{code-cell}
using IncompleteLU
iLU = ilu(A, τ=0.25)
@show nnz(iLU) / nnz(A);
```

所得因子中的非零元素几乎是 $\mathbf{A}$ 中的 10 倍，但它仍不是真正的 $\mathbf{A}$ 的分解。不过，它已经足够接近，可以用作预条件器中的近似逆。实际的预条件矩阵是 $\mathbf{M}=\mathbf{L}\mathbf{U}$，但我们只需将分解因子传给 `gmres`。

```{code-cell}
_, history = GMRES(A, b, Pl=iLU, maxiter=100, reltol=1e-5, log=true)
history
```

`ilu` 中的参数 $\tau$ 用于平衡 iLU 分解的精度与计算和求逆所需的时间。随着 $\tau\to 0$，保留的元素会增多，预条件器也会更有效，但每次迭代会更慢。

```{code-cell}
:tags: hide-input

plt = plot(0:40, resnorm[1:41] / resnorm[1];
    label="no preconditioning",  legend=:bottomright,
    xaxis=("iteration number"),
    yaxis=(:log10, "residual norm"),
    title="Incomplete LU preconditioning")
for τ in [2, 1, 0.25, 0.1]
    t = @elapsed iLU = ilu(A; τ)
    t += @elapsed _, history = GMRES(A, b, Pl=iLU, maxiter=100,
        reltol=1e-5, log=true)
    resnorm = history[:resnorm]
    label = "τ = $τ, time = $(round(t,digits=3))"
    plot!(0:length(resnorm)-1, resnorm / resnorm[1]; label)
end
plt
```

对于任何给定的问题，我们都不可能预先知道预条件器在精度和速度之间应如何权衡。
``````