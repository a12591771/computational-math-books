---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 7 章

## 示例

```{code-cell}
:tags: [remove-cell]
include("FNC_init.jl")
```

### 7.1 @section-matrixanaly-insight

(demo-insight-graph-julia)=
``````{dropdown} @demo-insight-graph
:open:
这里创建一个包含四个节点的图的邻接矩阵。

```{code-cell}
A = [0 1 0 0; 1 0 0 0; 1 1 0 1; 0 1 1 0]
```

```{index} ! Julia; graphplot
```

`graphplot` 函数可以将这个图可视化。

```{code-cell}
using Plots, GraphRecipes
graphplot(A, names=1:4, markersize=0.2, arrow=6)
```

由于这个邻接矩阵不是对称矩阵，图中的边都是有向的，如箭头所示。下面列出图中所有长度为 3 的游走的数量：

```{code-cell}
A^3
```

如果邻接矩阵是对称矩阵，得到的就是无向图：所有边都可以双向连接。

```{code-cell}
A = [0 1 1 0; 1 0 0 1; 1 0 0 0; 0 1 0 0]
graphplot(A, names=1:4, markersize=0.2)
```
``````

(demo-insight-image-julia)=
``````{dropdown} @demo-insight-image
:open:
```{index} ! Julia; Images
```

`Images` 包提供了许多图像处理函数，`TestImages` 则提供了一些可供尝试的标准图像。

```{code-cell}
using Images, TestImages
img = testimage("mandrill")
```

变量 `img` 是一个矩阵。

```{code-cell}
size(img)
```

不过，它的元素是颜色，而不是数值。

```{code-cell}
img[100, 10]
```

```{index} ! Julia; eltype
```

你可以使用 `eltype` 查明任意数组元素的类型。

```{code-cell}
eltype(img)
```

可以提取红、绿、蓝三种颜色强度构成的矩阵，并将强度缩放到 0 到 1 之间。

```{code-cell}
R, G, B = red.(img), green.(img), blue.(img);
@show minB, maxB = extrema(B);
```

也可以把像素转换为灰度值，同样将每个像素的灰度缩放到 0 到 1 之间。

```{code-cell}
Gray.(img)
```

为了执行常见的运算，我们需要告诉 Julia，将图像矩阵的元素解释为浮点数。

```{code-cell}
A = Float64.(Gray.(img))
A[1:4, 1:5]
```

我们可以用 `Gray` 将浮点数矩阵重新解释为灰度像素。

```{code-cell}
Gray.(reverse(A, dims=1))
```
``````

### 7.2 @section-matrixanaly-evd

(demo-evd-eigen-julia)=
``````{dropdown} @demo-evd-eigen
:open:

```{index} ! Julia; eigvals
```

`eigvals` 函数返回矩阵的特征值向量。

```{code-cell}
A = π * ones(2, 2)
```

```{code-cell}
λ = eigvals(A)
```

```{index} ! Julia; eigen
```

如果还需要特征向量，可以使用 `eigen`。

```{code-cell}
λ, V = eigen(A)
```

```{code-cell}
norm(A * V[:, 2] - λ[2] * V[:, 2])
```

```{index} ! Julia; sortby
```

这两个函数都允许按指定条件对特征值排序。

```{code-cell}
A = diagm(-2.3:1.7)
@show eigvals(A, sortby=real);
@show eigvals(A, sortby=abs);
```

如果矩阵不可对角化，函数不会给出提示，但此时 `V` 会是奇异矩阵。稳妥的检测方法是计算 $\kappa(\mathbf{V})$。

```{index} condition number; of a matrix
```

```{code-cell}
A = [-1 1; 0 -1]
λ, V = eigen(A)
```

```{code-cell}
cond(V)
```

即使在不可对角化的情形下，仍有 $\mathbf{A}\mathbf{V} = \mathbf{V}\mathbf{D}$。

```{code-cell}
opnorm(A * V - V * diagm(λ))
```
``````

(demo-evd-bauerfike-julia)=
``````{dropdown} @demo-evd-bauerfike
:open:

```{index} Julia; adjoint, Julia; \'
```

我们先定义一个厄米矩阵。注意，`'` 运算表示伴随，其中包含复共轭。

```{code-cell}
n = 7
A = randn(n, n) + 1im * randn(n, n)
A = (A + A') / 2
```

```{index} Julia; cond
```

我们通过检查 $\kappa(\mathbf{V}) = 1$（在舍入误差范围内），确认矩阵 $\mathbf{A}$ 是正规矩阵。

```{code-cell}
λ, V = eigen(A)
@show cond(V);
```

现在对 $\mathbf{A}$ 作扰动，并考察特征值受到的影响。Bauer–Fike 定理考察的是绝对差，而不是相对差。
```{tip}
:class: dropdown
由于特征值的排列顺序可能改变，我们考察所有两两差值，并取其中的最小值。
```

```{code-cell}
ΔA = 1e-8 * normalize(randn(n, n) + 1im * randn(n, n))
λ̃ = eigvals(A + ΔA)
dist = minimum([abs(x - y) for x in λ̃, y in λ], dims=2)
```

如我们所说，特征值的扰动不会超过原矩阵的范数意义下的扰动。

现在来看看三角矩阵会出现什么情况。

```{code-cell}
n = 20
x = 1:n
A = triu(x * ones(n)')
A[1:5, 1:5]
```

这个矩阵离正规矩阵并不算特别近。

```{code-cell}
λ, V = eigen(A)
@show cond(V);
```

因此，特征值的变化幅度可能大得多。

```{code-cell}
ΔA = 1e-8 * normalize(randn(n, n) + 1im * randn(n, n))
λ̃ = eigvals(A + ΔA)
dist = minimum([abs(x - y) for x in λ̃, y in λ], dims=2)
BF_bound = cond(V) * norm(ΔA)
@show maximum(dist), BF_bound;
```

如果绘出许多扰动矩阵的特征值，就会得到一团点；它大致表示用单精度精度表示这个矩阵时，所有可能出现的特征值。

```{code-cell}
using Plots
plt = scatter(λ, zeros(n), aspect_ratio=1)
for _ in 1:200
    ΔA = eps(Float32) * normalize(randn(n, n) + 1im * randn(n, n))
    λ̃ = eigvals(A + ΔA)
    scatter!(real(λ̃), imag(λ̃), m=1, color=:black)
end
plt
```

图中可以看到，有些特征值受到的影响远大于其他特征值。这种情况并不少见，但 Bauer–Fike 定理无法解释它。
``````

(demo-evd-francisqr-julia)=
``````{dropdown} @demo-evd-francisqr
:open:
先从一组已知特征值和一组正交特征向量基开始。

```{code-cell}
D = diagm([-6, -1, 2, 4, 5])
V, R = qr(randn(5, 5))    # V is unitary
A = V * D * V'
```

```{code-cell}
eigvals(A)
```

现在对矩阵进行 QR 分解，然后把两个因子调换顺序。

```{code-cell}
Q, R = qr(A)
A = R * Q;
```

事实证明，这是一个相似变换，因此特征值保持不变。

```{code-cell}
eigvals(A)
```

值得注意的是，虽然这并非显然的结论，但如果反复进行这一变换，所得矩阵会收敛到 $\mathbf{D}$。

```{code-cell}
for k in 1:40
    Q, R = qr(A)
    A = R * Q
end
A
```
``````

### 7.3 @section-matrixanaly-svd

(demo-svd-props-julia)=
``````{dropdown} @demo-svd-props
:open:
我们使用 `LinearAlgebra` 中的标准 Julia 函数，验证 SVD 的一些基本性质。

```{code-cell}
A = [i^j for i = 1:5, j = 0:3]
```

```{index} ! Julia; svdvals
```


若只需计算奇异值，请使用 `svdvals`。

```{code-cell}
σ = svdvals(A)
```

下面验证奇异值与范数、条件数之间的关系。

```{code-cell}
@show opnorm(A, 2);
@show σ[1];
```

```{code-cell}
@show cond(A, 2);
@show σ[1] / σ[end];
```

```{index} ! Julia; svd
```

若还需计算奇异向量，请使用 `svd`。默认采用薄型分解。

```{code-cell}
U, σ, V = svd(A);
@show size(U);
@show size(V);
```

下面验证奇异向量的正交性：

```{code-cell}
@show opnorm(U' * U - I);
@show opnorm(V' * V - I);
```
``````

### 7.4 @section-matrixanaly-symm-eig

(demo-symm-eig-rayleigh-julia)=
``````{dropdown} @demo-symm-eig-rayleigh
:open:
我们将使用一个已知特征值分解的对称矩阵，其特征值为从 1 到 20 的整数。

```{code-cell}
n = 20;
λ = 1:n
D = diagm(λ)
V, _ = qr(randn(n, n))   # get a random orthogonal V
A = V * D * V';
```

瑞利商是一个以向量为自变量、取标量值的函数。

```{code-cell}
R = x -> (x' * A * x) / (x' * x);
```

将特征向量代入瑞利商，得到的就是对应的特征值。

```{code-cell}
R(V[:, 7])
```

如果瑞利商的输入向量与某个特征向量相差不超过一个较小的 $\delta$，那么输出与对应特征值的差为 $O(\delta^2)$。在这个实验中，我们观察到，近似特征向量每多一位有效数字，瑞利商给出的特征值估计就多两位有效数字。

```{code-cell}
δ = @. 1 ./ 10^(1:5)
eval_diff = zeros(size(δ))
for (k, delta) in enumerate(δ)
    e = randn(n)
    e = delta * e / norm(e)
    x = V[:, 7] + e
    eval_diff[k] = R(x) - 7
end
pretty_table([δ δ.^2 eval_diff];
    column_labels = ["δ (perturbation)", "δ²", "R(x) - λ"], backend=:html)
```
``````

### 7.5 @section-matrixanaly-dimreduce

(demo-dimreduce-hello-julia)=
``````{dropdown} @demo-dimreduce-hello
:open:
我们先用一些文字生成图像，再将图像重新读入为矩阵。

```{code-cell}
using Plots, Images
plot(annotations=(0.5, 0.5, text("Hello world", 44, :center, :center)),
    grid=:none, frame=:none, size=(400, 150))
savefig("hello.png")
img = load("hello.png")
A = @. Float64(Gray(img))
Gray.(A)
```

接下来可以看到，奇异值逐渐减小，并在 $k=45$ 左右降至零（更准确地说，降至矩阵范数的 $\macheps$ 倍左右）。

```{code-cell}
U, σ, V = svd(A)
scatter(σ;
    xaxis=(L"i"),  yaxis=(:log10, L"\sigma_i"),
    title="Singular values")
```

奇异值迅速衰减，这表明我们可以得到相当好的低秩近似。

```{code-cell}
plt = plot(layout=(2, 2), frame=:none, aspect_ratio=1, titlefontsize=10)
for i in 1:4
    k = 3i
    Ak = U[:, 1:k] * diagm(σ[1:k]) * V[:, 1:k]'
    plot!(Gray.(Ak), subplot=i, title="rank = $k")
end
plt
```

想想看，重建这些图像只需要多么少的数据。例如，对于秩为 9 的近似，我们需要 9 个左奇异向量、9 个右奇异向量和 9 个奇异值，压缩比超过 12:1。

```{code-cell}
m, n = size(A)
compression = m * n / (9 * (m + n + 1))
```
``````

(demo-dimreduce-voting-julia)=
``````{dropdown} @demo-dimreduce-voting
:open:
[这个数据文件](https://raw.github.com/fncbook/fnc/master/julia/voting.jld2)中的矩阵记录了美国参议院第 111 届会议对议案的投票。（数据集取自 [voteview.com](https://voteview.com)。）每一行对应一位参议员，每一列对应一项投票。

```{code-cell}
using JLD2
@load "voting.jld2" A;
```

将投票结果可视化（黄色表示“赞成”，蓝色表示“反对”）后，可以看到许多行之间高度相似，反映出政党内部的投票一致性。

```{code-cell}
heatmap(A;
    color=:viridis,  xlabel="bill",  ylabel="senator",
    title="Votes in 111th U.S. Senate")
```

我们用 {eq}`sing-val-decay` 来量化这些值的衰减率。

```{code-cell}
U, σ, V = svd(A)
τ = cumsum(σ .^ 2) / sum(σ .^ 2)
scatter(τ[1:16];
    xaxis=("k"),  yaxis=(L"\tau_k"),
    title="Fraction of singular value energy")
```

第一和第二个奇异三元组分别包含矩阵约 58% 和 17% 的能量。其余奇异三元组的影响都小得多，这表明信息主要是二维的。第一和第二个左、右奇异向量也呈现出有趣的结构。

```{code-cell}
scatter(U[:, 1], label="", layout=(1, 2),
    xlabel="senator",  title="left singular vector")
scatter!(V[:, 1], label="", subplot=2,
    xlabel="bill",  title="right singular vector")
```

两个向量的元素都高度集中在常数 $C$ 的 $±C$ 附近。可以粗略地把这些元素理解为某位参议员或某项法案的党派倾向有多强，以及倾向于哪个政党。将参议员向量投影到前两个 $\mathbf{V}$ 坐标上，是把它们降到二维的一种特别直观的方法。政治学家将这两个维度称为*党派倾向*和*两党合作倾向*。这里我们按实际党籍为它们着色（数据文件中也给出了党籍）：共和党为红色，民主党为蓝色，无党派人士为黄色。

```{code-cell}
x1 = A * V[:, 1];
x2 = A * V[:, 2];

@load "voting.jld2" Rep Dem Ind
Rep = vec(Rep);
Dem = vec(Dem);
Ind = vec(Ind);
scatter(x1[Dem], x2[Dem];
    color=:blue,  label="D",
    xaxis=("partisanship"),  yaxis=("bipartisanship"), 
    title="111th US Senate by voting record")
scatter!(x1[Rep], x2[Rep], color=:red, label="R")
scatter!(x1[Ind], x2[Ind], color=:yellow, label="I")
```
``````