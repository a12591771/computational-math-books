---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---
# 第 7 章

## 示例

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+1;
```

### 7.1 @section-matrixanaly-insight

(demo-insight-graph-matlab)=
``````{dropdown} @demo-insight-graph
:open:
这里为一个有四个节点的图创建邻接矩阵。

```{code-cell}
A = [0 1 0 0; 1 0 0 0; 1 1 0 1; 0 1 1 0]
```

```{index} ! MATLAB; graph (network)
```

这个邻接矩阵不是对称矩阵，因此所有边都是有向的。我们用 `digraph` 创建有向图。

```{code-cell}
G = digraph(A);
plot(G)
```
下面列出了图中所有长度为 3 的游走的数量：

```{code-cell}
A^3
```

如果邻接矩阵是对称矩阵，那么得到的就是无向图：每条边都可以双向通行。

```{code-cell}
A = [0 1 1 0; 1 0 0 1; 1 0 0 0; 0 1 0 0];
plot(graph(A))
```

“巴基球”是一种碳的同素异形体，其连接结构与足球相同。

```{code-cell}
plot(graph(bucky))
```
``````

(demo-insight-image-matlab)=
``````{dropdown} @demo-insight-image
:open:
```{index} ! Julia; Images
```

MATLAB 自带了几张可供试用的测试图像。

```{code-cell}
A = imread('peppers.png');
color_size = size(A)
```

使用 `imshow` 显示图像。

```{code-cell}
imshow(A)
```

这张图像有三个层（也称通道），分别表示红、绿、蓝。我们可以把每一层作为一个矩阵来处理，也可以像下面这样将图像转换为一个矩阵，其中的数值表示从黑色（0）到白色（255）的灰度。无论采用哪种方式，都必须将元素显式转换为浮点数，而不是整数。


```{code-cell}
A = im2gray(A);   % collapse from 3 dimensions to 2
gray_size = size(A)
imshow(A)
```

在进行任何数值计算之前，我们需要先把图像转换为浮点数矩阵。

```{code-cell}
A = double(A);
```
``````

### 7.2 @section-matrixanaly-evd

(demo-evd-eigen-matlab)=
``````{dropdown} @demo-evd-eigen
:open:

```{index} ! MATLAB; eig
```

`eig` 函数只有一个输出参数时，返回矩阵的特征值向量。

```{code-cell}
A = pi * ones(2, 2);
lambda = eig(A)
```

给定两个输出参数时，`eig` 返回一个特征向量矩阵和一个特征值对角矩阵。

```{code-cell}
[V, D] = eig(A)
```

我们可以验证这确实是一个特征值分解（EVD）。

```{code-cell}
norm( A - V*D/V )   % / V is like * inv(V)
```

如果矩阵不可对角化，程序不会给出提示，但 `V` 会是奇异矩阵。稳妥的检测方法是计算 $\kappa(\mathbf{V})$。

```{index} condition number; of a matrix
```

```{code-cell}
A = [-1 1; 0 -1];
[V, D] = eig(A)
```

```{code-cell}
cond(V)
```

即使在不可对角化的情况下，$\mathbf{A}\mathbf{V} = \mathbf{V}\mathbf{D}$ 仍然成立。

```{code-cell}
norm(A * V - V * D)
```
``````

(demo-evd-bauerfike-matlab)=
``````{dropdown} @demo-evd-bauerfike
:open:

```{index} MATLAB; adjoint, MATLAB; \'
```

我们先定义一个厄米矩阵。注意，`'` 运算表示伴随运算，其中包括复共轭。

```{code-cell}
n = 7;
A = randn(n, n) + 1i * randn(n, n);
A = (A + A') / 2;
```

我们通过检查 $\kappa(\mathbf{V}) = 1$（在舍入误差范围内）来确认矩阵 $\mathbf{A}$ 是正规矩阵。

```{code-cell}
[V, D] = eig(A);
lambda = diag(D);
cond(V)
```

现在我们扰动 $\mathbf{A}$，并测量特征值受到的影响。Bauer–Fike 定理考察的是绝对差，而非相对差。注意：由于特征值的排列顺序可能改变，我们考察所有成对差值，并取其中的最小值。

```{code-cell}
E = randn(n, n) + 1i * randn(n, n);
E = 1e-8 * E / norm(E);
dd = eig(A + E);
dist = [];
for j = 1:n
    dist = [dist; min(abs(dd - lambda(j)))];
end
dist
```

正如所预期的，特征值的扰动不会超过原矩阵在范数意义下的扰动。

现在来看看三角矩阵的情形。

```{code-cell}
n = 20;
x = (1:n)';
A = triu(x * ones(1, n));
A(1:5, 1:5)
```

这个矩阵与正规矩阵相去甚远。

```{code-cell}
[V, D] = eig(A);
lambda = diag(D);
cond(V)
```

因此，特征值可能发生大得多的变化。

```{code-cell}
E = randn(n, n) + 1i * randn(n, n);
E = 1e-8 * E / norm(E);
dd = eig(A + E);
dist = -Inf;
for j = 1:n
    dist = max(dist, min(abs(dd - lambda(j))));
end
fprintf("max change in eigenvalues: %.2e", dist)
fprintf("Bauer-Fike upper bound: %.2e", cond(V) * norm(E))
```

如果绘出许多扰动矩阵的特征值，就会得到一团点；它大致表示以单精度精度表示该矩阵时，所有可能出现的特征值。

```{code-cell}
clf
scatter(lambda, 0*lambda)
axis equal; hold on
for k = 1:60
    E = randn(n, n) + 1i * randn(n, n);
    E = eps(single(1)) * E / norm(E);
    dd = eig(A + E);
    plot(real(dd), imag(dd), 'k.', markersize=2)
end
```

图中可以看到，有些特征值受到的影响远大于其他特征值。这种情况并不少见，但 Bauer–Fike 定理无法解释这种现象。
``````

(demo-evd-francisqr-matlab)=
``````{dropdown} @demo-evd-francisqr
:open:
先给定一组已知特征值和一组正交特征向量基。

```{code-cell}
D = diag([-6, -1, 2, 4, 5]);
[V, R]= qr(randn(5, 5));    % V is unitary
A = V * D * V';
```

```{code-cell}
sort(eig(A))
```

现在计算 QR 分解，然后交换两个因子的位置。

```{code-cell}
[Q, R] = qr(A);
A = R * Q;
```

事实证明，这是一个相似变换，因此特征值保持不变。

```{code-cell}
sort(eig(A))
```

值得注意的是（但这并不容易证明），如果反复进行这一变换，所得矩阵会收敛到 $\mathbf{D}$。

```{code-cell}
for k = 1:40
    [Q, R] = qr(A);
    A = R * Q;
end
format short e
A
```
``````

### 7.3 @section-matrixanaly-svd

(demo-svd-props-matlab)=
``````{dropdown} @demo-svd-props
:open:
我们使用内置函数 `svd` 验证 SVD 的一些基本性质。

```{index} ! MATLAB; svd
```

```{code-cell}
A = vander(1:5);
A = A(:, 1:4)
```

```{code-cell}
[U, S, V] = svd(A);
disp(sprintf("U is %d by %d. S is %d by %d. V is %d by %d.\n", size(U), size(S), size(V)))
```

下面验证奇异向量的正交性：

```{code-cell}
norm(U' * U - eye(5))
norm(V' * V - eye(4))
```

下面验证奇异值、范数和条件数之间的关系。

```{code-cell}
s = diag(S);
norm_A = norm(A)
sigma_max = s(1)
```

```{code-cell}
cond_A = cond(A)
sigma_ratio = s(1) / s(end)
```
``````

### 7.4 @section-matrixanaly-symm-eig

(demo-symm-eig-rayleigh-matlab)=
``````{dropdown} @demo-symm-eig-rayleigh
:open:
我们使用一个已知特征值分解的对称矩阵，其特征值为从 1 到 20 的整数。

```{code-cell}
n = 20;
lambda = 1:n;
D = diag(lambda);
[V, ~] = qr(randn(n, n));    % get a random orthogonal V
A = V * D * V';
```

瑞利商是向量的一个标量值函数。

```{code-cell}
R = @(x) (x' * A * x) / (x' * x);
```

在特征向量处计算瑞利商，得到相应的特征值。

```{code-cell}
format long
R(V(:, 7))
```

如果瑞利商的输入向量与某个特征向量相差不超过一个较小的 $\delta$，那么瑞利商的输出与相应特征值相差不超过 $O(\delta^2)$。在这个实验中，我们观察到，近似特征向量的精度每提高一位，瑞利商给出的特征值估计就会多两位有效数字。

```{code-cell}
delta = 1 ./ 10 .^ (1:5)';
dif = zeros(size(delta));
for k = 1:length(delta)
    e = randn(n, 1);
    e = delta(k) * e / norm(e);
    x = V(:, 6) + e;
    dif(k) = R(x) - lambda(6);
end
table(delta, dif, variablenames=["perturbation size", "R(x) - lambda"])
```
``````

### 7.5 @section-matrixanaly-dimreduce

(demo-dimreduce-hello-matlab)=
``````{dropdown} @demo-dimreduce-hello
:open:
我们先用一些文本生成图像，再将图像读入为矩阵。

```{code-cell}
:tags: hide-input
clf
tobj = text(0, 0,'Hello world','fontsize',44);
ex = get(tobj, 'extent');
axis([ex(1) ex(1) + ex(3) ex(2) ex(2) + ex(4)]), axis off
exportgraphics(gca, 'hello.png', resolution=300)
A = imread('hello.png');
A = double(im2gray(A));
size_A = size(A)
```

接下来我们会看到，奇异值逐渐减小，并在约 $k=100$ 处降至零（更准确地说，降至约为矩阵范数的 $\macheps$ 倍）。

```{code-cell}
[U, S, V] = svd(A);
sigma = diag(S);
semilogy(sigma, '.')
title('singular values'), axis tight 
xlabel('i'), ylabel('\sigma_i') 
r = find(sigma / sigma(1) > 10*eps, 1, 'last')
```

奇异值的快速衰减表明，我们可以得到相当好的低秩近似。

```{code-cell}
for i = 1:4
    subplot(2, 2, i)
    k = 2*i;
    Ak = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
    imshow(Ak, [0, 255])
    title(sprintf('rank = %d', k))
end
```

想想重建这些图像需要多么少的数据。例如，秩为 9 时，我们只需 9 个左奇异向量、9 个右奇异向量和 9 个奇异值，压缩比就能达到 12:1 以上。

```{code-cell}
[m, n] = size(A);
full_size = m * n;
compressed_size = 8 * (m + n + 1);
fprintf("compression ratio: %.1f", full_size / compressed_size)
```
``````

(demo-dimreduce-voting-matlab)=
``````{dropdown} @demo-dimreduce-voting
:open:
[这个数据文件](https://raw.github.com/fncbook/fnc/master/matlab/voting.mat)中的矩阵记录了美国参议院第 111 届会议对各项法案的表决情况。（该数据集来自 [voteview.com](https://voteview.com)。）每一行对应一位参议员，每一列对应一项表决。

```{code-cell}
load voting
```

将表决结果可视化后（黄色表示“赞成”，蓝色表示“反对”），可以看到许多行之间高度相似，反映出政党立场的一致性。

```{code-cell}
:tags: hide-input
clf
imagesc(A)
colormap parula
title('Votes in 111th U.S. Senate')
ylabel('senator'),  xlabel('bill');
```

我们用 {eq}`sing-val-decay` 来量化奇异值的衰减率。

```{code-cell}
[U, S, V] = svd(A);
sigma = diag(S);
tau = cumsum(sigma.^2) / sum(sigma.^2);
plot(tau(1:16), 'o')
xlabel('k'),  ylabel('\tau_k')
title('Fraction of singular value energy');
```

第一和第二个奇异三元组分别包含矩阵约 58% 和 17% 的能量。其余奇异三元组的影响都小得多，这表明信息主要分布在二维空间中。第一个左奇异向量和右奇异向量也呈现出有趣的结构。

```{code-cell}
subplot(211), plot(U(:, 1), '.')
xlabel('senator number'), title('left singular vector')
subplot(212), plot(V(:, 1), '.')
xlabel('bill number'), title('right singular vector');
```

两个向量的取值都高度集中在某个常数 $C$ 的 $\pm C$ 附近。大致来说，这些取值可以解释为某位参议员或某项法案的党派倾向强弱，以及所倾向的政党。将参议员对应的向量投影到前两个 $\mathbf{V}$ 坐标上，就能很好地把这些向量降至二维。政治学家把这两个维度称为*党派性*和*跨党派性*。这里我们按实际党派归属着色（数据文件中也有记录）：共和党为红色，民主党为蓝色，独立人士为黄色。

```{code-cell}
clf
x1 = V(:, 1)'*A';   x2 = V(:, 2)'*A'; 
scatter(x1(Dem), x2(Dem), 20, 'b'),  hold on
scatter(x1(Rep), x2(Rep), 20, 'r')
scatter(x1(Ind), x2(Ind), 20, 'm')
xlabel('partisanship'),  ylabel('bipartisanship')
legend('Democrat', 'Republican', 'Independent')
title('111th US Senate in 2D');
```
``````