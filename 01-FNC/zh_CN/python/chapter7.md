---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---
# 第 7 章

## 示例

```{code-cell} ipython3
:tags: remove-cell
1+2
exec(open("FNC_init.py").read())
```

### 7.1 @section-matrixanaly-insight

(demo-insight-graph-python)=
``````{dropdown} @demo-insight-graph
:open:
这里我们为一个有四个节点的图创建邻接矩阵。

```{code-cell}
A = array([[0, 1, 0, 0], [1, 0, 0, 0], [1, 1, 0, 1], [0, 1, 1, 0]])
print(A)
```

`networkx` 包提供了许多处理图的函数。这里，我们让它根据邻接矩阵创建一个有向图，然后绘制该图。

```{index} ! Python; networkx
```

```{code-cell}
import networkx as nx
G = nx.from_numpy_array(A, create_using=nx.DiGraph)
nx.draw(G, with_labels=True, node_color="yellow")
```

下面给出图中所有长度为 3 的游走的数量：

```{code-cell}
from numpy.linalg import matrix_power
print(matrix_power(A, 3))
```

如果邻接矩阵是对称的，那么得到的是无向图：每条边都可以双向通行。

```{code-cell}
A = array([[0, 1, 1, 0], [1, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
G = nx.from_numpy_array(A, create_using=nx.Graph)
nx.draw(G, with_labels=True, node_color="yellow")
```
``````

(demo-insight-image-python)=
``````{dropdown} @demo-insight-image
:open:
```{index} ! Python; Images
```

我们将使用知名的 `scikit-image` 包中的一张测试图像。

```{code-cell}
from skimage import data as testimages
img = getattr(testimages, "coffee")()
imshow(img)
```

变量 `img` 是一个矩阵。

```{code-cell}
size(img)
```

不过，它的元素表示颜色，而不是数值。

```{code-cell}
print(f"image has shape {img.shape}")
print(f"first pixel has value {img[0, 0]}")
```

每个像素的三个值分别表示红、绿、蓝三种颜色的强度。我们可以把每个颜色通道转换成一个普通矩阵，其中的值介于 0 和 255 之间；255 表示最大强度。

```{code-cell}
R = img[:, :, 0]
print("upper left corner of the red plane is:")
print(R[:5, :5])
print(f"red channel values range from {R.min()} to {R.max()}")
```

我们也可以把图像转换为灰度图像，这样只需一个值层，取值从 0（黑色）到 1（白色）。

```{code-cell}
from skimage.color import rgb2gray
A = rgb2gray(img)
A[:5, :5]
print("upper left corner of grayscale:")
print(A[:5, :5])
print(f"gray values range from {A.min()} to {A.max()}")
```

```{code-cell}
imshow(A, cmap='gray')
axis('off');
```

对灰度矩阵做的一些改动很容易从视觉上理解。

```{code-cell}
imshow(flipud(A), cmap='gray')
axis('off');
```
``````

### 7.2 @section-matrixanaly-evd

(demo-evd-eigen-python)=
``````{dropdown} @demo-evd-eigen
:open:

```{index} ! Python; eig
```

`scipy.linalg` 中的 `eig` 函数会返回一个特征值向量和一个由相应特征向量组成的矩阵。

```{code-cell}
from numpy.linalg import eig
A = pi * ones([2, 2])
d, V = eig(A)
print("eigenvalues:", d)
```

我们可以验证这确实是一个特征值分解（尽管实际计算中我们从不对矩阵求逆）。

```{code-cell}
from numpy.linalg import inv
D = diag(d)
print(f"should be near zero: {norm(A - V @ D @ inv(V), 2):.2e}")
```

如果矩阵不能对角化，程序不会给出提示，但 `V` 会是奇异矩阵。稳健的检测方法是计算 $\kappa(\mathbf{V})$。

```{index} condition number; of a matrix
```

```{index} Python; cond
```

```{code-cell}
from numpy.linalg import cond
A = array([[1, 1], [0, 1]])
d, V = eig(A)
print(f"cond(V) is {cond(V):.2e}")
```

不过，即使矩阵不能对角化，等式 $\mathbf{A}\mathbf{V} = \mathbf{V}\mathbf{D}$ 在舍入误差范围内仍然成立。

```{code-cell}
print(f"should be near zero: {norm(A @ V - V @ diag(d), 2):.2e}")
```
```
``````

(demo-evd-bauerfike-python)=
``````{dropdown} @demo-evd-bauerfike
:open:

我们先定义一个厄米矩阵。注意，我们把矩阵的*共轭转置*加到矩阵自身上。

```{code-cell}
n = 7
A = random.randn(n, n) + 1j * random.randn(n, n)
A = (A + conj(A.T)) / 2
```

```{index} Python; cond
```

我们通过检查 $\kappa(\mathbf{V}) = 1$（在舍入误差范围内）来确认矩阵 $\mathbf{A}$ 是正规矩阵。

```{code-cell}
from numpy.linalg import eig
d, V = eig(A)
print(f"eigenvector matrix has condition number {cond(V):.5f}")
```

现在我们扰动 $\mathbf{A}$，并观察特征值受到的影响。注意，Bauer–Fike 定理使用的是绝对差，而不是相对差。由于特征值的排列顺序可能改变，我们考察所有成对的差，并取其中的最小值。

```{code-cell}
E = random.randn(n, n) + 1j * random.randn(n, n)
E = 1e-8 * E / norm(E, 2)
dd, _ = eig(A + E)
dist = array([min([abs(x - y) for x in dd]) for y in d])
print(dist)
```
正如所承诺的，特征值的扰动不会超过原矩阵的范数意义下的扰动。

现在来看看三角矩阵会出现什么情况。

```{code-cell}
n = 20
x = arange(n) + 1
A = triu(outer(x, ones(n)))
print(A[:5, :5])
```

这个矩阵与正规矩阵相去甚远。

```{code-cell}
d, V = eig(A)
print(f"eigenvector matrix has condition number {cond(V):.2e}")
```

因此，特征值的变化可能大得多。

```{code-cell}
E = random.randn(n, n) + 1j * random.randn(n, n)
E = 1e-8 * E / norm(E, 2)
dd, _ = eig(A + E)
dist = array([min([abs(x - y) for x in dd]) for y in d])
print(f"Maximum eigenvalue change is {max(dist):.2e}")
print(f"The Bauer-Fike upper bound is {cond(V) * norm(E, 2):.2e}")
```

如果把许多扰动矩阵的特征值都画出来，就会得到一团点，大致表示用单精度精度表示这个矩阵时可能出现的所有特征值。

```{code-cell}
clf
scatter(d, zeros(n), 18)
axis("equal") 
for _ in range(100):
    E = random.randn(n, n) + 1j * random.randn(n, n)
    E = finfo(np.float32).eps * E / norm(E, 2)
    dd, _ = eig(A + E)
    scatter(real(dd), imag(dd), 2, 'k')
```

图中可以看到，有些特征值受到的影响远大于其他特征值。这种情况并不少见，但 Bauer–Fike 定理无法解释它。
``````

(demo-evd-francisqr-python)=
``````{dropdown} @demo-evd-francisqr
:open:
我们先取一组已知的特征值和一组正交特征向量基。

```{code-cell}
from numpy.linalg import qr
D = diag([-6, -1, 2, 4, 5])
V, R = qr(random.randn(5, 5))
A = V @ D @ V.T    # note that V.T = inv(V) here
```

```{code-cell}
print(sort(eig(A)[0]))
```

现在求 QR 分解，然后交换两个因子的位置。

```{code-cell}
Q, R = qr(A)
A = R @ Q;
```

结果表明，这是一个相似变换，因此特征值保持不变。

```{code-cell}
print(sort(eig(A)[0]))
```

值得注意的是（但这并非显而易见），如果反复进行这一变换，所得矩阵会收敛到 $\mathbf{D}$。

```{code-cell}
for k in range(40):
    Q, R = qr(A)
    A = R @ Q
set_printoptions(precision=4)
print(A)
```
``````

### 7.3 @section-matrixanaly-svd

(demo-svd-props-python)=
``````{dropdown} @demo-svd-props
:open:
我们使用 `numpy.linalg` 中的标准函数，验证 SVD 的一些基本性质。

```{code-cell}
A = array([[(i + 1.0) ** j for j in range(4)] for i in range(5)])
set_printoptions(precision=4)
print(A)
```

```{index} ! Python; svd
```

这个分解由 `numpy.linalg` 中的 `svd` 函数求得。

```{code-cell}
from numpy.linalg import svd
U, sigma, Vh = svd(A)
print("singular values:")
print(sigma)
```

默认情况下，函数返回完整分解形式。如果 $\mathbf{A}$ 的某个维度非常大，这种形式可能会占用大量内存。

```{code-cell}
print("size of U:", U.shape)
print("size of V:", Vh.T.shape)
```

$\mathbf{U}$ 和 $\mathbf{V}$ 都是正交矩阵（复数情形下为酉矩阵）。注意，返回的是 $\mathbf{V}^*$，而不是 $\mathbf{V}$。

```{code-cell}
print(f"should be near zero: {norm(U.T @ U - eye(5), 2):.2e}")
print(f"should be near zero: {norm(Vh @ Vh.T - eye(4), 2):.2e}")
```

接下来，我们用 `diagsvd` 构造一个矩形对角矩阵，以检验 SVD 所保证的分解关系。

```{code-cell}
from scipy.linalg import diagsvd
S = diagsvd(sigma, 5, 4)
print(f"should be near zero: {norm(A - U @ S @ Vh, 2):.2e}")
```

下面验证奇异值、范数和条件数之间的关系。

```{code-cell}
from numpy.linalg import cond
print("largest singular value:", sigma[0])
print("2-norm of the matrix:  ", norm(A, 2))
print("singular value ratio:", sigma[0] / sigma[-1])
print("2-norm condition no.:", cond(A, 2))
```

对于行数远多于列数的矩阵，薄 SVD 形式更节省内存，因为 $\mathbf{U}$ 的形状不变。

```{code-cell}
A = random.randn(1000, 10)
U, sigma, Vh = svd(A, full_matrices=False)
print("size of U:", U.shape)
print("size of V:", Vh.shape)
```
``````

### 7.4 @section-matrixanaly-symm-eig

(demo-symm-eig-rayleigh-python)=
``````{dropdown} @demo-symm-eig-rayleigh
:open:
我们使用一个已知特征值分解的对称矩阵，其特征值为从 1 到 20 的整数。

```{code-cell}
from numpy.linalg import qr
n = 20
d = arange(n) + 1
D = diag(d)
V, _ = qr(random.randn(n, n))    # get a random orthogonal V
A = V @ D @ V.T
```

瑞利商是一个以向量为自变量、取值为标量的函数。

```{code-cell}
R = lambda x: dot(x, A @ x) / dot(x, x)
```

在特征向量处计算 Rayleigh 商，得到的就是对应的特征值。

```{code-cell}
print(R(V[:, 6]))
```

如果 Rayleigh 商的输入与某个特征向量相差不超过一个较小的 $\delta$，那么输出与对应特征值相差 $O(\delta^2)$。在这个实验中，我们观察到：近似特征向量的精度每提高一位，Rayleigh 商给出的特征值估计就会多出两位精度。

```{code-cell}
results = PrettyTable(["perturbation size", "R.Q. - λ"])
for delta in 1 / 10 ** arange(1, 6):
    e = random.randn(n)
    e = delta * e / norm(e)
    x = V[:, 5] + e
    quotient = R(x)
    results.add_row([delta, quotient - d[5]])

print(results)
```
``````

### 7.5 @section-matrixanaly-dimreduce

(demo-dimreduce-hello-python)=
``````{dropdown} @demo-dimreduce-hello
:open:
我们用一段文字生成图像，然后将其重新读入为矩阵。

```{code-cell}
text(
    0.5,
    0.5,
    "Hello world",
    dict(fontsize=44),
    horizontalalignment="center",
    verticalalignment="center",
)
axis("off")
savefig("hello.png")
```

```{code-cell}
from skimage.io import imread
from skimage.color import rgb2gray
img = imread("hello.png")[:, :, :3]
A = rgb2gray(img)
print(f"image of size {A.shape}")
```


接下来，我们将看到奇异值逐渐减小，并在约第 $38$ 个奇异值处降至零（更准确地说，降至约为矩阵范数的 $\macheps$ 倍）。

```{code-cell}
from numpy.linalg import svd
U, sigma, Vt = svd(A)
semilogy(sigma, "o")
title("Singular values")
xlabel("$i$"), ylabel("$\\sigma_i$");
```

```{code-cell}
significant = sigma / sigma[0] > 10 * 2**-52
print(f"last significant singular value at index {max(where(significant)[0])}")
```

奇异值的快速衰减表明，我们可以得到相当好的低秩近似。

```{code-cell}
for k in range(4):
    r = 2 + 2 * k
    Ak = U[:, :r] @ diag(sigma[:r]) @ Vt[:r, :]
    subplot(2, 2, k + 1)
    imshow(Ak, cmap="gray", clim=(0.0, 1.0))
    title(f"rank = {r}")
    xticks([]), yticks([])
```

想一想，要重建这些图像需要多少数据。例如，对于秩为 $8$ 的近似，我们只需要 8 个左奇异向量、8 个右奇异向量，以及 8 个奇异值。

```{code-cell}
m, n = A.shape
full_size = m * n
compressed_size = 8 * (m + n + 1)
print(f"compression ratio: {full_size / compressed_size:.1f}")
```
``````

(demo-dimreduce-voting-python)=
``````{dropdown} @demo-dimreduce-voting
:open:
[这个数据文件](https://raw.github.com/fncbook/fnc/master/python/voting.mat)中的矩阵记录了美国参议院第 111 届会议期间对各项法案的投票。（该数据集来自 [voteview.com](https://voteview.com)。）每一行对应一位参议员，每一列对应一次投票。

```{code-cell}
from scipy.io import loadmat
vars = loadmat("voting.mat")
A = vars["A"]
m, n = A.shape
print("size:", (m, n))
```

将投票结果可视化后（黄色表示“赞成”，蓝色表示“反对”），可以看到许多行之间高度相似，这反映了党派团结。

```{code-cell}
imshow(A, cmap="viridis")
xlabel("bill")
ylabel("senator")
title("Votes in 111th U.S. Senate");
```

我们用 {eq}`sing-val-decay` 量化这些值的衰减率。

```{code-cell}
U, sigma, Vt = svd(A)
tau = cumsum(sigma**2) / sum(sigma**2)
plot(range(1, 17), tau[:16], "o")
xlabel("$k$")
ylabel("$\tau_k$")
title("Fraction of singular value energy");
```

第一和第二个奇异三元组分别包含矩阵约 58% 和 17% 的能量。其余奇异三元组的影响都小得多，这表明信息主要是二维的。第一个左奇异向量和第一个右奇异向量也呈现出有趣的结构。

```{code-cell}
subplot(1, 2, 1)
plot(U[:, 0], "o")
xlabel("senator"),title("left singular vector")
subplot(1, 2, 2)
plot(Vt[0, :], "o")
xlabel("bill"), title("right singular vector");
```

两个向量的取值都大量聚集在 $\pm C$ 附近，其中 $C$ 为常数。我们可以粗略地将其理解为某位参议员或某项法案的党派倾向，以及这种倾向所对应的政党。将参议员向量投影到前两个 $\mathbf{V}$ 坐标上，可以将其简洁地降到二维。政治学家把这两个维度称为*党派性*和*跨党派性*。这里，我们按照实际党籍为这些向量着色（数据文件中也提供了党籍）：共和党用红色表示，民主党用蓝色表示，无党派人士用黄色表示。

```{code-cell}
x1 = sigma[0] * U[:, 0]
x2 = sigma[1] * U[:, 1]

Rep = vars["Rep"] - 1
Dem = vars["Dem"] - 1
Ind = vars["Ind"] - 1

scatter(x1[Dem], x2[Dem], color="blue", label="D")
scatter(x1[Rep], x2[Rep], color="red", label="R")
scatter(x1[Ind], x2[Ind], color="darkorange", label="I")

xlabel("partisanship"),  ylabel("bipartisanship")
legend(),  title("111th US Senate in 2D");
```
``````