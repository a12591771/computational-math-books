---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---

# 第 2 章 

## 函数

(function-forwardsub-python)=
``````{dropdown} 前向代入
:open:
```{literalinclude} fncbook/fncbook/chapter02.py
:filename: forwardsub.py
:start-line: 2
:end-line: 14
:linenos: true
:language: python
```
``````

(function-backsub-python)=
``````{dropdown} 回代
:open:
```{literalinclude} fncbook/fncbook/chapter02.py
:filename: backsub.py
:start-line: 17
:end-line: 29
:linenos: true
:language: python
```
``````

(function-lufact-python)=
`````{dropdown} LU 分解（不稳定）
:open:
```{literalinclude} fncbook/fncbook/chapter02.py
:filename: lufact.py
:start-line: 31
:end-line: 49
:linenos: true
:language: python
```

```{admonition} 关于代码
:class: dropdown
{numref}`函数 {number} <function-lufact>` 的第 11 行指出了一个微妙的问题。数组变量实际上只是指向内存块的引用。与传递数组的全部内容相比，传递这样的引用效率高得多。不过，这也意味着，语句 `A_k = A` 只会把数组 `A` 的引用复制给新变量。之后对 `A_k` 中元素所做的任何修改，也会改动 `A` 中的元素，因为二者指向内存中的同一位置。在这里，我们不想改动原矩阵，因此使用 `copy` 创建数组内容的独立副本，并生成一个指向该副本的新引用。
``` 
`````

(function-plufact-python)=
``````{dropdown} 带部分选主元的 LU 分解
:open:
```{literalinclude} fncbook/fncbook/chapter02.py
:filename: plufact.py
:start-line: 51
:end-line: 71
:linenos: true
:language: python
```
``````

## 例子

```{code-cell} 
:tags: remove-cell
1+2
exec(open("FNC_init.py").read())
```

### 2.1 @section-linsys-polyinterp
(demo-interp-vander-python)=
``````{dropdown} @demo-interp-vander
:open:
我们为中国人口数据创建两个向量。第一个向量包含人口普查年份，第二个向量包含人口数量，单位为百万人。

```{code-cell} 
year = arange(1980, 2020, 10)   # from 1980 to 2020 by 10
pop = array([984.736, 1148.364, 1263.638, 1330.141])
```

用 1980 年以来的年数来表示时间很方便。 

```{code-cell} 
t = year - 1980
y = pop
```

现在我们有四个数据点 $(t_1,y_1),\dots,(t_4,y_4)$，因此 $n=4$，我们要找一个用于插值的三次多项式。下面构造相应的范德蒙德矩阵： 

```{code-cell} 
V = vander(t)
print(V)
```

:::{index} Python; solve
:::

要通过求解线性方程组 $\mathbf{V} \mathbf{c} = \mathbf{y}$ 来求多项式系数向量，我们使用 `scipy.linalg` 中的 `solve`：

```{code-cell}
from scipy import linalg
c = linalg.solve(V, y)
print(c)
```
`solve` 所用的算法是本章的主要内容。为检验解是否正确，我们可以计算*残差* $\mathbf{y} - \mathbf{V} \mathbf{c}$；残差应当很小（接近机器精度）。

```{tip}
:class: dropdown
在 NumPy 中，可以用 `@` 或 `matmul` 进行矩阵乘法。
```

```{code-cell} 
print(y - V @ c)
```

按我们的定义，`c` 中的系数按 $t$ 的幂次从高到低排列。利用得到的多项式，我们可以估算 2005 年中国的人口：

```{code-cell} 
p = poly1d(c)          # construct a polynomial
print(p(2005 - 1980))     # apply the 1980 time shift
```

官方统计数字为 1303.72，因此我们的估算相当准确。

我们可以把插值过程可视化。首先，将数据画成点；然后再画出插值函数，并注意把变量 $t$ 平移回实际年份。

```{code-cell} 
scatter(year, y, color="k", label="data");
tt = linspace(0, 30, 300)   # 300 times from 1980 to 2010
plot(1980 + tt, p(tt), label="interpolant");
xlabel("year");
ylabel("population (millions)");
title("Population of China");
legend();
```
``````

### 2.2 @section-linsys-matrices
(demo-matrices-python)=
``````{dropdown} @demo-matrices
:open:
```{note}
虽然 NumPy 确实分别提供了矩阵和二维数组的表示方式，但官方并不建议使用专门的矩阵类。这里我们遵循这一建议，用数组表示矩阵和向量。
```

:::{index} ! Python; array, ! Python; shape
:::

<!-- :::{index}
see: Python; size, Python; shape
::: -->

创建向量时，用方括号括住各个元素，并用逗号分隔。

```{code-cell} 
x = array([3, 3, 0, 1, 0 ])
print(x.shape)
```

要构造矩阵，可以嵌套方括号，形成一个“向量的向量”。内层向量就是矩阵的各行。

```{code-cell} 
A = array([ 
    [1, 2, 3, 4, 5],
    [50, 40, 30, 20, 10], 
    [pi, sqrt(2), exp(1), (1+sqrt(5))/2, log(3)] 
    ])

print(A)
print(A.shape)
```

在本书中，我们把所有向量都视为只有一列的矩阵。但在 NumPy 中并非如此：即使是 $n \times 1$ 数组，也有两个维度，而向量没有。

```{code-cell} 
array([[3], [1], [2]]).shape
```

:::{index} ! Python; hstack, ! Python; vstack
:::

可以用 `hstack` 和 `vstack` 拼接维度相容的数组。

```{code-cell} 
print( hstack([A, A]) )
```

```{code-cell} 
print( vstack([A, A]) )
```

```{index} ! Python; transpose, ! Python; adjoint
```

在矩阵后加上 `.T` 即可将其转置。

```{code-cell} 
print(A.T)
```

对于复数矩阵，我们通常需要取其伴随矩阵（也称厄米共轭），即 `.conj().T`。

```{code-cell} 
print((x + 1j).conj().T)
```

:::{index} ! Python; arange, ! Python; linspace
:::

除了逐项输入或用循环生成，构造向量和矩阵还有许多简便方法。要生成一个向量，使其各项在两个端点之间等距分布，可以选择以下两种方法。

```{code-cell} 
print(arange(1, 7, 2))   # from 1 to 7 (not inclusive), step by 2        
```

```{code-cell} 
print(linspace(-1, 1, 5))   # from -1 to 1 (inclusive), with 5 total values
```

这两种方法的实际区别在于：使用 `arange` 时指定步长，使用 `linspace` 时指定点的个数。

在方括号中给出一个索引值（用于向量）或两个索引值（用于矩阵），即可访问相应元素。**在 Python 中，索引总是从零开始，而不是从 1 开始。**

```{code-cell} 
A = array([ 
    [1, 2, 3, 4, 5],
    [50, 40, 30, 20, 10], 
    linspace(-5, 5, 5) 
    ])
x = array([3, 2, 0, 1, -1 ])
```

```{code-cell} 
print("row 2, col 3 of A:", A[1, 2])
print("first element of x:", x[0])
```

```{index} ! Python; slice, ! Python; \:
```
:::{index} ! Python; indexing arrays
:::

索引也可以是一个范围，此时访问的是矩阵的一个**切片**或子块。范围用冒号表示，格式为 `start:stop`。不过，这个范围的最后一个值是 `stop-1`，而不是 `stop`。

```{code-cell} 
print(A[1:3, 0:2])    # rows 2 and 3, cols 1 and 2
```

如果省略 `start` 或 `stop`，范围就会延伸到第一个或最后一个索引。

```{code-cell} 
print(x[1:])  # elements 2 through the end
```

```{code-cell} 
print(A[:2, 0])  # first two rows in column 1
```

注意上面最后一个例子：即使切片的形状像列向量，结果也只是一个一维向量，既不是行向量，也不是列向量。

冒号范围还有更多变化形式。负值表示从末尾而不是从开头计数。单独一个冒号则表示包含相应维度中的所有元素。

```{code-cell} 
print(A[:-1, :])    # all rows up to the last, all columns
```

最后，`start:stop:step` 表示采用不为 1 的步长或间隔。它可以与其他几种形式组合使用。

```{code-cell} 
print(x[::2])  # all the odd indexes
```

```{code-cell} 
print(A[:, ::-1])  # reverse the columns
```

向量和矩阵的加法、减法、数乘和数除，都可以用通常的符号表示。两个大小相同（NumPy 称之为形状相同）的矩阵会逐元素进行运算。

```{code-cell} 
print(A - 2 * ones([3, 5]))  # subtract two from each element
```

```{index} ! Python; broadcast
```

如果一个运算数的维数少于另一个，Python 会尝试在“缺少”的维度上对它进行**广播**；如果广播后两个运算数的形状相同，运算就可以进行。

```{code-cell} 
print(A - 2)    # subtract two from each element
```

```{code-cell} 
u = array([1, 2, 3, 4, 5])
print(A - u)    # repeat this row for every row of A
```

```{code-cell} 
:tags: raises-exception
v = array([1, 2, 3])
print(A - v)  # broadcasting this would be 3x3, so it's an error
```

```{code-cell} 
print(A - v.reshape([3, 1]))    # broadcasts to each column of A
```

```{index} ! Python; \@, ! Python; matmul
```

<!-- ```{index} 
see: Python; 矩阵乘法, Python; \@
``` -->

```{index} ! Python; diag
```

矩阵—矩阵乘积和矩阵—向量乘积可使用 `@` 或 `matmul` 计算。

```{code-cell} 
B = diag([-1, 0, -5])    # create a diagonal 3x3
print(B @ A)    # matrix product
```

对于这些矩阵的尺寸，$AB$ 没有定义。

```{code-cell} 
:tags: raises-exception
print(A @ B)    # incompatible sizes
```

```{index} ! Python; elementwise multiplication, Python; broadcasting
```

乘法运算符 `*` 专用于逐元素乘法。经过可能的广播后，两个操作数必须具有相同的尺寸。

```{code-cell} 
:tags: raises-exception
print(B * A)    # not the same size, so it's an error
```

```{code-cell} 
print((A / 2) * A)    # elementwise
```
要逐元素求幂，请使用双星号。此操作也会进行广播。

```{code-cell} 
print(B)
print(B**3)
```

```{code-cell} 
print(x)
print(2.0**x)
```

```{danger}
如果 `A` 是矩阵，那么 `A**2` *并不*等同于数学上将它平方。
```


```{index} Python; broadcasting
```

大多数数学函数（如 cos、sin、log、exp 和 sqrt）原本以标量为操作数，但用于数组时会自动广播。

```{code-cell} 
print(cos(pi * x))      
```
``````

### 2.3 @section-linsys-linear-systems
(demo-systems-backslash-python)=
``````{dropdown} @demo-systems-backslash
:open:
对于方阵 $A$，`scipy.linalg` 中的命令 `solve(A, b)` 在数学上等价于 $\mathbf{A}^{-1} \mathbf{b}$。 

```{code-cell} 
A = array([[1, 0, -1], [2, 2, 1], [-1, -3, 0]])
b = array([1, 2, 3])
```

```{code-cell}
from scipy import linalg
x = linalg.solve(A, b)
print(x)
```

```{index} residual
```

检查答案的一种方法是计算一个称为**残差**的量。理想情况下，它应接近机器精度（相对于数据中的元素而言）。

```{code-cell} 
residual = b - A @ x
print(residual)
```

如果矩阵 $\mathbf{A}$ 是奇异矩阵，程序可能会报错。

```{code-cell} 
:tags: raises-exception
A = array([[0, 1], [0, 0]])
b = array([1, -1])
linalg.solve(A, b)    # error, singular matrix
```

奇异矩阵对应的线性方程组可能无解，也可能有无穷多解；无论哪种情况，数值求解都会更加棘手。检测奇异性很像检查两个浮点数是否*完全*相等：舍入误差可能导致检测遗漏。接下来，我们将介绍一种更稳健的方法，全面描述这种情况。
``````

(demo-systems-triangular-python)=
``````{dropdown} @demo-systems-triangular
:open:

```{index} ! Python; tril, ! Python; triu
```

使用 `tril` 函数，可以轻松提取任意矩阵的下三角部分。

```{code-cell} 
A = 1 + floor(9 * random.rand(5, 5))
L = tril(A)
print(L)
```

我们将用这个矩阵建立并求解一个线性方程组。

```{code-cell} 
b = ones(5)
x = FNC.forwardsub(L, b)
print(x)
```

这个答案的精度并不明确。不过，残差应为零，或与 $\macheps$ 大小相当。

```{code-cell} 
b - L @ x
```

接下来，我们构造一个已知精确解的问题。

```{code-cell} 
alpha = 0.3;
beta = 2.2;
U = diag(ones(5)) + diag([-1, -1, -1, -1], k=1)
U[0, 3:5] = [ alpha - beta, beta ]
print(U)
```

```{code-cell} 
x_exact = ones(5)
b = array([alpha, 0, 0, 0, 1])
x = FNC.backsub(U, b)
print("error:", x - x_exact)
```

一切似乎都没问题。但换一个 $\beta$ 值再试一次，结果就更令人担忧了。

```{code-cell} 
alpha = 0.3;
beta = 1e12;
U = diag(ones(5)) + diag([-1, -1, -1, -1], k=1)
U[0, 3:5] = [ alpha - beta, beta ]
b = array([alpha, 0, 0, 0, 1])

x = FNC.backsub(U, b)
print("error:", x - x_exact)
```

从十六位有效数字开始，最后却只得到四位准确数字，实在不理想！不过，误差的来源不难追查。求解 $x_1$ 时，第一行要计算 $(\alpha-\beta)+\beta$。由于 $|\alpha|$ 远小于 $|\beta|$，这种计算很容易因相消而丢失有效数字。
``````

### 2.4 @section-linsys-lu
(demo-lu-outertri-python)= 
``````{dropdown} @demo-lu-outertri
:open:
```{index} Python; tril, Python; triu
```
我们用两个随机三角矩阵来考察外积公式。

```{code-cell}
from numpy.random import randint
L = tril(randint(1, 10, size=(3, 3)))
print(L)
```

```{code-cell}
U = triu(randint(1, 10, size=(3, 3)))
print(U)
```

下面是 {eq}`matrixouter` 中求和项所包含的三个外积：

```{code-cell}
print(outer(L[:, 0], U[0, :]))
```

```{code-cell}
print(outer(L[:, 1], U[1, :]))
```

```{code-cell}
print(outer(L[:, 2], U[2, :]))
```

由于三角矩阵中的零元素结构，整个乘积的第一行和第一列都只有第一个外积有贡献。
``````


(demo-lu-derive-python)=
``````{dropdown} @demo-lu-derive
:open:
为了说明问题，我们以一个 $4 \times 4$ 矩阵为例。我们给它加上下标，为后续推导做准备。

```{code-cell} 
A_1 = array([
     [2,    0,    4,    3], 
     [-4,    5,   -7,  -10], 
     [1,   15,    2,   -4.5],
     [-2,    0,    2,  -13]
        ])
L = eye(4)
U = zeros((4, 4));
```

现在利用 {eq}`outer-row1`。由于 $L_{11}=1$，可知 $\mathbf{U}$ 的第一行就是 $\mathbf{A}_1$ 的第一行。

```{code-cell}
U[0, :] = A_1[0, :]
print(U)
```

由 {eq}`outer-col1` 可知，我们可以根据 $\mathbf{A}_1$ 的第一列求出 $\mathbf{L}$ 的第一列。

```{code-cell}
L[:, 0] = A_1[:, 0] / U[0, 0]
print(L)
```

我们已经得到 $\mathbf{L}\mathbf{U}$ 在求和式 {eq}`matrixouter` 中的第一项，接下来从 $\mathbf{A}_1$ 中减去这一项。

```{code-cell}
A_2 = A_1 - outer(L[:, 0],  U[0, :])
```

现在，$\mathbf{A}_2 = \boldsymbol{\ell}_2\mathbf{u}_2^T + \boldsymbol{\ell}_3\mathbf{u}_3^T + \boldsymbol{\ell}_4\mathbf{u}_4^T.$ 若暂时忽略这个等式中各矩阵的第一行和第一列，那么剩下的部分与起初的情形相同。具体来说，只有 $\boldsymbol{\ell}_2\mathbf{u}_2^T$ 会影响第二行和第二列，因此现在就可以求出它们。

```{code-cell}
U[1, :] = A_2[1, :]
L[:, 1] = A_2[:, 1] / U[1, 1]
print(L)
```
减去最新得到的外积后，所得矩阵的前两行和前两列都为零。

```{code-cell}
A_3 = A_2 - outer(L[:, 1], U[1, :])
```

现在，我们可以用类似的方法处理余项右下角的 $2\times 2$ 子矩阵。

```{code-cell}
U[2, :] = A_3[2, :]
L[:, 2] = A_3[:, 2] / U[2, 2]
A_4 = A_3 - outer(L[:, 2], U[2, :])
```

最后，我们求出因子中最后一个未知量。

```{code-cell}
U[3, 3] = A_4[3, 3]
```

现在，矩阵 $\mathbf{L}$ 的所有元素都已求出：

```{code-cell} 
print(L)
```

矩阵 $\mathbf{U}$ 的所有元素也都已求出：

```{code-cell}
print(U)
```

我们可以计算后向误差，验证所得分解是否确实是原矩阵的正确分解：

```{code-cell} 
A_1 - L @ U
```

在浮点运算中，我们不能像这个简单示例那样，指望差恰好为零。只要上述差矩阵的每个元素都与机器精度同量级，我们就会满意。

``````

(demo-lu-solve-python)=
``````{dropdown} @demo-lu-solve
:open:
下面给出一个线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的数据。 

```{code-cell}
A = array([
    [2, 0, 4, 3], 
    [-4, 5, -7, -10], 
    [1, 15, 2, -4.5],
    [-2, 0, 2, -13]
    ])
b = array([4, 9, 9, 4])
```

我们应用 {numref}`函数 {number} <function-lufact>`，然后进行两次三角求解。

```{code-cell}
L, U = FNC.lufact(A)
z = FNC.forwardsub(L, b)
x = FNC.backsub(U, z)
```

检查残差后，我们可以确信已经求得该方程组的解。

```{code-cell}
b - A @ x
```

``````

### 2.5 @section-linsys-efficiency

(demo-flops-mvmult-python)=
``````{dropdown} @demo-flops-mvmult
:open:

下面是矩阵—向量乘法的一种直接实现。

```{code-cell} 
n = 6
A = random.rand(n, n)
x = ones(n)
y = zeros(n)
for i in range(n):
    for j in range(n):
        y[i] += A[i, j] * x[j]   # 2 flops
```

每个循环都对应若干次浮点运算。该算法的浮点运算总次数为

$$
\sum_{i=1}^n \sum_{j=1}^n 2 = \sum_{i=1}^n 2n = 2n^2.
$$

矩阵 $\mathbf{A}$ 有 $n^2$ 个元素，计算乘积时必须用到所有元素，因此一般来说，浮点运算次数似乎不可能低于 $O(n^2)$。

我们来用内置的矩阵—向量乘法做一个实验。假设浮点运算主导计算时间，因此我们测量运行时间。

```{code-cell} 
N = 400 * arange(1, 11)
t = []
print("  n           t")
for i, n in enumerate(N):
    A = random.randn(n, n)  
    x = random.randn(n)
    start = timer()
    for j in range(50): A @ x
    t.append(timer() - start)
    print(f"{n:5}   {t[-1]:10.3e}")
```

上面对每个 $n$ 都重复多次，是为了避免运行时间太短，以至于计时器的分辨率影响测量结果。

只看 $n=2000$ 和 $n=4000$ 时的运行时间，它们的比值为：

```{code-cell} 
print(t[9] / t[4])
```

如果运行时间主要由浮点运算决定，那么我们预期这个比值为

$$
\frac{2(4000)^2}{2(2000)^2}=4.
$$
``````


(demo-flops-loglog-python)=
``````{dropdown} @demo-flops-loglog
:open:
我们再来重复前一个例子的实验，取更多、更大的 $n$ 值。

```{code-cell} 
N = arange(400, 6200, 200)
t = zeros(len(N))
for i, n in enumerate(N):
    A = random.randn(n,n)  
    x = random.randn(n)
    start = timer()
    for j in range(20): A@x
    t[i] = timer() - start
```

在双对数坐标上绘制时间关于 $n$ 的图，相当于绘制变量的对数，不过这样排版更整齐。

```{code-cell} 
fig, ax = subplots()
ax.loglog(N, t, "-o", label="observed")
ylabel("elapsed time (sec)");
xlabel("$n$");
title("Timing of matrix-vector multiplications");
```

可以看出，尽管整体情况较为复杂，图像仍趋向于一条斜率为正的直线。作为比较，我们可以绘制一条恰好表示 $O(n^2)$ 增长的直线。（这类直线的斜率都等于 2。）

```{code-cell} 
ax.loglog(N, t[-1] * (N/N[-1])**2, "--", label="$O(n^2)$")
ax.legend();  fig
```
``````

(demo-flops-lufact-python)=
``````{dropdown} @demo-flops-lufact
:open:

我们将用从 `scipi.linalg` 导入的 `lu` 函数，通过实验检验浮点运算次数为 $O(n^3)$ 这一结论。

```{code-cell}
from scipy.linalg import lu
N = arange(200, 2600, 200)
t = zeros(len(N))
for i, n in enumerate(N):
    A = random.randn(n,n)  
    start = timer()
    for j in range(5): lu(A)
    t[i] = timer() - start
```

我们在双对数图上绘制运行时间，并与 $O(n^3)$ 进行比较。结果可能因机器而异，但理论上，当 $n\to\infty$ 时，数据曲线应逐渐与这条直线平行。

```{code-cell}
loglog(N, t, "-o", label="obseved")
loglog(N, t[-1] * (N / N[-1])**3, "--", label="$O(n^3)$")
legend();
xlabel("$n$");
ylabel("elapsed time (sec)");
title("Timing of LU factorizations");
```
``````

### 2.6 @section-linsys-pivoting
(demo-pivoting-fail-python)=
``````{dropdown} @demo-pivoting-fail
:open:
下面这个矩阵我们之前见过，它可以顺利地进行分解。

```{code-cell} 
A = array([
    [2, 0, 4, 3],
    [-4, 5, -7, -10],
    [1, 15, 2, -4.5],
    [-2, 0, 2, -13]
    ])
L, U = FNC.lufact(A)
print(L)
```

如果交换 $\mathbf{A}$ 的第二行和第四行，得到的矩阵仍然非奇异。但此时分解会失败。

```{code-cell} 
A[[1, 3], :] = A[[3, 1], :]  
L, U = FNC.lufact(A)
print(L)
```

```{index} Python; NaN
```

结果中出现 `NaN`，说明计算中需要执行某种不可能的运算。问题的根源很容易找到。我们可以顺利计算分解中的第一个外积：

```{code-cell}
U[0, :] = A[0, :]
L[:, 0] = A[:, 0] / U[0, 0]
A -= outer(L[:, 0],  U[0, :])
print(A)
```

下一步是 `U[1, :] = A[1, :]`，这一步没有问题。但接下来我们要除以 `U[1, 1]`，而它等于零。算法无法继续。
``````

(demo-pivoting-fix-python)=
``````{dropdown} @demo-pivoting-fix
:open:
这是来自 @demo-pivoting-fail 的问题矩阵。

```{code-cell}
A_1 = array([
    [2, 0, 4, 3],
    [-2, 0, 2, -13],
    [1, 15, 2, -4.5],
    [-4, 5, -7, -10]
    ])
```

现在，我们在第一列中找出最大的候选主元。我们不关心正负号，因此先取绝对值，再找最大值。
```{tip}
:class: dropdown
`argmax` 函数返回向量或矩阵中最大元素的位置。
```


```{code-cell}
i = argmax( abs(A_1[:, 0]) )
print(i)
```

我们提取矩阵的这一行，并将它放入 $\mathbf{U}$。这样就能保证用于求出 $\boldsymbol{\ell}_1$ 的除法有效。

```{code-cell}
L, U = eye(4), zeros((4, 4))
U[0, :] = A_1[i, :]
L[:, 0] = A_1[:, 0] / U[0, 0]
A_2 = A_1 - outer(L[:, 0], U[0, :])
print(A_2)
```

注意，$\mathbf{A}_2$ 现在多了一行零行和一列零列，但零行是第四行，而不是第一行。不过，我们继续进行下一次外积计算，并在第 2 列中选取尽可能大的主元。

```{code-cell}
i = argmax( abs(A_2[:, 1]) ) 
print(f"new pivot row is {i}")
U[1, :] = A_2[i, :]
L[:, 1] = A_2[:, 1] / U[1, 1]
A_3 = A_2 - outer(L[:, 1], U[1, :])
print(A_3)
```
现在，第三行也被消成了零行，第二列也被消成了零列。我们可以完成这个过程了。

```{code-cell}
i = argmax( abs(A_3[:, 2]) ) 
print(f"new pivot row is {i}")
U[2, :] = A_3[i, :]
L[:, 2] = A_3[:, 2] / U[2, 2]
A_4 = A_3 - outer(L[:, 2], U[2, :])
print(A_4)
```

```{code-cell}
i = argmax( abs(A_4[:, 3]) ) 
print(f"new pivot row is {i}")
U[3, :] = A_4[i, :]
L[:, 3] = A_4[:, 3] / U[3, 3];
```

我们确实得到了原矩阵的一个分解：

```{code-cell}
A_1 - L @ U
```

而且 $\mathbf{U}$ 具有所要求的结构：

```{code-cell}
print(U)
```

但是，$\mathbf{L}$ 的三角结构被破坏了。

```{code-cell}
print(L)
```
``````


(demo-pivoting-permute-python)=
``````{dropdown} @demo-pivoting-permute
:open:
这里再次给出来自 @demo-pivoting-fix 的矩阵。

```{code-cell}
A = array([
    [2, 0, 4, 3],
    [-2, 0, 2, -13],
    [1, 15, 2, -4.5],
    [-4, 5, -7, -10]
    ])
```

随着分解的进行，主元依次选自第 4、3、2 行，最后选自第 1 行（NumPy 的索引分别比行号小 1）。如果我们按这个顺序重排 $\mathbf{A}$ 的各行，那么该算法的运行过程就会与 {numref}`section-linsys-lu` 中不带主元选取的 LU 分解完全相同。

```{code-cell}
B = A[[3, 2, 1, 0], :]
L, U = FNC.lufact(B);
```

我们得到的 $\mathbf{U}$ 与之前相同：

```{code-cell}
print(U)
```

$\mathbf{L}$ 的各行也与之前相同，只是现在按三角结构的顺序排列：

```{code-cell}
print(L)
```
``````

(demo-pivoting-usage-python)=
``````{dropdown} @demo-pivoting-usage
:open:
`plufact` 的第三个输出是我们需要用于置换 $\mathbf{A}$ 的置换向量。

```{code-cell}
A = random.randn(4, 4)
L, U, p = FNC.plufact(A)
A[p, :] - L @ U   # should be ≈ 0
```

给定向量 $\mathbf{b}$，我们先对 $\mathbf{b}$ 的各个分量重新排列，再按前面的方法求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$。

```{code-cell}
b = random.randn(4)
z = FNC.forwardsub(L, b[p])
x = FNC.backsub(U, z)
```

残差检验通过：

```{code-cell}
b - A @ x
```
``````

(demo-pivoting-builtin-python)=
``````{dropdown} @demo-pivoting-builtin
:open:
在 `scipy.solve` 中，矩阵 `A` 先进行 PLU 分解，随后进行两次三角求解。如果想连贯地完成这些步骤，可以使用 `lu_factor` 和 `lu_solve`。

```{code-cell}
from scipy.linalg import lu_factor, lu_solve
A = random.randn(500, 500) 
b = ones(500)  
LU, perm = lu_factor(A)
x = lu_solve((LU, perm), b)
print(linalg.norm(b - A @ x))
```

为什么要这么做？在 {numref}`section-linsys-efficiency` 中，我们已经说明，分解是整个求解过程中代价最高的步骤。分解对象允许我们对每个矩阵只做一次这项代价高昂的工作，然后用它求解多个右端项。

```{code-cell}
start = timer()
for k in range(50): linalg.solve(A, random.rand(500))
print(f"elapsed time for 50 full solves: {timer() - start}")

start = timer()
LU, perm = lu_factor(A)
for k in range(50): lu_solve((LU, perm), random.rand(500))
print(f"elapsed time for 50 shortcut solves: {timer() - start}")
```
``````

(demo-pivoting-stable-python)=
``````{dropdown} @demo-pivoting-stable
:open:
令 $\epsilon=10^{-12}$，用这个矩阵构造一个线性方程组，其精确解为 $[1,1]$：

```{code-cell}
ep = 1e-12
A = array([[-ep, 1], [1, -1]])
b = A @ array([1, 1])
```

我们可以不选主元，直接分解矩阵并求解 $\mathbf{x}$。

```{code-cell}
L, U = FNC.lufact(A)
print(FNC.backsub( U, FNC.forwardsub(L, b) ))
```

注意，$x_1$ 只有约 5 位有效数字。进一步减小 $\epsilon$，结果还会更加不准确：

```{code-cell}
ep = 1e-20;
A = array([[-ep, 1], [1, -1]])
b = A @ array([1, 1])
L, U = FNC.lufact(A)
print(FNC.backsub( U, FNC.forwardsub(L, b) ))
```

这种现象并非问题病态所致——使用 PLU 分解求解时，结果完全准确：

```{code-cell}
from scipy import linalg
print(linalg.solve(A, b))
```
``````

### 2.7 @section-linsys-norms
(demo-norms-vector-python)=
``````{dropdown} @demo-norms-vector
:open:
```{index} ! Python; norm
```

`scipy.linalg` 中的 `norm` 函数可以计算向量范数。

```{code-cell} 
from scipy.linalg import norm
x = array([2, -3, 1, -1])
print(norm(x))       # 2-norm by default
```

```{code-cell} 
print(norm(x, inf))
```

```{code-cell} 
print(norm(x, 1))
```
``````

(demo-norms-matrix-python)=
``````{dropdown} @demo-norms-matrix
:open:
```{code-cell} 
from scipy.linalg import norm
A = array([ [2, 0], [1, -1] ])
```

```{index} ! Python; norm
```

默认的矩阵范数不是 2-范数。要计算 2-范数，必须显式指定。

```{code-cell} 
print(norm(A, 2))
```

也可以计算 1-范数。

```{code-cell} 
print(norm(A, 1))
```

```{index} ! Python; max, Python; sum
```

1-范数等价于 

```{code-cell} 
print(max( sum(abs(A), axis=0)) )  # sum down the rows
```

同样，我们可以计算 $\infty$-范数，并检验相应的公式。

```{code-cell} 
print(norm(A, inf))
```

```{code-cell} 
print(max( sum(abs(A), axis=1)) )  # sum across columns 
```

这里说明 2-范数的几何意义。首先，在 $\real^2$ 的单位圆上取大量向量样本。

```{code-cell} 
theta = linspace(0, 2*pi, 601)
x = vstack([cos(theta), sin(theta)])  # 601 unit columns
```

线性函数 $\mathbf{f}(\mathbf{x}) = \mathbf{A}\mathbf{x}$ 定义了一个从 $\real^2$ 到 $\real^2$ 的映射。只需进行一次矩阵乘法，就能用 `A` 作用于 `x` 的每一列。

```{code-cell} 
y = A @ x
```

我们在左图中绘制单位圆，在右图中绘制所有映射后向量的像：

```{code-cell} 
subplot(1,2,1)
plot(x[0, :], x[1, :])
axis("equal")
title("Unit circle")
xlabel("$x_1$")
ylabel("$x_2$")

subplot(1,2,2)
plot(y[0, :], y[1, :])
plot(norm(A, 2) * x[0, :], norm(A,2) * x[1, :],"--")
axis("equal")
title("Image under map")
xlabel("$y_1$")
ylabel("$y_2$");
```

从右图可以看到，变换后向量的像是一个椭圆，它恰好与半径为 $\|\mathbf{A}\|_2$ 的圆相切。

``````

### 2.8 @section-linsys-condition-number
(demo-condition-bound-python)=
``````{dropdown} @demo-condition-bound
:open:

```{index} ! Python; cond
```

`scipy.linalg` 中的 `cond` 函数用于计算矩阵的条件数。默认使用 2-范数。举例来说，*希尔伯特矩阵*族以病态著称。下面给出一个 $6\times 6$ 的例子。

```{code-cell} 
A = array([ 
    [1/(i + j + 2) for j in range(6)] 
    for i in range(6) 
    ])
print(A)
```

```{code-cell} 
from numpy.linalg import cond
from scipy import linalg
kappa = cond(A)
print(f"kappa is {kappa:.3e}")
```

接下来，我们构造一个线性方程组问题，并预先知道它的精确解。

```{code-cell} 
x_exact = 1.0 + arange(6)
b = A @ x_exact
```

现在，我们用一个范数为 $10^{-12}$ 的向量对数据施加随机扰动。

```{code-cell} 
dA = random.randn(6, 6)
dA = 1e-12 * (dA / linalg.norm(dA, 2))
db = random.randn(6)
db = 1e-12 * (db / linalg.norm(db, 2))
```

我们用内置的带主元 LU 分解求解这个受扰问题，观察解发生了怎样的变化。

```{code-cell} 
x = linalg.solve(A + dA, b + db) 
dx = x - x_exact
```

下面是解的相对误差。

```{code-cell} 
print(f"relative error is {linalg.norm(dx) / linalg.norm(x_exact):.2e}")
```

下面是根据原矩阵的条件数得到的误差上界。

```{code-cell} 
print(f"b_bound: {kappa * 1e-12 / linalg.norm(b):.2e}")
print(f"A_bound: {kappa * 1e-12 / linalg.norm(A, 2):.2e}")
```

即使我们不手动扰动数据，在数值求解线性方程组时，机器精度也会带来扰动。

```{code-cell}
x = linalg.solve(A, b)
print(f"relative error: {linalg.norm(x - x_exact) / linalg.norm(x_exact):.2e}")
print(f"rounding bound: {kappa / 2**52:.2e}")

```

由于 $\kappa\approx 10^8$，从 $A$ 和 $b$ 求得 $x$ 的过程中，最多可能损失 8 位精度。这与算法无关；只要数据用双精度表示，这种损失就不可避免。

更大的希尔伯特矩阵病态程度更严重。

```{code-cell} 
A = array([ [1/(i+j+2) for j in range(14)] for i in range(14) ])
kappa = cond(A)
print(f"kappa is {kappa:.3e}")
```

在计算解之前，请注意 $\kappa$ 大于 `1/eps`。因此，原则上我们可能得到完全错误的答案（也就是说，相对误差可能超过 100%）。

```{code-cell} 
print(f"rounding bound: {kappa / 2**52:.2e}")
```

```{code-cell} 
x_exact = 1.0 + arange(14)
b = A @ x_exact  
x = linalg.solve(A, b)
```

我们得到了一个答案。但事实上，误差确实超过了 100%：

```{code-cell} 
print(f"relative error: {linalg.norm(x - x_exact) / linalg.norm(x_exact):.2e}")
```
``````

### 2.9 @section-linsys-structure
(demo-structure-banded-python)=
``````{dropdown} @demo-structure-banded
:open:
下面这个矩阵的上下带宽都等于 1。这样的矩阵称为三对角矩阵。

```{code-cell} 
A = array([ 
    [2, -1,  0,  0,  0,  0],
    [4,  2, -1,  0,  0,  0],
    [0,  3,  0, -1,  0,  0],
    [0,  0,  2,  2, -1,  0],
    [0,  0,  0,  1,  1, -1],
    [0,  0,  0,  0,  0,  2 ]
    ])
```

```{index} ! Python; diag
```

我们可以用 `numpy` 中的 `diag` 函数提取任意一条对角线上的元素。“主”对角线或中央对角线编号为 0；它右上方的对角线编号为正，左下方的对角线编号为负。

```{code-cell} 
print( diag(A) )
```

```{code-cell} 
print( diag(A, 1) )
```

```{code-cell} 
print( diag(A, -1) )
```

我们也可以用 `diag` 函数指定一条对角线来构造矩阵。

```{code-cell} 
A = A + diag([pi, 8, 6, 7], 2)
print(A)
```

```{code-cell} 
L, U = FNC.lufact(A)
print(L)
```

```{code-cell} 
print(U)
```

注意，上面的例子中，$\mathbf{A}$ 的上下带宽在各个因子矩阵中都得到了保留。
``````

(demo-structure-symm-python)=
``````{dropdown} @demo-structure-symm
:open:
我们从一个对称矩阵 $\mathbf{A}$ 开始。 

```{code-cell} 
A_1 = array([
    [2,     4,     4,     2],
    [4,     5,     8,    -5],
    [4,     8,     6,     2],
    [2,    -5,     2,   -26]
    ])
```

我们不使用主元选取，因此主元位于 $(1,1)$ 位置。它将成为 $\mathbf{D}$ 对角线上的第一个元素。然后，我们用这个主元相除，得到 $\mathbf{L}$ 的第一列。

```{code-cell}
L = eye(4)
d = zeros(4)
d[0] = A_1[0, 0]
L[:, 0] = A_1[:, 0] / d[0]
A_2 = A_1 - d[0] * outer(L[:, 0], L[:, 0])
print(A_2)
```
现在，对于由第 2–4 行和第 2–4 列组成的子矩阵，我们也可以按同样的方式处理了。

```{code-cell}
d[1] = A_2[1, 1]
L[:, 1] = A_2[:, 1] / d[1]
A_3 = A_2 - d[1] * outer(L[:, 1], L[:, 1])
print(A_3)
```

我们沿着对角线继续逐步计算。

```{code-cell}
d[2] = A_3[2, 2]
L[:, 2] = A_3[:, 2] / d[2]
A_4 = A_3 - d[2] * outer(L[:, 2], L[:, 2])
print(A_4)
```

我们得到了所需的分解。

```{code-cell}
d[3] = A_4[3, 3]
print("diagonal of D:")
print(d)
print("L:")
print(L)
```

这应该与机器舍入误差相当：

```{code-cell}
print(norm(A_1 - (L @ diag(d) @ L.T), 2) / norm(A_1))
```
``````

(demo-structure-cholesky-python)=
``````{dropdown} @demo-structure-cholesky
:open:
随机选取的矩阵几乎不可能是对称矩阵。不过，有一种简单的方法可以将矩阵对称化。

```{code-cell} 
A = 1.0 + floor(9 * random.rand(4, 4))
B = A + A.T
print(B)
```

同样，随机生成的对称矩阵也不太可能是正定矩阵。Cholesky 算法总能检测出非正定矩阵：遇到这种矩阵时，它会报错并停止。

```{index} ! Python; cholesky
```

```{code-cell} 
:tags: raises-exception
from scipy.linalg import cholesky
cholesky(B)    # raises an error: not positive definite
```

构造一个对称正定矩阵来试用 Cholesky 分解并不难：

```{code-cell} 
B = A.T @ A
R = cholesky(B)
print(R)
```

```{code-cell} 
print(norm(R.T @ R - B) / norm(B))
```

```{warning} 
`cholesky` 函数 *不会* 检查矩阵是否对称。如果输入矩阵不对称，函数可能会给出毫无意义的结果。
```
``````
