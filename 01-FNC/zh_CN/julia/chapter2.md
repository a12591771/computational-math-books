---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---

# 第 2 章 

## 函数

(function-forwardsub-julia)=
``````{dropdown} 前向代入
:open:
```{literalinclude} FNCFunctions/src/chapter02.jl
:filename: forwardsub.jl
:start-after: # begin forwardsub
:end-before: # end forwardsub
:linenos: true
:language: julia
```

```{index} Julia; sum
```

```{admonition} 关于代码
:class: dropdown
如果 `i` 等于 1，第 12 行中的 `sum` 会报错，因此我们在循环开始前先处理这种情况。
``` 
``````

(function-backsub-julia)=
``````{dropdown} 后向代入
:open:
```{literalinclude} FNCFunctions/src/chapter02.jl
:filename: backsub.jl
:start-after: # begin backsub
:end-before: # end backsub
:linenos: true
:language: julia
```
``````

(function-lufact-julia)=
`````{dropdown} LU 分解（不稳定）
:open:
```{literalinclude} FNCFunctions/src/chapter02.jl
:filename: lufact.jl
:start-after: # begin lufact
:end-before: # end lufact
:linenos: true
:language: julia
```

```{admonition} 关于代码
:class: dropdown
{numref}`函数 {number} <function-lufact>` 的第 11 行指出了 Julia 中两个微妙的问题。首先，向量和矩阵变量实际上只是指向内存块的引用。与传递数组的全部内容相比，传递这样的引用效率高得多。然而，这也意味着语句 `Aₖ=A` 只是将 `A` 的数组引用复制到变量 `Aₖ` 中。由于二者指向内存中的同一位置，对 `Aₖ` 中元素所做的任何修改也会改动 `A` 中的元素。在这里，我们不希望改变原矩阵，因此使用 `copy` 来创建数组内容的独立副本，并生成指向该副本的新引用。

第二个问题是，即使 `A` 的所有元素都是整数，它的 LU 因子也未必是整数。因此，我们将 `Aₖ` 转换为浮点数，这样第 17 行就不会因为在整数矩阵中生成浮点数而报错。另一种做法是要求调用者一开始就提供浮点数组。
```
`````

(function-plufact-julia)=
``````{dropdown} 带部分主元选取的 LU 分解
:open:
```{literalinclude} FNCFunctions/src/chapter02.jl
:filename: plufact.jl
:start-after: # begin plufact
:end-before: # end plufact
:linenos: true
:language: julia
```
```
``````

## 示例

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```

### 2.1 @section-linsys-polyinterp
(demo-interp-vander-julia)=
``````{dropdown} @demo-interp-vander
:open:

我们创建两个向量，分别存放中国人口数据的年份和人口数，人口数以百万人为单位。

```{code-cell}
year = [1982, 2000, 2010, 2015]; 
pop = [1008.18, 1262.64, 1337.82, 1374.62];
```

:::{index} ! Julia; .-, ! Julia; .+
:::

:::{index} Julia; 广播
:::

以 1980 年为起点，按年计时会很方便。我们用 `.-` 从向量的每个元素中减去一个标量。减法中还会用到一个浮点数，因此结果也采用双精度。
```{tip}
:class: dropdown
带点的运算符（如 `.-` 或 `.*`）逐元素作用，并将标量值广播到与数组元素相匹配的位置。
```

```{code-cell}
t = year .- 1980.0
y = pop;
```

:::{index} ! Julia; 推导式
:::

现在我们有四个数据点 $(t_1,y_1),\dots,(t_4,y_4)$，因此 $n=4$，我们要寻找一个插值三次多项式。下面构造相应的范德蒙德矩阵：

```{tip}
:class: dropdown
方括号内以 `for` 语句结尾的表达式称为**推导式**。它通常是构造向量和矩阵的一种简便、易读的方式。
```

```{code-cell}
V = [ t[i]^j for i in 1:4, j in 0:3 ]
```

:::{index} Julia; \\
:::

要解出多项式系数构成的向量，我们用反斜杠求解线性系统：
```{tip}
:class: dropdown
反斜杠 `\` 用于求解线性方程组。
```

```{code-cell}
c = V \ y
```

反斜杠运算符所用的算法是本章的主要内容。我们可以计算*残差*来检验解。

```{code-cell} julia
y - V * c
```

使用浮点运算时，不现实地期待各个量完全相等；我们能追求的，只是相对差异达到与 $\macheps$ 相当的量级。

根据我们的定义，`c` 中的元素按次数从低到高排列，是插值多项式的系数。我们可以用这个多项式估算 2005 年中国的人口：
```{tip}
:class: dropdown
`Polynomials` 包提供了一些函数，让多项式运算更简便、高效。
```

```{code-cell}
using Polynomials
p = Polynomial(c)    # construct a polynomial
p(2005-1980)         # include the 1980 time shift
```

2005 年官方公布的人口数为 1303.72，因此我们的结果相当不错。 

:::{index} ! Julia; 散点图
:::

我们可以把插值过程可视化。首先，将数据绘制为点。

```{tip}
:class: dropdown
`scatter` 函数用于绘制散点图；也可以指定一条连接各点的线。
```

```{code-cell}
using Plots
scatter(t, y;
    label="actual",  legend=:topleft,
    xlabel="years since 1980",  ylabel="population (millions)", 
    title="Population of China")
```

:::{index} Julia; range
:::

```{index} ! Julia; broadcasting
```

::::{grid} 1 1 2 2
我们想在图中叠加多项式的图像。为此，我们在区间内取一个点向量，并计算多项式在这些点上的值。多项式名称后的点号是一种通用写法，表示将函数作用于数组的每个元素；这种技术称为**广播**。
:::{card}
`range` 函数根据端点以及数值个数或步长，构造等间距的数值序列。

在函数名末尾加点号，就会对该函数进行广播，也就是说，将它作用于向量或矩阵的每个元素。
:::
::::

```{code-cell}
# Choose 500 times in the interval [0,35].
tt = range(0, 35, 500)

# Evaluate the polynomial at all the vector components.
yy = p.(tt)

foreach(println, yy[1:4])
```

:::{index} ! Julia; \!
:::

现在，我们用 `plot!` 将内容添加到当前图中，而不是替换当前图。
```{tip}
:class: dropdown
`plot` 函数用于绘制连接给定 $x$ 值和 $y$ 值的线；也可以指定各点的标记。
按照惯例，名称以感叹号 `!` 结尾的函数会改变某个值或状态，此外还可能返回输出。
```

```{code-cell}
plot!(tt, yy, label="interpolant")
```
``````

### 2.2 @section-linsys-matrices
(demo-matrices-julia)=
``````{dropdown} @demo-matrices
:open:
:::{index} ! Julia; size, ! Julia; length
:::

在 Julia 中，向量和矩阵分别是一维数组和二维数组。矩阵或向量的元素用方括号括起来。用空格表示横向拼接，用分号或换行表示纵向拼接。
```{tip}
:class: dropdown
`size` 函数返回矩阵的行数和列数。用 `length` 获取向量或矩阵的元素个数。
```

```{code-cell}
A = [ 1 2 3 4 5; 50 40 30 20 10
    π sqrt(2) exp(1) (1+sqrt(5))/2 log(3) ]
```

```{code-cell}
m, n = size(A)
```
向量与矩阵并不完全相同：向量只有一个维度，而矩阵有两个维度。用逗号或分号分隔向量的元素：

```{code-cell}
x = [ 3, 3, 0, 1, 0 ]
size(x)
```

不过，在某些情况下，Julia 会把一个 $n$ 维向量视为具有列向量的形状。注意，方括号内改用空格而不是逗号时，结果会有所不同：

```{code-cell}
y = [ 3 3 0 1 0 ]
size(y)
```

这个 $1\times 5$ 矩阵并不等同于一个向量。

在方括号内拼接元素时，可以用矩阵或向量组成分块表示，只要各块的尺寸相容即可。

```{code-cell}
[ x  x ]
```

```{code-cell}
[ x; x ]
```

`zeros` 和 `ones` 函数分别用于构造元素全为零和全为一的矩阵。

```{code-cell}
B = [ zeros(3, 2) ones(3, 1) ]
```

```{index} ! Julia; transpose, ! Julia; adjoint, ! Julia; \'
```

在矩阵后加单引号 `'` 会返回它的伴随矩阵。对于实矩阵，伴随矩阵就是转置；对于复矩阵，元素还会取复共轭。 

```{code-cell}
A'
```

如果 `x` 只是一个向量，那么它的转置具有行向量的形状。

```{code-cell}
x'
```

```{index} ! Julia; range, ! Julia; \:
```

除了直接输入所有元素或用循环逐个生成之外，还有许多简便的方法可以创建向量和矩阵。要生成端点之间等间距的数列，有两种方法。一种是使用冒号 `:`。

```{code-cell}
y = 1:4              # start:stop
```

```{code-cell}
z = 0:3:12           # start:step:stop
```

（严格来说，范围并不算向量，但在大多数情况下，两者的行为完全相同。）如果使用 `range`，也可以指定范围内的点数，而不必指定步长。

```{code-cell}
s = range(-1, 1, 5)
```

:::{index} ! Julia; end, ! Julia; 数组索引
:::

在方括号内给出一个（向量）或两个（矩阵）索引值，即可访问相应元素。 

```{tip}
:class: dropdown
关键字 `end` 表示某个维度中的最后一个元素。这样就不必事先计算并保存矩阵的尺寸。
```

```{code-cell}
a = A[2, end-1]
```

```{code-cell}
x[2]
```

索引可以是向量或范围，此时访问的是矩阵的一个分块。

```{code-cell}
A[1:2, end-2:end]    # first two rows, last three columns
```

```{index} Julia; \:
```

如果某个维度的索引只有 `:`（冒号），就表示该维度上的所有矩阵元素。

```{code-cell}
A[:, 1:2:end]        # all of the odd columns
```

:::{index} ! Julia; diagm
:::

加法、减法、标量乘法、乘法和幂运算，无论是矩阵运算还是向量运算，都使用通常的符号。

```{tip}
:class: dropdown
使用 `diagm` 根据各条对角线构造矩阵。更通用的语法还可以指定超对角线或次对角线上的元素。
```

```{code-cell}
B = diagm( [-1, 0, -5] )   # create a diagonal matrix
```

```{code-cell}
@show size(A), size(B);
BA = B * A     # matrix product
```

这里执行 `A * B` 会报错，因为两个矩阵的维数不兼容。

```{tip}
:class: dropdown
在 Julia 中，错误的正式名称是*异常*。
```

```{code-cell} julia
:tags: [raises-exception]
A * B    # throws an error
```

方阵的整数次幂等于重复进行矩阵乘法。

```{code-cell}
B^3    # same as B*B*B
```

有时，我们只想把矩阵或向量当作普通数组，对其中的每个元素分别执行同一种运算。对于乘法、除法和幂运算，相应的运算符以点号开头。

```{code-cell}
C = -A;
```

由于两个矩阵都是 $3\times 5$，这里执行 `A * C` 会报错，但逐元素运算没有问题。

```{code-cell}
elementwise = A .* C
```

```{index} Julia; broadcasting
```

点运算符两侧的操作数必须大小相同；但如果其中一个是标量，就会将它扩展（或称*广播*）到与另一个操作数相同的大小。

```{code-cell}
x_to_two = x .^ 2
```

```{code-cell}
two_to_x = 2 .^ x
```

大多数数学函数（如 cos、sin、log、exp 和 sqrt）都以标量为操作数。不过，使用特殊的点号语法，可以将任意函数（包括自定义函数）广播到向量或数组的各个元素上。
```{tip}
:class: dropdown
在函数名末尾加点号，表示对数组逐元素应用该函数。
```

```{code-cell}
show(cos.(π * x))    # broadcast to a function
```

与其在多个函数名后分别加点号，不如在表达式前加上 `@.`，这样表达式中的所有运算都会进行广播。

```{code-cell}
show(@. cospi( (x + 1)^3) )    # broadcast an entire expression
```
``````

### 2.3 @section-linsys-linear-systems
(demo-systems-backslash-julia)=
``````{dropdown} @demo-systems-backslash
:open:
对于方阵 $\mathbf{A}$，语法 `A \ b` 在数学上等价于 $\mathbf{A}^{-1} \mathbf{b}$。

```{code-cell}
A = [1 0 -1; 2 2 1; -1 -3 0]
```

```{code-cell}
b = [1, 2, 3]
```

```{code-cell}
x = A \ b
```

```{index} residual
```

检验答案的一种方法是计算一个称为**残差**的量。理想情况下，残差相对于数据中的元素应接近机器精度。

```{code-cell}
residual = b - A * x
```

如果矩阵 $\mathbf{A}$ 是奇异矩阵，可能会报错。

```{code-cell} julia
:tags: [raises-exception]
A = [0 1; 0 0]
b = [1, -1]
x = A \ b    # throws an error
```

```{index} ! Julia; rank
```

在这种情况下，我们可以检查 $\mathbf{A}$ 的秩是否小于其列数；如果是，就说明矩阵奇异。
```{tip}
:class: dropdown
函数 `rank` 用于计算矩阵的秩。不过，对于接近奇异的矩阵，它在数值上并不稳定；这种情形将在后面的一个小节中定义。
```

```{code-cell}
rank(A)
```

奇异矩阵对应的线性方程组可能无解，也可能有无穷多个解，但无论哪种情况，反斜杠运算符都会失败。此外，检测奇异性很像检查两个浮点数是否*完全*相等：由于舍入误差，检测可能会漏掉奇异性。在 {numref}`section-linsys-condition-number` 中，我们将找到一种稳健的方法来完整描述这种情况。
``````

(demo-systems-triangular-julia)=
``````{dropdown} @demo-systems-triangular
:open:
```{index} ! Julia; tril, ! Julia; triu
```

使用 `tril` 函数可以轻松提取任意矩阵的下三角部分。
```{tip}
:class: dropdown
使用 `tril` 返回一个矩阵，其中主对角线上方的元素都被置为零。函数 `triu` 则将主对角线下方的元素置为零。
```

```{code-cell}
A = rand(1.:9., 5, 5)
L = tril(A)
```

我们将用这个矩阵建立并求解一个线性方程组。

```{code-cell}
b = ones(5)
x = FNC.forwardsub(L,b)
```

目前还不清楚这个答案有多准确。不过，残差应为零，或与 $\macheps$ 大小相当。

```{code-cell}
b - L * x
```

```{index} ! Julia; Pair, Julia; diagm
```

接下来，我们构造一个已知精确答案的问题。输入 `\alpha` <kbd>Tab</kbd> 和 `\beta` <kbd>Tab</kbd> 即可得到希腊字母。
```{tip}
:class: dropdown
记号 `0=>ones(5)` 会创建一个 `Pair`。在 `diagm` 中，成对参数分别指定对角线的位置以及要放置在该对角线上的元素。
```

```{code-cell}
α = 0.3
β = 2.2
U = diagm( 0=>ones(5), 1=>[-1, -1, -1, -1] )
U[1, [4, 5]] = [ α - β, β ]
U
```

```{code-cell}
x_exact = ones(5)
b = [α, 0, 0, 0, 1]
```

现在用回代法求解 $\mathbf{x}$，并与已知的精确解比较。

```{code-cell}
x = FNC.backsub(U,b)
err = x - x_exact
```

这里看起来一切正常。但换一个 $\beta$ 值再试，结果就不那么令人放心了。

```{code-cell}
α = 0.3;
β = 1e12;
U = diagm( 0=>ones(5), 1=>[-1, -1, -1, -1] )
U[1, [4, 5]] = [ α - β, β ]
b = [α, 0, 0, 0, 1]

x = FNC.backsub(U,b)
err = x - x_exact
```

起初有 16 位有效数字，最后却只有 4 位精度，这可不太理想！误差的来源不难找出。求解 $x_1$ 时，第一行需要计算 $(\alpha-\beta)+\beta$。由于 $|\alpha|$ 远小于 $|\beta|$，这样的计算很容易因相消而损失有效数字。
``````
### 2.4 @section-linsys-lu
(demo-lu-outertri-julia)= 
``````{dropdown} @demo-lu-outertri
:open:

```{index} Julia; tril, Julia; triu
```
我们来考察两个随机三角矩阵的外积公式。

```{code-cell}
L = tril( rand(1:9, 3, 3) )
```

```{code-cell}
U = triu( rand(1:9, 3, 3) )
```

下面是 {eq}`matrixouter` 中求和所包含的三个外积：
```{tip}
:class: dropdown
虽然 `U[1,:]` 是 `U` 的一行，但它是一个向量，因此默认按列向量理解。
```

```{code-cell}
L[:, 1] * U[1, :]'
```

```{code-cell}
L[:, 2] * U[2, :]'
```

```{code-cell}
L[:, 3] * U[3, :]'
```

仅仅由于三角矩阵中的零元素结构，整个乘积的第一行和第一列都只有第一个外积有贡献。 
``````

(demo-lu-derive-julia)=
``````{dropdown} @demo-lu-derive
:open:
为了说明问题，我们以一个 $4 \times 4$ 矩阵为例。我们用带下标的记号表示它，为接下来的内容做准备。

```{code-cell}
A₁ = [
     2    0    4     3 
    -4    5   -7   -10 
     1   15    2   -4.5
    -2    0    2   -13
    ];
L = diagm(ones(4))
U = zeros(4, 4);
```

现在利用 {eq}`outer-row1`。由于 $L_{11}=1$，可知 $\mathbf{U}$ 的第一行就是 $\mathbf{A}_1$ 的第一行。

```{code-cell}
U[1, :] = A₁[1, :]
U
```

由 {eq}`outer-col1` 可知，可以从 $\mathbf{A}_1$ 的第一列求出 $\mathbf{L}$ 的第一列。 

```{code-cell}
L[:, 1] = A₁[:, 1] / U[1, 1]
L
```

这样，我们得到了 $\mathbf{L}\mathbf{U}$ 在求和式 {eq}`matrixouter` 中的第一项，并将它从 $\mathbf{A}_1$ 中减去。

```{code-cell}
A₂ = A₁ - L[:, 1] * U[1, :]'
```

现在有 $\mathbf{A}_2 = \boldsymbol{\ell}_2\mathbf{u}_2^T + \boldsymbol{\ell}_3\mathbf{u}_3^T + \boldsymbol{\ell}_4\mathbf{u}_4^T.$ 忽略这个等式中各矩阵的第一行和第一列后，剩余部分与一开始的情形相同。具体来说，只有 $\boldsymbol{\ell}_2\mathbf{u}_2^T$ 会影响第二行和第二列，因此现在就可以确定它们。

```{code-cell}
U[2, :] = A₂[2, :]
L[:, 2] = A₂[:, 2] / U[2, 2]
L
```

减去最新得到的外积后，所得矩阵的前 *两* 行和前 *两* 列全为零。

```{code-cell}
A₃ = A₂ - L[:, 2] * U[2, :]'
```

现在，我们可以用类似的方法处理余矩阵右下角的 $2\times 2$ 子矩阵。

```{code-cell}
U[3, :] = A₃[3, :]
L[:, 3] = A₃[:, 3] / U[3, 3]
A₄ = A₃ - L[:, 3] * U[3, :]'
```

最后，我们求出因子中最后一个未知量。

```{code-cell}
U[4, 4] = A₄[4, 4];
```

现在，我们已经得到了完整的 $\mathbf{L}$：

```{code-cell} 
L
```

以及完整的 $\mathbf{U}$：

```{code-cell}
U
```

我们可以计算后向误差，验证所得分解是否确实分解了原矩阵：

```{code-cell} 
A₁ - L * U
```

在浮点运算中，我们不能指望差矩阵恰好为零；这个玩具例子中出现的情况并不现实。只要上面差矩阵的每个元素都与机器精度处于相近的量级，我们就会满意。

``````

(demo-lu-solve-julia)=
``````{dropdown} @demo-lu-solve
:open:
下面给出线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的数据。 

```{code-cell}
A = [2 0 4 3; -4 5 -7 -10; 1 15 2 -4.5; -2 0 2 -13];
b = [4,9,9,4];
```

我们先应用 {numref}`函数 {number} <function-lufact>`，然后求解两个三角方程组。

```{code-cell}
L, U = FNC.lufact(A)
z = FNC.forwardsub(L, b)
x = FNC.backsub(U, z)
```

检查残差后，可以确认我们求得了该方程组的解。

```{code-cell}
b - A*x
```
``````

### 2.5 @section-linsys-efficiency

(demo-flops-mvmult-julia)=
``````{dropdown} @demo-flops-mvmult
:open:
下面给出矩阵-向量乘法的一种直接实现。

```{code-cell}
n = 6
A = randn(n, n)
x = rand(n)
y = zeros(n)
for i in 1:n
    for j in 1:n
        y[i] += A[i, j] * x[j]    # 1 multiply, 1 add
    end
end
```

每个循环都会产生相应的浮点运算次数。该算法的浮点运算总次数为

$$ \sum_{i=1}^n \sum_{j=1}^n 2 = \sum_{i=1}^n 2n = 2n^2. $$

由于矩阵 $\mathbf{A}$ 有 $n^2$ 个元素，而矩阵-向量乘积必须用到所有这些元素，因此一般来说，运算次数似乎不可能低于 $O(n^2)$。

```{index} ! Julia; push\!, ! Julia; for
```

我们用内置的矩阵-向量乘法做个实验。注意，Julia 比较特别：循环有独立于外层代码的变量作用域。因此，下面的 `for n in n` 表示在循环内部，名称 `n` 会依次取此前赋给向量 `n` 的各个值。
```{tip}
:class: dropdown
`push!` 函数会把一个新值添加到向量末尾。
```

```{code-cell}
n = 1000:1000:5000
t = []
for n in n
    A = randn(n, n)  
    x = randn(n)
    time = @elapsed for j in 1:80; A * x; end
    push!(t, time)
end
```

上面的循环在每个 $n$ 值处重复多次，是为了避免计时过短，以致计时器的分辨率产生显著影响。

```{code-cell}
pretty_table([n t];
     column_labels=["size", "time (sec.)"], backend=:html)
```

```{index} Julia; Boolean indexing
```

只看 $n=2000$ 和 $n=4000$ 时的计时结果，它们的比值为
```{tip}
:class: dropdown
这里的表达式 `n.==4000` 会生成一个与 `n` 大小相同的布尔值（真/假）向量。随后用这个结果索引 `t`，只访问比较结果为真的那个值。
```

```{code-cell}
@show t[n.==4000] ./ t[n.==2000];
```

如果运行时间主要由浮点运算次数决定，那么我们预期这个比值为

$$
\frac{2(4000)^2}{2(2000)^2}=4.
$$
``````

(demo-flops-loglog-julia)=
``````{dropdown} @demo-flops-loglog
:open:
我们再重复上一幅图中的实验，这次取更多、更大的 $n$ 值。

```{code-cell}
randn(5,5)*randn(5);  # throwaway to force compilation

n = 400:200:6000
t = []
for n in n
    A = randn(n, n)  
    x = randn(n)
    time = @elapsed for j in 1:50; A * x; end
    push!(t, time)
end
```

在双对数坐标下绘制时间关于 $n$ 的图，相当于绘制这些变量的对数。

```{code-cell}
scatter(n, t, label="data", legend=false,
    xaxis=(:log10, L"n"), yaxis=(:log10, "elapsed time (sec)"),
    title="Timing of matrix-vector multiplications")
```

可以看到，尽管整体情况比较复杂，图像总体上趋向于一条斜率为正的直线。作为对比，我们可以画出一条精确表示 $O(n^2)$ 增长的直线。（所有这类直线的斜率都等于 2。）

```{code-cell}
plot!(n, t[end] * (n/n[end]).^2, l=:dash,
    label=L"O(n^2)", legend=:topleft)
```
``````

(demo-flops-lufact-julia)=
``````{dropdown} @demo-flops-lufact
:open:
我们将用实验检验浮点运算次数为 $O(n^3)$ 这一结论，并使用内置的 `lu` 函数，而不是仅用于讲解的 `lufact`。
```{tip}
:class: dropdown
函数第一次调用时，可能需要较长时间在内存中编译。因此，计时函数时，至少要先运行一次，再开始计时。
```

```{code-cell}
lu(randn(3, 3));   # throwaway to force compilation

n = 400:400:4000
t = []
for n in n
    A = randn(n, n)  
    time = @elapsed for j in 1:12; lu(A); end
    push!(t, time)
end
```

我们在双对数图上绘制计时结果，并将其与 $O(n^3)$ 进行比较。结果可能因机器而有很大差异，但从理论上说，当 $n\to\infty$ 时，数据应该会逐渐与这条直线平行。

```{code-cell}
scatter(n, t, label="data", legend=:topleft,
    xaxis=(:log10, L"n"), yaxis=(:log10, "elapsed time"))
plot!(n, t[end ]* (n/n[end]).^3, l=:dash, label=L"O(n^3)")
```
``````

### 2.6 @section-linsys-pivoting
(demo-pivoting-fail-julia)=
``````{dropdown} @demo-pivoting-fail
:open:
下面给出一个之前见过的矩阵，它可以顺利地进行分解。

```{code-cell}
A = [2 0 4 3 ; -4 5 -7 -10 ; 1 15 2 -4.5 ; -2 0 2 -13];
L, U = FNC.lufact(A)
L
```

如果交换 $\mathbf{A}$ 的第二行和第四行，得到的矩阵仍然非奇异。不过，此时分解会失败。

```{code-cell}
A[[2, 4], :] = A[[4, 2], :]  
L, U = FNC.lufact(A)
L
```

```{index} Julia; NaN
```

结果中出现 `NaN`，说明计算过程中需要执行某个不可能的运算。问题的根源很容易找到。我们可以顺利计算分解中的第一个外积：

```{code-cell}
U[1, :] = A[1, :]
L[:, 1] = A[:, 1] / U[1, 1]
A -= L[:, 1] * U[1, :]'
```

下一步是 `U[2, :] = A[2, :]`，这也没有问题。但接下来要除以 `U[2, 2]`，而它等于零。算法无法继续。
``````

(demo-pivoting-fix-julia)=
``````{dropdown} @demo-pivoting-fix
:open:
下面是 @demo-pivoting-fail 中那个导致问题的矩阵。

```{code-cell}
A₁ = [2 0 4 3 ; -2 0 2 -13; 1 15 2 -4.5 ; -4 5 -7 -10]
```

现在，我们找出第一列中绝对值最大的候选主元。我们不关心符号，所以先取绝对值，再求最大值。
```{tip}
:class: dropdown
`argmax` 函数返回向量或矩阵中最大元素的位置。
```


```{code-cell}
i = argmax( abs.(A₁[:, 1]) ) 
```

我们从矩阵中取出这一行，放入 $\mathbf{U}$。这样就能保证在求 $\boldsymbol{\ell}_1$ 时所需的除法有效。

```{code-cell}
L, U = zeros(4,4),zeros(4,4)
U[1, :] = A₁[i, :]
L[:, 1] = A₁[:, 1] / U[1, 1]
A₂ = A₁ - L[:, 1] * U[1, :]'
```

注意，$\mathbf{A}_2$ 多出了一行零和一列零，不过零行是第四行，而不是第一行。尽管如此，我们仍继续计算，在下一次外积中选取第 2 列中可能的最大主元。

```{code-cell}
@show i = argmax( abs.(A₂[:, 2]) ) 
U[2, :] = A₂[i, :]
L[:, 2] = A₂[:, 2] / U[2, 2]
A₃ = A₂ - L[:, 2] * U[2, :]'
```

现在，第三行和第二列都已被消去。我们可以完成这一过程了。

```{code-cell}
@show i = argmax( abs.(A₃[:, 3]) ) 
U[3, :] = A₃[i, :]
L[:, 3] = A₃[:, 3] / U[3, 3]
A₄ = A₃ - L[:, 3] * U[3, :]'
```

```{code-cell}
@show i = argmax( abs.(A₄[:, 4]) ) 
U[4, :] = A₄[i, :]
L[:, 4] = A₄[:, 4] / U[4, 4];
```

我们确实得到了原矩阵的一个分解：

```{code-cell}
A₁ - L * U
```

并且，$\mathbf{U}$ 具有所要求的结构：

```{code-cell}
U
```

但是，$\mathbf{L}$ 不再是三角矩阵。

```{code-cell}
L
```
``````

(demo-pivoting-permute-julia)=
``````{dropdown} @demo-pivoting-permute
:open:
这里再次给出 @demo-pivoting-fix 中的矩阵。

```{code-cell}
A = [2 0 4 3 ; -2 0 2 -13; 1 15 2 -4.5 ; -4 5 -7 -10]
```

在分解过程中，主元依次从第 4、3、2 行选取，最后从第 1 行选取。如果我们按这个顺序重排 $\mathbf{A}$ 的各行，那么算法的运行过程就与 {numref}`section-linsys-lu` 中的普通 LU 分解完全相同。 

```{code-cell}
B = A[[4, 3, 2, 1], :]
L, U = FNC.lufact(B);
```

得到的 $\mathbf{U}$ 与之前相同：

```{code-cell}
U
```

$\mathbf{L}$ 的各行也与之前相同，只是现在按三角形顺序排列：

```{code-cell}
L
```
``````

(demo-pivoting-usage-julia)=
``````{dropdown} @demo-pivoting-usage
:open:
`plufact` 的第三个输出是置换向量，我们需要用它对 $\mathbf{A}$ 进行置换。

```{code-cell}
A = rand(1:20, 4, 4)
L, U, p = FNC.plufact(A)
A[p,:] - L * U   # should be ≈ 0
```

给定向量 $\mathbf{b}$，求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 时，先对 $\mathbf{b}$ 的各个分量进行置换，然后按之前的方法继续求解。

```{code-cell}
b = rand(4)
z = FNC.forwardsub(L,b[p])
x = FNC.backsub(U,z)
```

残差检验通过：

```{code-cell}
b - A*x
```
``````

(demo-pivoting-builtin-julia)=
``````{dropdown} @demo-pivoting-builtin
:open:
使用 `A \ b` 这一语法时，程序会先对矩阵 `A` 进行 PLU 分解，然后进行两次三角方程组求解。

```{code-cell}
A = randn(500, 500)    # 500x500 with normal random entries
A \ rand(500)          # force compilation for timing
@elapsed for k=1:50; A \ rand(500); end
```

在 {numref}`section-linsys-efficiency` 中，我们指出，分解是求解过程中耗时最多的一步。内置包 `LinearAlgebra` 中的 `lu` 函数会返回一个分解对象，因此对于同一个矩阵，只需执行一次这项耗时的操作。

```{code-cell}
factored = lu(A)       # store factorization result
factored \ rand(500)   # force compilation for timing
@elapsed for k=1:50; factored \ rand(500); end
```
``````

(demo-pivoting-stable-julia)=
``````{dropdown} @demo-pivoting-stable
:open:
令 $\epsilon=10^{-12}$，为这个矩阵构造一个精确解为 $[1,1]$ 的线性方程组：

```{code-cell}
ϵ = 1e-12
A = [-ϵ 1; 1 -1]
b = A * [1, 1]
```

不进行选主元也能分解矩阵并求出 $\mathbf{x}$。

```{code-cell}
L, U = FNC.lufact(A)
x = FNC.backsub( U, FNC.forwardsub(L, b) )
```

注意，$x_1$ 只有约 5 位有效数字。若进一步减小 $\epsilon$，结果还会更加不准确：

```{code-cell}
ϵ = 1e-20; A = [-ϵ 1; 1 -1]
b = A * [1, 1]
L, U = FNC.lufact(A)
x = FNC.backsub( U, FNC.forwardsub(L, b) )
```

这种现象并非问题病态所致——使用 PLU 分解求解时，结果完全准确：

```{code-cell}
A \ b
```
``````

### 2.7 @section-linsys-norms
(demo-norms-vector-julia)=
``````{dropdown} @demo-norms-vector
:open:

```{index} ! Julia; norm
```

在 Julia 中，`LinearAlgebra` 包提供了计算向量范数的 `norm` 函数。

```{code-cell}
x = [2, -3, 1, -1]
twonorm = norm(x)         # or norm(x,2)
```

```{code-cell}
infnorm = norm(x, Inf)
```

```{code-cell}
onenorm = norm(x, 1)
```

```{index} ! Julia; normalize
```

此外，`normalize` 函数会将向量除以它的范数，从而得到一个单位向量。

```{code-cell}
normalize(x, Inf)
```
``````

(demo-norms-matrix-julia)=
``````{dropdown} @demo-norms-matrix
:open:
```{code-cell}
A = [ 2 0; 1 -1 ]
```

在 Julia 中，`norm` 可用于计算向量范数和矩阵的 Frobenius 范数。Frobenius 范数相当于先把矩阵的各个元素排成一个向量，再计算其 2-范数。

```{code-cell}
Fronorm = norm(A)
```

```{index} ! Julia; opnorm
```

````{warning}
在 Julia 中，`norm(A)` 计算的是矩阵的 Frobenius 范数，而不是诱导范数。要计算诱导范数，请使用 `opnorm`。
````

`opnorm` 默认计算 2-范数。

```{code-cell}
twonorm = opnorm(A)
```

也可以计算 1-范数。

```{code-cell}
onenorm = opnorm(A, 1)
```

```{index} ! Julia; maximum, ! Julia; minimum, ! Julia; sum
```

根据 {eq}`mxonenorm`，矩阵的 1-范数等于各列元素绝对值之和的最大值。
```{tip}
:class: dropdown
使用 `sum` 沿矩阵的某个维度求和。省略 `dims` 参数，则对整个矩阵求和。
`maximum` 和 `minimum` 函数也可沿某个维度或对整个矩阵取最大值或最小值。要一次得到这两个值，可以使用 `extrema`。
```

```{code-cell}
# Sum down the rows (1st matrix dimension):
maximum( sum(abs.(A), dims=1) )   
```

类似地，我们可以计算 $\infty$-范数，并检验它的公式。

```{code-cell}
infnorm = opnorm(A, Inf)
```

```{code-cell}
 # Sum across columns (2nd matrix dimension):
maximum( sum(abs.(A), dims=2) )  
```
接下来，我们用几何图像说明 2-范数。首先，在 $\real^2$ 的单位圆上采样大量向量。
```{tip}
:class: dropdown
函数也可以作为值使用，例如作为向量的元素。 
```

```{code-cell}
# Construct 601 unit column vectors.
θ = 2π * (0:1/600:1)   # type \theta then Tab
x = [ fun(t) for fun in [cos, sin], t in θ ];
```

```{index} ! Julia; subplots
```

要创建由多个子图组成的图形，先调用带有 `layout` 参数的 `plot`，再调用带有 `subplot` 参数的 `plot!`。

```{code-cell}
plot(aspect_ratio=1, layout=(1, 2),
    xlabel=L"x_1",  ylabel=L"x_2")
plot!(x[1, :], x[2, :], subplot=1, title="Unit circle") 
```

线性函数 $\mathbf{f}(\mathbf{x}) = \mathbf{A}\mathbf{x}$ 定义了从 $\real^2$ 到 $\real^2$ 的映射。只需进行一次矩阵乘法，就能将 `A` 作用于 `x` 的每一列。

```{code-cell}
Ax = A * x;
```

变换后这些向量的像构成一个椭圆。

```{code-cell}
plot!(Ax[1, :], Ax[2, :], 
    subplot=2, title="Image under x → Ax")
```

这个椭圆恰好与半径为 $\|\mathbf{A}\|_2$ 的圆相切。

```{code-cell}
plot!(twonorm*x[1, :], twonorm*x[2, :], subplot=2, l=:dash)
```
``````


### 2.8 @section-linsys-condition-number
(demo-condition-bound-julia)=
``````{dropdown} @demo-condition-bound
:open:

```{index} ! Julia; cond
```
Julia 提供了计算矩阵条件数的函数 `cond`。默认使用 2-范数。以希尔伯特矩阵族为例：众所周知，这类矩阵的条件很差。下面给出一个 $6\times 6$ 的例子。
```{tip}
:class: dropdown
输入 `\kappa`，然后按 <kbd>Tab</kbd> 键，即可得到希腊字母 $\kappa$。
```

```{code-cell}
A = [ 1 / (i + j) for i in 1:6, j in 1:6 ]
κ = cond(A)
```

由于 $\kappa\approx 10^8$，从 $\mathbf{A}$ 和 $\mathbf{b}$ 求出 $\mathbf{x}$ 的过程中，精度可能损失近 8 位。这与所用算法无关；只要数据以有限精度表示，这种损失就不可避免。

我们来构造一个线性方程组问题，观察扰动的影响。我们会确保自己知道精确解。

```{code-cell}
x = 1:6
b = A * x
```

现在将系统矩阵和向量分别随机扰动，扰动的范数为 $10^{-10}$。

```{code-cell} 
# type \Delta then Tab to get Δ
ΔA = randn(size(A));  ΔA = 1e-10 * (ΔA / opnorm(ΔA));
Δb = randn(size(b));  Δb = 1e-10 * normalize(Δb);
```

我们用带主元选取的 LU 分解求解扰动后的问题，看看解发生了怎样的变化。

```{code-cell}
new_x = ((A + ΔA) \ (b + Δb))
Δx = new_x - x
```

下面是解的相对误差。

```{code-cell}
@show relative_error = norm(Δx) / norm(x);
```

下面给出根据原矩阵的条件数得到的误差上界。

```{code-cell}
println("Upper bound due to b: $(κ * norm(Δb) / norm(b))")
println("Upper bound due to A: $(κ * opnorm(ΔA) / opnorm(A))")
```

即使我们没有手动扰动数据，机器舍入也会造成相对量级为 $\macheps$ 的扰动。

```{code-cell}
Δx = A\b - x
@show relative_error = norm(Δx) / norm(x);
@show rounding_bound = κ * eps();
```

更大的希尔伯特矩阵条件更差：

```{code-cell}
A = [ 1 / (i + j) for i=1:14, j=1:14 ];
κ = cond(A)
```

注意，$\kappa$ 大于 $1/\macheps$。因此，原则上我们得到的答案相对误差可能超过 100%。

```{code-cell}
rounding_bound = κ*eps()
```

我们来检验这个预测。

```{code-cell}
x = 1:14
b = A * x  
Δx = A\b - x
@show relative_error = norm(Δx) / norm(x);
```

正如预期，解在 2-范数下没有任何有效数字。
``````

### 2.9 @section-linsys-structure
(demo-structure-banded-julia)=
``````{dropdown} @demo-structure-banded
:open:
```{index} ! Julia; fill, Julia; diagm, ! Julia; diag
```

下面是一个小型三对角矩阵。注意，超对角线和次对角线上的元素都比主对角线少一个。
```{tip}
:class: dropdown
使用 `fill` 可以创建指定大小的数组，并将每个元素设为给定的值。
```

```{code-cell}
A = diagm( -1 => [4, 3, 2, 1, 0], 
    0 => [2, 2, 0, 2, 1, 2], 
    1 => fill(-1, 5) )
```

```{index} ! Julia; diag
```

我们可以用 `diag` 函数提取任意一条对角线上的元素。主对角线的编号为零；其右上方的对角线编号为正，左下方的对角线编号为负。
```{tip}
:class: dropdown
`diag` 函数可以提取矩阵中指定对角线上的元素。
```

```{code-cell}
@show diag_main = diag(A);
@show diag_minusone = diag(A, -1);
```
在不选主元的 LU 分解中，$\mathbf{A}$ 的下带宽和上带宽会分别保留在两个因子中。 

```{code-cell}
L, U = FNC.lufact(A)
L
```

```{code-cell}
U
```
``````

(demo-structure-symm-julia)=
``````{dropdown} @demo-structure-symm
:open:

先来看一个对称矩阵 $\mathbf{A}$。

```{code-cell}
A₁ = [  2     4     4     2
        4     5     8    -5
        4     8     6     2
        2    -5     2   -26 ];
```

我们不进行选主元，因此主元位于位置 (1,1)。它将成为 $\mathbf{D}$ 对角线上的第一个元素。然后，我们用这个主元相除，得到 $\mathbf{L}$ 的第一列。

```{code-cell}
L = diagm(ones(4))
d = zeros(4)
d[1] = A₁[1, 1]
L[:, 1] = A₁[:, 1] / d[1]
A₂ = A₁ - d[1] * L[:, 1] * L[:, 1]'
```

现在，对由第 2 至第 4 行和第 2 至第 4 列组成的子矩阵，我们也做好了同样的准备。

```{code-cell}
d[2] = A₂[2, 2]
L[:, 2] = A₂[:, 2] / d[2]
A₃ = A₂ - d[2] * L[:, 2] * L[:, 2]'
```

我们沿着对角线继续计算。

```{code-cell}
d[3] = A₃[3, 3]
L[:, 3] = A₃[:, 3] / d[3]
A₄ = A₃ - d[3] * L[:, 3] * L[:, 3]'
d[4] = A₄[4, 4]
@show d;
L
```

至此，我们得到了所需的分解，可以验证如下：

```{code-cell}
opnorm(A₁ - (L * diagm(d) * L'))
```
``````

(demo-structure-cholesky-julia)=
``````{dropdown} @demo-structure-cholesky
:open:
随机选取的矩阵几乎不可能是对称矩阵。不过，有一种简单的方法可以将矩阵对称化。

```{code-cell}
A = rand(1.0:9.0, 4, 4)
B = A + A'
```

```{index} ! Julia; cholesky
```

类似地，随机选取的对称矩阵也不太可能是正定矩阵。若矩阵不是正定的，Cholesky 算法总能检测出来，并以报错退出。
```{tip}
:class: dropdown
如果可能，`cholesky` 函数会计算 Cholesky 分解；如果矩阵不是正定的，则会报错。不过，它*不会*检查矩阵是否对称。
```

```{code-cell}
:tags: [raises-exception]
cholesky(B)    # throws an error
```

构造一个对称正定矩阵来试用 Cholesky 分解并不难。

```{code-cell}
B = A' * A
cf = cholesky(B)
```

返回结果是一个分解对象。还需要一步才能将分解因子提取为矩阵：

```{code-cell}
R = cf.U
```

下面验证这个分解：

```{code-cell}
opnorm(R' * R - B) / opnorm(B)
```
``````