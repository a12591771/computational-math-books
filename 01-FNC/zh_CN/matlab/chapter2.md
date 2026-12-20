---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---

# 第 2 章

## 函数

(function-forwardsub-matlab)=
``````{dropdown} 前向代入
:open:
```{literalinclude} FNC-matlab/forwardsub.m
:linenos: true
:language: matlab
```

```{admonition} 关于代码
:class: dropdown
第 12 行实现了 @forwardsub。该行计算 $\mathbf{L}$ 的第 $i$ 行与解向量 $\mathbf{x}$ 的内积，只使用已经求出的 $\mathbf{x}$ 中的分量。
```
``````

(function-backsub-matlab)=
``````{dropdown} 回代
:open:
```{literalinclude} FNC-matlab/backsub.m
:linenos: true
:language: matlab
```
``````

(function-lufact-matlab)=
`````{dropdown} LU 分解（不稳定）
:open:
```{literalinclude} FNC-matlab/lufact.m
:linenos: true
:language: matlab
```
`````

(function-plufact-matlab)=
``````{dropdown} 带部分选主元的 LU 分解
:open:
```{literalinclude} FNC-matlab/plufact.m
:linenos: true
:language: matlab
```
```
``````

## 例子

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init
1+1;
```

### 2.1 @section-linsys-polyinterp
(demo-interp-vander-matlab)=
``````{dropdown} @demo-interp-vander
:open:
我们创建两个列向量，分别记录中国人口数据中的年份和人口数（单位：百万人）。

```{code-cell}
year = [1982; 2000; 2010; 2015]; 
pop = [1008.18; 1262.64; 1337.82; 1374.62];
```

以 1980 年为起点计量时间会比较方便。

```{code-cell}
t = year - 1980;
y = pop;
```

```{index} ! MATLAB; vander
```

现在有四个数据点 $(t_1,y_1),\dots,(t_4,y_4)$，因此 $n=4$，我们要找一个用于插值的三次多项式。先构造相应的范德蒙德矩阵：

```{code-cell}
V = vander(t)
```

:::{index} MATLAB; \\
:::

要解出多项式系数向量，我们使用反斜杠求解线性方程组：
```{tip}
:class: dropdown
使用 **反斜杠** `\` 求解线性方程组。
```

```{code-cell}
c = V \ y
```

本章将重点讨论反斜杠运算符所使用的算法。我们可以计算*残差*来检验解。

```{code-cell}
y - V * c
```

使用浮点运算时，不应期待不同量之间完全相等；我们能期待的，只是相对差异与 $\macheps$ 大致相当。

按定义，`c` 的元素是插值多项式的系数，按次数从高到低排列。我们可以用这个多项式估算中国 2005 年的人口：

```{code-cell}
p = @(t) polyval(c, t - 1980);  % include the 1980 time shift
p(2005)
```

2005 年公布的人口数为 1303.72，因此我们的结果相当准确。 

:::{index} ! MATLAB; scatter
:::

我们可以把插值过程可视化。首先，将数据绘制为点。
```{tip}
:class: dropdown
`scatter` 函数用于绘制散点图；也可以指定一条线连接这些点。
```

```{code-cell}
scatter(year, y)
xlabel("years since 1980")
ylabel("population (millions)")
title("Population of China")
```

:::{index} ! MATLAB; linspace
:::

接下来，我们要在图中叠加多项式的图像。为此，在区间内选取一个点向量，并计算多项式在这些点处的值。
```{tip}
:class: dropdown
`linspace` 函数根据区间端点和所需的数值个数，生成等间距的数值。
```

```{code-cell}
tt = linspace(1980, 2015, 500);    % 500 times in the interval [1980, 2015]
yy = p(tt);                        % evaluate p at all the vector elements
yy(1:4)
```

```{index} ! MATLAB; hold on, ! MATLAB; plot
```

现在，我们用 `plot!` 将图形添加到当前图中，而不是替换当前图。
```{tip}
:class: dropdown
使用 `hold on` 可将图形添加到已有图中，而不是替换已有图。
`plot` 函数绘制连接给定 $x$ 和 $y$ 值的线；也可以指定在各点处显示的标记。
```

```{code-cell}
hold on 
plot(tt, yy)
legend("data", "interpolant", "location", "northwest");
```
``````

### 2.2 @section-linsys-matrices
(demo-matrices-matlab)=
``````{dropdown} @demo-matrices
:open:
:::{index} ! MATLAB; size, ! MATLAB; length
:::

在 MATLAB 中，每个数值都按矩阵处理。只有一行或一列的矩阵会被视为向量，而 $1\times 1$ 矩阵则被视为标量。 

用方括号括起矩阵或向量的元素。用空格进行横向拼接，用分号或换行表示纵向拼接。
```{tip}
:class: dropdown
`size` 函数返回矩阵的行数和列数。使用 `length` 可获取向量或矩阵中元素的个数。
```


```{code-cell}
A = [ 
    1       2      3             4      5; 
    50     40     30            20     10
    pi sqrt(2) exp(1) (1+sqrt(5))/2 log(3) 
    ]
```

```{code-cell}
[m, n] = size(A)
```

```{code-cell}
x = [ 3, 3, 0, 1, 0 ];   % row vector
size(x)
```

方括号内拼接的元素可以是矩阵或向量，从而构成分块表示；只要各分块的尺寸相容即可。

```{code-cell}
[ x  x ]
```

```{code-cell}
[ x; x ]
```

```{index} ! MATLAB; zeros, ! MATLAB; ones
```

`zeros` 和 `ones` 函数分别构造元素全为零和全为一的矩阵。

```{code-cell}
B = [ zeros(3, 2) ones(3, 1) ]
```

```{index} ! MATLAB; transpose, ! MATLAB; adjoint, ! MATLAB; \'
```

在矩阵后加单引号 `'`，会返回它的伴随矩阵。对于实矩阵，伴随矩阵就是转置；对于复矩阵，元素还会取复共轭。

```{code-cell}
A'
```

```{index} ! MATLAB; linspace, ! MATLAB; \:
```

除了直接输入所有元素或在循环中逐个输入外，还有许多方便的简写方式可以构造向量和矩阵。若要生成一个在两个端点之间等间距取值的序列，可以用两种方法。其中一种是使用冒号 `:`。

```{code-cell}
y = 1:4              % start:stop
```

```{code-cell}
z = 0:3:12           % start:step:stop
```

使用 `linspace` 时，可以不指定步长，而改为给出序列中的点数。

```{code-cell}
s = linspace(-1, 1, 5)    % row result
```

:::{index} ! MATLAB; end, ! MATLAB; indexing arrays
:::

在圆括号内给出一个索引值（用于向量）或两个索引值（用于矩阵），即可访问相应元素。 
```{tip}
:class: dropdown
关键字 `end` 表示某个维度中的最后一个元素。这样就不必先计算并保存矩阵的大小。
```

```{code-cell}
a = A(2, end-1)
```

```{code-cell}
x(2)
```

索引可以是向量或取值范围，此时访问的是矩阵的一个块。

```{code-cell}
A(1:2, end-2:end)    % first two rows, last three columns
```

```{index} MATLAB; \:
```

如果某个维度的索引只有 `:`（冒号），则表示矩阵该维度中的所有元素。

```{code-cell}
A(:, 1:2:end)        % all of the odd columns
```

:::{index} ! MATLAB; diag
:::

加法、减法、标量乘法、乘法和幂运算的矩阵形式与向量形式，都使用常见的运算符号。 
```{tip}
:class: dropdown
使用 `diag` 可以根据对角线构造矩阵。更一般的语法还可以指定将元素放在超对角线或次对角线上。
```

```{code-cell}
B = diag([-1, 0, -5])   % create a diagonal matrix
```

```{code-cell}
size(A)
size(B)
```

```{code-cell}
BA = B * A     % matrix product
```

这里的 `A * B` 会引发错误，因为两个矩阵的维数不兼容。
```{tip}
:class: dropdown
在 Julia 中，错误的正式名称是*异常*。
```

```{code-cell} julia
:tags: raises-exception
A * B    % throws an error
```

方阵的整数次幂等于将该矩阵反复相乘。

```{code-cell}
B^3    % same as B*B*B
```

有时，我们只想把矩阵或向量当作普通数组，并将某个运算分别应用于其中的每个元素。对于乘法、除法和幂运算，相应的运算符都以点号开头。

```{code-cell}
C = -A;
```

由于两个矩阵都是 $3\times 5$，这里执行 `A * C` 会报错，但逐元素运算没有问题。

```{code-cell}
elementwise = A .* C
```

```{index} MATLAB; broadcasting
```

点运算符两侧的操作数必须大小相同；但如果其中一个是标量，则会将其扩展或*广播*到与另一个操作数相同的大小。

```{code-cell}
x_to_two = x .^ 2
```

```{code-cell}
two_to_x = 2 .^ x
```

```{tip}
:class: dropdown
大多数数学函数（如 cos、sin、log、exp 和 sqrt）都可以对向量和矩阵逐元素运算。 
```

```{code-cell}
cos(pi * x) 
```
``````

### 2.3 @section-linsys-linear-systems
(demo-systems-backslash-matlab)=
``````{dropdown} @demo-systems-backslash
:open:
对于方阵 $\mathbf{A}$，语法 `A \ b` 在数学上等价于 $\mathbf{A}^{-1} \mathbf{b}$。 

```{code-cell}
A = [1 0 -1; 2 2 1; -1 -3 0]
```

```{code-cell}
b = [1; 2; 3]
```

```{code-cell}
x = A \ b
```

```{index} residual
```

检查答案的一种方法是计算一个称为**残差**的量。理想情况下，残差应接近机器精度（相对于数据中的元素而言）。

```{code-cell}
residual = b - A*x
```

如果矩阵 $\mathbf{A}$ 是奇异矩阵，程序可能会发出警告，并给出毫无意义的结果。

```{code-cell} julia
:tags: raises-exception
A = [0 1; 0 0]
b = [1; -1]
x = A \ b
```

在这种情况下，我们可以检查 $\mathbf{A}$ 的秩是否小于其列数；若是，则说明矩阵奇异。
```{tip}
:class: dropdown
函数 `rank` 用于计算矩阵的秩。不过，对于近似奇异的矩阵（其含义将在后文定义），该函数在数值上不稳定。
```

```{code-cell}
rank(A)
```

奇异矩阵对应的线性系统可能无解，也可能有无穷多个解；但无论哪种情况，反斜杠运算符都会失败。此外，检测奇异性很像检查两个浮点数是否*完全*相等：舍入误差可能导致漏检。在 {numref}`section-linsys-condition-number` 中，我们将找到一种稳健的方法来完整描述这种情况。
``````

(demo-systems-triangular-matlab)=
``````{dropdown} @demo-systems-triangular
:open:
```{index} ! MATLAB; tril, ! MATLAB; triu
```

使用 `tril` 函数可以轻松提取任意矩阵的下三角部分。
```{tip}
:class: dropdown
使用 `tril` 返回一个矩阵，其中主对角线上方的元素均置为零。函数 `triu` 则将主对角线下方的元素置为零。
```

```{code-cell}
A = randi(9, 5, 5);
L = tril(A)
```

我们将用这个矩阵建立并求解一个线性方程组。

```{code-cell}
b = ones(5, 1);
x = forwardsub(L, b)
```

```{index} residual
```

目前还看不出这个答案有多准确。不过，残差应该为零，或与 $\macheps$ 同量级。

```{code-cell}
b - L * x
```

```{index} ! MATLAB; diag, ! MATLAB; eye
```

接下来，我们构造一个已知精确解的问题。 
```{tip}
:class: dropdown
`eye` 函数用于创建单位矩阵。`diag` 函数用 0 表示主对角线，用正整数表示上对角线，用负整数表示下对角线。
```

```{code-cell}
alpha = 0.3;
beta = 2.2;
U = eye(5) + diag([-1 -1 -1 -1], 1);
U(1, [4, 5]) = [alpha - beta, beta]
```

```{code-cell}
x_exact = ones(5, 1);
b = [alpha; 0; 0; 0; 1];
```

现在，我们用回代法求解 $\mathbf{x}$，并与已知的精确解进行比较。

```{code-cell}
x = backsub(U, b);
err = x - x_exact
```

目前看来一切正常。不过，换一个 $\beta$ 值再试一个例子，情况就令人担忧了。

```{code-cell}
alpha = 0.3;
beta = 1e12;
U = eye(5) + diag([-1 -1 -1 -1], 1);
U(1, [4, 5]) = [alpha - beta, beta];
b = [alpha; 0; 0; 0; 1];

x = backsub(U, b);
err = x - x_exact
```

从一开始有 16 位精度，最后却只得到 4 位精度，这可不太妙！误差的来源不难追查。求解 $x_1$ 时，第一行要计算 $(\alpha-\beta)+\beta$。由于 $|\alpha|$ 远小于 $|\beta|$，这种计算很容易因相消而丢失有效数字。
``````
### 2.4 @section-linsys-lu
(demo-lu-outertri-matlab)= 
``````{dropdown} @demo-lu-outertri
:open:

```{index} MATLAB; tril, MATLAB; triu
```
我们来考察两个随机三角矩阵的外积公式。

```{code-cell}
L = tril( randi(9, 3, 3) )
```

```{code-cell}
U = triu( randi(9, 3, 3) )
```

下面是 {eq}`matrixouter` 中求和的三个外积：

```{code-cell}
L(:, 1) * U(1, :)
```

```{code-cell}
L(:, 2) * U(2, :)
```

```{code-cell}
L(:, 3) * U(3, :)
```

由于三角矩阵中零元素的分布，整个乘积的第一行和第一列只有第一个外积有贡献。 
``````

(demo-lu-derive-matlab)=
``````{dropdown} @demo-lu-derive
:open:
为作说明，我们以一个 $4 \times 4$ 矩阵为例。为便于后续讨论，我们给它加上一个下标。

```{code-cell}
A_1 = [
     2    0    4     3 
    -4    5   -7   -10 
     1   15    2   -4.5
    -2    0    2   -13
    ];
L = eye(4);
U = zeros(4, 4);
```

现在，我们利用 {eq}`outer-row1`。由于 $L_{11}=1$，可知 $\mathbf{U}$ 的第一行就是 $\mathbf{A}_1$ 的第一行。

```{code-cell}
U(1, :) = A_1(1, :)
```

由 {eq}`outer-col1` 可知，我们可以根据 $\mathbf{A}_1$ 的第一列求出 $\mathbf{L}$ 的第一列。

```{code-cell}
L(:, 1) = A_1(:, 1) / U(1, 1)
```

我们已经得到 {eq}`matrixouter` 中 $\mathbf{L}\mathbf{U}$ 求和式的第一项，现在从 $\mathbf{A}_1$ 中减去这一项。

```{code-cell}
A_2 = A_1 - L(:, 1) * U(1, :)
```

现在，$\mathbf{A}_2 = \boldsymbol{\ell}_2\mathbf{u}_2^T + \boldsymbol{\ell}_3\mathbf{u}_3^T + \boldsymbol{\ell}_4\mathbf{u}_4^T.$ 如果忽略这个等式中各矩阵的第一行和第一列，那么剩下的部分就与一开始的情形相同。具体来说，只有 $\boldsymbol{\ell}_2\mathbf{u}_2^T$ 会影响第二行和第二列，因此现在就可以求出它们。

```{code-cell}
U(2, :) = A_2(2, :)
L(:, 2) = A_2(:, 2) / U(2, 2)
```

减去最新得到的外积后，矩阵的前两行和前两列都为零。

```{code-cell}
A_3 = A_2 - L(:, 2) * U(2, :)
```

现在可以用类似的方法处理余矩阵右下角的 $2\times 2$ 子矩阵。

```{code-cell}
U(3, :) = A_3(3, :);
L(:, 3) = A_3(:, 3) / U(3, 3);
A_4 = A_3 - L(:, 3) * U(3, :)
```

最后，我们求出因子中最后一个未知量。

```{code-cell}
U(4, 4) = A_4(4, 4);
```

至此，我们得到了 $\mathbf{L}$ 的全部元素，

```{code-cell} 
L
```

以及 $\mathbf{U}$ 的全部元素，

```{code-cell}
U
```

我们可以通过计算后向误差来检验所得分解是否确实是原矩阵的正确分解：

```{code-cell} 
A_1 - L * U
```

在浮点运算中，我们不能指望差恰好为零，就像这个简单例子中那样。相反，如果上面差矩阵的每个元素都与机器精度大小相当，我们就会满意。

``````

(demo-lu-solve-matlab)=
``````{dropdown} @demo-lu-solve
:open:
下面给出线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的数据。 

```{code-cell}
A = [2 0 4 3; -4 5 -7 -10; 1 15 2 -4.5; -2 0 2 -13];
b = [4; 9; 9; 4];
```

我们应用 {numref}`函数 {number} <function-lufact>`，然后进行两次三角方程组求解。

```{code-cell}
[L, U] = lufact(A)
z = forwardsub(L, b);
x = backsub(U, z);
```

检查残差后，我们可以确认已经求得解。

```{code-cell}
b - A * x
```
``````

### 2.5 @section-linsys-efficiency
(demo-flops-mvmult-matlab)=
``````{dropdown} @demo-flops-mvmult
:open:
下面是矩阵—向量乘法的一种直接实现。

```{code-cell}
n = 6;
A = magic(n);
x = ones(n,1);
y = zeros(n,1);
for i = 1:n
    for j = 1:n
        y(i) = y(i) + A(i,j)*x(j);   % 2 flops
    end
end
```

每个循环都包含若干浮点运算。该算法的浮点运算总次数为

$$ \sum_{i=1}^n \sum_{j=1}^n 2 = \sum_{i=1}^n 2n = 2n^2. $$

矩阵 $\mathbf{A}$ 有 $n^2$ 个元素，计算乘积时必须用到每一个元素，因此一般来说，浮点运算次数似乎不可能低于 $O(n^2)$。

```{index} ! MATLAB; tic and toc
```

让我们用内置的矩阵—向量乘法做个实验，并用 `tic` 和 `toc` 测量运行时间。

```{code-cell}
n = (500:500:5000)';
t = zeros(size(n));
for k = 1:length(n)
    A = randn(n(k), n(k));  x = randn(n(k), 1);
    tic    % start a timer
    for j = 1:200      % repeat 100 times
        A*x;
    end
    time = toc;           % read the timer
    t(k) = time / 200;   % seconds per instance
end
```

上面的循环中，对每个 $n$ 值重复多次，是为了避免运行时间过短，以致计时器的分辨率对测量结果产生显著影响。

```{code-cell}
table(n, t, 'variablenames', ["size", "time"])
```

```{index} MATLAB; Boolean indexing
```

只看 $n=2500$ 和 $n=5000$ 时的计时结果，它们的比值为
```{tip}
:class: dropdown
这里的表达式 `n==5000` 会生成一个与 `n` 大小相同的布尔值（真/假）向量。随后用这个结果对 `t` 进行索引，只访问比较结果为真的那个值。
```

```{code-cell}
t(n==5000) / t(n==2500)
```

如果运行时间主要由浮点运算决定，那么我们预期这个比值为 

$$
\frac{2(5000)^2}{2(2500)^2}=4.
$$
``````

(demo-flops-loglog-matlab)=
``````{dropdown} @demo-flops-loglog
:open:

让我们对更多、更大的 $n$ 值重复上一个实验。

```{code-cell}
n = (400:400:6000)';
t = zeros(size(n));
for k = 1:length(n)
    A = randn(n(k), n(k));  x = randn(n(k), 1);
    tic    % start a timer
    for j = 1:100      % repeat ten times
        A*x;
    end
    time = toc;          % read the timer
    t(k) = time / 100;   % seconds per instance
end
```

在双对数坐标下绘制时间关于 $n$ 的图，相当于绘制这些变量的对数。

```{code-cell}
clf    % clear any existing figure
loglog(n, t, 'o-')
xlabel('size of matrix')
ylabel('time (sec)')
title('Timing of matrix-vector multiplications')
```

可以看到，尽管实际情况较为复杂，图像总体上趋向于一条斜率为正的直线。作为比较，我们可以画出一条精确表示 $O(n^2)$ 增长的直线。（所有这类直线的斜率都等于 2。）

```{code-cell}
hold on
loglog(n, 0.5 * t(end) * (n / n(end)).^2, 'k--')
axis tight
legend('data', 'O(n^2)', 'location', 'southeast')
```
``````

(demo-flops-lufact-matlab)=
``````{dropdown} @demo-flops-lufact
:open:
我们将用实验检验 $O(n^3)$ 次浮点运算这一结论，使用内置的 `lu` 函数，而不是仅供讲解的 `lufact`。
```{tip}
:class: dropdown
首次调用函数时，可能需要花较长时间将其编译到内存中。因此，测量函数运行时间时，应至少先运行一次，再开始计时。
```

```{code-cell}
n = (200:100:2400)';
t = zeros(size(n));
for k = 1:length(n)
    A = randn(n(k), n(k));  
    tic    % start a timer
    for j = 1:6,  [L, U] = lu(A);  end
    time = toc;
    t(k) = time / 6;  
end
```

我们在双对数图上绘出计时结果，并与 $O(n^3)$ 进行比较。结果可能因机器而异，但从理论上说，当 $n\to\infty$ 时，数据应逐渐与这条直线平行。

```{code-cell}
clf
loglog(n, t, 'o-')
hold on
loglog(n, 0.5 * t(end) * (n/n(end)).^3, 'k--')
axis tight
xlabel('size of matrix'), ylabel('time (sec)')
title('Timing of LU factorization')
legend('lu','O(n^3)','location','southeast');
```
``````

### 2.6 @section-linsys-pivoting
(demo-pivoting-fail-matlab)=
``````{dropdown} @demo-pivoting-fail
:open:
下面给出一个之前遇到过的矩阵，它可以顺利地进行分解。

```{code-cell}
A = [
    2 0 4 3
    -4 5 -7 -10
    1 15 2 -4.5
    -2 0 2 -13
    ];
[L, U] = lufact(A);
L
```

如果交换 $\mathbf{A}$ 的第二行和第四行，得到的矩阵仍然非奇异。然而，此时分解会失败。

```{code-cell}
A([2, 4], :) = A([4, 2], :);    % swap rows 2 and 4
[L, U] = lufact(A);
L
```

```{index} MATLAB; NaN
```

结果中出现 `NaN`，说明算法需要执行某个不可能的运算。问题出在哪里很容易找到。分解中的第一个外积可以顺利计算：

```{code-cell}
U(1, :) = A(1, :);
L(:, 1) = A(:, 1) / U(1, 1)
A = A - L(:, 1) * U(1, :)
```

下一步是 `U(2, :) = A(2, :)`，这也没有问题。但接下来我们要除以 `U(2, 2)`，而它等于零。算法无法继续。
``````

(demo-pivoting-fix-matlab)=
``````{dropdown} @demo-pivoting-fix
:open:
下面给出 @demo-pivoting-fail 中那个导致问题的矩阵。

```{code-cell}
A_1 = [2 0 4 3; -2 0 2 -13; 1 15 2 -4.5; -4 5 -7 -10]
```

```{index} ! MATLAB; max, ! MATLAB; \~
```

现在，我们在第一列中寻找最大的候选主元。主元的符号无关紧要，因此先取绝对值，再求最大值。
```{tip}
:class: dropdown
`max` 的第二个输出给出向量中最大元素的位置。符号 `~` 用来忽略第一个输出的值。
```


```{code-cell}
[~, i] = max( abs(A_1(:, 1)) ) 
```

我们从矩阵中取出这一行并将其放入 $\mathbf{U}$。这样就能保证计算 $\boldsymbol{\ell}_1$ 时所做的除法有效。

```{code-cell}
L = zeros(4, 4);
U = zeros(4, 4);
U(1, :) = A_1(i, :);
L(:, 1) = A_1(:, 1) / U(1, 1);
A_2 = A_1 - L(:, 1) * U(1, :)
```

注意，$\mathbf{A}_2$ 现在有一行和一列全为零，但全零行是第四行，而不是第一行。不过，我们继续进行计算，在第 2 列中选取尽可能大的主元，来计算下一个外积。

```{code-cell}
[~, i] = max( abs(A_2(:, 2)) )
U(2, :) = A_2(i, :);
L(:, 2) = A_2(:, 2) / U(2, 2);
A_3 = A_2 - L(:, 2) * U(2, :)
```

现在，第三行和第二列也都已消为零。我们可以完成这一过程。

```{code-cell}
[~, i] = max( abs(A_3(:, 3)) ) 
U(3, :) = A_3(i, :);
L(:, 3) = A_3(:, 3) / U(3, 3);
A_4 = A_3 - L(:, 3) * U(3, :)
```

```{code-cell}
[~, i] = max( abs(A_4(:, 4)) ) 
U(4, :) = A_4(i, :);
L(:, 4) = A_4(:, 4) / U(4, 4);
```

我们确实得到了原矩阵的一个分解：

```{code-cell}
A_1 - L * U
```

而且，$\mathbf{U}$ 具有所需的结构：

```{code-cell}
U
```

不过，$\mathbf{L}$ 的三角结构被破坏了。

```{code-cell}
L
```
``````

(demo-pivoting-permute-matlab)=
``````{dropdown} @demo-pivoting-permute
:open:
这里再次给出 @demo-pivoting-fix 中的矩阵。

```{code-cell}
A = [2 0 4 3; -2 0 2 -13; 1 15 2 -4.5; -4 5 -7 -10]
```

分解过程中，主元依次从第 4、3、2 行选出，最后选自第 1 行。如果我们把 $\mathbf{A}$ 的各行按这个顺序排列，那么该算法的执行过程就会与 {numref}`section-linsys-lu` 中的普通 LU 分解完全相同。

```{code-cell}
B = A([4, 3, 2, 1], :);
[L, U] = lufact(B);
```

我们得到与之前相同的 $\mathbf{U}$：

```{code-cell}
U
```

$\mathbf{L}$ 的各行也与之前相同，只是现在按三角形结构排列：

```{code-cell}
L
```
``````

(demo-pivoting-usage-matlab)=
``````{dropdown} @demo-pivoting-usage
:open:
`plufact` 的第三个输出是需要用于重排 $\mathbf{A}$ 的置换向量。

```{code-cell}
A = randi(20, 4, 4);
[L, U, p] = plufact(A);
A(p, :) - L * U    % should be ≈ 0
```

给定向量 $\mathbf{b}$，我们先重排 $\mathbf{b}$ 的各个分量，再按之前的方法求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$。

```{code-cell}
b = rand(4, 1);
z = forwardsub(L, b(p));
x = backsub(U, z)
```

残差检验通过：

```{code-cell}
b - A*x
```
``````

(demo-pivoting-builtin-matlab)=
``````{dropdown} @demo-pivoting-builtin
:open:
使用语法 `A \ b` 时，程序会先对矩阵 `A` 做 PLU 分解，再进行两次三角求解。

```{code-cell}
A = randn(500, 500);    % 500x500 with normal random entries
tic; for k=1:50; A \ rand(500, 1); end; toc
```

在 {numref}`section-linsys-efficiency` 中，我们说明过，求解过程中代价最高的步骤远非其他步骤可比，那就是矩阵分解。使用分解对象后，对于同一个矩阵，只需执行一次这个高代价步骤。

```{code-cell}
[L, U, p] = lu(A, 'vector');    % keep factorization result
tic
for k=1:50
    b = rand(500, 1);
    U \ (L \ b(p));
end
toc
```
``````

(demo-pivoting-stable-matlab)=
``````{dropdown} @demo-pivoting-stable
:open:
取 $\epsilon=10^{-12}$，为这个矩阵构造一个线性方程组，其精确解为 $[1, 1]$：

```{code-cell}
ep = 1e-12
A = [-ep 1; 1 -1];
b = A * [1; 1];
```

我们可以不选主元，直接对矩阵做分解，再求出 $\mathbf{x}$。

```{code-cell}
[L, U] = lufact(A);
x = backsub( U, forwardsub(L, b) )
```

注意，$x_1$ 只有约 5 位有效数字。如果把 $\epsilon$ 取得更小，结果还会更加不准确：

```{code-cell}
ep = 1e-20; A = [-ep 1; 1 -1];
b = A * [1; 1];
[L, U] = lufact(A);
x = backsub( U, forwardsub(L, b) )
```

这种现象并非问题病态所致——使用 PLU 分解求解时，结果非常准确：

```{code-cell}
A \ b
```
``````

### 2.7 @section-linsys-norms
(demo-norms-vector-matlab)=
``````{dropdown} @demo-norms-vector
:open:
```{index} ! MATLAB; norm
```

```{code-cell}
x = [2; -3; 1; -1];
twonorm = norm(x)    % or norm(x, 2)
```

```{code-cell}
infnorm = norm(x, Inf)
```

```{code-cell}
onenorm = norm(x, 1)
```
``````

(demo-norms-matrix-matlab)=
``````{dropdown} @demo-norms-matrix
:open:

```{code-cell}
A = [ 2 0; 1 -1 ]
```

```{index} ! MATLAB; norm
```

默认矩阵范数为 2-范数。

```{code-cell}
twonorm = norm(A)
```

我们也可以计算 1-范数。

```{code-cell}
onenorm = norm(A, 1)
```

```{index} ! MATLAB; max, ! MATLAB; sum
```

根据 {eq}`mxonenorm`，矩阵 1-范数等于各列元素绝对值之和的最大值。
```{tip}
:class: dropdown
使用 `sum` 沿矩阵的某个维度求和。`max` 和 `min` 函数也可以沿一个维度计算。
```

```{code-cell}
% Sum down the rows (1st matrix dimension):
max( sum(abs(A), 1) )   
```

类似地，我们可以计算 $\infty$-范数，并检验它的公式。

```{code-cell}
infnorm = norm(A, Inf)
```

```{code-cell}
% Sum across columns (2nd matrix dimension):
max( sum(abs(A), 2) )  
```
接下来，我们用几何方式解释 2-范数。首先，在 $\real^2$ 的单位圆上取许多向量样本。
```{tip}
:class: dropdown
函数也可以作为值使用，例如作为向量的元素。
```

```{index} ! MATLAB; subplot
```

```{code-cell}
theta = linspace(0, 2*pi, 601);
x = [ cos(theta); sin(theta) ];    % 601 unit column vectors
clf
subplot(1, 2, 1)
plot(x(1, :), x(2, :)), axis equal
title('Unit circle in 2-norm')
xlabel('x_1')
ylabel(('x_2'));
```

线性函数 $\mathbf{f}(\mathbf{x}) = \mathbf{A}\mathbf{x}$ 定义了从 $\real^2$ 到 $\real^2$ 的映射。只需进行一次矩阵乘法，就可以将 `A` 作用于 `x` 的每一列。

```{code-cell}
Ax = A * x;
```

变换后的向量构成一个椭圆，它恰好与半径为 $\|\mathbf{A}\|_2$ 的圆相切：

```{code-cell}
subplot(1,2,2), plot(Ax(1,:), Ax(2,:)), axis equal
hold on, plot(twonorm * x(1,:), twonorm * x(2,:), '--')
title('Image of Ax, with ||A||')
xlabel('x_1')
ylabel(('x_2'));
```
``````


### 2.8 @section-linsys-condition-number
(demo-condition-bound-matlab)=
``````{dropdown} @demo-condition-bound
:open:

```{index} ! MATLAB; cond
```
MATLAB 提供了函数 `cond` 来计算矩阵的条件数。默认使用 2-范数。举例来说，*希尔伯特矩阵*族以病态著称。下面是一个 $6\times 6$ 的希尔伯特矩阵。

```{code-cell}
A = hilb(6)
kappa = cond(A)
```

由于 $\kappa\approx 10^8$，从 $\mathbf{A}$ 和 $\mathbf{b}$ 求出 $\mathbf{x}$ 的过程中，精度可能损失近 8 位。这与所用算法无关；只要数据以有限精度表示，这种损失就不可避免。 

下面我们构造一个线性方程组问题，以观察扰动的影响。我们会确保知道精确解。

```{code-cell}
x = (1:6)';
b = A * x;
```

现在，我们对系统矩阵和向量施加范数为 $10^{-10}$ 的随机扰动。

```{code-cell} 
dA = randn(size(A));  dA = 1e-10 * (dA / norm(dA));
db = randn(size(b));  db = 1e-10 * (db / norm(db));
```

我们使用带主元选取的 LU 分解求解扰动后的问题，观察解发生了怎样的变化。

```{code-cell}
new_x = ((A + dA) \ (b + db));
dx = new_x - x;
```

这是解的相对误差。

```{code-cell}
relative_error = norm(dx) / norm(x)
```

下面是根据原矩阵的条件数得到的误差上界。

```{code-cell}
upper_bound_b = (kappa * norm(db) / norm(b))
upper_bound_A = (kappa * norm(dA) / norm(A))
```

即使我们没有手动扰动数据，机器舍入误差也会使数据产生相对量级为 $\macheps$ 的扰动。

```{code-cell}
dx = A\b - x;
relative_error = norm(dx) / norm(x)
rounding_bound = kappa * eps
```

更大的希尔伯特矩阵条件更差：

```{code-cell}
A = hilb(14);
kappa = cond(A)
```

注意，$\kappa$ 大于 $1/\macheps$。因此，原则上我们可能得到相对误差超过 100% 的答案。

```{code-cell}
rounding_bound = kappa * eps
```

我们来检验一下这个预测。

```{code-cell}
x = (1:14)';  b = A * x;
dx = A\b - x;
relative_error = norm(dx) / norm(x)
```

正如预期，解在 2-范数下没有任何有效数字。
``````

### 2.9 @section-linsys-structure
(demo-structure-banded-matlab)=
``````{dropdown} @demo-structure-banded
:open:
```{index} ! MATLAB; fill, MATLAB; diagm, ! MATLAB; diag
```

这是一个小型三对角矩阵。注意，超对角线和次对角线上的元素都比主对角线少一个。

```{code-cell}
A = [ 2 -1  0  0  0  0
      4  2 -1  0  0  0
      0  3  0 -1  0  0
      0  0  2  2 -1  0
      0  0  0  1  1 -1
      0  0  0  0  0  2 ];
```

```{index} ! MATLAB; diag
```

我们可以用 `diag` 函数提取任意一条对角线上的元素。主对角线编号为零；其右上方的对角线编号为正，其左下方的对角线编号为负。
```{tip}
:class: dropdown
`diag` 函数用于提取矩阵指定对角线上的元素。
```

```{code-cell}
diag_main = diag(A, 0)'
diag_plusone = diag(A, 1)'
diag_minusone = diag(A,-1)'
```

% 我们也可以用 `diag` 将任意数值放到任意一条对角线上。
    
```{code-cell}
A = A + diag([5 8 6 7], 2)
```

在不选主元的 LU 分解中，$\mathbf{A}$ 的下带宽和上带宽会分别保留在分解因子中。 

```{code-cell}
[L, U] = lufact(A)
```
``````

(demo-structure-symm-matlab)=
``````{dropdown} @demo-structure-symm
:open:

我们从一个对称矩阵 $\mathbf{A}$ 开始。

```{code-cell}
A_1 = [ 2     4     4     2
        4     5     8    -5
        4     8     6     2
        2    -5     2   -26 ];
```

我们不选主元，因此主元位于位置 (1,1)。它将成为 $\mathbf{D}$ 的第一个对角元素。然后用该主元相除，得到 $\mathbf{L}$ 的第一列。

```{code-cell}
L = eye(4);
d = zeros(4, 1);
d(1) = A_1(1, 1);
L(:, 1) = A_1(:, 1) / d(1);
A_2 = A_1 - d(1) * L(:, 1) * L(:, 1)'
```

现在，对于由第 2–4 行和第 2–4 列构成的子矩阵，我们也做好了同样的准备。

```{code-cell}
d(2) = A_2(2, 2);
L(:, 2) = A_2(:, 2) / d(2);
A_3 = A_2 - d(2) * L(:, 2) * L(:, 2)'
```

我们继续沿着对角线向下计算。

```{code-cell}
d(3) = A_3(3, 3);
L(:, 3) = A_3(:, 3) / d(3);
A_4 = A_3 - d(3) * L(:, 3) * L(:, 3)'
d(4) = A_4(4, 4);
d
L
```

现在得到了所需的分解，可以验证一下：

```{code-cell}
norm(A_1 - (L * diag(d) * L'))
```
``````

(demo-structure-cholesky-matlab)=
``````{dropdown} @demo-structure-cholesky
:open:
随机选取的矩阵几乎不可能是对称矩阵。不过，有一种简单的方法可以将矩阵对称化。

```{code-cell}
A = magic(4) + eye(4);
B = A + A'
```

```{index} ! MATLAB; chol
```

同样，随机生成的对称矩阵也不太可能是正定矩阵。对于非正定矩阵，Cholesky 算法总能检测出来，并以报错退出。
```{tip}
:class: dropdown
如果可能，`chol` 函数会计算 Cholesky 分解；如果矩阵不是正定矩阵，则会抛出错误。
```

```{warning} 
`chol` 函数*不会*检查矩阵是否对称。如果输入矩阵不对称，它可能给出毫无意义的结果。
```

```{code-cell}
:tags: raises-exception
chol(B)    % throws an error
```

构造一个正定矩阵来试试 Cholesky 分解并不难。

```{code-cell}
B = A' * A;
R = chol(B)
```

下面验证这个分解：

```{code-cell}
norm(R' * R - B) / norm(B)
```
``````