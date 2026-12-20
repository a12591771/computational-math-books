---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 3 章

## 函数

(function-lsnormal-julia)=
``````{dropdown} 用正规方程求解最小二乘问题
:open:
```{literalinclude} FNCFunctions/src/chapter03.jl
:filename: lsnormal.jl
:language: julia
:start-after: # begin lsnormal
:end-before: # end lsnormal
:linenos: true
```
:::{admonition} 代码说明
:class: dropdown
第 9 行使用了*字段引用*，从 `cholesky` 返回的结构中提取我们需要的矩阵。
:::

``````

(function-lsqrfact-julia)=
``````{dropdown} 用 QR 分解求解最小二乘问题
:open:
```{literalinclude} FNCFunctions/src/chapter03.jl
:filename: lsqrfact.jl
:language: julia
:start-after: # begin lsqrfact
:end-before: # end lsqrfact
:linenos: true
```
``````

(function-qrfact-julia)=
``````{dropdown} 用 Householder 反射进行 QR 分解
:open:
```{literalinclude} FNCFunctions/src/chapter03.jl
:filename: qrfact.jl
:language: julia
:start-after: # begin qrfact
:end-before: # end qrfact
:linenos: true
```
``````

## 示例

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
```

### 3.1 @section-leastsq-fitting
(demo-fitting-tempinterp-julia)=
``````{dropdown} @demo-fitting-tempinterp
:open:
这里给出了全球温度异常的 5 年平均值，参照期为 1951—1980 年（数据来源：NASA）。

```{code-cell}
using Plots
year = 1955:5:2000
temp = [ -0.0480, -0.0180, -0.0360, -0.0120, -0.0040,
       0.1180, 0.2100, 0.3320, 0.3340, 0.4560 ]
    
scatter(year, temp, label="data",
    xlabel="year", ylabel="anomaly (degrees C)", 
    legend=:bottomright)
```

可以用多项式插值函数拟合这些数据。这里我们用 Vandermonde 矩阵构造一个多项式。不过，首先把时间改写为自 1950 年起经过的十年数，这样可以改善矩阵的条件数。

```{code-cell}
t = @. (year - 1950) / 10
n = length(t)
V = [ t[i]^j for i in 1:n, j in 0:n-1 ]
c = V \ temp
```

```{index} Julia; plotting functions
```

向量 `c` 中的系数用来构造一个多项式。然后，我们创建一个函数；它先像构造 Vandermonde 矩阵时那样变换时间变量，再计算多项式的值。
```{tip}
:class: dropdown
如果对一个函数使用 `plot`，系统会自动选取点，从而绘出平滑曲线。
```

```{code-cell}
using Polynomials
p = Polynomial(c)
f = yr -> p((yr - 1950) / 10)
plot!(f, 1955, 2000, label="interpolant")
```

可以看到，从某种意义上说，这个插值函数确实表示了这些数据。但对于这个应用来说，曲线看起来却很奇怪。为了精确复现所有数据而过度拟合，称为_过拟合_。

``````

(demo-fitting-tempfit-julia)=
``````{dropdown} @demo-fitting-tempfit
:open:
这里再次给出温度的 5 年平均值。

```{code-cell}
year = 1955:5:2000
t = @. (year - 1950) / 10
temp = [ -0.0480, -0.0180, -0.0360, -0.0120, -0.0040,
          0.1180, 0.2100, 0.3320, 0.3340, 0.4560 ]
```

```{index} Julia; \\
```

标准的最佳拟合直线，是用满足最小二乘准则的一次多项式得到的。
```{tip}
:class: dropdown
反斜杠运算符以最小二乘意义求解超定线性方程组。
```

```{code-cell}
V = [ t.^0 t ]    # Vandermonde-ish matrix
@show size(V)
c = V \ temp
p = Polynomial(c)
```

```{code-cell}
f = yr -> p((yr - 1950) / 10)
scatter(year, temp, label="data",
    xlabel="year", ylabel="anomaly (degrees C)", leg=:bottomright)
plot!(f, 1955, 2000, label="linear fit")
```

如果使用全局三次多项式，拟合结果会更贴近这些点。

```{code-cell}
V = [ t[i]^j for i in 1:length(t), j in 0:3 ]   
@show size(V);
```

现在，我们求解新的最小二乘问题，重新确定拟合多项式。
```{tip}
:class: dropdown
上面 `f` 的定义依赖于 `p`。修改 `p` 后，调用 `f` 时就会使用新的 `p`。
```

```{code-cell}
p = Polynomial( V \ temp )
plot!(f, 1955, 2000, label="cubic fit")
```

如果继续提高多项式的次数，数据点处的残差会变小，但过拟合会加重。
``````

(demo-fitting-pirate-julia)=
``````{dropdown} @demo-fitting-pirate
:open:

```{code-cell}
a = [1/k^2 for k in 1:100] 
s = cumsum(a)        # cumulative summation
p = @. sqrt(6*s)

scatter(1:100, p;
    title="Sequence convergence", xlabel=L"k",  ylabel=L"p_k")
```

这张图表明，或许 $p_k\to \pi$，但序列究竟能接近到什么程度，远不那么明了。绘制误差序列 $\epsilon_k= |\pi-p_k|$ 会更有助于分析。将误差序列绘制在双对数坐标系中，可以看到它们之间近似呈线性关系。

```{code-cell}
ϵ = @. abs(π - p)    # error sequence
scatter(1:100, ϵ;
    title="Convergence of errors", xaxis=(:log10, L"k"),  yaxis=(:log10, L"\epsilon_k"))
```

双对数坐标系中的直线表明，两者之间可能存在幂律关系：$\epsilon_k\approx a k^b$，或者 $\log \epsilon_k \approx b (\log k) + \log a$。

```{code-cell}
k = 1:100
V = [ k.^0 log.(k) ]     # fitting matrix
c = V \ log.(ϵ)          # coefficients of linear fit
```

用上面使用的参数 $a$ 和 $b$ 表示，我们有

```{code-cell}
a, b = exp(c[1]), c[2];
@show b;
```

我们很容易猜想，斜率 $b$ 渐近趋于 $-1$。下面比较数值拟合结果与原始收敛曲线。

```{code-cell}
plot!(k, a * k.^b, l=:dash, label="power-law fit")
```
``````

### 3.2 @section-leastsq-normaleqns

(demo-normaleqns-instab-julia)=
``````{dropdown} @demo-normaleqns-instab
:open:

由于函数 $\sin^2(t)$、$\cos^2(t)$ 和 $1$ 线性相关，我们预计下面的矩阵会有些病态。
```{tip}
:class: dropdown
循环的局部变量作用域规则同样适用于推导式。
```

```{code-cell}
t = range(0, 3, 400)
f = [ x -> sin(x)^2, x -> cos((1 + 1e-7) * x)^2, x -> 1. ]
A = [ f(t) for t in t, f in f ]
@show κ = cond(A);
```

现在，我们构造一个人工的线性最小二乘问题。它的精确解已知，而且确实能使残差为零。

```{code-cell}
x = [1., 2, 1]
b = A * x;
```

用反斜杠求解最小二乘问题，得到的相对误差远小于 $\kappa$ 乘以机器精度。

```{code-cell}
x_BS = A \ b
@show observed_error = norm(x_BS - x) / norm(x);
@show error_bound = κ * eps();
```

如果用正规方程来构造并求解问题，相对误差会大得多。由于 $\kappa^2\approx 10^{14}$，最终可能只能保留大约 2 位准确数字。

```{code-cell}
N = A' * A
x_NE = N \ (A'*b)
@show observed_err = norm(x_NE - x) / norm(x);
@show digits = -log10(observed_err);
```
``````

### 3.3 @section-leastsq-qr
(demo-qr-qrfact-julia)=
``````{dropdown} @demo-qr-qrfact
:open:

Julia 可以使用 QR 分解的瘦形式和完整形式。

```{code-cell}
A = rand(1.:9., 6, 4)
@show m, n = size(A);
```

下面是一个标准调用：

```{code-cell}
Q, R = qr(A)
Q
```

```{code-cell}
R
```

仔细观察会发现，我们似乎得到了完整的 $\mathbf{Q}$，却得到了瘦的 $\mathbf{R}$。不过，上面的 $\mathbf{Q}$ 并不是标准的矩阵类型。将它转换为真正的矩阵后，它就会恢复为瘦形式。
```{tip}
:class: dropdown
要输入带帽符号的字符 `Q̂`，请键入 `Q\hat`，然后按 <kbd>Tab</kbd>。
```

```{code-cell}
Q̂ = Matrix(Q)
```

我们可以检验 $\mathbf{Q}$ 是否为正交矩阵：

```{code-cell}
opnorm(Q' * Q - I)
```

瘦的 $\hat{\mathbf{Q}}$ 不是方阵，因此不可能是正交矩阵，但它仍然是 ONC：

```{code-cell}
Q̂' * Q̂ - I
```
``````

(demo-qr-stable-julia)=
``````{dropdown} @demo-qr-stable
:open:
我们将重复 @demo-normaleqns-instab 中的实验；该实验揭示了正规方程的不稳定性。 

```{code-cell}
t = range(0, 3, 400)
f = [ x -> sin(x)^2, x -> cos((1 + 1e-7) * x)^2, x -> 1. ]
A = [ f(t) for t in t, f in f ]
x = [1., 2, 1]
b = A * x;
```

由 {numref}`函数 {number} <function-lsqrfact>` 求得的解，其误差与条件数给出的界相近。

```{code-cell}
observed_error = norm(FNC.lsqrfact(A, b) - x) / norm(x);
@show observed_error;
@show error_bound = cond(A) * eps();
```
``````

### 3.4 @section-leastsq-house
(demo-house-qr-julia)=
``````{dropdown} @demo-house-qr
:open:

我们将用 Householder 反射对一个随机矩阵进行 QR 分解。
```{tip}
:class: dropdown
`rand` 函数可以从区间 $[0,1]$ 中随机取值，也可以从你指定的向量或范围中随机选取。
```

```{code-cell}
A = rand(float(1:9), 6, 4)
m, n = size(A)
```

```{index} Julia; normalize, ! Julia; I
```

第一步是使用 {eq}`hhvector` 和 {eq}`hhreflect`，将第 1 列对角线下方的元素置零。 

```{tip}
:class: dropdown
`I` 可以表示任意大小的单位矩阵；需要时，程序会根据上下文推断其大小。
```

```{code-cell}
z = A[:, 1];
v = normalize(z - norm(z) * [1; zeros(m-1)])
P₁ = I - 2v * v'   # reflector
```

我们来检查这个反射是否按预期将元素置零：

```{code-cell}
P₁ * z
```

现在用 $\mathbf{P}\mathbf{A}$ 替换 $\mathbf{A}$。

```{code-cell}
A = P₁ * A
```

接下来要将第 2 列中的元素置零。我们不能以任何方式使用第 1 行，否则会破坏刚刚引入的零。因此，构造下一个反射时要排除第 1 行。

```{code-cell}
z = A[2:m, 2]
v = normalize(z - norm(z) * [1; zeros(m-2)])
P₂ = I - 2v * v'
```

现在，我们只将这个反射子作用于第 2 行及其下方各行。

```{code-cell}
A[2:m, :] = P₂ * A[2:m, :]
A
```

接下来，我们需要对最后两列重复这一过程。

```{code-cell}
for j in 3:n
    z = A[j:m, j]
    v = normalize(z - norm(z) * [1; zeros(m-j)])
    P = I - 2v * v'
    A[j:m, :] = P * A[j:m, :]
end
```

经过四次正交 Householder 反射，我们已将原矩阵化为上三角矩阵：

```{code-cell}
R = triu(A)
```
``````