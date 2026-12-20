---
kernelspec:
  display_name: Julia 1
  language: julia
  name: julia-1.12
numbering:
  headings: false
---
# 第 1 章

## 函数

(function-horner-julia)=
`````{dropdown} **用于计算多项式的霍纳算法**
:open:
```{literalinclude} FNCFunctions/src/chapter01.jl
:filename: horner.jl
:start-after: # begin horner
:end-before: # end horner
:linenos: true
:language: julia
```

```{index} ! Julia; length, ! Julia; for
```

:::{admonition} 关于代码
:class: dropdown
开头的引号内文字是文档字符串。函数本身以关键字 `function` 开始，后面跟着输入参数列表。第一个参数被假定为一个向量；我们可以获取它的长度，也可以用方括号访问其中的各个分量。计算完成后，`return` 关键字指定要返回给调用者的一个或多个值。

第 8 行中的 `length` 函数返回向量 `c` 的元素个数。这里，这个值比多项式的次数大 1。语法 `c[i]` 用于访问向量 `c` 的第 `i` 个元素。Julia 中向量的默认起始索引为 1，因此第 9 行访问的是 `c` 的最后一个元素。

第 10–12 行中的 `for` / `end` 结构是一个*循环*。局部变量 `k` 先被赋值为 `n-1`，随后执行循环体；然后 `k` 被赋值为 `n-2`，再次执行循环体；如此继续，直到 `k` 最后被设为 1，循环体也最后执行一次。

第 13 行中的 `return` 语句终止函数，并指定要返回给调用者的一个或多个值。
:::

:::{important}
Julia 的 `Polynomials` 软件包提供了自己的快速多项式求值方法，取代了我们这个简单的 `horner` 函数。本书中的所有代码都是如此，因为我们研究的问题都很经典，也很重要。在更实际的场景中，通常可以直接使用基本方法的现成实现，并在此基础上开展工作。
:::

`````

```{code-cell}
:tags: remove-cell
include("FNC_init.jl")
1+1;
```

## 示例

### 1.1 @section-intro-floating-point
(demo-float-accuracy-julia)=
``````{dropdown} @demo-float-accuracy
:open:
:::{tip} Julia 入门
:class: dropdown
关于如何为本书安装和使用 Julia，请参见 @section-setup-julia。
:::

回想一下小学里对圆周率 $\pi$ 的近似值。

```{code-cell}
@show p = 22/7;
```
`p` 显示的数字并非都与 $\pi$ 的数字相同。

```{tip}
:class: dropdown
`pi` 的值是预先定义好的，与 `π` 等价。输入 `\pi` 后立即按 <kbd>Tab</kbd> 键，即可输入 `π`。
```

```{code-cell}
@show float(π);
```

```{index} ! Julia; string interpolation
```


下面给出该近似值的绝对精度和相对精度。

```{tip}
:class: dropdown
字符串中的美元符号 `$` 会将指定的变量或表达式代入（或*插值*到）字符串中。
```

```{code-cell}
acc = abs(p-π)
println("absolute accuracy = $acc")
println("relative accuracy = $(acc/π)")
```

这里计算 `p` 中准确数字的位数。

```{tip}
:class: dropdown
函数 `log` 用于计算自然对数。计算其他常用底数的对数，请使用 `log10` 或 `log2`。
```

```{code-cell}
println("Number of accurate digits = $(-log10(acc/π))")
```
使用 `floor` 可以将这个最后的值向下取整。

``````

(demo-float-double-julia)=
``````{dropdown} @demo-float-double
:open: 
在 Julia 中，`1` 和 `1.0` 是不同的值，因为它们的类型不同：

```{code-cell}
@show typeof(1);
@show typeof(1.0);
```

浮点数通常采用 `Float64` 类型，即使用 64 个二进制位的双精度格式。使用 `bitstring` 可以查看所有位。

```{code-cell}
bitstring(1.0)
```


最高位决定数的符号：

```{tip}
:class: dropdown
方括号会将其中的值连接成向量。
```

```{code-cell}
[bitstring(1.0), bitstring(-1.0)]
```

接下来的 11 位决定数的指数（缩放因子），其余各位依此类推。

```{code-cell}
[bitstring(1.0), bitstring(2.0)]
```

可以直接访问 {eq}`floatpoint` 中的符号位、指数和有效数。

```{code-cell}
x = 3.14
@show sign(x), exponent(x), significand(x);
```

```{code-cell}
x = x / 8
@show sign(x), exponent(x), significand(x);
```

在 $[2^n,2^{n+1})$ 区间内，浮点数之间的间距为 $2^n \macheps$，其中 $\macheps$ 是机器精度。可以使用 Julia 中的 `eps` 函数获取它的值。默认情况下，该函数返回双精度的机器精度。

```{tip}
:class: dropdown
调用函数（包括 `eps`）时，即使没有输入参数，也必须使用括号。
```

```{code-cell} julia
eps()
```

由于双精度格式为有效数分配了 52 位，机器精度的默认值为 $2^{-52}$。

```{code-cell}
log2(eps())
```

相邻浮点数之间的间距与数值本身的大小成正比。这样，整个数值范围内的相对精度就大致保持不变。调用 `eps` 并传入一个数值，即可得到该处调整后的间距。

```{code-cell}
eps(1.618)
```

```{code-cell}
eps(161.8)
```

```{code-cell}
nextfloat(161.8)
```

```{code-cell}
ans - 161.8
```

一个常见的误解是认为 $\macheps$ 是最小的浮点数。它只是相对于 $1$ 而言最小。正确的理解是：数值的缩放范围受指数限制，而不是受尾数限制。双精度格式中正数的实际范围为

```{code-cell}
@show floatmin(), floatmax();
```

在大多数情况下，整数和浮点数可以混合使用，结果也符合预期。

```{code-cell}
1/7
```

```{code-cell}
37.3 + 1
```

```{code-cell}
2^(-4)
```

但也有例外。例如，浮点数不能用作数组索引，即使它在数值上等于某个整数也不行。遇到这种情况时，可以用 `Int` 将它转换为整数。

```{code-cell}
@show 5.0, Int(5.0);
```

如果试图将非整数浮点数转换为整数，就会得到 `InexactValue` 错误。只要试图强行进行一种含义不明确的类型转换，就会出现这种情况。
``````

(demo-float-arithmetic-julia)=
``````{dropdown} @demo-float-arithmetic
:open: 

在 $1$ 和 $1+\macheps$ 之间不存在双精度数。因此，下面这个差虽然看起来不为零，实际却是零。

```{code-cell}
e = eps()/2
(1.0 + e) - 1.0
```

不过，在区间 $[1/2,1)$ 内，浮点数之间的间距为 $\macheps/2$，所以 $1-\macheps/2$ 及其相反数都能精确表示：

```{code-cell}
1.0 + (e - 1.0)
```

这下结果符合预期了。不过，我们发现加法的结合律竟然会如此惊人地失效！
``````

### 1.2 @section-intro-conditioning
(demo-condition-roots-julia)=
``````{dropdown} @demo-condition-roots
:open: 
多项式 $p(x) = \frac{1}{3}(x-1)(x-1-\epsilon)$ 的根为 $1$ 和 $1+\epsilon$。当 $\epsilon$ 很小时，这些根是病态的。

```{tip}
:class: dropdown
语句 `x,y = 10,20` 会分别给 `x` 和 `y` 赋值。
```


```{code-cell}
ϵ = 1e-6   # type \epsilon and then press Tab
a,b,c = 1/3,(-2-ϵ)/3,(1+ϵ)/3   # coefficients of p
```

下面给出用求根公式计算得到的根。

```{code-cell}
d = sqrt(b^2 - 4a*c)
r₁ = (-b - d) / (2a)   # type r\_1 and then press Tab
r₂ = (-b + d) / (2a)
(r₁, r₂)
```

这些值的相对误差为

```{code-cell}
@show abs(r₁ - 1) / abs(1);
@show abs(r₂ - (1+ϵ)) / abs(1+ϵ);
```

每个根的条件数为
$$
\kappa(r_i) = \frac{|r_i|}{|r_1-r_2|} \approx \frac{1}{\epsilon}. 
$$
因此，数据中达到舍入误差量级的相对误差，在结果中大约会放大到


```{code-cell}
eps() / ϵ
```

这与观察结果相当吻合。
``````

### 1.3 @section-intro-algorithms

(demo-algorithms-horner-julia)=
``````{dropdown} @demo-algorithms-horner
:open: 
下面介绍如何使用 {numref}`函数 {number} <function-horner>` 求多项式的值。这个函数不属于 Julia 核心功能，因此你需要下载并安装本书的程序包一次，并在每次启动新的 Julia 会话时加载它。按下面几行代码即可下载。

```{code-cell}
:tags: remove-output
#import Pkg
#Pkg.add("FNCBook");
```

```{index} ! Julia; using
```
安装后，可以用 `using` 命令加载任意程序包，如下所示。

```{tip}
:class: dropdown
包括本书中使用的函数在内，许多 Julia 函数都属于程序包，必须在每个会话中通过 `using` 或 `import` 加载。如果程序包刚刚安装或更新过，执行 `using` 语句有时需要几秒钟，甚至几分钟。
```

```{code-cell}
:tags: remove-output
using FNCFunctions
```

```{tip}
:class: dropdown
如果不确定某个函数定义在哪里，可以对函数名运行 `methods`，查找它的所有定义。
```

回到 `horner`。我们先按次数从低到高的顺序，定义多项式 $p(x)=(x-1)^3=x^3-3x^2+3x-1$ 的系数向量。

```{code-cell}
c = [-1, 3, -3, 1]
```

```{index} ! Julia; FNC, ! Julia; namespace
```

为避免同名函数相互冲突，Julia 将本书中的所有函数放在名为 `FNC` 的**命名空间**中。每次调用这些函数时，都必须使用这个命名空间。

```{tip}
:class: dropdown
通过 `import` 加载程序包时，必须使用模块名；通过 `using` 加载时，某些函数则可以不加前缀直接使用。
```

```{code-cell}
FNC.horner(c, 1.6)
```

这就是 $p(1.6)$ 的值。

虽然使用命名空间会多敲几个字符，但这种做法还有一个不错的附带好处：如果输入 `FNC.`（包括句点）并按下 <kbd>Tab</kbd> 键，就会看到该命名空间中所有已知函数的列表。

{numref}`函数 {number} <function-horner>` 开头的多行字符串是文档说明，我们可以通过 `?FNC.horner` 查看。
``````

### 1.4 @section-intro-stability
(demo-stability-quadbad-julia)= 
``````{dropdown} @demo-stability-quadbad
:open:

```{index} ! Julia; scientific notation
```

我们用求根公式通过 {eq}`quadunstable` 求二次方程的根。 

```{tip}
:class: dropdown
科学记数法中的数应输入为 `1.23e4`，而不是 `1.23*10^{4}`。
```

```{code-cell}
a = 1;  b = -(1e6 + 1e-6);  c = 1;
@show x₁ = (-b + sqrt(b^2 - 4a*c)) / 2a;
@show x₂ = (-b - sqrt(b^2 - 4a*c)) / 2a;
```

第一个值的所有存储位数都正确，但第二个值准确的数字不到六位：

```{code-cell}
error = abs(1e-6 - x₂) / 1e-6 
@show accurate_digits = -log10(error);
```

不稳定性很容易解释。由于 $a=c=1$，我们把它们视为精确数。首先，计算求“较好”根时每个基本步骤相对于 $b$ 的条件数：

| 计算 | 结果 | $\kappa$ |
|:------------|:-------|:---------|
|$u_1 = b^2$  | $1.000000000002000\times 10^{12}$ |  2 |
|$u_2 = u_1 - 4$ | $9.999999999980000\times 10^{11}$  | $\approx 1.00$ |
|$u_3 = \sqrt{u_2}$ | $999999.9999990000$ | 1/2 |
|$u_4 = u_3 - b$ | $2000000$ | $\approx 0.500$ |
|$u_5 = u_4/2$ | $1000000$  | 1 |

根据 {eq}`condition-chain`，即条件数的链式法则，整个计算链的条件数等于各步骤条件数的乘积，因此这里相对误差几乎没有增长。然而，如果用求根公式计算“较差”的根，倒数第二步就变为 $u_4=(-u_3) - b$，此时 $\kappa=|u_3|/|u_4|\approx 5\times 10^{11}$。因此，我们预计会损失 11 位精度，这与观察到的情况一致。关键问题在于这一步发生了相消。
``````

(demo-stability-quadgood-julia)=
````{dropdown} @demo-stability-quadgood
:open:
我们用另一种算法重复 @demo-stability-quadbad 中的求根实验。

```{code-cell}
a = 1;  b = -(1e6 + 1e-6);  c = 1;
```

首先，用求根公式求出“好”的根。

```{code-cell}
@show x₁ = (-b + sqrt(b^2 - 4a*c)) / 2a;
```

然后利用恒等式 $x_1x_2=\frac{c}{a}$ 计算较小的根：

```{code-cell}
@show x₂ = c / (a * x₁);
```

如输出所示，Julia 通常会省略小数末尾的零。为了确认结果足够准确，我们计算它的相对误差。

```{code-cell}
abs(x₂ - 1e-6) / 1e-6
```
````

(demo-stability-roots-julia)=
````{dropdown} @demo-stability-roots
:open: 

本例中，我们将使用 `Polynomials` 软件包。`FNC` 软件包会安装它。  

```{tip}
:class: dropdown
本书其余部分不再显示加载本书软件包所需的 `using` 语句，但如果你想自行运行代码，就需要输入该语句。
```

第一步是构造一个已知六个根的多项式。

```{code-cell}
using Polynomials
r = [-2.0, -1, 1, 1, 3, 6]
p = fromroots(r)
```

现在，我们使用一种标准数值方法求这些根，并假装事先并不知道它们。这对应于 {numref}`定义 {number} <definition-backward-error>` 中的 $\tilde{y}$。 

```{code-cell}
r̃ = sort(roots(p))   # type r\tilde and then press Tab
```

```{index} ! Julia; @., Julia; broadcasting
```

下面是各个计算所得根的相对误差。 

```{tip}
:class: dropdown
开头的 `@.` 表示对给定向量的每个元素分别执行指定运算。
```

```{code-cell}
println("Root errors:") 
@. abs(r - r̃) / r
```

除 $x=1$ 处的二重根外，所有情形下的前向误差似乎都足够接近双精度的机器精度。不过，这并不意外，因为这类根的条件很差。

接下来考虑后向误差。求根问题中的数据是多项式的系数。我们可以使用 `fromroots` 求出一个多项式的系数（即数据），使得该多项式的根就是数值算法实际计算出的根。这对应于 {numref}`定义 {number} <definition-backward-error>` 中的 $\tilde{x}$。

```{code-cell}
p̃ = fromroots(r̃)
```

我们发现，从相对意义上说，这些系数与原多项式的精确系数非常接近：

```{code-cell}
c,c̃ = coeffs(p), coeffs(p̃)
println("Coefficient errors:") 
@. abs(c - c̃) / c
```

总之，尽管有些计算得到的根与正确值相差较远，但它们仍然是一个与原多项式非常接近的多项式的根。
````