---
kernelspec:
  display_name: Python 3
  language: python
  name: FNC
numbering:
  headings: false
---

# 第 1 章 

## 函数

(function-horner-python)=
`````{dropdown} **用霍纳算法计算多项式的值**
:open: true
````{literalinclude} fncbook/fncbook/chapter01.py
:lineno-start: 1
:start-at: def horner
:end-at: return
:filename: horner.py
:language: python
````
`````

## 示例

```{code-cell} ipython3
:tags: remove-cell
1+1
exec(open("FNC_init.py").read())
```

## 1.1 @section-intro-floating-point
(demo-float-accuracy-python)=
``````{dropdown} @demo-float-accuracy
:open:

```{tip} Python 入门
:class: dropdown
:open:
参见 @section-setup-python，了解如何为本书中的演示配置 Python。
```

回忆一下中学里对圆周率 $\pi$ 的近似。

```{code-cell} ipython3
p = 22/7
print(p)
```
并非 `p` 显示的所有数字都与 $\pi$ 的对应数字相同。
```{tip}
:class: dropdown
`numpy` 包中预先定义了 `pi` 的值。
```

```{code-cell} ipython3
print(pi)
```

该近似值的绝对精度和相对精度如下：
```{tip}
:class: dropdown
我们常用 [Python f 字符串](https://docs.python.org/3/tutorial/inputoutput.html#tut-f-strings)来格式化数值输出。
```


```{code-cell} ipython3
print(f"absolute accuracy: {abs(p - pi)}")
```

```{code-cell} ipython3
rel_acc = abs(p - pi) / pi
print(f"relative accuracy: {rel_acc:.4e}")
```

下面计算 `p` 中准确数字的位数：
```{tip}
:class: dropdown
`log` 函数计算自然对数。对于其他常用底数，可使用 `log10` 或 `log2`。
```


```{code-cell} ipython3
print(f"accurate digits: {-log10(rel_acc):.1f}")
```
``````

(demo-float-double-python)=
``````{dropdown} @demo-float-double
:open: 

Python 原生支持 `int` 和 `float` 类型。

```{code-cell} ipython3
print(f"The type of {1} is {type(1)}")
print(f"The type of {float(1)} is {type(1.0)}")
```

`numpy` 包有自己的 `float` 类型：

```{code-cell} ipython3
one = float64(1)
print(f"The type of {one} is {type(one)}")
```

`float` 和 `float64` 都是双精度类型，每个值使用 64 个二进制位。虽然通常不必这样做，但我们可以将一个浮点数分解为尾数和指数：

```{code-cell} ipython3
x = 3.14
mantissa, exponent = frexp(x)
print(f"significand: {mantissa * 2}, exponent: {exponent - 1}")
```

```{code-cell} ipython3
mantissa, exponent = frexp(x / 8)
print(f"significand: {mantissa * 2}, exponent: {exponent - 1}")
```

在 $[2^n,2^{n+1})$ 内，浮点数之间的间距为 $2^n \macheps$，其中 $\macheps$ 是机器精度；这里给出的是双精度下的值：

```{code-cell} ipython3
mach_eps = finfo(float).eps
print(f"machine epsilon is {mach_eps:.4e}")
```

由于双精度格式为有效数分配了 52 位，因此机器精度的默认值为 $2^{-52}$。

```{code-cell} ipython3
print(f"machine epsilon is 2 to the power {log2(mach_eps)}")
```

一个常见的误解是认为 $\macheps$ 是最小的浮点数。其实它只是相对于 $1$ 而言最小。正确的理解是：数值的范围受指数限制，而不是受有效数限制。双精度格式中正数的实际范围为

```{code-cell}
finf = finfo(float)
print(f"range of positive values: [{finf.tiny}, {finf.max}]")
```

大多数情况下，你可以混用整数和浮点数，结果也会符合预期。

```{code-cell}
1/7
```

```{code-cell}
37.3 + 1
```

```{code-cell}
2**(-4)
```

将浮点数传给 `int`，即可把它转换为整数。

```{code-cell}
int(3.14)
```
``````

(demo-float-arithmetic-python)=
``````{dropdown} @demo-float-arithmetic
:open: 

在 $1$ 和 $1+\varepsilon_\text{mach}$ 之间不存在双精度数。因此，下面的差值尽管看起来并非如此，结果却是零。

```{code-cell} ipython3
eps = finfo(float).eps
e = eps/2
print((1.0 + e) - 1.0)
```

不过，$1-\varepsilon_\text{mach}/2$ 是一个双精度数，所以它及其相反数都能精确表示：

```{code-cell} ipython3
print(1.0 + (e - 1.0))
```

现在结果“正确”了。但我们却发现，加法的结合律竟然会如此惊人地失效！

``````

### 1.2 @section-intro-conditioning

(demo-condition-roots-python)=
``````{dropdown} @demo-condition-roots
:open: 

多项式 $p(x) = \frac{1}{3}(x-1)(x-1-\epsilon)$ 的根为 $1$ 和 $1+\epsilon$。当 $\epsilon$ 很小时，这些根是病态的。 

```{tip}
:class: dropdown
语句 `x, y = 10, 20` 分别为 `x` 和 `y` 赋值。
```


```{code-cell}
ep = 1e-6   
a, b, c = 1/3, (-2 - ep) / 3, (1 + ep) / 3   # coefficients of p
```

下面是用求根公式计算得到的根。

```{code-cell}
d = sqrt(b**2 - 4*a*c)
r1 = (-b - d) / (2*a)
r2 = (-b + d) / (2*a)
print(r1, r2)
```

`r2` 的显示结果表明，末尾约五位数字可能不准确。该值的相对误差为 

```{code-cell}
print(abs(r1 - 1) / abs(1))
print(abs(r2 - (1 + ep)) / abs(1 + ep))
```

每个根的条件数为 
$$
\kappa(r_i) = \frac{|r_i|}{|r_1-r_2|} \approx \frac{1}{\epsilon}. 
$$
因此，数据中的舍入误差会在结果中放大到大约
```{code-cell}
print(finfo(float).eps / ep)
```

这与观察结果相当吻合。
``````

### 1.3 @section-intro-algorithms

(demo-algorithms-horner-python)=
``````{dropdown} @demo-algorithms-horner
:open: 

下面演示如何用 `horner` 计算多项式的值。首先，我们需要确保已导入本书的程序包。
  
```{code-cell} ipython3
import fncbook as FNC
```

下面是该函数的帮助信息：

```{code-cell} ipython3
help(FNC.horner)
```

现在，我们按次数从高到低的顺序，定义多项式 $p(x)=(x−1)^3=x^3−3x^2+3x−1$ 的系数向量。注意，本教材中的函数都位于名为 `FNC` 的命名空间中，以便与其他 Python 命令和模块区分开来。

```{code-cell} ipython3
c = array([1, -3, 3, -1])
print(FNC.horner(c, 1.6))
```

以上结果是 $p(1.6)$ 的值，存在舍入误差。

``````

### 1.4 @section-intro-stability

(demo-stability-quadbad-python)= 
``````{dropdown} @demo-stability-quadbad
:open: 
```{index} ! Python; scientific notation
```

我们用求根公式，根据 {eq}`quadunstable` 求二次方程的根。 
```{tip}
:class: dropdown
科学记数法中的数应输入为 `1.23e4`，而不是 `1.23*10^{4}`。
```

```{code-cell}
a = 1;  b = -(1e6 + 1e-6);  c = 1;
x1 = (-b + sqrt(b**2 - 4*a*c)) / 2*a
x2 = (-b - sqrt(b**2 - 4*a*c)) / 2*a
print(x1, x2)
```

第一个值的所有已存储位数都准确，但第二个值的有效位数不到六位：

```{code-cell}
error = abs(1e-6 - x2) / 1e-6 
print(f"There are {-log10(error):.2f} accurate digits.")
```

不稳定性很容易解释。由于 $a=c=1$，我们把它们视为精确数。首先，计算求“较好”根时每个基本步骤相对于 $b$ 的条件数：

| 计算 | 结果 | $\kappa$ |
|:------------|:-------|:---------|
|$u_1 = b^2$  | $1.000000000002000\times 10^{12}$ |  2 |
|$u_2 = u_1 - 4$ | $9.999999999980000\times 10^{11}$  | $\approx 1.00$ |
|$u_3 = \sqrt{u_2}$ | $999999.9999990000$ | 1/2 |
|$u_4 = u_3 - b$ | $2000000$ | $\approx 0.500$ |
|$u_5 = u_4/2$ | $1000000$  | 1 |

根据 {eq}`condition-chain`，也就是条件数的链式法则，整个计算链的条件数等于各步骤条件数的乘积，因此这里相对误差基本不会增长。然而，如果用求根公式计算“较差”根，倒数第二步就变成 $u_4=(-u_3) - b$，此时 $\kappa=|u_3|/|u_4|\approx 5\times 10^{11}$。因此，我们可以预期会损失 11 位精度，这与观察结果一致。关键问题在于这一步发生了相消。 
``````

(demo-stability-quadgood-python)=
````{dropdown} @demo-stability-quadgood
:open:
我们用另一种算法重复 @demo-stability-quadbad 中的求根实验。

```{code-cell}
a = 1;  b = -(1e6 + 1e-6);  c = 1;
```

首先，用求根公式求出“好”的根。

```{code-cell}
x1 = (-b + sqrt(b**2 - 4*a*c)) / 2*a
```

然后利用恒等式 $x_1x_2=\frac{c}{a}$ 计算较小的根：

```{code-cell}
x2 = c / (a * x1)
print(x1, x2)
```

为确认结果足够准确，我们计算它的相对误差。

```{code-cell}
print(abs(x2 - 1e-6) / 1e-6)
```
````

(demo-stability-roots-python)=
````{dropdown} @demo-stability-roots
:open: 

第一步，构造一个有六个已知根的多项式。

```{code-cell} ipython3
r = [-2, -1, 1, 1, 3, 6]
p = poly(r)
print(p)
```

接下来，我们用一种标准数值方法求这些根，假装自己事先并不知道它们。这对应于 {numref}`定义 {number} <definition-backward-error>` 中的 $\tilde{y}$。

```{code-cell} ipython3
r_computed = sort(roots(p))
print(r_computed)
```

下面是各个计算所得根的相对误差。

```{code-cell} ipython3
print(abs(r - r_computed) / r)
```

除了 $x=1$ 处的二重根，所有情形下的前向误差似乎都与双精度的机器精度相差不大，处于可接受的范围内。不过，这并不令人意外，因为这类根的条件很差。

再来考察后向误差。求根问题的数据是多项式的系数。我们可以用 poly 求出其根恰好是数值算法所计算出的那些根的多项式系数（也就是数据）。这对应于 {numref}`定义 {number} <definition-backward-error>` 中的 $\tilde{x}$。 

```{code-cell} ipython3
p_computed = poly(r_computed)
print(p_computed)
```

我们发现，从相对意义上说，这些系数与原多项式的精确系数非常接近：

```{code-cell} ipython3
print(abs(p - p_computed) / p)
```

总之，尽管有些计算所得的根与正确值相差较远，但它们仍然是一个与原多项式非常接近的多项式的根。
````