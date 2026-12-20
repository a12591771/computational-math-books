---
kernelspec:
  display_name: MATLAB
  language: matlab
  name: jupyter_matlab_kernel
numbering:
  headings: false
---

# 第 1 章

## 函数 

(function-horner-matlab)=
`````{dropdown} 用霍纳算法计算多项式的值
:open: true
```{literalinclude} FNC-matlab/horner.m
:lineno-start: 1
:language: matlab
```
`````

## 示例

```{code-cell}
:tags: [remove-cell]
cd  /Users/driscoll/Documents/GitHub/fnc/matlab
FNC_init;
1+1;
```

### 1.1 @section-intro-floating-point
(demo-float-accuracy-matlab)=
``````{dropdown} @demo-float-accuracy
:open:

:::{tip} MATLAB 入门
:class: dropdown
有关如何为本书安装 MATLAB 函数的说明，请参阅 @section-setup-matlab。
:::

回顾一下小学时学过的对数 $\pi$ 的近似值。

```{index} MATLAB; format
```

```{tip}
:class: dropdown
显示的位数由 `format` 控制，但它不会影响底层数值。
```

```{code-cell}
format long
p = 22/7
```
`p` 显示的数字并非都与 $\pi$ 的数字相同。 

```{tip}
:class: dropdown
`pi` 的值是预先定义好的。
```

下面计算该近似值的绝对精度和相对精度。

```{code-cell}
abs_accuracy = abs(p - pi)
rel_accuracy = abs(p - pi) / pi
```

这里计算 `p` 中准确数字的位数。
```{tip}
:class: dropdown
`log` 函数计算自然对数。若要计算其他常见底数的对数，请使用 `log10` 或 `log2`。
```

```{code-cell}
format short
accurate_digits = -log10(rel_accuracy)
```

``````

(demo-float-double-matlab)=
``````{dropdown} @demo-float-double
:open:
在 MATLAB 中，除非另有声明，数值均为双精度浮点数。 

```{code-cell}
fprintf('1 has type: %s', class(1))
fprintf('1.0 has type: %s', class(1.0))
```

在区间 $[2^n,2^{n+1})$ 内，相邻浮点数之间的间距为 $2^n \macheps$，其中 $\macheps$ 是机器精度，其值预先定义为 `eps`。

```{tip}
:class: dropdown
虽然可以给 `eps` 赋一个不同的值，但这不会改变任何算术运算。通常不建议这样做。 
```

```{code-cell} 
eps
```

由于双精度格式为有效数分配了 52 位，机器精度的默认值为 $2^{-52}$。

```{code-cell}
log2(eps)
```

相邻浮点数之间的间距与数值本身的大小成正比。这样，整个数值范围内的相对精度就大致保持不变。调用 `eps` 并传入一个数值，可以得到该数值处调整后的间距。

```{code-cell}
eps(1.618)
```

```{code-cell}
eps(161.8)
```

```{code-cell}
x = 161.8 + 0.1*eps(161.8);
x - 161.8
```

一个常见的误解是把 $\macheps$ 当成最小的浮点数。它只是*相对于 1 而言*最小的。正确的理解是：数值的缩放范围受指数限制，而不是受尾数限制。双精度格式中正数的实际范围为

```{code-cell}
format short e
[realmin, realmax]
```

``````

(demo-float-arithmetic-matlab)=
``````{dropdown} @demo-float-arithmetic
:open:

在 $1$ 和 $1+\macheps$ 之间不存在双精度数。因此，下面的差虽然看起来不为零，结果却是零。

```{code-cell}
( 1 + eps / 2 ) - 1
```

但是，在 $[1/2,1)$ 中，浮点数之间的间距是 $\macheps/2$，所以 $1-\macheps/2$ 及其相反数都能被精确表示：

```{code-cell}
1 - (1 - eps / 2)
```

现在得到的结果符合预期。不过，我们也发现加法的结合律竟然会如此惊人地失效！
``````

### 1.2 @section-intro-conditioning

(demo-condition-roots-matlab)=
``````{dropdown} @demo-condition-roots
:open: 

多项式 $p(x) = \frac{1}{3}(x-1)(x-1-\epsilon)$ 的根为 $1$ 和 $1+\epsilon$。当 $\epsilon$ 很小时，这些根是病态的。


```{code-cell} matlab
ep = 1e-6;
a = 1/3;             % coefficients of p...
b = (-2 - ep) / 3;   % ...
c = (1 + ep) / 3;    % ...in ascending order
```

下面是用求根公式计算得到的根。

```{code-cell}
d = sqrt(b^2 - 4*a*c);
format long   % show all digits
r1 = (-b - d) / (2*a)
r2 = (-b + d) / (2*a)
```

`r2` 的显示结果表明，末尾大约五位数字不准确。相对误差为
```{tip}
:class: dropdown
把数值放在方括号内，就会创建一个向量。
```

```{code-cell}
format short e
err = abs(r1 - 1) ./ abs(1)
err = abs(r2 - (1 + ep)) ./ abs(1 + ep)
```

每个根的条件数为 
$$
\kappa(r_i) = \frac{|r_i|}{|r_1-r_2|} \approx \frac{1}{\epsilon}. 
$$
因此，数据中处于舍入误差量级的相对误差，在结果中大约会放大到

```{code-cell}
eps / ep
```

这与观察到的情况相当吻合。
``````

### 1.3 @section-intro-algorithms

(demo-algorithms-horner-matlab)=
``````{dropdown} @demo-algorithms-horner
:open: 
这里演示如何使用{numref}`函数编号 <function-horner>`计算多项式的值。我们先按次数从低到高的顺序，定义多项式 $p(x)=(x-1)^3=x^3-3x^2+3x-1$ 的系数向量。

```{code-cell}
c = [1, -3, 3, 1]
```

现在使用函数 `horner` 计算 $p(1.6)$。

```{code-cell}
horner(c, 1.6)
```

上面的结果就是 $p(1.6)$ 的值。

```{tip}
{numref}`函数编号 <function-horner>`开头的注释是文档说明，可以通过 `help horner` 查看。
```
``````

### 1.4 @section-intro-stability

(demo-stability-quadbad-matlab)= 
``````{dropdown} @demo-stability-quadbad
:open: 

```{index} ! MATLAB; scientific notation
```

我们通过{eq}`quadunstable`使用求根公式求二次多项式的根。 

```{tip}
:class: dropdown
科学计数法表示的数应输入为 `1.23e4`，而不是 `1.23 * 10^4`。
```

```{code-cell}
a = 1;  b = -(1e6 + 1e-6);  c = 1;
x1 = (-b + sqrt(b^2 - 4*a*c)) / (2*a)
x2 = (-b - sqrt(b^2 - 4*a*c)) / (2*a)
```

第一个值在所有存储位数上都正确，但第二个值的准确数字不足六位：

```{code-cell}
error = abs(x2 - 1e-6) / 1e-6 
accurate_digits = -log10(error)
```

 这种不稳定性很容易解释。由于 $a=c=1$，我们把它们视为精确数。首先，计算求出“好”根的各个基本步骤相对于 $b$ 的条件数：

| 计算 | 结果 | $\kappa$ |
|:------------|:-------|:---------|
|$u_1 = b^2$  | $1.000000000002000\times 10^{12}$ |  2 |
|$u_2 = u_1 - 4$ | $9.999999999980000\times 10^{11}$  | $\approx 1.00$ |
|$u_3 = \sqrt{u_2}$ | $999999.9999990000$ | 1/2 |
|$u_4 = u_3 - b$ | $2000000$ | $\approx 0.500$ |
|$u_5 = u_4/2$ | $1000000$  | 1 |

根据{eq}`condition-chain`所述的条件数链式法则，整个计算链的条件数等于各步条件数的乘积，因此这里相对误差基本不会增长。但是，如果用求根公式计算“坏”根，倒数第二步就变成 $u_4=(-u_3) - b$，此时 $\kappa=|u_3|/|u_4|\approx 5\times 10^{11}$。因此，我们预计会损失 11 位精度，这与观察结果一致。关键问题在于这一步发生了相消。

(demo-stability-quadgood-matlab)=
``````{dropdown} @demo-stability-quadgood
:open:
我们用另一种算法重复 @demo-stability-quadbad 中的求根实验。

```{code-cell}
a = 1;  b = -(1e6 + 1e-6);  c = 1;
```

首先，我们用求根公式求出“好”的根。

```{code-cell}
x1 = (-b + sqrt(b^2 - 4*a*c)) / (2*a);
```

然后利用恒等式 $x_1x_2=\frac{c}{a}$ 计算较小的根：

```{code-cell}
x2 = c / (a*x1)
```

显示出的数位与精确根一致；为确认结果确实准确，我们计算其相对误差。

```{code-cell}
abs(x2 - 1e-6) / 1e-6
```
``````

(demo-stability-roots-matlab)=
``````{dropdown} @demo-stability-roots
:open: 

首先，构造一个已知六个根的多项式。
```{tip}
:class: dropdown
`'` 运算符用于转置。这里，我们要把 `r` 变成列向量。
```

```{code-cell}
r = [-2 ,-1, 1, 1, 3, 6]';
p = poly(r)
```

现在，我们假装并不知道这些根，用一种标准数值方法求出它们。这对应于 {numref}`Definition {number} <definition-backward-error>` 中的 $\tilde{y}$。 

```{code-cell}
rr = sort(roots(p))   
```

下面是每个计算所得根的相对误差。
```{tip}
:class: dropdown
`./` 运算符用于逐元素相除。
```

```{code-cell}
disp("Root errors:") 
abs(r - rr) ./ r
```

除了 $x=1$ 处的二重根，所有情况下的前向误差似乎都足够接近双精度的机器精度。不过，考虑到这类根的条件很差，这并不令人意外。

接下来考虑后向误差。求根问题中的数据是多项式系数。我们可以用 `poly` 求出数值算法实际算得的那些根所对应的多项式系数（也就是数据）。这对应于 {numref}`Definition {number} <definition-backward-error>` 中的 $\tilde{x}$。 

```{code-cell}
pp = poly(rr)
```

我们发现，从相对误差的角度看，这些系数与原多项式的精确系数非常接近：

```{code-cell}
disp("Coefficient errors:") 
abs(p - pp) ./ abs(p)
```

总之，尽管有些计算所得的根与正确值相差较大，但它们仍然是一个与原多项式非常接近的多项式的根。
``````