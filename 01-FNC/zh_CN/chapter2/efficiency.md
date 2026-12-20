---
numbering:
  enumerator: 2.5.%s
---
(section-linsys-efficiency)=

# 矩阵计算的效率

要预测某个算法用某种编程语言、按某种方式编写后，在某台计算机上解决某个特定问题需要多长时间，是一件极其困难的事。更实际的做法是预测所需时间如何随问题规模变化。对于线性方程组，问题规模为 $n$，即方程组中的方程数和变量数。由于计算时间的表达式必然是近似的，人们通常只保留 $n\to\infty$ 时占主导地位的项。我们先来介绍描述这类表达式所需的术语。

## 渐近分析

```{index} ! asymptotic notation
```

::::{prf:definition} 渐近记号
:label: definition-asymptotic-notation
设 $f(n)$ 和 $g(n)$ 是取正值的函数。如果当 $n\to\infty$ 时，$f(n)/g(n)$ 有上界，则称当 $n\rightarrow \infty$ 时 $f(n)=O(g(n))$（读作“$f$ 是 $g$ 的{term}`大 O <big-O>`”）。

如果当 $n\rightarrow\infty$ 时，$f(n)/g(n)\rightarrow 1$，则称当 $n\rightarrow \infty$ 时 $f(n)\sim g(n)$（读作“$f$ 与 $g${term}`渐近等价 <asymptotic>`”）。
::::

由此立即可知，$f\sim g$ 蕴含 $f=O(g)$。[^sets]

[^sets]: 更准确地说，$O(g)$ 和 $\sim g$ 都是函数的*集合*，且 $\sim g$ 是 $O(g)$ 的子集。我们写 $f=O(g)$ 而不写 $f\in O(g)$，只是约定上的一个特殊之处。

````{prf:example}
考虑函数 $f(n) = a_1 n^3 + b_1 n^2 + c_1 n$ 和 $g(n) = a_2 n^3$，并令 $n\to \infty$。那么
  
```{math}
    \lim_{n \to \infty} \frac{f(n)}{g(n)}
    = \lim_{n \to \infty} \frac{a_1 + b_1n^{-1} + c_1n^{-2}}{a_2} =
    \frac{a_1}{a_2} .
```

由于 $a_1/a_2$ 是常数，$f(n) = O(g(n))$；如果 $a_1=a_2$，则 $f \sim g$。
````

````{prf:example}
  考虑 $f(n) = \sin (1/n)$、$g(n)=1/n$ 和 $h(n) = 1/n^2$。当 $n$ 很大时，带余项的泰勒定理表明
  
```{math}
f(n) = \frac{1}{n} - \cos(1/\xi)\frac{1}{6 n^3},
```

其中 $0 < 1 / \xi < 1/n$，或者更简单地说，$\xi > n$。但是
  
```{math}
\lim_{n\to \infty} \frac{f}{g} = \lim_{n\to \infty} 1-\cos(1/\xi)\frac{1}{6 n^2} = 1,
```

因此 $f \sim g$。另一方面，比较 $f$ 和 $h$，可得

```{math}
\lim_{n\to \infty} \frac{f}{h} = \lim_{n\to \infty}  n-\cos(1/\xi)\frac{1}{6 n} = \infty,
```

所以不能说 $f = O(h)$。不过，考察 $h/f$ 可知 $h = O(f)$。
````

按照惯例，使用渐近记号时应尽可能具体。例如，虽然 $n^2+n=O(n^{10})$ 确实成立，但说 $n^2+n=O(n^2)$ 更有信息量，而且通常也符合预期。还有一些记号会严格要求做到这一点，但我们只采用非正式的约定。

下面这种用渐近记号简化求和的方法很容易记住：

```{math}
:label: sumflops
\begin{split}
  \sum_{k=1}^n k&\sim \frac{n^2}{2} = O(n^2), \text{ as $n\to\infty$}, \\
  \sum_{k=1}^n k^2 &\sim \frac{n^3}{3} = O(n^3), \text{ as $n\to\infty$}, \\
  &\vdots \\
  \sum_{k=1}^n k^p &\sim \frac{n^{p+1}}{p+1} = O(n^{p+1}), \text{ as $n\to\infty$}.
\end{split}
```

这些公式与 $x^p$ 的定积分非常相似。

::::{prf:example}
:label: example-efficiency-sums

```{math}
:numbered: false
\begin{align*}
\sum_{k=1}^{n-1} 4k^2 + 3 & = 4 \left( \sum_{k=1}^{n-1} k^2\right)  + 3 \sum_{k=1}^{n-1} 1\\
&\sim 4 \left( \frac{1}{3} (n-1)^3 \right) + 3(n-1) \\
& = \frac{4}{3} (n^3 - 3n^2 + 3n - 1)  + 3n - 3 \\
&\sim \frac{4}{3} n^3.
\end{align*}
```

::::

## 浮点运算计数

```{index} ! flops
```

传统上，在数值线性代数中，我们通过计算算术运算的次数来衡量算法的运行时间。

::::{prf:definition} 浮点运算
:label: definition-flop
一次**浮点运算**（{term}`flop`）指对两个浮点数进行一次加法、减法、乘法、除法或平方根运算。
::::

:::{important}
坦率地说，浮点运算次数只是衡量计算机程序运行时间的一个非常粗略的指标。内存访问、数据复制等许多其他因素也会显著影响运行时间。尽管如此，浮点运算次数仍可用于比较不同算法，并估算运行时间需求如何随问题规模增长。
:::

::::{prf:example} 矩阵—向量乘法中的浮点运算
:label: demo-flops-mvmult

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-flops-mvmult-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-flops-mvmult-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-flops-mvmult-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_sbhsp8ln&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_sdidv6du%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
:sync: python
````
`````

::::

假设某算法的运行时间 $t$ 满足 $O(n^p)$ 级增长。当 $n$ 足够大时，$t\approx Cn^p$（其中 $C$ 为常数）应是一个良好的近似。因此

```{math}
:label: loglogfit
t \approx Cn^p \qquad \Longleftrightarrow \qquad \log t \approx p(\log n) + \log C.
```

所以，我们预计以 $\log n$ 为横坐标、$\log t$ 为纵坐标作图，会得到一条斜率为 $p$ 的直线。

::::{prf:example} 双对数图中的渐近行为
:label: demo-flops-loglog

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-flops-loglog-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-flops-loglog-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-flops-loglog-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_w4r8q07j&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_2cqnume0%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
:sync: python
````
`````

::::

## 线性方程组的求解

回顾求解线性系统 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的 {numref}`算法 {number} <algorithm-lu-solve>` 中的步骤：

1. 用高斯消去法分解 $\mathbf{L}\mathbf{U}=\mathbf{A}$。
2. 用前代法求解 $\mathbf{L}\mathbf{z}=\mathbf{b}$，得到 $\mathbf{z}$。
3. 用回代法求解 $\mathbf{U}\mathbf{x}=\mathbf{z}$，得到 $\mathbf{x}$。

第二步和第三步分别由 {numref}`函数 {number} <function-forwardsub>` 和 {numref}`函数 {number} <function-backsub>` 求解。

`````{tab-set}
````{tab-item} Julia
:sync: julia

以 `forwardsub` 为例。第 10 行包含一次浮点运算。第 12 行计算

```julia  
sum(L[i, j] * x[j] for j in 1:i-1)
```

这一行需要 $i-1$ 次乘法和 $i-2$ 次加法，共计 $2i-3$ 次浮点运算。第 13 行再增加两次运算，因此共计 $2i-1$ 次。这几行位于一个循环中，$i$ 从 2 取到 $n$，所以总运算次数为

```{math}
:numbered: false
1 + \sum_{i=2}^n (2i-1) = \sum_{i=1}^n (2i-1) = -n + 2 \sum_{i=1}^n i.
```
````

````{tab-item} MATLAB
:sync: matlab
以 `forwardsub` 为例。所有浮点运算都在第 12 行：

```matlab
(b(i) - L(i, 1:i-1) * x(1:i-1)) / L(i, i);
```

这一行首先计算内积 `L(i, 1:i-1) * x(1:i-1)`，需要 $i-1$ 次乘法和 $i-2$ 次加法，共计 $2i-3$ 次浮点运算。随后还要进行一次减法和一次除法，再增加两次运算。这几行位于一个循环中，$i$ 从 1 取到 $n$，所以总运算次数为

```{math}
:numbered: false
\sum_{i=1}^n (2i-1) = -n + 2 \sum_{i=1}^n i.
```
````

````{tab-item} Python
:sync: python
以 `forwardsub` 为例。第 11 行计算
```python
s = L[i, :i] @ x[:i]
```

这是 `L` 的第 $i$ 行前 $i$ 个元素与 `x` 的前 $i$ 个元素的内积，需要 $i$ 次乘法和 $i-1$ 次加法。第 12 行再增加两次浮点运算，因此循环每执行一次，共需 $2i+1$ 次运算。在这个循环中，$i$ 从 $0$ 取到 $n-1$，所以总运算次数为

```{math}
:numbered: false
\sum_{i=0}^{n-1} (2i+1) = \sum_{i=1}^n (2i-1) = -n + 2 \sum_{i=1}^n i.
```
````

`````

不难求出上面这个和的精确公式，但我们用渐近表达式 {eq}`sumflops` 将它简化为 $\sim n^2$。毕竟，浮点运算次数只是实际运行时间的近似估计，何必费力写出更复杂的精确表达式呢？对回代法进行分析，也会得到相同的结果。

```{prf:lemma}
用前代或回代法求解一个三角形 $n\times n$ 线性方程组，渐近所需的浮点运算次数为 $\sim n^2$。
```

在统计 LU 分解的浮点运算次数之前，我们得承认，@function-lufact 中的 {numref}`函数 {number} <function-lufact>` 写得不够精简。回想 @demo-lu-derive 中的例子：第一次外积运算将 $\mathbf{A}$ 的第一行和第一列清零，第二次外积运算将第二行和第二列清零，依此类推。对已知为零的值进行乘法和加法，实在没有道理。

`````{tab-set}
````{tab-item} Julia
:sync: julia
假设我们将 @function-lufact 中 `lufact` 的第 14–18 行替换为

```{code-block} julia
:lineno-start: 14
for k in 1:n-1
    U[k, k:n] = Aₖ[k, k:n]
    L[k:n, k] = Aₖ[k:n, k] / U[k, k]
    Aₖ[k:n, k:n] -= L[k:n, k] * U[k, k:n]'
end
```

我们将用到下面这个方便的事实。
:::{prf:observation}
当 $k\le n$ 时，Julia 中的区间 `k:n` 含有 $n-k+1$ 个元素。
:::

上面的第 16 行将向量 `Aₖ[k:n, k]` 的每个元素都除以一个标量。因此，浮点运算次数等于该向量的长度，即 $n-k+1$。

第 17 行先计算外积，再进行矩阵减法。根据外积的定义 @definition-outerprod 可知，计算结果中的每个元素需要进行一次浮点运算（乘法）；这里因此需要 $(n-k+1)^2$ 次浮点运算。减法的次数也相同。

总之，该分解需要

```{math}
:numbered: false
\sum_{k=1}^{n-1} n-k + 1 + 2(n-k+1)^2
```

次浮点运算。

````
````{tab-item} MATLAB
:sync: matlab
假设我们将 @function-lufact 中 `lufact` 的第 14–18 行替换为

```{code-block} matlab
:lineno-start: 14
for k = 1:n-1
    U(k, k:n) = A_k(k, k:n);
    L(k:n, k) = A_k(k:n, k) / U(k, k);
    A_k(k:n, k:n) = A_k(k:n, k:n) - L(k:n, k) * U(k, k:n);
end
```

我们将用到下面这个方便的事实。
:::{prf:observation}
当 $k\le n$ 时，MATLAB 中的向量 `k:n` 含有 $n-k+1$ 个元素。
:::

上面的第 16 行将向量 `A_k(k:n, k)` 的每个元素都除以一个标量。因此，浮点运算次数等于该向量的长度，即 $n-k+1$。

第 17 行先计算外积，再进行矩阵减法。根据外积的定义 @definition-outerprod 可知，计算结果中的每个元素需要进行一次浮点运算（乘法）；这里因此需要 $(n-k+1)^2$ 次浮点运算。减法的次数也相同。

总的来说，LU 分解需要

```{math}
:numbered: false
\sum_{k=1}^{n-1} n-k + 1 + 2(n-k+1)^2
```

次浮点运算。

````
````{tab-item} Python
:sync: python
假设将 @function-lufact 中的 `lufact` 第 14–17 行替换为
```{code-block} python
:lineno-start: 14
for k in range(n-1):
    U[k, k:n] = A_k[k, k:n]
    L[k:n, k] = A_k[k:n, k] / U[k, k]
    A_k[k:n, k:n] -= np.outer(L[k:n, k], U[k, k:n])
```

下面用到一个方便的事实。
:::{prf:observation}
Numpy 切片 `k:n`（其中 $k\le n$）包含 $n-k$ 个元素。
:::

上面第 16 行将向量 `A_k[k:n, k] / U[k, k]` 的每个元素都除以一个标量。因此，浮点运算次数等于该向量的长度，即 $n-k$。

第 17 行先计算外积，再进行矩阵减法。根据外积的定义 @definition-outerprod，结果中的每个元素都需要一次乘法，因此这里需要 $(n-k)^2$ 次浮点运算。减法的次数也相同。

总的来说，该分解需要

```{math}
:numbered: false
\sum_{k=0}^{n-2} n-k + 2(n-k)^2 = \sum_{k=1}^{n-1} n-k + 1 + 2(n-k+1)^2
```

次浮点运算。

````

`````

化简总运算次数的方法有很多，

```{math}
:label: gecount1
\sum_{k=1}^{n-1} n-k + 1 + 2(n-k+1)^2.
```

我们令 $j=n-k$，改变求和指标。当 $k=1$ 时，$j=n-1$；当 $k=n-1$ 时，$j=1$。由于求和项的顺序无关紧要，因此有

```{math}
\begin{align*}
\sum_{j=1}^{n-1} 1+j+2(j+1)^2 &=  \sum_{j=1}^{n-1} 3 + 5j + 2j^2 \\
  & \sim  3(n-1) + \frac{5}{2}(n-1)^2 + \frac{2}{3}(n-1)^3 \\
  & \sim \frac{2}{3}n^3.
\end{align*}
```

我们已经证明了以下结论。

```{prf:theorem} LU 分解的计算效率
当 $n\to \infty$ 时，对一个 $n\times n$ 矩阵进行 LU 分解需要 $\sim\frac{2}{3}n^3$ 次浮点运算。与求解一个 $n\times n$ 线性系统所需的浮点运算次数相比，这一数量占主导地位。
```

::::{prf:example} LU 分解中的浮点运算次数
:label: demo-flops-lufact

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-flops-lufact-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-flops-lufact-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-flops-lufact-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_rgriw92o&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_pdkcw6sc%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

```
:::
````

````{tab-item} MATLAB
:sync: matlab
````

````{tab-item} Python
````
`````

::::

在实际应用中，实现所耗费的时间并不只取决于浮点运算次数。我们认为，用浮点运算次数衡量性能是一种有用的简化。我们将假设，LU 分解（因此，求解一个含 $n$ 个方程的线性方程组）在实际中所需的时间大致为 $O(n^3)$。这种增长速度比方说 $O(2^n)$ 要容易应付得多，但这也意味着，当（截至本书写作时）$n$ 大于约 10,000 时，就必须改用一般 LU 分解以外的方法。

## 练习

``````{exercise}
:label: problem-efficiency-asmptotic1
✍ 下列各式是关于极限 $n\rightarrow\infty$ 的渐近断言。请分别证明其成立或不成立。

**(a)** $n^2 = O(\log n),\quad$ 
**(b)** 若 $a\le b$，则 $n^{a} = O(n^b),\quad$
**(c)** $e^n \sim e^{2n},\quad$
**(d)** $n+\sqrt{n}\sim n+2\sqrt{n}$。
``````

``````{exercise}
:label: problem-efficiency-asmptotic2
✍ 下列各式是关于极限 $h\to 0$ 的渐近断言。请分别证明其成立或不成立。

**(a)** $h^2\log(h) = O(h^3),\quad$
**(b)** 若 $a < b$，则 $h^{a} = O(h^b),\quad$
**(c)** $\sin(h) \sim h,\quad$
**(d)** $(e^{2h}-1)\sim h$。
``````

``````{exercise}
:label: problem-efficiency-innerproduct
✍ 证明，两个 $n$ 维向量的内积恰好需要 $2n-1$ 次浮点运算。
``````

``````{exercise}
:label: problem-efficiency-matrixmult
✍ 证明，两个 $n\times n$ 矩阵相乘需要 $\sim 2n^3$ 次浮点运算。
``````

``````{exercise}
:label: problem-efficiency-polynomial
✍ 本题讨论如何计算多项式 $c_1 + c_2 x + \cdots + c_{n}x^{n-1}$。

**(a)** 下面是一段用于计算该多项式的小程序。

`````{tab-set}
````{tab-item} Julia
:sync: julia

``` julia
y = c[1]
xpow = 1
for i in 2:n
    xpow *= x
    y += c[i]*xpow
end
```

```` 

````{tab-item} MATLAB
:sync: matlab

``` matlab
y = c(1);
xpow = 1;
for i = 2:n
    xpow = xpow*x;
    y = y + c(i)*xpow;
end
```

````

````{tab-item} Python
:sync: python

``` python
y = c[0]
xpow = 1
for i in range(1, n):
    xpow *= x
    y += c[i]*xpow
```

```` 
`````

假设 `x` 是标量，求此函数所需的浮点运算次数（flops）关于 $n$ 的表达式。

**(b)** 将 (a) 中的运算次数与霍纳算法 {numref}`函数 {number} <function-horner>` 的运算次数进行比较。
``````

``````{exercise}
:label: problem-efficiency-exact

@sumflops 中 $p=1,2$ 时的精确求和结果如下：

```{math}
:numbered: false
\sum_{k=1}^{n} k = \frac{n(n+1)}{2}, \qquad 
\sum_{k=1}^{n} k^2 = \frac{n(n+1)(2n+1)}{6}.
```

**(a)** ✍ 利用这些结果求出 @gecount1 的精确结果。

**(b)** ⌨ 对所有 $n=10^{1+0.03i}$、$i=0,\dots,100$，绘制 (a) 中结果与渐近结果 $2n^3/3$ 的比值。对 $n$ 使用对数刻度，对比值使用线性刻度。（曲线应渐近趋于 1。）
``````

``````{exercise}
:label: problem-efficiency-power
✍ 证明对任意非负整数常数 $m$，

```{math}
:numbered: false
\sum_{k=0}^{n-m} k^p \sim \frac{n^{p+1}}{p+1}.
```
``````

``````{exercise}
:label: problem-efficiency-triangular
⌨ *（仅限 Julia 或 MATLAB）* 三角系统的求解速度远快于一般系统，因此，Julia 和 MATLAB 中的反斜杠运算符值得检查矩阵是否具有三角结构，并在可能时采用前代或回代。 

定义一个随机的 $1000\times 1000$ 矩阵 $\mathbf{A}$，以及一个随机的 1000 维列向量 $\mathbf{b}$。然后定义 `T = tril(A)`，得到一个下三角矩阵。使用反斜杠运算符，比较求解系统 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 和 $\mathbf{T}\mathbf{x}=\mathbf{b}$ 所需的时间。（每次至少求解 100 个系统，才能获得可靠的计时结果。）
``````
