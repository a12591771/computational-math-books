---
numbering:
  enumerator: 9.1.%s
---
(section-globalapprox-polynomial)=

# 多项式插值

```{index} interpolation; by polynomials, Julia; indexing arrays
```

在 {numref}`section-linsys-polyinterp` 和 {numref}`section-localapprox-interpolation` 中，我们讨论了对 $n+1$ 个数据点 $(t_0,y_0),\ldots, (t_n,y_n)$ 进行多项式插值。与前文一样，我们用 $t_i$ 表示插值节点或数据节点，用 $x$ 表示自变量。请记住，虽然数学记号从零开始给点编号，但在代码中，索引必须加 1。

从理论上说，我们总能构造出一个插值多项式；在次数小于 $n+1$ 的多项式中，这个插值多项式是唯一的。

::::{prf:theorem}
:label: theorem-polyinterp
如果节点 $t_0,\dots,t_n$ 两两不同，那么存在唯一一个次数至多为 $n$ 的多项式 $p$，满足对所有 $k=0,\dots,n$，都有 $p(t_k)=y_k$。
::::

::::{prf:proof}
:enumerated: false

存在性留待式 {eq}`lagrangeinterp` 说明。至于唯一性，设 $p$ 和 $q$ 是两个插值多项式，则 $p-q$ 是一个次数至多为 $n$ 的多项式，并且在 $n+1$ 个点 $t_0,\dots,t_n$ 处都为零。根据代数基本定理，$k$ 次多项式至多有 $k$ 个根，因此 $p-q\equiv 0$，即 $p=q$。
::::

## 拉格朗日公式

```{index} cardinal function
```

前面讨论多项式插值时，我们通过求解一个含范德蒙矩阵的线性方程组来求插值函数。第一步是用自然的单项式基 $1,x,x^2,\ldots$ 表示多项式。然而，正如我们在 {numref}`section-localapprox-pwlin` 中所见，没有哪种基比*基数基*更方便：其中每个基函数在一个节点处取值为 1，在其他所有节点处取值为 0。

构造全局多项式插值的基数基出奇地简单。根据定义，对 $k=0,\ldots,n$，基中的每个函数 $\ell_{k}$ 都是一个 $n$ 次多项式，并满足基数条件

```{math}
:label: lagrangecond
  \ell_{k}(t_j) = \begin{cases}
  1 &\text{if $j=k$,}\\
  0 & \text{otherwise.}
  \end{cases}
```

回顾一下，任意一个 $n$ 次多项式都可以表示为

$$
c(x-r_1)(x-r_2)\dots(x-r_n) = c\prod_{k=1}^n(x-r_k),
$$

其中 $r_1,\dots,r_n$ 是该多项式的根，$c$ 是一个常数。条件 {eq}`lagrangecond` 给出了 $\ell_{k}$ 的全部 $n$ 个根，而归一化条件 $\ell_{k}(t_k)=1$ 则告诉我们如何确定 $c$。

```{index} ! Lagrange polynomial
```

::::{prf:definition} 拉格朗日基数多项式
:label: definition-lagrangecardinal
给定互不相同的节点 $t_0,\ldots,t_n$，多项式

```{math}
:label: lagrange
\begin{split}
\ell_{k}(x) & = \frac{(x-t_0)\dots(x-t_{k-1})(x-t_{k+1})\dots(x-t_n)}{(t_k-t_0)\dots(t_k-t_{k-1})(t_k-t_{k+1})\dots(t_k-t_n)} \\[1mm]
&= \prod_{\substack{i=0\\i\ne k}}^n \frac{(x-t_i)}{(t_k-t_i)}
\end{split}
```

次数不超过 $n$，并满足基数条件 {eq}`lagrangecond`。
::::

::::{prf:example} 拉格朗日基数多项式
:label: demo-polynomial-lagrange

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-polynomial-lagrange-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-polynomial-lagrange-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-polynomial-lagrange-python
:::
````
`````

::::

由于拉格朗日多项式构成一个基数基，因此插值点 $(t_k,y_k)$ 对应的插值多项式可以用一个简单的表达式写出。

```{index} ! Lagrange interpolation formula
```

::::{prf:theorem} 拉格朗日插值公式
:label: theorem-lagrangeinterp
给定点 $(t_k,y_k)$（$k=0,\ldots,n$），且所有 $t_k$ 互不相同。插值这些点的唯一一个次数不超过 $n$ 的多项式为

```{math}
:label: lagrangeinterp
p(x) = \sum_{k=0}^n y_k \ell_k(x).
```

::::

至此，我们可以说，@theorem-polyinterp 的证明已经完成。

::::{prf:example}
:label: example-ClassicalLagrange
我们构造次数 $n=1$ 和 $n=2$ 的拉格朗日插值多项式，用来插值函数 $f(x) = \tan (x)$ 的样本。对于 $n=1$，取 $t_0= 0$ 和 $t_1 = \pi/3$。由拉格朗日公式可得

```{math}
:numbered: false
\begin{align*}
  P_1(x) & = y_0 \ell_0(x)  +  y_1 \ell_1(x) \\
      & = y_0 \frac{x-t_1}{t_0-t_1} + y_1 \frac{x-t_0}{t_1-t_0} \\
      & = 0 \cdot \frac{x-\frac{\pi}{3}}{0-\frac{\pi}{3}} + \sqrt{3} \cdot \frac{x-0}{\frac{\pi}{3}-0} \\
      & = \frac{3 \sqrt{3}}{\pi} x.
\end{align*}
```

这是经过 $(0,0)$ 和 $(\pi/3,\sqrt{3})$ 的唯一一次函数。

对于 $n=2$，取 $t_0= 0$、$t_1 = \pi/6$ 和 $t_2 = \pi/3$。此时有

```{math}
:numbered: false
\begin{align*}
  P_2(x) & = y_0 \ell_0(x) +  y_1 \ell_1(x) +  y_2 \ell_2(x) \\
    & = y_0 \frac{(x-t_1)(x-t_2)}{(t_0-t_1)(t_0-t_2)}  +
        y_1 \frac{(x-t_0)(x-t_2)}{(t_1-t_0)(t_1-t_2)}  +
        y_2  \frac{(x-t_0)(x-t_1)}{(t_2-t_0)(t_2-t_1)} \\
    & = 0
      + \frac{1}{\sqrt{3}} \frac{\left(x-0\right)\left(x-\frac{\pi}{3}\right)}
      {\left(\frac{\pi}{6}-0\right)\left(\frac{\pi}{6}-\frac{\pi}{3}\right)}
      + \sqrt{3} \frac{\left(x-0\right)\left(x-\frac{\pi}{6}\right)}
      {\left(\frac{\pi}{3}-0\right)\left(\frac{\pi}{3}-\frac{\pi}{6}\right)}
           = \frac{6\sqrt{3}}{\pi^2}x^2 + \frac{\sqrt{3}}{\pi} x.
\end{align*}
```

::::

## 误差公式

除了存在性、唯一性和构造性的拉格朗日公式外，当数据是光滑函数的样本值时，我们还有一个有用的多项式插值误差公式。先给出下面的定义。

::::{prf:definition} 误差指示函数
:label: definition-polynomial-indicator
对于一组互不相同的节点 $t_0,\ldots,t_n$，**误差指示函数**定义为

```{math}
:label: lagrange-phi
\Phi(x) = \prod_{i=0}^n (x-t_i).
```

::::

::::{prf:theorem} 多项式插值误差
:label: theorem-polynomial-interperror
设 $t_0,\dots,t_n$ 是 $[a,b]$ 中互不相同的点，并假设 $f$ 在该区间上至少有 $n+1$ 阶连续导数。设 $p(x)$ 是在 $t_0,\dots,t_n$ 处插值 $f$ 的唯一一个次数不超过 $n$ 的多项式。那么，对每个 $x\in[a,b]$，都存在一个数 $\xi(x)\in(a,b)$，使得
  
```{math}
:label: interperror
f(x) - p(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!} \Phi(x),
```

其中 $\Phi$ 由 {eq}`lagrange-phi` 给出。
::::

::::{prf:proof}
:enumerated: false

若 $x=t_i$ 对某个 $i$ 成立，则定理结论显然成立。否则，我们定义一个新函数 $g(s)$：
  
```{math}
g_x(s) = \Phi(s)[f(x)-p(x)] - \Phi(x)[f(s)-p(s)].
```

注意，此时 $x$ 是任意选定但固定的。显然，对每个 $i=0,\dots,n$，都有 $g_x(t_i)=0$，因为 $\Phi$ 和误差 $f-p$ 都有这一性质。此外，$g_x(x)=0$。因此，$g_x$ 在 $[a,b]$ 中至少有 $n+2$ 个零点。只有当 $g_x$ 在 $(a,b)$ 中至少有 $n+1$ 个局部极小值时，这才可能成立；也就是说，$g_x'$ 至少有 $n+1$ 个零点。但这意味着 $g_x''$ 必须至少有 $n$ 个零点，依此类推。最终，我们得出 $g_x^{(n+1)}$ 在 $(a,b)$ 中至少有一个零点。令 $\xi(x)$ 为这样的一个零点。

注意，$\Phi$ 是一个首一多项式（即其首项系数为 1），次数为 $n+1$。因此，$\Phi^{(n+1)}(t)=(n+1)!$。由于 $p$ 的次数不超过 $n$，所以 $p^{(n+1)}=0$。最后，我们写出
  
```{math}
:numbered: false
\begin{align*}
0 = g_x^{(n+1)}(\xi) &= \Phi^{(n+1)}(\xi)[f(x)-p(x)] - \Phi(x)[f^{(n+1)}(\xi)-p^{(n+1)}(\xi)]\\
&= (n+1)!\,[f(x)-p(x)] - \Phi(x)f^{(n+1)}(\xi),
\end{align*}
```

这就是 {eq}`interperror` 的另一种表述。
::::

通常，$f^{(n+1)}$ 和函数 $\xi(x)$ 都是未知的。公式 {eq}`interperror` 的重要之处在于，它有助于将误差表示为 $x$ 的函数，并揭示误差对节点 $t_0,\dots,t_n$ 的依赖关系。我们将在后文利用这一认识。

::::{prf:example} 多项式插值误差
:label: demo-polynomial-error
考虑在节点 $1, 1.6, 1.9, 2.7, 3$ 处对 $\log(x)$ 进行插值。于是 $n=4$，且 $f^{(5)}(\xi) = 4!/\xi^5$。当 $\xi\in[1, 3]$ 时，有 $|f^{(5)}(\xi)| \le 4!$。因此

$$ |f(x)-p(x)| \le \frac{1}{5} \left| \Phi(x) \right|.$$

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-polynomial-error-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-polynomial-error-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-polynomial-error-python
:::
````
`````

::::

对于等距节点，@theorem-polynomial-interperror 可直接推出如下结论。

::::{prf:corollary}
:label: theorem-polyequi
设 $t_i=i h$，其中步长 $h$ 为常数，且 $i=0,1,\ldots,n$。假设 $f$ 在 $(t_0,t_n)$ 上有 $n+1$ 阶连续导数。若 $x\in[t_0,t_n]$，则存在 $\xi(x)\in(t_0,t_n)$，以及一个与 $x$ 无关的常数 $C$，使得
  
```{math}
:label: equisperror
|f(x) - p(x)| \le C \bigl|f^{(n+1)}(\xi)\bigr| h^{n+1}.
```

特别地，当 $h\to 0$ 时，$|f(x)-p(x)|=O(h^{n+1})$。
::::

::::{prf:proof}
:enumerated: false

若 $x\in[t_0,t_n]$，则对所有 $i$ 都有 $|x-t_i|<nh$，由 {eq}`interperror` 可得 {eq}`equisperror`。当 $h\to 0$ 时，$\xi\to x$；利用 $f^{(n+1)}$ 的连续性，即可得到上述渐近结论。
::::

```{index} order of accuracy
```

这一结果与我们在 {numref}`section-localapprox-fd-converge` 中的观察一致：节点间距为 $h$ 的分段线性插值具有 $O(h^2)$ 的精度；基于 $n+1$ 个间距为 $h$ 的节点计算一阶导数的有限差分方法，其误差为 $O(h^n)$。这里要记住，有限差分公式中还要除以 $h$。

如 {eq}`lagrangeinterp` 所示，拉格朗日公式并不适合数值计算，因为它不稳定（见 @problem-lagrange-instability）。下一节将推导一个代数上等价、数值稳定且计算速度更快的公式。

## 习题

``````{exercise}
:label: problem-polynomial-lagrange
✍ 写出给定函数和节点对应的 $n$ 次插值多项式的拉格朗日形式。用计算器计算该多项式在 $x=\pi/4$ 处的值，并求出该处的误差。

**(a)** $f(x) = \sin(x), \ n=1, \ t_0=0, t_1 = \pi/2$

**(b)** $f(x) = \sin(x), \ n=2, \ t_0=0, t_1 = \pi/6, t_2 = \pi/2$

**(c)** $f(x) = \cos(x), \ n=2, \ t_0=0, t_1 = \pi/3, t_2 = \pi/2$

**(d)** $f(x) = \tanh(x), \ n=2, \ t_0=0, t_1 = \pi/3, t_2 = \pi/2$
``````

``````{exercise}
:label: problem-polynomial-cardinal
⌨ 对每种情况，在区间 $[t_0,t_n]$ 上绘出给定节点对应的拉格朗日基多项式，并在图上叠加点或圆圈，标出基函数条件 {eq}`lagrangecond` 所表示的各点。

**(a)** $n=2,\quad t_0=-1, \, t_1=-0.2,\, t_2=0, \quad \ell_2(x)$

**(b)** $n=4,\quad t_0=0, \, t_1=1,\, t_2=1.5,\, t_3=2.5,\, t_4=3, \quad \ell_3(x)$

**(c)** $n=20, \quad t_i=i/n \text{ for } i=0,\ldots,n, \quad \ell_0(x)$

**(d)** $n=20, \quad t_i=i/n \text{ for } i=0,\ldots,n, \quad \ell_{10}(x)$ 

**(e)** $n=40, \quad t_i=i/n \text{ for } i=0,\ldots,n, \quad \ell_{20}(x)$ 
``````

``````{exercise}
:label: problem-polynomial-quadraticdiff
✍ 设 $p$ 是经过点 $(-2,12),$ $(1,3a)$ 和 $(2,0)$ 的二次插值多项式。利用 {eq}`lagrangeinterp` 计算 $p'(0)$。
``````

``````{exercise}
:label: problem-polynomial-flops
✍ 详细说明为什么利用 {eq}`lagrangeinterp` 计算 $p(x)$ 在一个给定 $x$ 值处的值，需要 $O(n^2)$ 次浮点运算。
``````

``````{exercise}
:label: problem-polynomial-partition
✍ 说明为什么对于任意节点分布以及所有 $x$，

$$
1 = \sum_{k=0}^n \ell_k(x).
$$

（提示：这道题不需要手算或作任何代数变形。这里插值的是什么？） 
``````

``````{exercise}
:label: problem-polynomial-phi
✍ 证明：

$$
\ell_k(x) = \frac{\Phi(x)}{(x-t_k)\Phi'(t_k)},
$$

其中，$\Phi$ 是 {eq}`lagrange-phi` 中定义的函数。 
``````

``````{exercise}
:label: problem-lagrange-instability
✍ 设节点为 $t_0=0$、$t_1=1$、$t_2=\beta$，其中 $\beta>1$。

**(a)** 写出拉格朗日基函数 $\ell_0$、$\ell_1$ 和 $\ell_2$。      

**(b)** 在 (a) 的结果中令 $x=1/2$，并设 $y_1 = y_2$。当 $\beta\to 1$（从大于 1 的一侧趋近）时，为什么我们应当预期会发生相消？
``````