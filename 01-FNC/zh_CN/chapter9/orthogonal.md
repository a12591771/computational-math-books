---
numbering:
  enumerator: 9.4.%s
---
(section-globalapprox-orthogonal)=

# 正交多项式

多项式用于函数的全局逼近，并不只有插值这一种方式。在 {numref}`section-leastsq-fitting` 中，我们看到可以通过求解线性最小二乘矩阵问题，找到数据的最小二乘多项式拟合。这个思路也可以推广到函数拟合。

::::{prf:example} 连续最小二乘拟合
:label: demo-orthogonal-approx

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-orthogonal-approx-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-orthogonal-approx-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-orthogonal-approx-python
:::
````
`````

::::

我们可以通过推广几个熟悉的有限维定义，把数据的最小二乘拟合推广到函数。求和的连续对应物是积分，由此得到下面的定义。

```{index} ! inner product; of functions, ! inner product space, ! orthogonal functions
```

::::{prf:definition} 函数的内积
:label: definition-funinnerproduct
设 $S$ 为区间 $[-1,1]$ 上所有连续实值函数组成的集合。$S$ 中任意函数 $f$ 和 $g$ 的**内积**是实数

```{math}
:label: leginner
\langle f,g \rangle  = \int_{-1}^1 f(x)g(x)\,dx.
```

在这个内积下，$S$ 是一个**内积空间**。函数 $f\in S$ 的 2-范数为

```{math}
:label: fun2norm
\|f\|_2 = \sqrt{\rule[1mm]{0pt}{0.75em}\langle f,f \rangle}.
```

若 $S$ 中的函数 $f$ 和 $g$ 满足下式，则称它们**正交**：

$$
\langle f,g \rangle = 0.
$$
::::

## 拟矩阵

如果要把向量的概念推广到连续函数，那么矩阵应当如何推广？矩阵最重要的解释之一，是它与线性组合的联系。例如，{eq}`vandersystemrect` 中的类范德蒙系统 $\mathbf{V} \mathbf{c} \approx \mathbf{y}$ 表示

$$
\mathbf{y} \approx \mathbf{V} \mathbf{c} = c_0 \mathbf{v}_0 + c_1 \mathbf{v}_1 + \cdots + c_n \mathbf{v}_n,
$$

其中，$\mathbf{v}_j$ 的第 $i$ 行是 $t_i^j$。这是对 $j=0,\ldots,n$ 得到的离散近似。

```{math}
\mathbf{y} \approx c_0 + c_1 x + \cdots + c_n x^n,
```

我们希望把它简写成“矩阵”–向量形式。

```{index} ! quasimatrix, ! Gram matrix
```

::::{prf:definition} 准矩阵
:label: definition-quasimatrix
给定内积空间 $S$ 中的函数 $f_1,\ldots,f_n$，定义**准矩阵**

```{math}
:label: quasimat
\mathbf{F} =
\begin{bmatrix}
    \underline{f_1(x)} & \underline{f_2(x)} & \cdots &  \underline{f_n(x)}
\end{bmatrix}.
```

对向量 $\mathbf{z} \in \real^n$，定义准矩阵–向量乘积

```{math}
:label: quasimatvec
\mathbf{F}\mathbf{z} = z_1f_1(x) + z_2f_2(x) + \cdots + z_n f_n(x).
```

对另一个函数 $g\in S$，定义伴随乘积

```{math}
:label: quasimatfun
  \mathbf{F}^T g =
  \begin{bmatrix}
    \langle f_1,g \rangle \\ \vdots  \\  \langle f_n,g \rangle
  \end{bmatrix}.
```

::::

::::{prf:definition} Gram 矩阵
:label: definition-grammatrix

给定内积空间 $S$ 中的函数 $f_1,\ldots,f_n$，它们的 **Gram 矩阵**是 $n\times n$ 矩阵

```{math}
:label: Gram
\mathbf{F}^T \mathbf{F} = \bigl[ \langle f_i,f_j \rangle \bigr]_{\,i,j=1,\ldots,n},
```

其中 $\mathbf{F}$ 是由这些函数构成的准矩阵，$\langle f_i,f_j \rangle$ 是 $f_i$ 与 $f_j$ 的内积。
::::

我们把涉及准矩阵的其他表达式都视为未定义。可以把 $\mathbf{F}$ 想象成一个 $\infty\times n$ 矩阵；这与以下定义是一致的：$\mathbf{F}\mathbf{z}$ 是一个函数（$\infty\times 1$），$\mathbf{F}^T g$ 是一个向量（$n\times 1$），而 $\mathbf{F}^T\mathbf{F}$ 是一个矩阵（$n \times n$）。在乘积中合并无限维时，我们用积分代替求和。

::::{prf:example}
令 $\mathbf{F} = \bigl[ \,\underline{\cos(\pi x)} \quad \underline{\sin(\pi x)}\, \bigr]$。则

$$
\begin{split}
\mathbf{F} \begin{bmatrix} -2 \\ 1 \end{bmatrix} &= -2\cos(\pi x) + \sin(\pi x), \\
\mathbf{F}^T x & = \begin{bmatrix} \int_{-1}^1 x\cos(\pi x)\, dx \\  \int_{-1}^1 x\sin(\pi x)\, dx\end{bmatrix} = \begin{bmatrix} 0 \\ 2/\pi \end{bmatrix}, \\
\mathbf{F}^T\mathbf{F} &= \begin{bmatrix} \int_{-1}^1 \cos^2(\pi x)\, dx & \int_{-1}^1 \cos(\pi x)\sin(\pi x)\, dx \\
\int_{-1}^1 \cos(\pi x)\sin(\pi x)\, dx & \int_{-1}^1 \sin^2(\pi x)\, dx \end{bmatrix} = \mathbf{I}.
\end{split}
$$
::::

## 正规方程

给定矩阵 $\mathbf{V}$ 和数据向量 $\mathbf{y}$，离散线性最小二乘问题是在所有可能的 $\mathbf{c}$ 中，求使 $\| \mathbf{y} - \mathbf{V} \mathbf{c} \|_2$ 最小的解。该问题可通过正规方程 {eq}`normaleqns` 求解：

```{math}
:label: normalLS
\mathbf{c} = \left(\mathbf{V}^T\mathbf{V}\right)^{-1} \mathbf{V}^T \mathbf{y}.
```

现在，我们可以用准矩阵重新表述 {eq}`normalLS`。

::::{prf:theorem}
:label: theorem-orthogonal-normal
给定内积空间 $S$ 中的函数 $f_1,\ldots,f_n$ 和 $y$，最小二乘问题

```{math}
\operatorname{argmin}_{\mathbf{c}\in \real^n} \| c_1f_1(x) + \cdots + c_n f_n(x) - y(x) \|_2
```

的解为

```{math}
:label: contLSsol
\mathbf{c} = \left(\mathbf{F}^T\mathbf{F}\right)^{-1} \mathbf{F}^T y,
```

其中 $\mathbf{F}$ 是准矩阵 {eq}`quasimat`。
::::

无需证明 @theorem-orthogonal-normal，因为证明过程与离散正规方程的证明完全相同。前面的工作都花在建立定义上，目的是形成完美的类比。回过头看，在最初的离散情形中，我们只需要线性组合和内积。

::::{prf:example}
:label: example-lsfitexpfun
我们重新考察 @demo-orthogonal-approx 中提出的 $e^x$ 逼近问题。取范德蒙德拟矩阵 $\mathbf{V}= \begin{bmatrix} \underline{1} & \underline{x} \end{bmatrix}$，得到
  
$$
  \mathbf{V}^Te^x =
  \begin{bmatrix}
    \langle 1,e^x \rangle \\[1mm] \langle x,e^x \rangle
  \end{bmatrix} =
  \begin{bmatrix}
    \int_{-1}^1 e^x\, dx \\[1mm] \int_{-1}^1 x e^x\, dx
  \end{bmatrix} =
  \begin{bmatrix}
    e-e^{-1} \\ 2 e^{-1}
  \end{bmatrix}
$$

以及

$$
  \mathbf{V}^T \mathbf{V} =
  \begin{bmatrix}
    \langle 1,1 \rangle & \langle 1,x \rangle \\[1mm] \langle x,1 \rangle & \langle x,x \rangle
  \end{bmatrix} =
  \begin{bmatrix}
    2 & 0 \\ 0 & 2/3
  \end{bmatrix}.
$$

因此，正规方程 {eq}`contLSsol` 的解为

$$
  \mathbf{c} = \begin{bmatrix}
    2 & 0 \\ 0 & 2/3
  \end{bmatrix}^{-1}
  \begin{bmatrix}
    e-e^{-1} \\ 2 e^{-1}
  \end{bmatrix}
  =
  \begin{bmatrix}
    \sinh(1) \\ 3e^{-1}
  \end{bmatrix} \approx
  \begin{bmatrix}
    1.175201\\ 1.103638
  \end{bmatrix},
$$

这与 @demo-orthogonal-approx 中得到的数值十分吻合。

如果在 $\mathbf{V}$ 中再增加一列 $x^2$，那么还需要计算 $\int_{-1}^1 x^2 e^x \, dx = e - 5e^{-1}$ 和 $\int_{-1}^1 x^4\, dx = 2/5$，从而得到

$$
  \mathbf{c} = \begin{bmatrix}
    2 & 0 & 2/3\\ 0 & 2/3 & 0 \\ 2/3 & 0 & 2/5
  \end{bmatrix}^{-1}
  \begin{bmatrix}
    e-e^{-1} \\ 2 e^{-1} \\ e - 5e^{-1}
  \end{bmatrix}
  \approx
  \begin{bmatrix}
    0.9962940 \\ 1.103638 \\ 0.5367215
  \end{bmatrix}.
$$
::::

## 勒让德多项式

```{index} ! orthogonal polynomials
```

如果 $\mathbf{V}^T\mathbf{V}$ 是对角矩阵，方程 {eq}`contLSsol` 就会简单得多。根据我们的定义，这意味着 $\mathbf{V}$ 的各列在函数内积意义下两两正交。单项式函数 $x^j$ 并不满足这一条件。不过，存在满足这一条件的**正交多项式**。

下面令 $\mathcal{P}_n \subset S$ 表示次数不超过 $n$ 的多项式集合。

```{index} ! Legendre polynomials
```

::::{prf:definition} 勒让德多项式
:label: definition-legendrepoly
**勒让德多项式**定义为

```{math}
:label: legendre
 \begin{split}
     P_0(x) &= 1, \\
     P_1(x) &= x, \\
     P_{k}(x) &= \frac{2k-1}{k}xP_{k-1}(x) - \frac{k-1}{k}P_{k-2}(x), \qquad k = 2,3,\ldots.
 \end{split}
```

::::

以下几个重要性质都很容易证明。

::::{prf:theorem} 勒让德多项式的性质
:label: theorem-orthogonal-legendre

1. $P_k$ 的次数为 $k$。
2. $P_0,\ldots,P_n$ 构成 $\mathcal{P}_n$ 的一组基。
3. 勒让德多项式两两正交。更具体地说，其 Gram 矩阵为

```{math}
:label: legendreortho
 \langle P_i,P_j \rangle =
 \begin{cases}
   0, & i \neq j, \\
   \alpha_i^2 = \bigl(i+\tfrac{1}{2}\bigr)^{-1}, & i=j.
 \end{cases}
```

::::

现在定义准矩阵

```{math}
:label: legquasi
  \mathbf{L}_n(x) =
  \begin{bmatrix}
    \alpha_0^{-1} \underline{P_0} & \alpha_1^{-1} \underline{P_1} & \cdots
    & \alpha_{n}^{-1} \underline{P_{n}}
  \end{bmatrix}.
```

于是，$\mathbf{L}_n^T\mathbf{L}_n=\mathbf{I}$。因此，正规方程 {eq}`contLSsol` 相应地简化。展开各项定义，可得最小二乘解

```{math}
:label: funlssoln
  \mathbf{L}_n \bigl( \mathbf{L}_n^T f \bigr) = \sum_{k=0}^n c_k P_k(x), \quad \text{where }
  c_k = \frac{1}{\alpha_k^2} \langle P_k,f \rangle.
```

## 切比雪夫多项式

式 {eq}`leginner` 并不是在函数空间上定义内积的唯一有用方式。我们可以将它推广为

```{math}
:label: weightedinner
  \langle f,g \rangle = \int_{-1}^1 f(x)g(x)w(x)\,dx
```

其中，正函数 $w(x)$ 称为该内积的**权函数**。一个重要的特例是

```{math}
:label: chebinner
  \langle f,g \rangle  = \int_{-1}^1 \frac{f(x)g(x)}{\sqrt{1-x^2}}\,dx.
```

```{index} ! Chebyshev polynomials
```

::::{prf:definition} 切比雪夫多项式
:label: definition-chebyshevpoly
**切比雪夫多项式**定义为

```{math}
:label: chebyshev
 \begin{split}
     T_0(x) &= 1, \\
     T_1(x) &= x, \\
     T_{k}(x) &= 2xT_{k-1}(x) - T_{k-2}(x) ,\qquad k = 2,3,\ldots.
 \end{split}
```

::::

切比雪夫多项式还有一种令人惊讶的另一种形式：

```{math}
:label: chebaltform
T_k(x) = \cos\left( k \theta \right), \quad \theta = \arccos(x).
```

@theorem-orthogonal-legendre 中的结果同样适用于切比雪夫多项式，只需将正交性理解为式 {eq}`chebinner` 意义下的正交性。它们的 Gram 矩阵为

$$
\langle T_i,T_j \rangle
  = \begin{cases} 0, &  i\neq j, \\
      \gamma_0^2 = \pi, & i=j=0, \\
      \gamma_i^2=\pi/2, & i=j>0.
    \end{cases}
$$

勒让德多项式和切比雪夫多项式给出的最小二乘解并不相同：两者都在求给定 $f(x)$ 的最近似，但衡量距离所用的范数不同。

## 正交多项式的根

仅凭正交条件就能推出一些有趣的性质。下面的结果将在 {numref}`section-globalapprox-integration` 中用到。对于采用不同权函数的正交多项式族，例如切比雪夫多项式，也有同样的结论。

::::{prf:theorem}
:label: theorem-orthogonal-roots
勒让德多项式 $P_n(x)$ 的 $n$ 个根都是单根和实根，且都位于开区间 $(-1,1)$ 内。
::::

::::{prf:proof}
:enumerated: false

设 $x_1,\ldots,x_m$ 是 $P_n(x)$ 在 $-1$ 与 $1$ 之间所有使其变号的不同根（换言之，即所有奇重根）。定义
  
$$
  r(x) = \prod_{i=1}^m (x-x_i).
$$

根据定义，$r(x)P_n(x)$ 在 $(-1,1)$ 上不变号。因此

```{math}
:label: legrootint
  \int_{-1}^1 r(x)P_n(x) \, dx \neq 0.
```

由于 $r$ 是 $m$ 次多项式，因此可以将它表示为 $P_0,\ldots,P_m$ 的线性组合。若 $m<n$，根据勒让德多项式的正交性，积分 {eq}`legrootint` 就等于零。因此 $m\ge n$。由于 $P_n(x)$ 至多有 $n$ 个实根，所以 $m=n$。因此，所有根都必须是单根，证毕。
::::

对于其他权函数对应的正交多项式族，@theorem-orthogonal-roots 的结论同样成立。切比雪夫情形比较特别：由 {eq}`chebaltform` 可知，$T_n$ 的根有显式表达式：

```{math}
:label: chebfirstpoints
  t_k = \cos\left(\frac{2k-1}{2n}\pi\right), \qquad k=1,\ldots,n.
```

```{index} ! Chebyshev points; first kind
```

这些点称为**第一类切比雪夫点**。第一类点与第二类点的主要区别在于，第二类点包含端点 $\pm 1$。两类点都适用于多项式插值，并且都能给出谱收敛。

## 最小二乘与插值

插值和求解线性最小二乘问题，都会将函数投影到多项式空间 $\mathcal{P}_n$ 中。在最小二乘问题中，内积与正交性的密切联系，让 $2$-范数（也可以带权）成为一种自然的分析框架。常数权函数是最简单的选择，因此最小二乘问题中常用勒让德多项式。

插值与内积或 $2$-范数之间没有简单的联系。分析插值函数时，采用另一类方法往往更有成效；这类方法通常涉及复平面，而无穷范数是其中自然的选择。出于本书范围之外的原因，在这种情形下，切比雪夫多项式通常最便于使用。

## 练习

``````{exercise}
:label: problem-orthogonal-quasimatrix
✍ 设 $\mathbf{F}$ 为拟矩阵 $\bigl[\, \underline{1} \quad\! \underline{\cos(\pi x)}\quad\! \underline{\sin(\pi x)}\,\bigr]$，其中 $x\in[-1,1]$。 

**(a)** 求 $\mathbf{F}^T e^x$。

**(b)** 求 $\mathbf{F}^T \mathbf{F}$。
``````

``````{exercise}
:label: problem-orthogonal-leastsq
✍ **(a)** 求函数 $\sin(x)$ 在区间 $[-1,1]$ 上的最佳线性最小二乘逼近。 

**(b)** 利用 @theorem-orthogonal-normal 解释为什么最佳拟合二次多项式就是你在 (a) 中求出的线性函数。（注意：无需完成全部计算。）
``````

``````{exercise}
:label: problem-orthogonal-legendre
**(a)** ✍ ⌨ 利用 {eq}`legendre` 写出 $P_2(x)$ 和 $P_3(x)$。在同一张图上绘出 $P_0,P_1,P_2,P_3$，其中 $-1\le x \le 1$。（你可能会想将所得图像与 @problem-qr-legendre 中的图像比较。）

**(b)** ✍ ⌨ 利用 {eq}`chebyshev` 写出 $T_2(x)$ 和 $T_3(x)$。在同一张图上绘出 $T_0,T_1,T_2,T_3$，其中 $-1\le x \le 1$。
``````

``````{exercise}
:label: problem-orthogonal-parity
✍ 利用 {eq}`legendre` 证明：当 $n$ 为奇数时，$P_n(x)$ 是奇函数；当 $n$ 为偶数时，$P_n(x)$ 是偶函数。
``````

``````{exercise}
:label: problem-orthogonal-legpoly
⌨ 利用 {eq}`legendre` 编写函数 `legpoly(x,n)`，使其返回一个矩阵：矩阵的各列分别是勒让德多项式 $P_0,P_1,\ldots,P_n$ 在向量 `x` 的所有点处的取值。然后用该函数在同一张图上绘出 $P_0,P_1,P_2,P_3$。 
``````

``````{exercise}
:label: problem-orthogonal-cond
⌨（续 @problem-orthogonal-legpoly。）在区间 $[-1,1]$ 上选取 1600 个等距点。对于 $n=1,2,\ldots,16$，利用这些点和函数 `legpoly` 构造一个 $1600\times (n+1)$ 矩阵，以离散化拟矩阵

$$
\mathbf{A}_n = 
\begin{bmatrix}
\underline{P_0} &  \underline{P_1} & \cdots 
&  \underline{P_{n}}
\end{bmatrix}.
$$

列出矩阵条件数 $\kappa(\mathbf{A}_n)$ 关于 $n$ 的表格。（这些条件数不会远大于 1，这说明勒让德多项式是很好的基。） 
``````

``````{exercise}
:label: problem-orthogonal-chebpoly
⌨ 利用 {eq}`chebaltform`，编写函数 `chebpoly`，使其返回一个矩阵：矩阵的各列分别是在向量 $x$ 的所有点处取值的切比雪夫多项式 $T_0,T_1,\ldots,T_n$。然后用该函数在同一张图上绘制 $T_0,T_1,T_2,T_3$。
``````

``````{exercise}
:label: problem-orthogonal-chebpoints
**(a)** ✍ 利用 {eq}`chebaltform` 证明，一类第一类点 {eq}`chebfirstpoints` 是 $T_n$ 的根。

**(b)** ✍ 利用 {eq}`chebaltform` 证明，第二类点 {eq}`chebextreme` 是 $T_n$ 的局部极值点。
``````

``````{exercise}
:label: problem-orthogonal-recursion
 ✍ 证明定义 {eq}`chebaltform` 满足 {eq}`chebyshev` 中的递推关系。
``````

``````{exercise}
:label: problem-orthogonal-chebweight
✍ 利用 {eq}`chebaltform` 证明，在切比雪夫加权内积下，$\langle T_0,T_0 \rangle=\pi$，且当 $k>0$ 时，$\langle T_k,T_k \rangle=\pi/2$。（提示：换元为 $\theta$。）
``````