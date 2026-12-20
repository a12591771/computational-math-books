---
numbering:
  enumerator: 10.6.%s
---
(section-bvp-galerkin)=

# 伽辽金方法

用有限差分法时，我们定义了一种配点方法，要求微分方程的近似在有限个节点处成立。本节将介绍另一种方法：它基于积分，而非微分。下面只讨论线性边值问题

$$
u'' = p(x)\,u' + q(x)\,u + r(x), \quad a \le x \le b, \quad u(a)=0,\;
u(b)=0.
$$

不过，我们假设这个线性问题已写成等价形式

```{math}
:label: strongbvp
    - \frac{d }{d x} \Bigl[ c(x)\, u'(x) \Bigr] + s(x) \, u(x) = f(x),
    \quad u(a)=0,\; u(b)=0.
```

这种变换原则上总是可行的（见 @problem-galerkin-neumann）。与有限差分法一样，求解非线性问题时，通常采用牛顿迭代生成一系列线性问题。

## 弱形式表述

将 {eq}`strongbvp` 乘以一个称为**检验函数**的任意函数 $\psi(x)$，然后对两边关于 $x$ 积分：

```{math}
:label: int-by-parts
\begin{split}
\int_a^b f(x)\psi(x) \,dx  &= \int_a^b \bigl[ -(c(x)u'(x))'\psi(x) +
s(x)u(x)\psi(x) \bigr] \,dx \\
&= \Bigl[-c(x)u'(x)\psi(x) \Bigr]_{\,a}^{\,b} + \int_a^b \bigl[ c(x)u'(x)\psi'(x) + s(x)u(x)\psi(x)\bigr] \, dx. 
\end{split}
```

上面最后一行用到了分部积分。

现在，我们对检验函数作一个重要且方便的假设。若要求 $\psi(a)=\psi(b)=0$，则 {eq}`int-by-parts` 中由边界处取值构成的第一项消失。这样便得到

```{math}
:label: weakbvp
  \int_a^b \bigl[ c(x)u'(x)\psi'(x) + s(x)u(x)\psi(x)\bigr]  \,dx = \int_a^b f(x)\psi(x) \,dx,
```

这称为微分方程 {eq}`strongbvp` 的**弱形式**。

```{index} ! weak solution
```

:::{prf:definition} 弱解
若函数 $u(x)$ 满足：对于所有符合条件的 $\psi$，{eq}`weakbvp` 均成立，则称 $u$ 是边值问题 {eq}`strongbvp` 的**弱解**。
:::

{eq}`strongbvp` 的每个解（现在也可以称为该问题的强形式解）都是弱解，但反过来并不总是成立。弱形式看起来或许有些奇怪，但在许多数学模型中，它可能比 {eq}`strongbvp` 更为根本。

## 伽辽金条件

我们的目标是求解一个有限维问题，以近似边值问题的弱形式。设 $\phi_1,\ldots,\phi_m$ 是线性无关函数，且满足 $\phi_i(a)=\phi_i(b)=0$。如果我们要求

$$
\psi(x) = \sum_{i=1}^m z_i \phi_i(x),
$$

于是，经过一些整理后，{eq}`weakbvp` 可写为

$$
\begin{split}
  \sum_{i=1}^m z_i \left[ \int_a^b  \bigl[ c(x)u'(x)\phi_i'(x)  + s(x)u(x)\phi_i(x) - f(x) \phi_i(x)\bigr] \, d x \right] = 0.
\end{split}
$$

满足这一条件的一种方法是：对每个可能的 $i$，都令方括号内的项为零，即

```{math}
:label: weakdiscrete
  \int_a^b \bigl[ c(x)u'(x)\phi_i'(x)  +  s(x)u(x)\phi_i(x)\bigr] \,dx = \int_a^b f(x)\phi_i(x) \,dx 
```

此外，$\phi_i$ 的线性无关性保证这就是*唯一*的可能，因此我们不必再考虑 $z_i$。

现在，我们已经用有限个约束近似了边值问题（BVP）的弱形式，下一步也要用有限个量来表示近似解。一个自然的选择是像近似试验函数 $\psi$ 那样近似 $u(x)$，并用 $\phi_j$ 作为表示解的一组基：

```{math}
:label: galsolution
  u(x) = \sum_{j=1}^m w_j \phi_j(x).
```

将 {eq}`galsolution` 代入 {eq}`weakdiscrete`，得到

$$
  \int_a^b \left\{ c(x) \Bigl[ \sum_{j=1}^m w_j \phi_j'(x) \Bigr] \phi_i'(x)  +
  s(x)\Bigl[ \sum_{j=1}^m w_j \phi_j(x) \Bigr]\phi_i(x) \right\} \,dx = \int_a^b f(x)\phi_i(x) \,dx
$$

对 $i=1,\ldots,m$，这很容易整理为

```{index} ! Galerkin conditions
```

```{math}
:label: galerkin
  \sum_{j=1}^m w_j \left[ \int_a^b c(x)\phi_i'(x)\phi_j'(x) \,dx  +
  \int_a^b s(x)\phi_i(x)\phi_j(x) \,dx \right]  = \int_a^b f(x)\phi_i(x) \,dx,
```

仍然对每个 $i=1,\ldots,m$ 成立。这些就是定义数值解的 {term}`Galerkin 条件`。它们完全由边值问题和 $\phi_i$ 的选取推导而来。

条件 {eq}`galerkin` 构成一个关于未知系数 $w_j$ 的线性方程组。定义 $m\times m$ 矩阵 $\mathbf{K}$ 和 $\mathbf{M}$，以及向量 $\mathbf{f}$：

```{math}
:label: galerkinsystem
\begin{split}
    K_{ij} &= \int_a^b c(x)\phi_i'(x)\phi_j'(x) \,dx, \quad i,j=1,\ldots,m,\\
    M_{ij} &= \int_a^b s(x)\phi_i(x)\phi_j(x) \,dx,
    \quad i,j=1,\ldots,m,   \\
    f_i &= \int_a^b f(x)\phi_i(x) \,dx \quad i=1,\ldots,m. 
\end{split}
```

于是，{eq}`galerkin` 简写为

```{math}
:label: galerkinsystemlinalg
  (\mathbf{K}+\mathbf{M})\mathbf{w} = \mathbf{f}.
```

```{index} ! stiffness matrix, ! mass matrix
```

矩阵 $\mathbf{K}$ 称为**刚度矩阵**，$\mathbf{M}$ 称为**质量矩阵**。根据定义，这两个矩阵都是对称的。最后一步是选定 $\phi_1,\ldots,\phi_m$，从而得到一个完整明确的算法。

::::{prf:example}
设给定 $-u''+4u=x$，且 $u(0)=u(\pi)=0$。我们可以选取基函数 $\phi_k=\sin(kx)$，其中 $k=1,2,3$。于是

```{math}
:numbered: false
\begin{split}
  M_{ij} & = 4 \int_0^\pi \sin(ix) \sin(jx)\, dx, \\
  K_{ij} & = ij \int_0^\pi \cos(ix) \cos(jx)\, dx, \\
  f_i &= \int_0^\pi x \sin(ix)\, dx.
\end{split}
```

经过一些计算，我们得到

```{math}
:numbered: false
\mathbf{M} = 2\pi
\begin{bmatrix}
  1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1
\end{bmatrix}, \qquad
  \mathbf{K} = \frac{\pi}{2}
\begin{bmatrix}
  1 & 0 & 0 \\ 0 & 4 & 0 \\ 0 & 0 & 9
\end{bmatrix}, \qquad
\mathbf{f} = \pi
\begin{bmatrix}
  1 \\ -1/2 \\ 1/3
\end{bmatrix}.
```

解出所得的对角线性方程组后，近似解为
  
```{math}
:numbered: false
\frac{2}{5}\sin(x) - \frac{1}{8} \sin(2x) + \frac{2}{39}\sin(3x).
```

::::

(section-galerkin-fem)=

## 有限元

```{index} interpolation; by piecewise linear polynomials
```

对 $\phi_i$，一种实用且通用的选择是 {numref}`section-localapprox-pwlin` 中构造的分段线性帽函数。照例，选取节点 $a=t_0 < t_1 < \cdots < t_n=b$。再定义

$$
  h_i = t_i - t_{i-1}, \qquad i=1,\ldots,n.
$$

然后令 $m=n-1$，并取 {eq}`galsolution` 中的 $\phi_i$ 为

```{math}
:label: plfembasis
  \phi_i(x) =  H_i(x) =
  \begin{cases}
      \dfrac{x-t_{i-1}}{h_i} & \text{if $x\in[t_{i-1},t_i]$},\\[2.5ex]
      \dfrac{t_{i+1}-x}{h_{i+1}} & \text{if
          $x\in[t_{i},t_{i+1}]$},\\[2.5ex]
      0 & \text{otherwise}.
  \end{cases}
```

回顾一下，这些函数具有基数性质，即 $H_i(t_i)=1$，且当 $i\neq j$ 时 $H_i(t_j)=0$。因此

```{math}
:label: fempl
  u(x) = \sum_{j=1}^m w_j \phi_j(x) = \sum_{j=1}^{n-1} u_j H_j(x),
```

这里，照例，$u_j$ 表示数值解在 $t_j$ 处的值。注意，我们省略了 $H_0$ 和 $H_n$。它们在区间端点处的值为 1，但由于 $u$ 满足边界条件，这两个函数不会产生影响。

在伽辽金方法中，帽函数基的重要之处在于，每个帽函数只在两个相邻区间上非零。因此，我们不再像 {eq}`galerkinsystem` 那样在整个区间上积分，而是转为在每个子区间 $I_k=[t_{k-1},t_k]$ 上积分。具体来说，我们计算

```{math}
:label: femsystem
    \begin{split}
      K_{ij} &= \sum_{k=1}^{n} \left[ \int_{I_k} c(x) H_i'(x) H_j'(x) \,dx\right],
               \qquad i,j=1,\ldots,n-1, \\
        M_{ij} &= \sum_{k=1}^{n} \left[ \int_{I_k} s(x)H_i(x)H_j(x) \,dx\right],
         \qquad i,j=1,\ldots,n-1,  \\
      f_i &= \sum_{k=1}^{n} \left[ \int_{I_k}  f(x) H_i(x) \,dx\right]
            \qquad i=1,\ldots,n-1. 
    \end{split}
```

先看第一个子区间 $I_1$。在 $I_1$ 上，唯一非零的帽函数是 $H_1(x)$。因此，我们只需考虑 $i=j=1$ 时在 $I_1$ 上的积分：

$$
  \int_{I_1} c(x) H_1'(x) H_1'(x) \,dx, \qquad  \int_{I_1} s(x) H_1(x) H_1(x) \,dx, \qquad \int_{I_1} f(x) H_1(x) \,dx,
$$

它们分别对 $K_{11}$、$M_{11}$ 和 $f_1$ 的求和作出贡献。

在写出更多公式之前，我们再作一项非常有用的简化。除非问题中给出的系数函数 $c(x)$、$s(x)$ 和 $f(x)$ 特别简单，否则计算所有所需积分的自然选择是数值积分，例如采用梯形公式。不过，事实证明，我们并不需要真正进行这样的积分。由于我们用分段线性插值函数近似边值问题（BVP）的解，该数值方法整体上具有二阶精度。可以证明，若在每个 $I_k$ 上用系数函数端点值的平均值替代该函数，误差仍然是二阶的：

$$
  c(x) \approx \overline{c}_k = \frac{c(t_{k-1})+c(t_k)}{2} \quad \text{for $x\in I_k$}.
$$

因此，{eq}`femsystem` 中的积分只需根据节点位置就能计算。例如，

$$
  \int_{I_1} c(x) H_1'(x) H_1'(x) \,dx \approx \overline{c}_1 \int_{t_0}^{t_1} h_1^{-2} \, dx = \frac{\overline{c}_1}{h_1}.
$$

现在考虑区间 $I_2=[t_1,t_2]$。在这个区间上，$H_1$ 和 $H_2$ 都不为零，因此矩阵元素 $K_{11}$、$K_{12}=K_{21}$、$K_{22}$、$M_{11}$、$M_{12}=M_{21}$、$M_{22}$ 以及 $f_1$ 和 $f_2$ 都会得到贡献。在 $I_2$ 上，$H_2'= h_2^{-1}$，而 $H_{1}'= -h_2^{-1}$。因此，{eq}`femsystem` 中 $K_{11}$ 和 $K_{22}$ 的贡献为 $\overline{c}_2/h_2$，而 $K_{12}=K_{21}$ 的贡献为 $-\overline{c}_2/h_2$。我们用下面的关系概括这些贡献：

$$
  \frac{\overline{c}_k}{h_k}
  \begin{bmatrix}
    1 & -1 \\ -1 & 1
  \end{bmatrix}
  \rightsquigarrow
  \begin{bmatrix}
    K_{11} & K_{12} \\ K_{21} & K_{22}
  \end{bmatrix},
$$

这里的波浪箭头表示：将左侧 $2\times 2$ 矩阵中的值加到右侧 $\mathbf{K}$ 的相应子矩阵中。用类似的方法可以得到 $\mathbf{M}$ 和 $\mathbf{f}$ 在 {eq}`femsystem` 中的贡献；见下文。

一般地，在 $I_k$（$1<k<n$）上，有 $H_k'= h_k^{-1}$，且 $H_{k-1}'=-h_k^{-1}$。因此，$I_k$ 对刚度矩阵的贡献为

```{math}
:label: PLstiff
  \frac{\overline{c}_k}{h_k}
  \begin{bmatrix}
    1 & -1 \\ -1 & 1
  \end{bmatrix}
  \rightsquigarrow
  \begin{bmatrix}
    K_{k-1,k-1} & K_{k-1,k} \\ K_{k,k-1} & K_{k,k}
  \end{bmatrix}, \qquad k=2,\ldots,n-1.
```

用类似的计算可以得到其他结构中的相应贡献：

```{math}
:label: PLmass
  \frac{\overline{s}_k h_k}{6}
  \begin{bmatrix}
    2 & 1 \\ 1 & 2
  \end{bmatrix}
  \rightsquigarrow
  \begin{bmatrix}
    M_{k-1,k-1} & M_{k-1,k} \\ M_{k,k-1} & M_{k,k}
  \end{bmatrix}, \qquad k=2,\ldots,n-1,
```

以及

```{math}
:label: PLrhs
  \frac{\overline{f}_k h_k}{2}
  \begin{bmatrix}
    1 \\ 1
  \end{bmatrix}
  \rightsquigarrow
  \begin{bmatrix}
    f_{k-1} \\ f_{k}
  \end{bmatrix}, \qquad k=2,\ldots,n-1.
```

来自 $I_n$ 的贡献只影响 $K_{n-1,n-1}$、$M_{n-1,n-1}$ 和 $f_{n-1}$，所得公式与 $I_1$ 的情形类似。

```{index} ! finite element method
```

除 $I_1$ 和 $I_n$ 外，每个 $I_k$ 都对每个矩阵中的四个元素以及向量 $\mathbf{f}$ 中的两个元素作出贡献；$I_1$ 和 $I_n$ 则各自只对每个矩阵和向量 $\mathbf{f}$ 中的一个元素作出贡献。矩阵中这些局部化的空间贡献是**有限元方法**（FEM）的特征。将所有贡献汇总起来，组成 {eq}`galerkinsystemlinalg` 中的完整代数系统，这一过程通常称为*组装*。

## 实现与收敛性

{numref}`函数 {number} <function-fem>` 使用等距网格，实现了 {eq}`weakbvp` 中所述线性问题的分段线性有限元方法。代码基本按照上文的说明编写。

``````{prf:algorithm} fem
:label: function-fem

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-fem-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-fem-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-fem-python
:::
````
`````
``````

::::{prf:example} BVP 的有限元解
:label: demo-galerkin-fem
我们求解方程

```{math}
:numbered: false
  -(x^2u')' + 4 u = \sin(\pi x), \qquad u(0)=u(1)=0,
```

其中

```{math}
:numbered: false
c(x) = x^2, \qquad s(x) = 4, \qquad f(x)=\sin(\pi x).
```

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-galerkin-fem-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-galerkin-fem-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-galerkin-fem-python
:::
````
`````

::::

```{index} order of accuracy; of the finite element method
```

均匀网格步长为 $h$ 时，分段线性插值的精度为 $O(h^2)$。因此，这里实现的基于线性插值的有限元方法，其精度与二阶有限差分方法相近。

## 练习

``````{exercise}
⌨ 对每个线性边值问题，使用 {numref}`函数 {number} <function-fem>` 求解，并在 $n=40$ 时绘制解的图像。然后对每个 $n=10,20,40,\ldots,640$，计算误差的范数。绘制误差关于 $n$ 的双对数收敛图，并通过图形与二阶收敛进行比较。  

**(a)** $-u''+u=-8 + 16 x^2 - x^4, \quad u(0) =u(2) =0$ 

精确解：$x^2(4-x^2)$

**(b)** $[(2+x)u']' +11x u = -e^x \left(12 x^3+7 x^2+1\right), \quad u(-1) =u(1) =0$

精确解：$e^x \left(1-x^2\right)$

**(c)** $u''+x(u'+u) = -x[4 \sin(x)+5 x \cos(x)], \quad u(0) =u(2\pi) =0$ 

精确解：$-x^2\sin(x)$
``````

``````{exercise}
:label: problem-galerkin-bvpnonhom
✍  假设要像方程 {eq}`strongbvp` 中那样求解微分方程 $-[c(x)u']'+d(x)u = f(x)$，但边界条件改为 $u(a)=\alpha$、$u(b)=\beta$。求常数 $p$ 和 $q$，使得令 $v(x)=u(x)+px+q$ 后，$v$ 满足同一个边值问题，只是边界条件变为 $v(a)=v(b)=0$，而 $f$ 被另一个函数替代。
``````

``````{exercise}
:label: problem-galerkin-galintfactor
✍  假设 $p(x)u''(x)+q(x)u'(x)+r(x)=0$，并且对 $[a,b]$ 中所有 $x$ 都有 $p(x)\neq 0$。设 $z(x)$ 是任意满足 $z'=q/p$ 的函数。证明该微分方程等价于 {eq}`strongbvp` 形式的方程，并求出该方程中的函数 $c(x)$、$d(x)$ 和 $f(x)$。（提示：先将方程两边乘以 $\exp(z)$。）
``````

``````{exercise}
:label: problem-galerkin-mass
✍ 从质量矩阵的定义 {eq}`femsystem` 出发，推导 {eq}`PLmass`。在区间 $I_k$ 内，用常数 $\overline{s}_k$ 替换 $s(x)$。  
``````

``````{exercise}
:label: problem-galerkin-neumann
假设将狄利克雷边界条件 $u(a)=u(b)=0$ 替换为齐次诺伊曼条件 $u'(a)=u'(b)=0$。

**(a)** ✍ 说明为什么推导弱形式 {eq}`weakbvp` 时，不必对检验函数 $\psi$ 施加任何边界条件。

**(b)** ⌨ (a) 问的结果表明，可以用下式替换 {eq}`fempl`：

$$
u(x) = \sum_{j=0}^{n} u_j H_j(x)
$$ 

并令 {eq}`femsystem` 对所有 $i,j=0,\ldots,n$ 成立。修改 {numref}`函数 {number} <function-fem>`，据此求解诺伊曼问题。（注意，现在 $I_1$ 和 $I_n$ 都会像其他积分子区间一样，分别产生多个贡献。）

**(c)** ⌨ 用下面的问题检验你的函数

$$
u''+u = -2 \sin(x), \quad u'(0)=u'(1)=0,
$$

其精确解为 $(x-1)\cos(x) - \sin(x)$。证明该方法具有二阶收敛性。
``````