---
numbering:
  enumerator: 7.2.%s
---
(section-matrixanaly-evd)=

# 特征值分解

到目前为止，我们经常讨论线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的求解问题。与这一问题同样重要的，是线性代数中的特征值问题。

```{index} ! eigenvalue, ! eigenvector
```

::::{prf:definition} 特征值与特征向量
:label: definition-eigenvalue
给定方阵 $\mathbf{A}$，若

```{math}
:label: eigdef
\mathbf{A}\mathbf{x} = \lambda \mathbf{x}
```

对某个标量 $\lambda$ 和某个非零向量 $\mathbf{x}$ 成立，则称 $\lambda$ 为一个{term}`特征值 <eigenvalue>`，称 $\mathbf{x}$ 为与之对应的{term}`特征向量 <eigenvector>`。
::::

## 复矩阵

实矩阵可能具有复特征值。因此，在下文中，我们假设矩阵、向量和标量都可以是复数。回忆一下，复数可以表示为 $a+i b$，其中 $a$ 和 $b$ 是实数，且 $i^2=-1$。复数 $x=a+i b$ 的**共轭复数**记为 $\bar{x}$，定义为 $\bar{x}=a-i b$。复数 $z$ 的**模**或*绝对值*为

$$
|z| = \sqrt{z\cdot \bar{z}}.
$$

```{index} ! unitary matrix, orthogonal matrix
```

::::{prf:definition} 复矩阵的相关术语
:label: definition-complexmatrix
矩阵 $\mathbf{A}$ 的{term}`伴随矩阵 <adjoint>`（也称*厄米共轭*）记为 $\mathbf{A}^*$，定义为 $\mathbf{A}^*=(\overline{\mathbf{A}})^T=\overline{\mathbf{A}^T}$。如果 $\mathbf{A}^*=\mathbf{A}$，则称矩阵 $\mathbf{A}$ 为**自伴矩阵**或{term}`厄米矩阵 <hermitian>`。

复向量 $\mathbf{u}$ 的 **2-范数**为 $\sqrt{\mathbf{u}^*\mathbf{u}}$。其他向量范数和所有矩阵范数的定义见 {numref}`section-linsys-norms`。

维数相同的复向量 $\mathbf{u}$ 和 $\mathbf{v}$ 若满足 $\mathbf{u}^*\mathbf{v}=0$，则称为{term}`正交向量 <orthogonal vectors>`；若它们还都具有单位 2-范数，则称为{term}`标准正交向量 <orthonormal vectors>`。{term}`酉矩阵 <unitary matrix>`是列向量标准正交的方阵；等价地，它满足 $\mathbf{A}^* = \mathbf{A}^{-1}$。
::::

将前面的结果应用于复矩阵时，大体上用“伴随”代替“转置”，用“厄米”代替“对称”，用“酉矩阵”代替“正交矩阵”。

## 特征值分解

```{index} ! characteristic polynomial
```

将特征值的定义 {eq}`eigdef` 简单改写一下，就得到 $(\mathbf{A} - \lambda\mathbf{I}) \mathbf{x} = \boldsymbol{0}$。因此，$(\mathbf{A} - \lambda\mathbf{I})$ 是奇异矩阵，其行列式必为零。手算特征值时，最常用的就是这一性质。

::::{prf:example}
已知

```{math}
\mathbf{A} = \begin{bmatrix} 1 & 1 \\ 4 & 1 \end{bmatrix},
```

计算得

```{math}
\begin{vmatrix}
1-\lambda & 1\\ 
4 & 1-\lambda
\end{vmatrix}
= (1-\lambda)^2 - 4 = \lambda^2-2\lambda-3.
```

这个二次方程的根就是特征值：$\lambda_1=3$，$\lambda_2=-1$。
::::

行列式 $\det(\mathbf{A} - \lambda \mathbf{I})$ 称为**特征多项式**。它的根就是特征值，因此，一个 $n\times n$ 矩阵有 $n$ 个特征值（按代数重数计）。

设 $\mathbf{A}\mathbf{v}_k=\lambda_k\mathbf{v}_k$，其中 $k=1,\ldots,n$。我们可以将这些等式概括为

```{math}
\begin{split}
   \begin{bmatrix}
    \mathbf{A}\mathbf{v}_1 & \mathbf{A}\mathbf{v}_2 & \cdots & \mathbf{A}\mathbf{v}_n
  \end{bmatrix}
  &=
    \begin{bmatrix}
      \lambda_1 \mathbf{v}_1 & \lambda_2\mathbf{v}_2 & \cdots & \lambda_n \mathbf{v}_n
    \end{bmatrix}, \\[1mm]
  \mathbf{A} \begin{bmatrix}
    \mathbf{v}_1 & \mathbf{v}_2 & \cdots & \mathbf{v}_n
  \end{bmatrix}
  &=
\begin{bmatrix}
    \mathbf{v}_1 & \mathbf{v}_2 & \cdots & \mathbf{v}_n
  \end{bmatrix}
  \begin{bmatrix}
    \lambda_1 & &  &  \\
    & \lambda_2 & & \\
    & & \ddots & \\
    & & & \lambda_n
  \end{bmatrix},
\end{split}
```

记作

```{math}
:label: ev-all
  \mathbf{A} \mathbf{V} = \mathbf{V} \mathbf{D}.
```

如果 $\mathbf{V}$ 是非奇异矩阵，就可以得到一个重要的分解。[^factdecomp]

[^factdecomp]: “因式分解”和“分解”这两个术语含义相同；它们并存主要是历史原因。

```{index} ! matrix factorization; EVD, diagonal matrix
```

```{index} ! eigenvalue decomposition, ! diagonalizable matrix
```

::::{prf:definition} 特征值分解（EVD）
:label: definition-evd
方阵 $\mathbf{A}$ 的**特征值分解**（EVD）是

```{math}
:label: evdecomp
\mathbf{A} = \mathbf{V} \mathbf{D} \mathbf{V}^{-1}.
```

如果 $\mathbf{A}$ 有特征值分解，就称 $\mathbf{A}$ 为{term}`可对角化矩阵`；否则称 $\mathbf{A}$ 为**不可对角化矩阵**（或*缺陷矩阵*）。
::::

注意，如果 $\mathbf{A}\mathbf{v} = \lambda \mathbf{v}$ 对非零向量 $\mathbf{v}$ 成立，那么对 $\mathbf{v}$ 的任意非零倍数，这个等式仍然成立。因此：

:::{important}
有特征值分解的矩阵有无穷多个特征值分解。
:::

我们强调，虽然所有方阵都满足 {eq}`ev-all`，但并非所有方阵都满足 {eq}`evdecomp`。一个不可对角化矩阵的简单例子是

```{math}
:label: jordanblock
  \mathbf{B} = \begin{bmatrix}
    1 & 1\\0 & 1
  \end{bmatrix}.
```

有一种常见情形可以保证特征值分解存在。下面定理的证明可见许多线性代数基础教材。

````{prf:theorem}
若 $n\times n$ 矩阵 $\mathbf{A}$ 有 $n$ 个互异特征值，则 $\mathbf{A}$ 可对角化。
````

::::{prf:example}  特征值与特征向量
:label: demo-evd-eigen

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-evd-eigen-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-evd-eigen-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-evd-eigen-python
:::
```` 
`````

::::

## 相似与矩阵幂

```{index} ! similarity transformation
```

{eq}`evdecomp` 中矩阵 $\mathbf{A}$ 与 $\mathbf{D}$ 之间的特定关系非常重要。

:::{prf:definition} 相似矩阵
:label: definition-similar
若 $\mathbf{S}$ 是任意非奇异矩阵，则称 $\mathbf{B}=\mathbf{S}\mathbf{A}\mathbf{S}^{-1}$ 是 $\mathbf{A}$ 的{term}`相似变换`，并称 $\mathbf{A}$ 与 $\mathbf{B}$ 是{term}`相似矩阵`。
:::

因此，特征值分解将 $\mathbf{A}$ 变换为一个与它相似的对角矩阵，而对角矩阵是最简单的矩阵。

理解相似变换的一种方式是把它看作基变换（见 @obs-basis）：

```{math}
\mathbf{B}\mathbf{x} = \mathbf{S}\mathbf{A}\mathbf{S}^{-1} \mathbf{x} 
= \underbrace{\mathbf{S} \underbrace{ \Bigl(\mathbf{A} \underbrace{\left( \mathbf{S}^{-1} \mathbf{x}\right)}_{\text{into $S$-basis}}\Bigr)}_{\text{apply $\mathbf{A}$}}}_{\text{out of $S$-basis}} .
```

也就是说，$\mathbf{A}$ 和 $\mathbf{B}$ 在不同基下表示同一个线性变换。

相似变换不会改变特征值，这一事实通常会在线性代数基础教材中证明：

````{prf:theorem}
若 $\mathbf{S}$ 是非奇异矩阵，则 $\mathbf{S}\mathbf{A}\mathbf{S}^{-1}$ 与 $\mathbf{A}$ 有相同的特征值。
````

特征值分解（EVD）在计算矩阵幂时尤其有用。首先，

```{math}
\mathbf{A}^2=(\mathbf{V}\mathbf{D}\mathbf{V}^{-1})(\mathbf{V}\mathbf{D}\mathbf{V}^{-1})=\mathbf{V}\mathbf{D}(\mathbf{V}^{-1}\mathbf{V})\mathbf{D}\mathbf{V}^{-1}=\mathbf{V}\mathbf{D}^2\mathbf{V}^{-1}.
```

反复用 $\mathbf{A}$ 乘这个结果，可得

```{math}
:label: evdpower
\mathbf{A}^k = \mathbf{V}\mathbf{D}^k\mathbf{V}^{-1}.
```

由于 $\mathbf{D}$ 是对角矩阵，$\mathbf{D}^k$ 就是以各特征值的 $k$ 次幂为对角元的对角矩阵。

此外，给定多项式 $p(z)=c_0+c_1 z + \cdots + c_m z^m$，我们可以直接将这个多项式作用于矩阵：

```{math}
:label: matrixpoly
p(\mathbf{A}) = c_0\mathbf{I}  +c_1 \mathbf{A} + \cdots + c_m \mathbf{A}^m.
```

应用 {eq}`evdpower` 可得

```{math}
:label: matrixpolyevd
\begin{split}
p(\mathbf{A}) & = c_0\mathbf{V}\mathbf{V}^{-1}  +c_1 \mathbf{V}\mathbf{D}\mathbf{V}^{-1} + \cdots + c_m \mathbf{V}\mathbf{D}^m\mathbf{V}^{-1} \\ 
&= \mathbf{V} \cdot [ c_0\mathbf{I}  +c_1 \mathbf{D} + \cdots + c_m \mathbf{D}^m] \cdot \mathbf{V}^{-1} \\[1mm] 
&= \mathbf{V} \cdot \begin{bmatrix}
  p(\lambda_1) & & & \\ & p(\lambda_2) & &  \\ & & \ddots & \\ & & & p(\lambda_n)  
\end{bmatrix} \cdot \mathbf{V}^{-1}.
\end{split}
```

最后，既然泰勒多项式收敛到常见函数，只要级数收敛[^converge]，我们就可以在 {eq}`matrixpolyevd` 中用 $f$ 替换 $p$，从而将函数 $f$ 作用于方阵。

[^converge]: 技术上的要求是，矩阵的特征值必须位于相应标量泰勒级数的收敛域内。

## 特征值的条件性

```{index} ! eigenvalue; conditioning of, condition number; of eigenvalues
```

```{index} ! Bauer–Fike theorem
```

线性方程组有条件数来量化有限精度的影响，特征值问题也可能是病态的。虽然可以推导出许多相关结果，这里我们只介绍其中一个：**Bauer–Fike 定理**。

````{prf:theorem} Bauer–Fike 定理
:label: theorem-bauer-fike
设 $\mathbf{A}\in\mathbb{C}^{n\times n}$ 可对角化，即 $\mathbf{A}=\mathbf{V}\mathbf{D}\mathbf{V}^{-1}$，其特征值为 $\lambda_1,\ldots,\lambda_n$。若复矩阵 $\mathbf{A}+\mathbf{E}$ 的一个特征值为 $\mu$，则

```{math}
:label: bauerfike
\min_{j=1,\ldots,n} |\mu - \lambda_j| \le \kappa(\mathbf{V}) \, \| \mathbf{E} \|\,,
```

其中 $\|\cdot\|$ 和 $\kappa$ 均采用 2-范数。
````

Bauer–Fike 定理告诉我们，特征值的扰动量最多可达到矩阵扰动量的 $\kappa(\mathbf{V})$ 倍。这个结论并不像表面看起来那么直接：特征向量并不唯一，因此 $\kappa(\mathbf{V})$ 也有多个可能的取值。即便如此，该定理仍提醒我们：若矩阵的特征向量组成的矩阵病态，就应当谨慎对待。极限情形 $\kappa(\mathbf{V})=\infty$ 可以理解为矩阵 $\mathbf{A}$ 不可对角化。另一个极端也值得关注：$\kappa(\mathbf{V})=1$，这意味着 $\mathbf{V}$ 是酉矩阵。

```{index} ! normal matrix, unitary matrix
```

::::{prf:definition} 正规矩阵
:label: definition-normalmatrix
如果 $\mathbf{A}$ 有一个 EVD {eq}`evdecomp`，且特征向量矩阵 $\mathbf{V}$ 是酉矩阵，那么 $\mathbf{A}$ 就是{term}`normal matrix`。
::::

正如我们将在 {numref}`section-matrixanaly-symm-eig` 中看到的，厄米矩阵和实对称矩阵都是正规矩阵。酉矩阵的条件数等于 1，因此 {eq}`bauerfike` 保证：正规矩阵受到扰动后，其特征值的变化量不会超过扰动量。

::::{prf:example} 特征值的条件性
:label: demo-evd-bauerfike

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-evd-bauerfike-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-evd-bauerfike-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-evd-bauerfike-python
:::
```` 
`````

::::

## 计算特征值分解

数值方法不会通过求特征多项式的根来计算特征值。[^eigpoly] 实际上，用于计算特征值分解（EVD）的算法超出了本书的讨论范围。关键在于它与矩阵幂之间的联系，这一点由 {eq}`evdpower` 指出。（第 8 章将进一步讨论矩阵幂的重要性。）

如果各特征值的复数模长各不相同，那么当 $k\to\infty$ 时，$\mathbf{D}^k$ 的对角线元素会逐渐拉开差距，因而更容易辨认出来。令人惊讶的是，无须显式计算矩阵幂，也有一种极其简单而优雅的方法可以实现这种分离。

[^eigpoly]: 事实上，情况恰好相反：特征值方法是计算给定多项式的根的最佳方法之一。

::::{prf:example} Francis QR 迭代
:label: demo-evd-francisqr

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-evd-francisqr-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-evd-francisqr-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-evd-francisqr-python
:::
```` 
`````

::::

```{index} ! Francis QR iteration
```

@demo-evd-francisqr 中展示的过程称为 *Francis QR 迭代*，可以将其表述为一个 $O(n^3)$ 算法，用于求解特征值分解（EVD）。它是大多数实际特征值计算的基础，至少在矩阵规模接近 $10^4$ 之前是如此。

## 练习

``````{exercise}
:label: problem-evd-norm
**(a)** ✍ 设矩阵 $\mathbf{A}$ 有一个特征值 $\lambda$。证明，对于任意诱导矩阵范数，都有 $\| \mathbf{A} \|\ge |\lambda|$。

**(b)** ✍ 找一个矩阵 $\mathbf{A}$，使得对所有特征值 $\lambda$，都有 $\| \mathbf{A} \|_\infty > |\lambda|$。（这里不允许用计算机证明。）
``````

``````{exercise}
:label: problem-evd-defective
✍ 证明，{eq}`jordanblock` 中的矩阵 $\mathbf{B}$ 没有两个线性无关的特征向量。

``````
<!-- TODO: Get rid of rank. -->

``````{exercise}
:label: problem-evd-residual
⌨ 对每一小题，求出 $\mathbf{A}$ 的所有特征值。然后选取一个特征值 $\lambda$ 及其对应的特征向量 $\mathbf{v}$，计算 $\twonorm{\mathbf{A} \mathbf{v} - \lambda \mathbf{v}}$；该值应与机器精度相当。

**(a)** $\mathbf{A} = \begin{bmatrix}
2  & -1 & 0 \\
-1 &  2 & -1 \\
0  & -1 & 2
\end{bmatrix}$

**(b)** $\mathbf{A} = \begin{bmatrix}
2 & -1 & -1 \\
-2 &  2 & -1 \\
-1 & -2 & 2
\end{bmatrix}$

**(c)** $ \mathbf{A} = \begin{bmatrix}
2 & -1 & -1 \\
-1 &  2 & -1 \\
-1 & -1 & 2
\end{bmatrix} $

**(d)** $\mathbf{A} = \begin{bmatrix}
3 & 1 & 0 & 0 \\
1 & 3 & 1 & 0 \\
0 & 1 & 3 & 1 \\
0 & 0 & 1 & 3
\end{bmatrix}\qquad $

**(e)** $\mathbf{A} = \begin{bmatrix}
4 & -3 & -2 & -1\\
-2 &  4 & -2 & -1 \\
-1 & -2 & 4  & -1 \\
-1 & -2 & -1 & 4 \\
\end{bmatrix} $
``````

``````{exercise}
:label: problem-evd-triangular
 **(a)** ✍ 证明：对角 $n\times n$ 矩阵 $\mathbf{D}$ 的特征值就是 $\mathbf{D}$ 的对角元素。（也就是说，求出相应的特征向量。）

**(b)** ✍ 三角矩阵的特征值就是它的对角元素。请在 $3\times 3$ 情形下证明这一结论，

```{math}
:numbered: false
\mathbf{T} =
\begin{bmatrix}
t_{11} & t_{12}&  t_{13}\\ 0 & t_{22} & t_{23} \\ 0 & 0 & t_{33}
\end{bmatrix},
```

方法是求出特征向量。（先证明 $[1,0,0]$ 是一个特征向量。然后说明如何构造 $[a,1,0]$，使它成为特征向量；有一种特殊情形不会改变结论。接着对 $[a,b,1]$ 运用同样的思路。）
``````

``````{exercise}
:label: problem-evd-matrixpoly
✍ 设 $\mathbf{A}=\displaystyle\frac{\pi}{8}\begin{bmatrix} 6 & 1 \\ 4 & 6 \end{bmatrix}$.

**(a)** 证明

$$
\lambda_1=\pi,\, \mathbf{v}_1=\begin{bmatrix}1 \\ 2 \end{bmatrix}, \quad \lambda_2=\frac{\pi}{2},\, \mathbf{v}_2=\begin{bmatrix}1 \\ -2 \end{bmatrix}
$$

构成 $\mathbf{A}$ 的特征值分解。

**(b)** 利用 {eq}`matrixpolyevd` 计算 $p(\mathbf{A})$，其中 $p(x) = (x-\pi)^4$。

**(c)** 利用 {eq}`matrixpolyevd` 的函数类比形式计算 $\cos(\mathbf{A})$。
``````

``````{exercise}
:label: problem-evd-lumpstring
⌨ 在 @problem-linearsystems-lumpstring 中，你证明了沿弦放置的点质量的位移满足线性方程组 $\mathbf{A}\mathbf{q}=\mathbf{f}$，其中 $\mathbf{A}$ 是一个 $(n-1)\times(n-1)$ 矩阵。$\mathbf{A}$ 的特征值和特征向量分别对应弦的共振频率和振动模态。取 $n=40$，并使用该练习 (b) 部分给出的物理参数，求出 $\mathbf{A}$ 的特征值分解。报告绝对值最小的三个特征值，并在同一张图上绘出对应的三个特征向量（以向量的行指标为自变量）。
``````

``````{exercise}
:label: problem-evd-francisqr
⌨ @demo-evd-francisqr 表明，当 $k\to\infty$ 时，Francis QR 迭代的结果会按某种特定顺序排列对角线上的特征值。参照该处的代码，生成一个特征值为 $-9.6,-8.6,\ldots,10.4$ 的随机矩阵，执行 200 次迭代，并检验你的实验是否也符合这一排序准则。
``````

``````{exercise}
:label: problem-evd-random
⌨ 随机矩阵及其扰动的特征值可能很有意思。本题应从标准正态分布生成随机数。（Julia 和 MATLAB 中使用 `randn`，Python 中使用 `numpy.random.randn`。）

**(a)** 设 $\mathbf{A}$ 为一个 $60\times 60$ 随机矩阵。在复平面上绘制其特征值的散点图，图形纵横比设为 1，标记使用红色菱形。

**(b)** 进行 100 次迭代：每次取另一个 $60\times 60$ 随机矩阵 $\mathbf{E}$，并在前一幅图上用蓝点绘出 $\mathbf{A}+0.05\mathbf{E}$ 的特征值。

**(c)** 设 $\mathbf{T}$ 为 $\mathbf{A}$ 的上三角部分。在新图中绘制 $\mathbf{T}$ 的特征值在复平面上的散点图。（不过，这些特征值都位于实轴上。）

**(d)** 用 $\mathbf{T}$ 替代 $\mathbf{A}$，重复 (b) 的操作。

**(e)** 计算若干条件数，并应用 @theorem-bauer-fike 解释两幅图中的点分布为何有如此显著的差异。（注意：$\mathbf{A}$ 和 $\mathbf{T}$ 的条件数与此无关。）
``````

```{index} ! 矩阵函数; 特征值分解
``````

``````{exercise}
:label: problem-evd-functions
设 $\mathbf{A}$ 可对角化，并用 @matrixpolyevd 定义 $\cos(\mathbf{A})$ 和 $\sin(\mathbf{A})$，将这两个函数代入该等式。$\cos(\mathbf{A})^2+\sin(\mathbf{A})^2$ 是否必定是单位矩阵？请说明理由。
``````