---
numbering:
  enumerator: A.%s
---
(section-appendix-linear-algebra)=
# 线性代数回顾

## 术语

$\real$ 或 $\mathbb{C}$ 中的普通数称为**标量**。$m\times n$ 矩阵 $\mathbf{A}$ 是由称为**元素**或*条目*的数组成的 $m$ 行 $n$ 列矩形阵列。数 $m$ 和 $n$ 分别称为**行维数**和**列维数**；二者共同描述 $\mathbf{A}$ 的**大小**或*形状*。如果 $\mathbf{A}$ 的元素都是实数，我们称 $\mathbf{A}$ 属于集合 $\real^{m\times n}$；如果元素是复数，则称其属于 $\mathbb{C}^{m\times n}$。**方阵**的行维数与列维数相等。**行向量**的维数为 $1\times n$，**列向量**的维数为 $m \times 1$。

本文中，*所有向量都是列向量*，我们用 $\real^n$ 或 $\mathbb{C}^n$ 表示这些向量构成的空间。需要行向量时，我们会明确标出转置符号（见下文）。

我们用粗体大写字母表示矩阵，用粗体小写字母表示向量。粗体符号 $\boldsymbol{0}$ 根据上下文可以表示全零向量或零矩阵；标量零则只用 $0$ 表示。

要表示矩阵中的某个具体元素，我们使用矩阵名称的大写形式，但*不加粗*。例如，$A_{24}$ 表示 $\mathbf{A}$ 的第 $(2,4)$ 个元素。表示向量中的元素时，只用一个下标，例如 $x_3$。另一方面，带一个或多个下标的粗体字母表示某个编号集合中的矩阵（大写）或向量（小写）。

我们经常需要把矩阵的各列看作向量。我们用矩阵名称的小写粗体形式加下标来表示列的编号。例如，$\mathbf{a}_1,\mathbf{a}_2,\ldots,\mathbf{a}_n$ 是 $m\times n$ 矩阵 $\mathbf{A}$ 的各列。反过来，每当我们定义一列向量 $\mathbf{v}_1,\ldots,\mathbf{v}_p$ 时，也可以默认把它们看作矩阵 $\mathbf{V}$ 的各列。有时我们可能会写成

$$
\mathbf{V}=\bigl[ \mathbf{v}_j \bigr]
$$ 

以强调矩阵与其各列之间的联系。

$n\times n$ 矩阵 $\mathbf{A}$ 的**对角线**（更具体地说，**主对角线**）由元素 $A_{ii}$（$i=1,\ldots,n$）组成。满足 $j-i=k$ 的元素 $A_{ij}$，当 $k>0$ 时位于**上对角线**，当 $k<0$ 时位于**下对角线**。各条对角线的编号如下所示：

```{math}
  \begin{bmatrix}
    0 & 1 & 2 & \cdots & n-1 \\
    -1 & 0 & 1 & \cdots & n-2 \\
    \vdots & \ddots & \ddots & \ddots & \vdots \\
    -n+2 & \cdots & -1 & 0 & 1\\
    -n+1 & \cdots & -2 & -1 & 0
  \end{bmatrix}.
```

```{index} ! triangular matrix, ! diagonal matrix
```

```{prf:definition} 对角矩阵与三角矩阵
:label: definition-diagonalmatrix
**对角矩阵**的主对角线以外的元素全为零。**上三角矩阵** $\mathbf{U}$ 满足：若 $i>j$，则 $U_{ij}=0$；**下三角矩阵** $\mathbf{L}$ 满足：若 $i<j$，则 $L_{ij}=0$。
```

```{index} ! transpose
```

$\mathbf{A}\in\mathbb{C}^{m\times n}$ 的**转置**是矩阵 $\mathbf{A}^T\in\mathbb{C}^{n\times m}$，定义为

```{math}
  \mathbf{A}^T =
  \begin{bmatrix}
    A_{11} & A_{21} & \cdots & A_{m1}\\
    \vdots & \vdots & & \vdots\\
    A_{1n} & A_{2n} & \cdots & A_{mn}
  \end{bmatrix}.
```

```{index} ! adjoint of a matrix, ! hermitian matrix
```

矩阵 $\mathbf{A}$ 的**伴随**（或**厄米伴随**）定义为 $\mathbf{A}^*=\overline{\mathbf{A}^T}$，其中上横线表示逐元素取复共轭。[^conj] 若 $\mathbf{A}$ 是实矩阵，则 $\mathbf{A}^*=\mathbf{A}^T$。若方阵满足 $\mathbf{A}^T=\mathbf{A}$，则称其为**对称矩阵**；若满足 $\mathbf{A}^*=\mathbf{A}$，则称其为**厄米矩阵**。

[^conj]: 复数的共轭通过将其中虚数单位 $i$ 全部替换为 $-i$ 得到。本书到后半部分才会用到复数。

## 代数

大小相同的矩阵和向量可以逐元素相加。数乘也按逐元素的方式定义。这些运算遵循熟悉的交换律、结合律和分配律。另一方面，两个矩阵相乘则没有这么简单。

```{index} ! inner product; of vectors
```

向量之间有两种乘法方式。若 $\mathbf{v}$ 和 $\mathbf{w}$ 属于 $\mathbb{C}^n$，它们的 {term}`内积` 为

```{math}
:label: eq-innerprod
  \mathbf{v}^* \mathbf{w} = \sum_{k=1}^n \overline{v_k}\, w_k.
```

显然，$\mathbf{w}^* \mathbf{v} = \overline{(\mathbf{v}^*\mathbf{w})}$。

```{index} ! outer product
```

此外，任意两个向量 $\mathbf{v}\in\mathbb{C}^m$ 和 $\mathbf{w}\in\mathbb{C}^n$（允许 $m\neq n$）都有一个**外积**，它是一个 $m\times n$ 矩阵：

```{math}
:label: definition-outerprod
  \mathbf{v} \mathbf{w}^*
  = \bigl[ v_i \overline{w_j} \bigr]_{\,i=1,\ldots,m,\, j=1,\ldots,n }
  = \begin{bmatrix}
    v_1\,\overline{w_1} & v_1\,\overline{w_2} & \cdots & v_1\,\overline{w_n}\\
    v_2\,\overline{w_1} & v_2\,\overline{w_2} & \cdots & v_2\,\overline{w_n}\\
    \vdots & \vdots & & \vdots\\
    v_m\,\overline{w_1} & v_m\,\overline{w_2} & \cdots & v_m\,\overline{w_n}
  \end{bmatrix}.
```

```{index} ! matrix multiplication
```

对于实向量，上述复共轭不起作用，${}^*$ 也就变成了 ${}^T$。

要使矩阵 $\mathbf{A}$ 和 $\mathbf{B}$ 可以相乘，它们的内部维数必须相同。因此，若 $\mathbf{A}$ 的尺寸为 $m\times p$，则 $\mathbf{B}$ 必须为 $p \times n$。用标量分量表示，$\mathbf{C}=\mathbf{A}\mathbf{B}$ 的第 $(i,j)$ 个元素为

```{math}
:label: scalarmatrixmult
  C_{ij} = \sum_{k=1}^p A_{ik} B_{kj}.
```

注意，即使 $\mathbf{A}\mathbf{B}$ 有定义，$\mathbf{B}\mathbf{A}$ 也未必有定义。此外，即使这两个乘积都有定义，它们也未必相等。

:::{prf:observation}
矩阵乘法不满足交换律，也就是说，乘积中各项的顺序会影响结果。
:::

不过，矩阵乘法满足结合律：

$$
\mathbf{A}\mathbf{B}\mathbf{C}=(\mathbf{A}\mathbf{B})\mathbf{C}=\mathbf{A}(\mathbf{B}\mathbf{C}).
$$

因此，我们不能改变各个*因子*的顺序，但可以改变各项*运算*的顺序。我们会反复用到这一性质。这里还要指出一个重要的恒等式

```{math}
:label: transposeidentity
  (\mathbf{A}\mathbf{B})^T=\mathbf{B}^T\mathbf{A}^T.
```

具体来说，只要其中一个乘积有定义，另一个也有定义，而且二者相等。

## 线性组合

我们不妨从向量的角度重新理解 {eq}`scalarmatrixmult`。若 $\mathbf{A}$ 的尺寸为 $m\times n$，则可以在右侧乘以一个 $n \times 1$ 列向量 $\mathbf{v}$，得到一个 $m \times 1$ 列向量 $\mathbf{A}\mathbf{v}$，并且

```{math}
:label: mvcol
  \mathbf{A}\mathbf{v} =
  \begin{bmatrix}
    \displaystyle \sum_k A_{1k}v_k \\[2mm]
    \displaystyle \sum_k A_{2k}v_k \\
    \vdots\\
    \displaystyle \sum_k A_{mk}v_k
  \end{bmatrix}
  = v_1
  \begin{bmatrix}
    A_{11}\\A_{21}\\\vdots\\A_{m1}
  \end{bmatrix} +
  v_2
  \begin{bmatrix}
    A_{12}\\A_{22}\\\vdots\\A_{m2}
  \end{bmatrix} +
  \cdots + v_n
  \begin{bmatrix}
    A_{1n}\\A_{2n}\\\vdots\\A_{mn}
  \end{bmatrix} = v_1 \mathbf{a}_1 + \cdots + v_n \mathbf{a}_n.
```

```{index} ! linear combination
```

我们称 $\mathbf{A}\mathbf{v}$ 为 $\mathbf{A}$ 的各列的一个**线性组合**。  

::::{prf:observation}
矩阵右乘列向量，得到的是该矩阵各列的一个线性组合。
::::

左乘行向量也有类似的解释。按照粗体字母表示列向量的约定，对于 $\mathbf{v}\in\real^m$，我们写作

```{math}
:label: mvrow
  \begin{split}
  \mathbf{v}^T \mathbf{A} &=
  \begin{bmatrix}
    \displaystyle \sum_k v_k A_{k1} & \displaystyle \sum_k v_k A_{k2} & \cdots & \displaystyle \sum_k v_k A_{kn}
  \end{bmatrix} \\
   & = v_1
  \begin{bmatrix}
    A_{11} &  \cdots & A_{1n}
  \end{bmatrix} +
  v_2
  \begin{bmatrix}
    A_{21} & \cdots & A_{2n}
  \end{bmatrix} +
  \cdots + v_m
  \begin{bmatrix}
    A_{m1} & \cdots & A_{mn}
  \end{bmatrix}.
  \end{split}
```

::::{prf:observation}
矩阵左乘行向量，得到的是矩阵各行的线性组合。
::::

这两个观察可以推广到更一般的矩阵乘法。可以证明（假设 $\mathbf{A}$ 的尺寸为 $m\times p$，$\mathbf{B}$ 的尺寸为 $p\times n$）

```{math}
:label: mmhoriz
  \mathbf{A}\mathbf{B} =
  \mathbf{A} \begin{bmatrix}
    \mathbf{b}_1 & \mathbf{b}_2 & \cdots & \mathbf{b}_n
  \end{bmatrix}
  = \begin{bmatrix}
    \mathbf{A}\mathbf{b}_1 & \mathbf{A}\mathbf{b}_2 & \cdots & \mathbf{A} \mathbf{b}_n
  \end{bmatrix}.
```

等价地，如果用各行来表示 $\mathbf{A}$，那么

```{math}
:label: mmvert
  \mathbf{A} =
  \begin{bmatrix}
    \mathbf{w}_1^T \\[2mm] \mathbf{w}_2^T \\ \vdots \\ \mathbf{w}_m^T
  \end{bmatrix}
  \qquad \Longrightarrow \qquad
    \mathbf{A}\mathbf{B} =
  \begin{bmatrix}
    \mathbf{w}_1^T \mathbf{B} \\[2mm] \mathbf{w}_2^T \mathbf{B} \\ \vdots \\ \mathbf{w}_m^T \mathbf{B}
  \end{bmatrix}.
```

::::{prf:observation}
矩阵乘积可以表示为：将右侧矩阵的各列分别与左侧矩阵相乘所得的矩阵向水平方向拼接。等价地，矩阵乘积也可以表示为：将左侧矩阵的各行分别与右侧矩阵相乘所得的向量向垂直方向拼接。
::::

矩阵乘法的各种表示可以互换；任何时候都可以采用最方便的表示。

````{prf:example}
例如，令
```{math}
\mathbf{A} = \begin{bmatrix}
      1 & -1 \\ 0 & 2 \\ -3 & 1
    \end{bmatrix}, \qquad
\mathbf{B} = \begin{bmatrix}
      2 & -1 & 0 & 4 \\ 1 & 1 & 3 & 2
    \end{bmatrix}.
```

那么，根据 {eq}`scalarmatrixmult`，可得

```{math}
\begin{split}
  \mathbf{A}\mathbf{B} &= \begin{bmatrix}
          (1)(2) + (-1)(1) & (1)(-1) + (-1)(1) & (1)(0) + (-1)(3) & (1)(4) + (-1)(2) \\
          (0)(2) + (2)(1) & (0)(-1) + (2)(1) & (0)(0) + (2)(3) & (0)(4) + (2)(2) \\
          (-3)(2) + (1)(1) & (-3)(-1) + (1)(1) & (-3)(0) + (1)(3) & (-3)(4) + (1)(2)
        \end{bmatrix} \\
  &= \begin{bmatrix}
      1 & -2 & -3 & 2 \\ 2 & 2 & 6 & 4 \\ -5 & 4 & 3 & -10
    \end{bmatrix}.
\end{split}
```

不过还要注意，例如，

```{math}
  \mathbf{A} \begin{bmatrix} 2 \\ 1 \end{bmatrix} = 2 \begin{bmatrix} 1 \\ 0 \\ -3
    \end{bmatrix} + 1 \begin{bmatrix} -1 \\ 2 \\ 1 \end{bmatrix} = \begin{bmatrix} 1 \\ 2 \\ -5 \end{bmatrix},
```

依此类推，这也符合 {eq}`mmhoriz`。
```` 

在[](#section-linsys-lu)中，我们还会从向量外积的角度解释矩阵乘积。
## 单位矩阵与逆矩阵

```{index} ! identity matrix
```

大小为 $n$ 的**单位矩阵**记作 $\mathbf{I}$（有时也记作 $\mathbf{I}_n$），它是一个对角线元素全为 1 的 $n\times n$ 对角矩阵。从 {eq}`mmhoriz` 和 {eq}`mmvert` 可以看出，对于 $\mathbf{A}\in\mathbb{C}^{m\times n}$，有 $\mathbf{A}\mathbf{I}=\mathbf{A}$；对于 $\mathbf{B}\in\mathbb{C}^{n\times p}$，有 $\mathbf{I}\mathbf{B}=\mathbf{B}$。因此，单位矩阵就是数 1 在矩阵中的对应物，也就是乘法单位元。

::::{prf:example}
令
  
```{math}
  \mathbf{B} =
  \begin{bmatrix}
    2 & 1 & 7 & 4\\
    6 & 0 & -1 & 0\\
    -4 & -4 & 0 & 1
  \end{bmatrix}.
```

假设我们要通过将第一行的 $-3$ 倍加到第二行，在第 $(2,1)$ 个位置上得到零，同时保持其他行不变。

我们可以将这一操作表示为乘积 $\mathbf{A}\mathbf{B}$，如下所示。仅从维数考虑，$\mathbf{A}$ 必须是 $3\times 3$ 矩阵。根据 {eq}`mvrow`，将 $\mathbf{B}$ 左乘列向量 $\bigl[ -3,\: 1,\: 0 \bigr]$，就能得到“第 1 行的 $-3$ 倍加上第 2 行”。由公式 {eq}`mmvert` 可知，这一向量必须是 $\mathbf{A}$ 的第二行。

由于 $\mathbf{A}\mathbf{B}$ 的第一行和第三行分别与 $\mathbf{B}$ 的第一行和第三行相同，用类似的推理可知，$\mathbf{A}$ 的第一行和第三行与单位矩阵相同：
  
```{math}
  \begin{bmatrix}
    1 & 0 & 0\\
    -3 & 1 & 0\\
    0 & 0 & 1
  \end{bmatrix} \mathbf{B}  =
  \begin{bmatrix}
    2 & 1 & 7 & 4\\
    0 & -3 & -22 & -12\\
    -4 & -4 & 0 & 1
  \end{bmatrix}.
```

利用 {eq}`scalarmatrixmult` 可以验证这一点。
::::

注意，方阵 $\mathbf{A}$ 总能与自身相乘，得到一个同样大小的矩阵。因此，我们可以定义它的整数次幂：$\mathbf{A}^2=(\mathbf{A})(\mathbf{A})$，$\mathbf{A}^3=(\mathbf{A}^2) \mathbf{A} = (\mathbf{A}) \mathbf{A}^2$（利用结合律），依此类推。按定义，$\mathbf{A}^0=\mathbf{I}$。

```{index} ! matrix inverse, ! invertible matrix
```

若 $\mathbf{A}$ 是一个 $n\times n$ 矩阵，那么至多存在一个与它同样大小的矩阵 $\mathbf{Z}$，满足

$$
\mathbf{Z}\mathbf{A} = \mathbf{A}\mathbf{Z} = \mathbf{I}.
$$

如果 $\mathbf{Z}$ 存在，就称它为 $\mathbf{A}$ 的**逆矩阵**，记作 $\mathbf{A}^{-1}$。此时称 $\mathbf{A}$ **可逆**。

```{index} ! singular matrix
```

零矩阵没有逆矩阵。当 $n>1$ 时，也存在非零矩阵没有逆矩阵。这类矩阵称为**奇异矩阵**。“可逆”和“奇异”是互斥的对立概念；因此，*非奇异*表示可逆，*不可逆*表示奇异。


## 线性方程组

给定一个 $n\times n$ 方阵 $\mathbf{A}$，以及 $n$ 维向量 $\mathbf{x}$ 和 $\mathbf{b}$，方程 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 等价于

```{math}
\begin{split}
  A_{11}x_1 + A_{12}x_2 + \cdots + A_{1n}x_n &= b_1 \\
  A_{21}x_1 + A_{22}x_2 + \cdots + A_{2n}x_n &= b_2 \\
  \vdots  \\
  A_{n1}x_1 + A_{n2}x_2 + \cdots + A_{nn}x_n &= b_n.
\end{split}
```

以下事实通常会在任何一本线性代数入门教材中得到证明。

````{prf:theorem} 线性代数中的等价条件
:label: theorem-singularity
以下命题等价：

1. $\mathbf{A}$ 非奇异。
2. $\mathbf{A}$ 的列空间维数等于列数。
3. $\mathbf{A}\mathbf{x}=\boldsymbol{0}$ 蕴含 $\mathbf{x}=\boldsymbol{0}$。
4. 对任意 $n$ 维向量 $\mathbf{b}$，方程 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 有唯一解 $\mathbf{x}=\mathbf{A}^{-1}\mathbf{b}$。
````

注意，若 $\mathbf{A}$ 非奇异，则 $(\mathbf{A}^{-1})^{-1} = \mathbf{A}$。

## 基变换

将一个 $n$ 维向量写成分量形式，例如

```{math}
\mathbf{v} = \begin{bmatrix}
1 \\ -2 \\ 3
\end{bmatrix},
```

这实际上是相对于 $n$ 维空间的**标准基**来表示该向量，即

```{math}
\mathbf{v} = (1) \begin{bmatrix}
1 \\ 0 \\ 0
\end{bmatrix} + (-2) \begin{bmatrix} 
0 \\ 1 \\ 0
\end{bmatrix} + (3) \begin{bmatrix}
0 \\ 0 \\ 1
\end{bmatrix}.
```

如果我们想改用其他基向量 $\mathbf{u}_1,\ldots,\mathbf{u}_n$ 的线性组合来表示它，可以沿用上例写成

```{math}
\begin{bmatrix}
1 \\ -2 \\ 3
\end{bmatrix} 
= x_1 \mathbf{u}_1 + x_2 \mathbf{u}_2 + x_3 \mathbf{u}_3
= \underbrace{\begin{bmatrix}
\mathbf{u}_1 & \mathbf{u}_2 & \mathbf{u}_3
\end{bmatrix}}_{\mathbf{U}}
\begin{bmatrix}
x_1 \\ x_2 \\ x_3
\end{bmatrix},
```

其中 $x_i$ 是向量 $\mathbf{v}$ 在新基下的分量。这就是一个关于 $\mathbf{x}$ 的线性方程组。因此：

:::{prf:observation}
:label: obs-basis
向量 $\mathbf{v}$ 左乘 $\mathbf{U}^{-1}$，就会从标准基表示变为以 $\mathbf{U}$ 的列向量为基的表示。

反过来，左乘 $\mathbf{U}$，则会从 $\mathbf{U}$ 基下的表示变为标准基表示。
:::

## 习题

``````{exercise}
:label: problem-linalg-markov
✍ 在壁球比赛中，一回合的获胜者发球开始下一回合。通常，发球方占有优势。假设 Ashley 和 Barbara 打壁球时，Ashley 在自己发球的回合中有 60\% 的概率获胜，而 Barbara 在自己发球的回合中有 70\% 的概率获胜。设 $\mathbf{x}\in\real^2$，其中 $x_1$ 是 Ashley 先发球的概率，$x_2=1-x_1$ 是 Barbara 先发球的概率。定义矩阵 $\mathbf{A}$，使得 $\mathbf{A}\mathbf{x}$ 是 Ashley 和 Barbara 各自在第二回合发球的概率组成的向量。$\mathbf{A}^{10}\mathbf{x}$ 有什么含义？
``````

``````{exercise}
:label: problem-linalg-termdoc
✍ 假设有 $n$ 个词语和 $m$ 篇文档。我们可以定义一个 $m\times n$ 矩阵 $\mathbf{A}$，使得当词语 $j$ 出现在文档 $i$ 中时，$A_{ij}=1$；否则，$A_{ij}=0$。现在假设词语列表为

``` julia
"数值", "分析", "更多", "很酷", "会计"
```

并且 $\mathbf{x} = \begin{bmatrix} 1 & 1 & 0 & 1 & 0  \end{bmatrix}^T$。请解释乘积 $\mathbf{A}\mathbf{x}$ 的含义。
``````

``````{exercise}
:label: problem-linalg-nilpotent
✍ 设

```{math}
\mathbf{A} =
\begin{bmatrix}
  0 & 1 & 0 & 0 \\
  0 & 0 & 0 & 1 \\
  0 & 0 & 0 & 0 \\
  0 & 0 & 1 & 0
\end{bmatrix}.
```

证明当 $n\ge 4$ 时，$\mathbf{A}^n=0$。
``````

``````{exercise}
:label: problem-linalg-singular
✍ 找出两个矩阵 $\mathbf{A}$ 和 $\mathbf{B}$，它们都不是零矩阵，但满足 $\mathbf{A}\mathbf{B}=\boldsymbol{0}$。
``````

``````{exercise}
:label: problem-linalg-prodtranspose
✍ 证明：当 $\mathbf{A} \mathbf{B}$ 有定义时，$\mathbf{B}^T\mathbf{A}^T$ 也有定义；再利用方程 {eq}`scalarmatrixmult` 证明 $(\mathbf{A}\mathbf{B})^T=\mathbf{B}^T\mathbf{A}^T$。
``````

``````{exercise}
:label: problem-linalg-inversetranspose
✍ 证明：如果 $\mathbf{A}$ 可逆，那么 $(\mathbf{A}^T)^{-1}=(\mathbf{A}^{-1})^T$。（这个矩阵通常简记为 $\mathbf{A}^{-T}$。）
``````

``````{exercise}
:label: problem-linalg-triangular
✍ 证明下述命题，或给出反例：上三角方阵的乘积仍是上三角矩阵。
``````
