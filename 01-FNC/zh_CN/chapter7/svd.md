---
numbering:
  enumerator: 7.3.%s
---
(section-matrixanaly-svd)=

# 奇异值分解

现在我们介绍另一种与特征值分解（EVD）同样基础的矩阵分解。

```{index} unitary matrix, diagonal matrix
```

```{index} ! matrix factorization; SVD, ! singular value decomposition
```

```{index} see: SVD; singular value decomposition
```

::::{prf:definition} 奇异值分解（SVD）
:label: definition-svd
$m\times n$ 矩阵 $\mathbf{A}$ 的{term}`奇异值分解`为

```{math}
:label: svd
\mathbf{A} = \mathbf{U} \mathbf{S} \mathbf{V}^*,
```

其中，$\mathbf{U}\in\mathbb{C}^{m\times m}$ 和 $\mathbf{V}\in\mathbb{C}^{n\times n}$ 是酉矩阵，$\mathbf{S}\in\real^{m\times n}$ 是实对角矩阵，且对角元素非负。

$\mathbf{U}$ 和 $\mathbf{V}$ 的列分别称为**左奇异向量**和**右奇异向量**。$\mathbf{S}$ 的对角元素记为 $\sigma_1,\ldots,\sigma_r$，其中 $r=\min\{m,n\}$，称为 $\mathbf{A}$ 的**奇异值**，并按如下顺序排列：

```{math}
:label: svdorder
\sigma_1 \ge \sigma_2 \ge \cdots \ge \sigma_r\ge 0, \qquad r=\min\{m,n\}.
```

我们称 $\sigma_1$ 为**主奇异值**，称 $\mathbf{u}_{1}$ 和 $\mathbf{v}_{1}$ 为**主奇异向量**。
::::

````{prf:theorem}
:label: theorem-svd
每个 $m\times n$ 矩阵都有 SVD。矩阵的奇异值是唯一的，但奇异向量不唯一。若矩阵为实矩阵，则 {eq}`svd` 中的 $\mathbf{U}$ 和 $\mathbf{V}$ 可以选为实正交矩阵。  
````

:::{prf:proof}
:enumerated: false

奇异向量不唯一这一点很容易看出：例如，将 $\mathbf{U}$ 和 $\mathbf{V}$ 同时换成它们的相反数，不会影响 {eq}`svd`。其余结论的证明通常依赖于对 $\mathbf{A}$ 的大小进行归纳，可参见高等线性代数教材。
:::

````{prf:example}
:label: example-svd-vector
容易验证，

```{math}
\begin{bmatrix} 3 \\ 4 \end{bmatrix}
= \underbrace{\left(\frac{1}{5} \begin{bmatrix}
  3 & -4 \\ 4 & 3
\end{bmatrix}\,\right)}_{\mathbf{U}} \cdot 
\underbrace{\begin{bmatrix}
  5 \\ 0
\end{bmatrix}}_{\mathbf{S}} \cdot 
\underbrace{\begin{bmatrix}
  1
\end{bmatrix}}_{\mathbf{V}^T}
```

满足 SVD 的所有要求。因此，将向量 $[3,4]$ 看作一个 $2\times 1$ 矩阵时，它唯一的奇异值是 5。
````

````{prf:example}
设 $\mathbf{A}$ 是实矩阵，且 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^T$ 是一个 SVD。那么 $\mathbf{A}^T=\mathbf{V}\mathbf{S}^T\mathbf{U}^T$ 满足 $\mathbf{A}^T$ 的 SVD 所有要求：首末两个矩阵都是正交矩阵，中间的矩阵是对角元素非负的对角矩阵。因此，$\mathbf{A}$ 和 $\mathbf{A}^T$ 具有相同的奇异值。
````

## 与特征值分解的联系

```{index} matrix factorization
```

```{index} hermitian matrix
```

:::{prf:theorem}
:label: theorem-svd-ATA
$\mathbf{A}^*\mathbf{A}$ 的特征值均为实数且非负，其中最大的 $\min\{m,n\}$ 个特征值是 $\mathbf{A}$ 的奇异值的平方。
:::

::::{prf:proof}
:enumerated: false

设 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^*$，其中 $\mathbf{A}$ 为 $m\times n$ 矩阵。由于 $\mathbf{S}$ 是实矩阵，$\mathbf{S}^* = \mathbf{S}^T$。将方阵厄米矩阵 $\mathbf{B}=\mathbf{A}^*\mathbf{A}$ 写成

```{math}
\mathbf{B} = (\mathbf{V}\mathbf{S}^*\mathbf{U}^*) (\mathbf{U}\mathbf{S}\mathbf{V}^*) = \mathbf{V}\mathbf{S}^*\mathbf{S}\mathbf{V}^* = \mathbf{V}(\mathbf{S}^T\mathbf{S})\mathbf{V}^{-1},
```

这里用到了 $\mathbf{V}$ 为酉矩阵这一事实。注意，$\mathbf{S}^T\mathbf{S}$ 是一个 $n \times n$ 对角矩阵。分两种情况讨论。如果 $m \ge n$，那么

$$
\mathbf{S}^T\mathbf{S} =
\begin{bmatrix}
  \sigma_1^2 & & \\
  & \ddots & \\
  & & \sigma_n^2
\end{bmatrix}.
$$

另一方面，如果 $m<n$，那么

$$
\mathbf{S}^T\mathbf{S} =
\begin{bmatrix}
  \sigma_1^2 & & & \\
  & \ddots & & \\
  & & \sigma_m^2 & \\
  & & & \boldsymbol{0}
\end{bmatrix}.
$$
::::

:::{important}
这个证明还表明，适当排序并归一化后，$\mathbf{A}^*\mathbf{A}$ 的特征向量就是 $\mathbf{A}$ 的右奇异向量。随后可由恒等式 $\mathbf{A}\mathbf{V} = \mathbf{U}\mathbf{S}$ 求出左奇异向量。
:::

EVD 与 SVD 之间的另一个密切联系来自如下 $(m+n)\times (m+n)$ 矩阵：

```{math}
:label: svdaugment
\mathbf{C} =
\begin{bmatrix}
0 & \mathbf{A}^* \\ \mathbf{A} & 0
\end{bmatrix}.
```

如果 $\sigma$ 是 $\mathbf{A}$ 的一个奇异值，那么 $\sigma$ 和 $-\sigma$ 都是 $\mathbf{C}$ 的特征值，相应的特征向量可直接给出一个左奇异向量和一个右奇异向量（见 @problem-svd-svdtoevd）。软件在计算 SVD 时会隐式利用这一联系。

## 如何理解 SVD

$\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^*$ 还可以写成

$$
\mathbf{A}\mathbf{V}=\mathbf{U}\mathbf{S}.
$$

按列来看，这个等式表示

```{math}
:label: svdcolumns
\mathbf{A} \mathbf{v}_{k} = \sigma_k \mathbf{u}_{k}, \qquad k=1,\ldots,r=\min\{m,n\}.
```

换句话说，$\mathbf{A}$ 将每个右奇异向量映射为其对应左奇异向量的一个倍数；缩放因子的绝对值就是相应的奇异值。

SVD 和 EVD 都用一些特殊向量和少数几个标量来描述矩阵。{numref}`tab-evdsvd` 总结了二者的主要区别。SVD 不再要求定义域和像空间使用同一组基——毕竟，这两个空间甚至可能维数不同——但因此可以在两个空间中都获得正交性。

:::{table} EVD 与 SVD 的比较
:label: tab-evdsvd
:align: center

| EVD | SVD |
|:---:|:---:|
| 对大多数方阵都存在 | 对所有矩形矩阵和方阵都存在 |
| $\mathbf{A}\mathbf{x}_k = \lambda_k \mathbf{x}_k$ | $\mathbf{A} \mathbf{v}_k = \sigma_k \mathbf{u}_k$ |
| $\mathbf{A}$ 的定义域与值域使用同一组基 | 使用两组正交归一基 |
| 可能条件较差 | 条件极佳 |

:::

## 薄形式

```{index} ! singular value decomposition; thin form
```

在 {numref}`section-leastsq-qr` 中，我们看到矩阵的 QR 分解有**完整形式**和**薄形式**之分。SVD 也有类似的情形。

设 $\mathbf{A}$ 为 $m\times n$ 矩阵，其中 $m > n$，并设 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^*$ 为其 SVD。由于 $\mathbf{S}$ 是对角矩阵，其最后 $m-n$ 行全为零。因此

```{math}
:numbered: false
\begin{align*}
  \mathbf{U} \mathbf{S} & =
  \begin{bmatrix}
    \mathbf{u}_1 & \cdots & \mathbf{u}_n & \mathbf{u}_{n+1} & \cdots & \mathbf{u}_m
  \end{bmatrix}
  \begin{bmatrix}
    \sigma_1 & &  \\
    & \ddots &  \\
    & & \sigma_n \\
    & & \\
    & \boldsymbol{0} & \\
    & &
  \end{bmatrix} \\
  &=
  \begin{bmatrix}
    \mathbf{u}_1 & \cdots & \mathbf{u}_n
  \end{bmatrix}
  \begin{bmatrix}
    \sigma_1 & &  \\
    & \ddots &  \\
    & & \sigma_n
  \end{bmatrix} = \hat{\mathbf{U}} \hat{\mathbf{S}},
\end{align*}
```

```{index}  ONC matrix
```

其中，$\hat{\mathbf{U}}$ 为 $m\times n$ 矩阵，$\hat{\mathbf{S}}$ 为 $n\times n$ 矩阵。由此可定义**薄 SVD**

```{math}
:label: thinSVD
\mathbf{A}=\hat{\mathbf{U}}\hat{\mathbf{S}}\mathbf{V}^*,
```

其中，$\hat{\mathbf{S}}$ 是方形对角矩阵，而 $\hat{\mathbf{U}}$ 的列正交归一（ONC），但它不是方阵。

因此，略去细节后，一个高于宽度的矩阵的完整 SVD 可写成

```{math}
\rule{1cm}{2.4cm} \; \raisebox{11mm}{=} \; \rule{2.4cm}{2.4cm} \; \raisebox{11mm}{$\centerdot$} \; \rule{1cm}{2.4cm}\; \raisebox{11mm}{$\centerdot$} \; \rule[6mm]{1cm}{1cm}\quad 
```

而薄 SVD 则可写成

```{math}
\rule{1cm}{2.4cm} \; \raisebox{11mm}{=} \; \rule{1cm}{2.4cm} \; \raisebox{11mm}{$\centerdot$} \; \rule[6mm]{1cm}{1cm} \; \raisebox{11mm}{$\centerdot$} \; \rule[6mm]{1cm}{1cm}
```

::::{prf:example}
已知 {numref}`例 {number} <example-svd-vector>` 的完整 SVD，其对应的薄 SVD 为

```{math}
\begin{bmatrix} 3 \\ 4 \end{bmatrix}
= \left(\frac{1}{5} \begin{bmatrix}
  3 \\ 4 
\end{bmatrix}\, \right) \cdot \begin{bmatrix}
  5 
\end{bmatrix}\cdot \begin{bmatrix}
  1
\end{bmatrix}.
```

::::

薄形式保留了 SVD 中关于 $\mathbf{A}$ 的全部信息；这个分解仍是一个等式，而不是近似。当 $m \gg n$ 时，薄形式在计算上更合适，因为它所需的存储空间远小于完整 SVD。对于列数多于行数的矩阵，可以对 $\mathbf{A}^*$ 的薄 SVD 取伴随，从而得到其薄形式。

## SVD 与 2-范数

如下定理所述，SVD 与 2-范数密切相关。

```{index} norm; matrix
```

::::{prf:theorem} SVD 的性质
:label: theorem-svdprops
设 $\mathbf{A}\in\mathbb{C}^{m\times n}$ 的 SVD 为 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^*$，且满足 {eq}`svdorder`。那么：

1. 2-范数满足

    ```{math}
    :label: svdnorm
    \| \mathbf{A} \|_2 = \sigma_1.
    ```

2. $\mathbf{A}$ 的秩等于非零奇异值的个数。

3. 令 $r=\min\{m,n\}$。则

    ```{math}
    :label: svdcond
    \kappa_2(\mathbf{A}) = \|\mathbf{A}\|_2\|\mathbf{A}^+\|_2 = \frac{\sigma_1}{\sigma_r},
    ```

    其中，若出现除以零的情况，则 $\mathbf{A}$ 不满秩。
::::

结论 {eq}`svdnorm` 可以用向量微积分证明。当 $m=n$ 时，$\mathbf{A}$ 满秩等价于 $\mathbf{A}$ 可逆。通常用奇异值分解计算矩阵的 2-范数和条件数。

::::{prf:example} 奇异值分解的性质
:label: demo-svd-props

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-svd-props-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-svd-props-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-svd-props-python
:::
```` 
`````

::::

## 习题

``````{exercise}
:label: problem-svd-def
✍ 下面的每个分解在代数上都成立。记号 $\mathbf{I}_n$ 表示 $n\times n$ 单位矩阵。请逐一判断它是否为奇异值分解。若是，请写出 $\sigma_1$、$\mathbf{u}_1$ 和 $\mathbf{v}_1$；若不是，请指出它不满足哪些必要性质。

**(a)** 
$\begin{bmatrix}
0 & 0 \\ 0 & -1
\end{bmatrix} = \begin{bmatrix}
0 & 1 \\ 1 & 0 
\end{bmatrix} \begin{bmatrix}
1 & 0 \\ 0 & 0
\end{bmatrix} \begin{bmatrix}
0 & 1 \\ -1 & 0 
\end{bmatrix}$

**(b)** 
$\begin{bmatrix}
0 & 0 \\ 0 & -1
\end{bmatrix} =
\mathbf{I}_2 \begin{bmatrix}
0 & 0 \\ 0 & -1
\end{bmatrix}
\mathbf{I}_2$

**(c)**
$\begin{bmatrix}
1 & 0\\ 0 & \sqrt{2}\\ 1 & 0
\end{bmatrix} = \begin{bmatrix}
\alpha & 0 & -\alpha \\ 0 & 1 & 0 \\ \alpha & 0 & -\alpha 
\end{bmatrix}  \begin{bmatrix}
\sqrt{2} & 0 \\ 0 & \sqrt{2} \\ 0 & 0 
\end{bmatrix}  \begin{bmatrix}
0 & 1 \\ 1 & 0 
\end{bmatrix}, \quad \alpha=1/\sqrt{2}$

**(d)**
$\begin{bmatrix}
\sqrt{2} & \sqrt{2}\\ -1 & 1\\ 0 & 0
\end{bmatrix} =
\mathbf{I}_3  \begin{bmatrix}
2 & 0 \\ 0 & \sqrt{2} \\ 0 & 0 
\end{bmatrix}  \begin{bmatrix}
\alpha & \alpha \\ -\alpha & \alpha 
\end{bmatrix}, \quad \alpha=1/\sqrt{2}$
``````

``````{exercise}
:label: problem-svd-ATA
✍ 应用 @theorem-svd-ATA 求 $\mathbf{A}=\displaystyle \begin{bmatrix} 1 & 0 \\ 0 & 0 \\ 0 & 1 \\ -1 & -1 \end{bmatrix}.$ 的奇异值。
``````

``````{exercise}
:label: problem-svd-vandermonde
⌨ 设 `x` 是由 1000 个等距点组成的向量，这些点位于 0 和 1 之间。假设 $\mathbf{A}_n$ 是一个 $1000\times n$ 矩阵，其第 $(i,j)$ 个元素为 $x_i^{j-1}$，其中 $j=1,\ldots,n$。

**(a)** 打印出 $\mathbf{A}_1$、$\mathbf{A}_2$ 和 $\mathbf{A}_3$ 的奇异值。

**(b)** 绘制 $\mathbf{A}_{40}$ 的奇异值的半对数图。 

**(c)** 将 `x` 的元素转换为单精度后，重复 (b) 部分。

**(d)** 看过 (c) 小题的图后，你怀疑 (b) 小题中的哪些奇异值可能有误？
``````

``````{exercise}
:label: problem-svd-image
⌨ 参见 @demo-insight-image，了解如何获取“狒狒”测试图像。绘制灰度强度值矩阵的奇异值对数—线性散点图。（在各种图像中，这类图的形状都惊人地相似。） 
``````

``````{exercise}
:label: problem-svd-square
✍ 证明：对于实方阵 $\mathbf{A}$，有 $\| \mathbf{A} \|_2=\| \mathbf{A}^T \|_2$。
``````

``````{exercise}
:label: problem-svd-cond
✍ 为了证明 @theorem-svdprops 中的 {eq}`svdcond`，证明 $\twonorm{\mathbf{A}^+} = \sigma_n^{-1}$。为简单起见，假设 $m\ge n$，且 $\mathbf{A}$ 的秩为 $n$。
``````

``````{exercise}
:label: problem-svd-pinv
✍ 设 $\mathbf{A}\in\real^{m\times n}$，其中 $m>n$，且其薄 SVD 为 $\mathbf{A}=\hat{\mathbf{U}}\hat{\mathbf{S}}\mathbf{V}^T$。假设所有奇异值均非零。证明矩阵 $\mathbf{A}\mathbf{A}^{+}$ 等于 $\hat{\mathbf{U}}\hat{\mathbf{U}}^T$，其中 $\mathbf{A}^{+}$ 是 @pinv 中给出的 $\mathbf{A}$ 的{term}`伪逆`。（推导时务必注意矩阵的尺寸。）
``````

``````

``````{exercise}
:label: problem-svd-rectcond
✍ 在 {eq}`rectcond` 中，我们将矩形矩阵的 2-范数条件数定义为 $\kappa(\mathbf{A})=\|\mathbf{A}\|\cdot \|\mathbf{A}^{+}\|$，并声称（在实数情形下）$\kappa(\mathbf{A}^*\mathbf{A})=\kappa(\mathbf{A})^2$。请利用奇异值分解证明这一结论。
``````

``````{exercise}
:label: problem-svd-AAT
✍ 证明：对任意 $m\times n$ 矩阵 $\mathbf{A}$，其每个奇异值的平方都是矩阵 $\mathbf{A}\mathbf{A}^*$ 的一个特征值。（请分别考虑 $m<n$ 和 $m\ge n$ 两种情形。）
``````

``````{exercise}
:label: problem-svd-proof
✍ 本题将展示如何在实数情形下证明 {eq}`svdnorm`。

**(a)** 用拉格朗日乘数法证明：在满足 $\|\mathbf{x}\|_2^2=1$ 的向量中，任何使 $\|\mathbf{A}\mathbf{x}\|_2^2$ 取得最大值的向量，都是 $\mathbf{A}^T\mathbf{A}$ 的特征向量。下面这个事实会对你有所帮助：若 $\mathbf{B}$ 是任意对称矩阵，则标量函数 $\mathbf{x}^T\mathbf{B}\mathbf{x}$ 关于 $\mathbf{x}$ 的梯度为 $2\mathbf{B}\mathbf{x}$。

**(b)** 利用 (a) 的结果证明实矩阵满足 {eq}`svdnorm`。 
``````

``````{exercise}
:label: problem-svd-svdtoevd
✍ 设 $\mathbf{A}\in\real^{n \times n}$，并按 {eq}`svdaugment` 定义 $\mathbf{C}$。 

**(a)** 设 $\mathbf{v}=\begin{bmatrix} \mathbf{x} \\ \mathbf{y} \end{bmatrix}$，将分块方程 $\mathbf{C}\mathbf{v} = \lambda \mathbf{v}$ 写成两个分别包含 $\mathbf{x}$ 和 $\mathbf{y}$ 的方程。

**(b)** 设 $\sigma_k$ 是 $\mathbf{A}$ 的一个奇异值。用奇异向量 $\mathbf{u}_k$ 和 $\mathbf{v}_k$ 定义 $\mathbf{x}$ 和 $\mathbf{y}$，证明 $\sigma_k$ 和 $-\sigma_k$ 都是 $\mathbf{C}$ 的特征值。
``````
