---
numbering:
  enumerator: 7.4.%s
---
(section-matrixanaly-symm-eig)=

# 对称性与定性

```{index} symmetric matrix
```

正如我们在 {numref}`section-linsys-structure` 中看到的，对称性可以将 LU 分解简化为对称形式 $\mathbf{A}=\mathbf{L}\mathbf{D}\mathbf{L}^T$。特征值分解和奇异值分解也有重要的特殊形式。本节讨论复矩阵，因此我们关注满足 $\mathbf{A}^*=\mathbf{A}$ 的情形，也就是 $\mathbf{A}$ 为厄米矩阵的情形。不过，即使在复数情形下，我们也常常宽泛地用*对称性*来指代这一性质。本节中的所有结论都可以直接特化到实数情形。

## 正规性

现在设 $\mathbf{A}^*=\mathbf{A}$，且 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^*$ 是一个奇异值分解。由于 $\mathbf{S}$ 是实方阵，我们有

```{math}
\mathbf{A}^* = \mathbf{V} \mathbf{S}^* \mathbf{U}^* = \mathbf{V} \mathbf{S} \mathbf{U}^*,
```

于是很容易想当然地认为 $\mathbf{U}=\mathbf{V}$。所幸，这个结论几乎成立。下面的定理通常会在高等线性代数课程中证明。

```{index} normal matrix
```

````{prf:theorem} 谱分解
:label: theorem-symm-eig-spectral
若 $\mathbf{A}=\mathbf{A}^*$，则 $\mathbf{A}$ 可对角化为 $\mathbf{A}=\mathbf{V} \mathbf{D} \mathbf{V}^{-1}$，其中 $\mathbf{V}$ 是酉矩阵，$\mathbf{D}$ 是实对角矩阵。换句话说，$\mathbf{A}$ 是一个具有实特征值的 {term}`正规矩阵 <normal matrix>`。
````

厄米矩阵是正规矩阵，因此根据 {numref}`定理 {number} <theorem-bauer-fike>`，其特征值的条件数必为 1。这一性质使特征值成为厄米情形下稳健的计算目标。

:::{note}
{numref}`定理 {number} <theorem-symm-eig-spectral>` 的逆命题也成立：每个具有实特征值的正规矩阵都是厄米矩阵。@demo-evd-bauerfike 展示了这一点。
:::

对于厄米矩阵，特征值分解

$$
\mathbf{A}=\mathbf{V}\mathbf{D}\mathbf{V}^{-1}=\mathbf{V} \mathbf{D} \mathbf{V}^*,
$$

其中我们已经知道 $\mathbf{D}$ 是实矩阵，因此它几乎就是一个奇异值分解。

```{index} unitary matrix
```

````{prf:theorem}
若 $\mathbf{A}^*=\mathbf{A}$，且 $\mathbf{A}=\mathbf{V}\mathbf{D}\mathbf{V}^{-1}$ 是一个酉对角化，则
  
```{math}
:label: herm-svd
\mathbf{A} = (\mathbf{V}\mathbf{T})\cdot |\mathbf{D}|\cdot \mathbf{V}^*
```

是一个奇异值分解，其中 $|\mathbf{D}|$ 表示逐元素取绝对值，$\mathbf{T}$ 是对角矩阵，且对所有 $i$ 都有 $T_{ii}=\pm 1$。特别地，$\mathbf{A}$ 的特征值的绝对值就是 $\mathbf{A}$ 的奇异值。
````

::::{prf:proof}
:enumerated: false

对所有 $i$，令 $T_{ii}=\operatorname{sign}(D_{ii})$。于是 $\mathbf{T}^2=\mathbf{I}$，$|\mathbf{D}|=\mathbf{T}\mathbf{D}$，并且

$$
\mathbf{A}=\mathbf{V} \mathbf{D} \mathbf{V}^*=\mathbf{V} \mathbf{T}^2 \mathbf{D} \mathbf{V}^*=(\mathbf{V} \mathbf{T}) (\mathbf{T} \mathbf{D}) \mathbf{V}^*.
$$

又因为 $\mathbf{T}^* = \mathbf{T}$，所以 $\mathbf{T}$ 是酉矩阵，从而 $\mathbf{V}\mathbf{T}$ 也是酉矩阵。
::::

## 瑞利商

```{index} ! Rayleigh quotient
```

对于厄米矩阵 $\mathbf{A}$，数值 $\mathbf{x}^* \mathbf{A} \mathbf{x}$ 的作用很像标量二次项 $ax^2$。

````{prf:theorem}
:label: theorem-quadraticform
若 $\mathbf{A}^*=\mathbf{A}$，则对于任意维数相容的向量 $\mathbf{x}$，二次型 $\mathbf{x}^* \mathbf{A} \mathbf{x}$ 是实数。
````

::::{prf:proof}
:enumerated: false

各项的维数保证 $\mathbf{x}^* \mathbf{A} \mathbf{x}$ 是一个标量。因此，它的复共轭等于它自身的厄米转置，并且

```{math}
\begin{align*}
\overline{\mathbf{x}^* \mathbf{A} \mathbf{x}} & = (\mathbf{x}^* \mathbf{A} \mathbf{x})^* \\ 
& = \mathbf{x}^* \mathbf{A}^* (\mathbf{x}^*)^* \\ 
& = \mathbf{x}^* \mathbf{A} \mathbf{x},
\end{align*}
```

最后一步用到了已知的厄米性质。任何等于自身复共轭的复数都是实数，因此结论成立。
::::

::::{prf:definition}
:label: definition-rayleighquotient
给定厄米矩阵 $\mathbf{A}$ 和非零向量 $\mathbf{x}$，{term}`瑞利商`是函数

```{math}
:label: rayleigh
R_{\mathbf{A}}(\mathbf{x}) = \frac{ \mathbf{x}^* \mathbf{A} \mathbf{x}}{\mathbf{x}^* \mathbf{x}}.
```

::::

通过直接计算即可证明以下结论。

```{prf:theorem} 瑞利商
:label: theorem-rayleighquotient

若 $\mathbf{A}^*=\mathbf{A}$，$\mathbf{v}$ 是 $\mathbf{A}$ 的特征向量，且 $R_{\mathbf{A}}$ 是瑞利商，则：

1. $R_{\mathbf{A}}(\mathbf{v})=\lambda,$ 其中 $\lambda$ 是对应的特征值，并且
1. 梯度满足 $\nabla R_{\mathbf{A}}(\mathbf{v})=\boldsymbol{0}$.

``` 

根据 @theorem-rayleighquotient，瑞利商可以将对特征向量 $\mathbf{v}$ 的估计转化为对其特征值 $\lambda$ 的估计。具体来说，

```{math}
:label: rq-series
R_{\mathbf{A}}(\mathbf{v}+\delta\mathbf{z}) = \lambda + O(\delta^2),
```

当 $\delta \to 0$ 时。

::::{prf:example} 瑞利商
:label: demo-symm-eig-rayleigh

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-symm-eig-rayleigh-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-symm-eig-rayleigh-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-symm-eig-rayleigh-python
:::
```` 
`````

::::

## 正定、半正定与不定矩阵

```{index} symmetric positive definite matrix
```

```{index} see: hermitian positive definite matrix; symmetric positive definite matrix
```

在实数情形下，若对所有非零向量 $\mathbf{x}$ 都有 $\mathbf{x}^T \mathbf{A}\mathbf{x} > 0 $，我们就称对称矩阵 $\mathbf{A}$ 为 SPD 矩阵。复矩阵也有类似的定义。

::::{prf:definition} HPD 矩阵
:label: definition-HPDmatrix
{term}`HPD 矩阵`是一个 $n\times n$ 复矩阵 $\mathbf{A}$，它是厄米矩阵，并且满足

```{math}
:label: HPD-def
  \mathbf{x}^* \mathbf{A} \mathbf{x} > 0
```

对所有非零 $\mathbf{x}\in\mathbb{C}^n$ 都成立。

::::

:::{warning}
人们经常在不加“对称”或“厄米”修饰语的情况下使用“正定”一词。这会造成混淆，因为如果没有对称性，正定性就没什么用处；而人们通常认为这里默认包含对称性。
:::

将 HPD 性质与瑞利商结合起来，可以得到以下结论。

````{prf:theorem}
:label: theorem-symm-eig-hpd
若 $\mathbf{A}^*=\mathbf{A}$，则以下命题等价。

1. $\mathbf{A}$ 是 HPD 矩阵。
2. $\mathbf{A}$ 的特征值都是正数。
````

::::{prf:proof}
:enumerated: false

假设命题 1 成立。若 $\mathbf{A}\mathbf{x} = \lambda \mathbf{x}$ 是一个特征对，则由瑞利商可得

$$
\lambda = \frac{ \mathbf{x}^*\mathbf{A}\mathbf{x} }{\mathbf{x}^*\mathbf{x}} > 0.
$$

因此，命题 2 成立。反过来，假设命题 2 成立。于是，我们可以将 EVD 写成 $\mathbf{A}=\mathbf{V}\mathbf{S}^2\mathbf{V}^*$，其中 $S_{ii}$ 是特征值的正平方根。因此

$$
\mathbf{x}^*\mathbf{A}\mathbf{x} = \mathbf{x}^*\mathbf{V}\mathbf{S}^2\mathbf{V}^*\mathbf{x} = \twonorm{\mathbf{S}\mathbf{V}^*\mathbf{x}}^2 > 0,
$$

因为 $\mathbf{S}$ 和 $\mathbf{V}$ 都可逆。因此，命题 1 成立。
::::

根据 {numref}`定理 {number} <theorem-symm-eig-hpd>`，对于 HPD 矩阵，只要适当排列特征值，EVD $\mathbf{A}=\mathbf{V}\mathbf{D}\mathbf{V}^*$ 就满足 SVD 的全部要求。

```{note}
所有特征值均为负数的厄米矩阵称为**负定矩阵**；特征值有正有负的厄米矩阵称为**不定矩阵**。最后，如果一个或多个特征值为零，而其余特征值同号，则该矩阵为正或负**半定矩阵**。
```

## 练习

``````{exercise}
:label: problem-symmeig-definite
✍ 下面每一行都是一个厄米矩阵的 EVD。判断该矩阵是定矩阵、不定矩阵还是半定矩阵。然后判断给出的分解是否也是一个 SVD；如果不是，请修改它，求出一个 SVD。

**(a)** 
$\begin{bmatrix}
0 & 0 \\ 0 & -1
\end{bmatrix} =   \begin{bmatrix}
0 & 1 \\ 1 & 0
\end{bmatrix}  \begin{bmatrix}
-1 & 0 \\ 0 & 0
\end{bmatrix}  \begin{bmatrix}
0 & 1 \\ 1 & 0
\end{bmatrix}$

**(b)** 
$\begin{bmatrix}
4 & -2 \\ -2 & 1
\end{bmatrix} = \begin{bmatrix}
1 & -0.5 \\ -0.5 & -1
\end{bmatrix}  \begin{bmatrix}
5 & 0 \\ 0 & 0
\end{bmatrix}  \begin{bmatrix}
0.8 & -0.4 \\ -0.4 & -0.8
\end{bmatrix}$

**(c)**
$\begin{bmatrix}
-5 & 3\\ 3 & -5
\end{bmatrix} =  \begin{bmatrix}
\alpha & \alpha \\ \alpha & -\alpha
\end{bmatrix}  \begin{bmatrix}
-2 & 0 \\ 0 & -8
\end{bmatrix}  \begin{bmatrix}
\alpha & \alpha \\ \alpha & -\alpha
\end{bmatrix}, \quad\alpha=1/\sqrt{2}$
``````

``````{exercise}
:label: problem-symmeig-named
⌨ 下面的矩阵名称可在 Julia 的 `MatrixDepot`、MATLAB 的 `gallery` 和 Python 的 `rogues` 中找到。你需要相应调整语法。对每个矩阵，判断它是正定、负定、正半定、负半定还是不定。 

**(a)** `pei(5)` $ - 6 \mathbf{I}$

**(b)** `hilb(8)` $ - 2 \mathbf{I}$

**(c)** `dingdong(20)`

**(d)** `lehmer(100)`

**(e)** `fiedler(200)`
``````

``````{exercise}
:label: problem-symmeig-linearity
✍ 证明命题成立，或给出一个反例：如果 $\mathbf{A}$ 和 $\mathbf{B}$ 是大小相同的厄米矩阵，那么

$$
R_{\mathbf{A}+\mathbf{B}}(\mathbf{x}) = R_{\mathbf{A}}(\mathbf{x})+R_{\mathbf{B}}(\mathbf{x}).
$$
``````

```{index} field of values
```

``````{exercise}
:label: problem-symmeig-fov
⌨ 函数 $R_{\mathbf{A}}(\mathbf{x})$ 的值域是复平面的一个子集，称为矩阵 $\mathbf{A}$ 的*值域*或[数值域](wiki:Numerical_Range)。 

**(a)** 用 1000 个随机实向量，在矩阵的值域中绘制点 

```{math}
:numbered: false
\displaystyle  \begin{bmatrix}
1  &   0   & -2\\
0  &   2  &   0\\
-2   &  0 &    1
\end{bmatrix}.
```

你应当会得到 1000 个落在实轴上的点。

**(b)** 计算该矩阵的特征值。对照 (a) 中的图，猜测其精确值域是什么。
``````

``````{exercise}
:label: problem-symmeig-gradient
✍ 矩阵 $\mathbf{A}=\displaystyle \begin{bmatrix} 3 & -2 \\ -2 & 0 \end{bmatrix}$ 有一个特征向量 $[1,\, 2]$。

**(a)** 将 $R_{\mathbf{A}}(\mathbf{x})$ 对 $\mathbf{x}\in\real^2$ 显式写成 $x_1$ 和 $x_2$ 的函数。

**(b)** 求 $x_1=1$、$x_2=2$ 时的 $R_{\mathbf{A}}(\mathbf{x})$。

**(c)** 求任意 $\mathbf{x}$ 处的梯度向量 $\nabla R_{\mathbf{A}}(\mathbf{x})$。

**(d)** 证明当 $x_1=1$、$x_2=2$ 时，梯度向量为零。
``````

``````{exercise}
:label: problem-symmeig-skew
✍ *斜 Hermitian* 矩阵满足 $\mathbf{A}^*=-\mathbf{A}$。证明：若 $\mathbf{A}$ 是斜 Hermitian 矩阵，则 $R_{\mathbf{A}}$ 取纯虚值。
``````

``````{exercise}
:label: problem-symmeig-evd
⌨ 这在很大程度上要归功于 {numref}`定理 {number} <theorem-symm-eig-spectral>`：与一般矩阵相比，对称矩阵／Hermitian 矩阵的特征值问题在计算上更容易。

**(a)** 取一个 $1000\times 1000$ 的实随机矩阵 $\mathbf{A}$，并令 $\mathbf{S}=\mathbf{A}+\mathbf{A}^T$。分别计时，求出 $\mathbf{A}$ 和 $\mathbf{S}$ 的特征值。你应该会发现，计算 $\mathbf{S}$ 的特征值大约快一个数量级。

**(b)** 对 $n\times n$ 矩阵重复 (a) 中的实验，其中 $n=200,300,\ldots,1600$。在同一张双对数图上绘出两个矩阵的运行时间随 $n$ 变化的曲线。运行时间之比大致恒定，还是会随 $n$ 增大？
``````
