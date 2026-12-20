---
numbering:
  enumerator: 8.3.%s
---
(section-krylov-inviter)=

# 逆迭代

幂迭代只能求出主特征值。下面我们将说明，只要初始估计足够准确，就可以调整幂迭代来求出任意特征值。只需用到一些简单的线性代数。

::::{prf:theorem}
设 $\mathbf{A}$ 是一个 $n\times n$ 矩阵，其特征值为 $\lambda_1,\ldots,\lambda_n$（可能有重根），$s$ 是一个复数。则：

1. 矩阵 $\mathbf{A}-s\mathbf{I}$ 的特征值为 $\lambda_1-s,\ldots,\lambda_n-s$。
2. 若 $s$ 不是 $\mathbf{A}$ 的特征值，则矩阵 $(\mathbf{A}-s\mathbf{I})^{-1}$ 的特征值为 $(\lambda_1-s)^{-1},\ldots,(\lambda_n-s)^{-1}$。
3. 前两部分中各特征值对应的特征向量，与 $\mathbf{A}$ 的特征向量相同。
::::

::::{prf:proof}
:enumerated: false

由等式 $\mathbf{A}\mathbf{v}=\lambda \mathbf{v}$ 可得 $(\mathbf{A}-s\mathbf{I})\mathbf{v} = \mathbf{A}\mathbf{v} - s\mathbf{I}\mathbf{v} = \lambda\mathbf{v} - s\mathbf{v} = (\lambda-s)\mathbf{v}$。这就证明了定理的第一部分，以及第三部分的一半。

至于其余部分，由假设可知 $(\mathbf{A}-s\mathbf{I})$ 非奇异，因此 $(\mathbf{A}-s\mathbf{I})\mathbf{v} = (\lambda-s) \mathbf{v}$ 蕴含 $\mathbf{v} = (\lambda-s)^{-1} (\mathbf{A}-s\mathbf{I}) \mathbf{v}$，也就是 $ (\lambda-s)^{-1} \mathbf{v} =(\mathbf{A}-s\mathbf{I})^{-1} \mathbf{v}$。
::::

先考虑定理第 2 部分中 $s=0$ 的情形，并假设 $\mathbf{A}$ 有一个*最小*特征值 $\lambda_1$，满足

```{math}
|\lambda_n| \ge |\lambda_{n-1}| \ge \cdots > |\lambda_1|.
```

显然，

```{math}
|\lambda_1^{-1}| > |\lambda_{2}^{-1}| \ge \cdots \ge |\lambda_n^{-1}|,
```

```{index} eigenvalue; dominant
```

并且 $\mathbf{A}^{-1}$ 的{term}`主特征值`为 $\lambda_1^{-1}$。因此，可以对 $\mathbf{A}^{-1}$ 使用幂迭代，求出 $\mathbf{A}$ 中离零最近的特征值。对于非零的 $s$，我们则假设存在一种排列顺序

```{math}
:label: shiftorder
|\lambda_n-s| \ge \cdots \ge |\lambda_2-s|  > |\lambda_1-s|.
```

由此可得

```{math}
|\lambda_1-s|^{-1} > |\lambda_{2}-s|^{-1} \ge \cdots \ge |\lambda_n-s|^{-1},
```

对矩阵 $(\mathbf{A}-s\mathbf{I})^{-1}$ 进行幂迭代，会收敛到 $(\lambda_1-s)^{-1}$，再由此即可求出 $\lambda_1$。

## 算法

若直接应用 @definition-poweriteration，就会包含以下步骤：

```{math}
:label: shiftinvstepbad
\mathbf{y}_k = (\mathbf{A}-s\mathbf{I})^{-1} \mathbf{x}_k.
```

不过，和往常一样，我们不想显式求出矩阵的逆。相反，应将这一步实现为求解一个线性方程组。

```{index} ! inverse iteration
```

```{index} see: shifted inverse iteration; inverse iteration
```

::::{prf:definition} 逆迭代
:label: definition-inviter
给定矩阵 $\mathbf{A}$ 和位移 $s$：

1. 选取 $\mathbf{x}_1$，使得 $\twonorm{\mathbf{x}_1} = 1$。
2. 对 $k=1,2,\ldots$，

    a. 求解 $\mathbf{y}_k$，使其满足
    :::{math}
    :label: shiftinvstep
    (\mathbf{A}-s\mathbf{I}) \mathbf{y}_k =\mathbf{x}_k.
    :::

    b. 令 $\beta_k = s + \dfrac{1}{\mathbf{x}_k^* \mathbf{y}_k}$。 

    c. 令 $\mathbf{x}_{k+1} = {\mathbf{y}_k} / {\twonorm{\mathbf{y}_k}}.$

返回 $\beta_1,\beta_2,\ldots$ 作为特征值估计，返回 $\mathbf{x}_1,\mathbf{x}_2,\ldots$ 作为相应的特征向量估计。
::::

:::{note}
在 @definition-poweriteration 中，我们用 $\mathbf{x}_k^* \mathbf{y}_k$ 估计 $\mathbf{A}$ 的主导特征值。这里，这个比值估计的是 $(\lambda_1-s)^{-1}$；解出 $\lambda_1$ 后，便得到 @definition-inviter 中的 $\beta_k$。
:::

逆迭代的每一步都需要求解一个系数矩阵为 $\mathbf{B}=\mathbf{A}-s\mathbf{I}$ 的线性方程组。我们稍后会介绍可用于求解这类方程组的方法。这里，我们采用（稀疏）PLU 分解，并希望一切顺利。由于矩阵 $\mathbf{B}$ 不变，所有迭代只需进行一次分解。具体细节见 {numref}`函数 {number} <function-inviter>`。

``````{prf:algorithm} inviter
:label: function-inviter

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-inviter-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-inviter-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-inviter-python
:::
````
`````
``````

## 收敛速度

收敛是线性的，其收敛速度可通过将 @theorem-poweriterconv 中的 $\mathbf{A}$ 换成 $(\mathbf{A}-s\mathbf{I})^{-1}$ 得到。按 {eq}`shiftorder` 中的顺序排列特征值，一般情形下有

```{math}
:label: inviterconv
\frac{\abs{\beta_{k+1} - \lambda_1}}{\abs{\beta_{k} - \lambda_1}} \rightarrow
\abs{\frac{  \lambda_1 - s } {\lambda_2 - s}}\quad \text{ as } \quad k\rightarrow \infty,
```

在厄米情形下，则有

```{math}
:label: inviterconvherm
\frac{\abs{\beta_{k+1} - \lambda_1}}{\abs{\beta_{k} - \lambda_1}} \rightarrow
\abs{\frac{  \lambda_1 - s } {\lambda_2 - s}}^2  \quad \text{ as } \quad k\rightarrow \infty.
```

因此，当位移 $s$ 接近目标特征值时，收敛最快——具体来说，$s$ 与该特征值的距离要远小于它与任何其他特征值的距离。

::::{prf:example} 逆迭代的收敛
:label: demo-inviter-conv

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-inviter-conv-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-inviter-conv-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-inviter-conv-python
:::
```` 
`````

::::

## 瑞利商迭代

@definition-inviter 中有一个显而易见的正反馈机会。位移越接近真实特征值，逆迭代的收敛速度就越快；而算法又会不断改进特征值估计！每次迭代后将位移更新为 $s=\beta_k$，就能大幅加快收敛。请在 @problem-inviter-dynamicshift 中实现这一算法。

```{index} convergence rate; quadratic
```

若按特征值与 $s$ 的距离排序，那么（渐近地）一次逆迭代会使误差缩小为原来的 $|\lambda_1-s|/|\lambda_2-s|$。当 $s \to\lambda_1$ 时，分母的变化可以忽略。因此，如果某一步的误差 $\abs{\lambda_1-s}$ 约为 $\epsilon$，那么下一次估计的误差就会缩小 $O(\epsilon)$ 倍，变为 $O(\epsilon^2)$。也就是说，此时每一步都会使误差平方，这就是 {term}`二次收敛`。

::::{prf:example} 动态位移策略
:label: demo-inviter-accel

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-inviter-accel-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-inviter-accel-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-inviter-accel-python
:::
```` 
`````

::::

这种改进需要付出代价。每次迭代都要解线性方程组，其系数矩阵 $(\mathbf{A}-s\mathbf{I})$ 也随之改变。这意味着我们不能再为整个迭代过程只做一次 LU 分解。不过，收敛速度的提升通常值得付出这一代价。

在实际应用中，幂迭代和逆迭代的效果不如 `eigs` 所用的算法；本章后续内容将介绍这些算法背后的数学原理。不过，逆迭代可以用来根据特征值估计求出特征向量估计。

## 习题

``````{exercise}
:label: problem-inviter-convergence
⌨  对给定的矩阵和位移，使用 {numref}`函数 {number} <function-inviter>` 进行 10 次迭代。将所得结果与 {eq}`inviterconv` 给出的收敛情况进行定量比较。

**(a)**  $\mathbf{A} = \begin{bmatrix}
1.1 & 1 \\
0 & 2.1
\end{bmatrix}, \; s = 1 \qquad $
**(b)** $\mathbf{A} = \begin{bmatrix}
1.1 & 1 \\
0 & 2.1
\end{bmatrix}, \; s = 2\qquad $

**(c)** $\mathbf{A} = \begin{bmatrix}
1.1 & 1 \\
0 & 2.1
\end{bmatrix}, \; s = 1.6\qquad $
**(d)** $\mathbf{A} = \begin{bmatrix}
2 & 1 \\
1 & 0
\end{bmatrix}, \; s = -0.33 \qquad$

**(e)** $\mathbf{A} = \begin{bmatrix}
6 & 5 & 4 \\
5 & 4 & 3 \\
4 & 3 & 2
\end{bmatrix}, \;  s = 0.1 $
``````

``````{exercise}
:label: problem-inviter-shift
✍ 设 $\mathbf{A} = \displaystyle \begin{bmatrix} 1.1 & 1 \\ 0 & 2.1 \end{bmatrix}.$ 给定初始向量 $\mathbf{x}_1=[1,1]$，求下列位移对应的向量 $\mathbf{x}_2$。

**(a)** $s=1\quad$ **(b)** $s=2\quad$ **(c)** $s=1.6$
``````

``````{exercise}
:label: problem-inviter-imaginary
✍ 为什么对矩阵 $\displaystyle \begin{bmatrix} 0 & 1 \\ -1 & 0 \end{bmatrix}$ 使用不带位移的逆迭代不是个好主意？取位移 $s=-1$ 能改善情况吗？
``````

``````{exercise}
:label: problem-inviter-illconditioned
✍ 当位移 $s$ 非常接近矩阵 $\mathbf{A}$ 的某个特征值时，矩阵 $\mathbf{A}-s\mathbf{I}$ 就接近奇异矩阵。此时，{eq}`shiftinvstep` 是一个系数矩阵病态的线性方程组，因此数值求解得到的 $\mathbf{y}_k$ 应该会有很大的误差。不过，误差大多沿着我们要找的特征向量方向。下面这个简单例子说明了这一点。

证明矩阵 $\displaystyle \begin{bmatrix} 1 & 1 \\ 0 & 0 \end{bmatrix}$ 的特征值为零，对应的特征向量为 $\mathbf{v}=[-1,1]^T$。假设这个矩阵受到微小扰动，变为 $\displaystyle \mathbf{A} = \begin{bmatrix} 1 & 1 \\ 0 & \epsilon \end{bmatrix}$，并且在 {eq}`shiftinvstep` 中取 $\mathbf{x}_k=[1,1]$。证明将 $\mathbf{y}_k$ 除以其无穷范数进行归一化后，所得向量与 $\mathbf{v}$ 的某个倍数相差不超过 $\epsilon$。
``````

% must stay as #5

``````{exercise}
:label: problem-inviter-lumpmembrane
⌨ （续 @problem-power-lumpmembraneeig.）本题讨论由整数 $n$ 确定的稀疏矩阵 `FNC.poisson(n)`，其大小为 $n^2\times n^2$。该矩阵表示一个集总模型：一张边缘固定的正方形薄膜振动。


**(a)** $\mathbf{A}$ 中最接近零的特征值，近似等于薄膜振动频率的平方。使用 `eigs` 求 $n=10,15,20,25$ 时最接近零的特征值 $\lambda_m$。

**(b)** 对 (a) 中的每个 $n$，使用零位移执行 {numref}`函数 {number} <function-inviter>` 的 50 步迭代。在同一张图上用半对数坐标绘出四条收敛曲线 $|\beta_k-\lambda_m|$。

**(c)** 令 `v` 为 $n=25$ 时 {numref}`函数 {number} <function-inviter>` 求得的特征向量（第二个输出）。将 `v` 重塑为一个 $n\times n$ 矩阵，并绘制该振型的曲面图。
``````

% must remain as number 6

``````{exercise}
:label: problem-inviter-dynamicshift
⌨ 本题探讨瑞利商迭代的应用。

**(a)** 修改 {numref}`函数 {number} <function-inviter>`，使位移 $s$ 的值每次都更新为向量 $\beta$ 中最近计算出的值。注意，矩阵 `B` 也必须在每次迭代时更新，因此不能只进行一次 LU 分解。

**(b)** 定义一个 $100\times 100$ 矩阵：主对角线上的元素为 $k^2$（$k=1,\ldots,100$），第一超对角线上的元素为在 0 与 1 之间均匀分布的随机数。（由于该矩阵是三角矩阵，对角线元素就是它的特征值。）取初始位移 $s=920$，执行瑞利商迭代。确定迭代求得的是哪个特征值，并列表给出误差的 `log10` 值随迭代次数的变化。（由于迭代具有二次收敛性，这些值应当近似每次加倍，直至达到机器精度。）

**(c)** 选取另一个初始位移，重复 (b)。
``````
