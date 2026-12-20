---
numbering:
  enumerator: 3.4.%s
---
(section-leastsq-house)=

# 计算 QR 分解

```{index} orthogonal matrix
```

我们可以像计算 LU 分解那样，利用外积公式 {eq}`matrixouter` 计算薄 QR 分解。不过，为了稳定地计算该分解，更好的策略是使用正交矩阵，逐列将下三角部分的元素消为零。根据 @theorem-qr-orthogmatrix，正交矩阵的乘积仍然是正交矩阵。

## Householder 反射

我们将使用一种特殊的正交矩阵。

```{index} ! Householder reflector, orthogonal matrix
```

::::{prf:definition} Householder 反射矩阵
:label: definition-hhreflect
**Householder 反射矩阵**是具有下列形式的矩阵：

```{math}
:label: hhreflect
  \mathbf{P} = \mathbf{I} - 2 \mathbf{v} \mathbf{v}^T,
```

其中，$\mathbf{v}$ 是任意的单位向量（按 2-范数计）。
::::

在 @problem-house-reflector 中，我们将要求你证明这样的 $\mathbf{P}$ 必定是正交矩阵。注意，对于任意维数适当的向量 $\mathbf{x}$，

```{math}
:label: hhapply
  \mathbf{P}\mathbf{x} = \mathbf{x} - 2 \mathbf{v} (\mathbf{v}^T\mathbf{x}).
```

{numref}`fig-hhreflect` 示意了为什么称 $\mathbf{P}$ 为反射矩阵。

```{figure} figures/hhreflect.svg
:name: fig-hhreflect
Householder 反射矩阵。由于 $\mathbf{v}$ 是单位向量，$\mathbf{v}^T\mathbf{x}$ 是 $\mathbf{x}$ 在 $\mathbf{v}$ 方向上的分量。因此，减去 $(\mathbf{v}^T\mathbf{x})\mathbf{v}$，就相当于将 $\mathbf{x}$ 投影到与 $\mathbf{v}$ 正交的超平面上。若再多减去一倍，就会得到 $\mathbf{x}$ 关于该超平面的反射。
```

给定向量 $\mathbf{z}$，我们可以选取 $\mathbf{v}$，使得 $\mathbf{P}$ 将 $\mathbf{z}$ 反射到 $x_1$ 轴上——也就是说，使 $\mathbf{P}\mathbf{z}$ 只有第一个元素非零。由于正交矩阵保持 2-范数不变，必有

```{math}
:label: hhgoal
\mathbf{P}\mathbf{z} =
\begin{bmatrix}
\pm \| \mathbf{z} \|\\0 \\ \vdots \\ 0
\end{bmatrix} = \pm \| \mathbf{z} \| \mathbf{e}_1.
```

（回忆一下，$\mathbf{e}_k$ 是单位矩阵的第 $k$ 列。）上面的讨论中我们选取正号；但重要的计算细节请参见 {numref}`Function {number} <function-qrfact>` 和 @problem-house-sign。令

```{math}
:label: hhvector
  \mathbf{w} = \| \mathbf{z} \| \mathbf{e}_1-\mathbf{z}, \quad \mathbf{v} = \frac{\mathbf{w}}{\|\mathbf{w}\|}.
```

如果结果发现 $\mathbf{w}=\boldsymbol{0}$，那么 $\mathbf{z}$ 已经具有目标形式，我们可以取 $\mathbf{P}=\mathbf{I}$。否则，有以下结论。

````{prf:theorem} Householder 反射
:label: theorem-hhreflect
设 $\mathbf{v}$ 由 {eq}`hhvector` 定义，$\mathbf{P}$ 由 {eq}`hhreflect` 给出。那么 $\mathbf{P}$ 是对称正交矩阵，并且 $\mathbf{P}\mathbf{z}=\| \mathbf{z} \|\mathbf{e}_1$。
````

````{prf:proof}
:enumerated: false

对称性和正交性的证明留作 @problem-house-reflector。为证明最后一个结论，我们利用 {eq}`hhapply` 计算
  
```{math}
\mathbf{P}\mathbf{z} = \mathbf{z} - 2 \frac{\mathbf{w}^T \mathbf{z}}{\mathbf{w}^T\mathbf{w}} \mathbf{w}.
```

由于 $\mathbf{e}_1^T\mathbf{z}=z_1$，
  
```{math}
\begin{split}
    \mathbf{w}^T\mathbf{w} &= \| \mathbf{z} \|^2 - 2 \| \mathbf{z} \| z_1 + \mathbf{z}^T\mathbf{z}
    = 2\| \mathbf{z} \|(\| \mathbf{z} \|-z_1),\\
    \mathbf{w}^T\mathbf{z} &= \| \mathbf{z} \|z_1 - \mathbf{z}^T\mathbf{z} = -\| \mathbf{z} \|\bigl(\| \mathbf{z} \|-z_1\bigr),
\end{split}
```

最后得到
  
```{math}
\mathbf{P}\mathbf{z} = \mathbf{z} - 2\cdot
\frac{-\| \mathbf{z} \| \bigl(\| \mathbf{z} \|-z_1\bigr)}{2\| \mathbf{z} \| \bigl(\| \mathbf{z} \|-z_1\bigr)} \mathbf{w}
= \mathbf{z} + \mathbf{w} = \| \mathbf{z} \|\mathbf{e}_1.
```
````

## 分解算法

```{index} matrix factorization; QR
```

QR 分解通过依次应用 Householder 反射来计算，每次在一列中引入零元素。我们先在 @demo-house-qr 中用一个小型数值例子展示这一过程。

::::{prf:example} Householder QR 分解
:label: demo-house-qr

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-house-qr-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-house-qr-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-house-qr-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ujr71idu&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_fgs2hckx%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

你或许会想知道，在 @demo-house-qr 中，$\mathbf{Q}$ 到哪里去了。每个 Householder 反射都是正交变换，但维数不够大。我们必须补上相应的块，才能在代数上表示前面的若干行保持不变这一事实。给定一个阶数为 $m-k+1$ 的方阵反射矩阵 $\mathbf{P}_k$，定义

```{math}
\mathbf{Q}_k =
\begin{bmatrix}
\mathbf{I}_{k-1} & \boldsymbol{0} \\ \boldsymbol{0} & \mathbf{P}_k
\end{bmatrix}.
```

容易证明，$\mathbf{Q}_k$ 也是正交矩阵。于是，该算法得到

```{math}
  \mathbf{Q}_n \mathbf{Q}_{n-1}\cdots \mathbf{Q}_1 \mathbf{A} = \mathbf{R}.
```

然而，$\mathbf{Q}_n \mathbf{Q}_{n-1}\cdots \mathbf{Q}_1$ 也是正交矩阵。我们在左侧乘以它的转置，得到 $\mathbf{A}=\mathbf{Q}\mathbf{R}$，其中 $\mathbf{Q} =  (\mathbf{Q}_n \mathbf{Q}_{n-1}\cdots \mathbf{Q}_1)^T$。我们甚至不必显式构造这些矩阵。记

```{math}
:label: hhbuildQ
\mathbf{Q}^T = \mathbf{Q}_n \mathbf{Q}_{n-1}\cdots \mathbf{Q}_1 = \mathbf{Q}_n \Bigl( \mathbf{Q}_{n-1}\bigl(\cdots (\mathbf{Q}_1\mathbf{I})\cdots\bigr)\Bigr),
```

我们可以从单位矩阵出发，逐步执行与作用于 $\mathbf{A}$ 时相同的行变换，从而构造 $\mathbf{Q}^T$。与显式构造各个 $\mathbf{Q}_k$ 矩阵相比，这个过程所需的内存少得多。

我们介绍的算法封装在 {numref}`Function {number} <function-qrfact>` 中。不过，算法还做了一项改进。如 {eq}`hhapply` 所示，将反射矩阵 $\mathbf{P}$ 作用于向量时，无须显式构造矩阵 $\mathbf{P}$。

``````{prf:algorithm} qrfact
:label: function-qrfact

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-qrfact-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-qrfact-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-qrfact-python
:::
````
`````
``````

## 无需显式形成 Q 的 QR 分解与最小二乘

在 @demo-qr-qrfact 中可以看到，Julia 的 `qr` 函数输出的 $\mathbf{Q}$ 并不是一个标准矩阵。原因在于，由方程 {eq}`lsqr` 可知，要解决线性最小二乘问题，我们只需利用 $\mathbf{Q}$ 计算 $\hat{\mathbf{Q}}^T\mathbf{b}$。再参照 {eq}`hhbuildQ` 和 {eq}`hhapply`，反射矩阵的特殊结构表明，为了完成这项计算，我们只需对构造出的每个 Householder 向量 $\mathbf{v}$ 执行类似 {numref}`Function {number} <function-qrfact>` 第 18 行和第 21 行的代码。

这一观察引出了 *无显式 $\mathbf{Q}$ 的 QR 分解*（Q-less QR factorization）的思想：整个或薄的 $\mathbf{Q}$ 矩阵都不会被显式计算。Julia 的 `qr` 使用的就是这种变体。在{numref}`函数 {number} <function-lsqrfact>`中，返回值 `Q` 是一种特殊类型，Julia 可以利用它高效地计算 `Q'*b`，从而求解最小二乘问题。

在@problem-house-flops中，你将推导无显式 $\mathbf{Q}$ 的分解的以下结果。

:::{prf:theorem}
:label: theorem-house-flops
利用 Householder 反射进行无显式 $\mathbf{Q}$ 的 QR 分解需要 $\sim(2mn^2-\frac{2}{3}n^3)$ 次浮点运算。
:::

@theorem-house-flops给出的浮点运算次数，决定了通过 QR 分解求解最小二乘问题的运行时间。与通过正规方程求解时@theorem-normaleqns-flops给出的运算次数相比，当 $m=n$ 时，两者的运算次数基本相同；但当 $m\gg n$ 时，QR 解法的代价约为其两倍。QR 解法的优点是稳定性更好；这里不讨论这一点。

## 习题

``````{exercise}
:label: problem-house-find
⌨ 求一个 Householder 反射矩阵 $\mathbf{P}$，使得

```{math}
:numbered: false
\mathbf{P}
\begin{bmatrix}
2 \\ 9 \\ -6
\end{bmatrix} =
\begin{bmatrix}
11\\0\\0
\end{bmatrix}.
```
``````

``````{exercise}
:label: problem-house-reflector
✍ 证明@theorem-hhreflect中尚未证明的结论，即 Householder 反射矩阵 $\mathbf{P}$ 是对称且正交的。
``````

``````{exercise}
:label: problem-house-negate
✍ 设 $\mathbf{P}$ 是{eq}`hhreflect`中的 Householder 反射矩阵。

**(a)** 求一个向量 $\mathbf{u}$，使得 $\mathbf{P}\mathbf{u} = -\mathbf{u}$。（{fig-hhreflect}或许能帮上忙。）

**(b)** 向量 $\mathbf{x}$ 满足 $\mathbf{P}\mathbf{x}=\mathbf{x}$ 的充要代数条件是什么？在 $n$ 维空间中，有多少个这样的线性无关向量？

``````

``````{exercise}
:label: problem-house-sign
✍ 在某些情况下，计算{eq}`hhvector`中的向量 $\mathbf{v}$ 会导致相减消去，这也是@function-qrfact中以特定方式计算 `w` 的原因。构造一个例子，说明使用{eq}`hhvector`会导致相减消去。
``````

``````{exercise}
:label: problem-house-square
✍ 假设用 QR 分解求解一个*方形*线性方程组 $\mathbf{A} \mathbf{x}=\mathbf{b}$，即令 $m=n$。

**(a)** 求出该算法的渐近浮点运算次数，并与 LU 分解算法进行比较。

**(b)** 证明在 2-范数下，$\kappa(\mathbf{A}) = \kappa(\mathbf{R})$。
``````

``````{exercise}
:label: problem-house-cond
✍ 证明当 $\mathbf{A}$ 不是方阵时，$\kappa_2(\mathbf{A})=\kappa_2(\mathbf{R})$。（注意！不能对 $\mathbf{A}$ 或 $\mathbf{R}$ 求逆。）
``````

``````{exercise}
:label: problem-house-givens
另一种通过正交变换在矩阵中引入零元素的算法是 *Givens 旋转*。给定一个二维向量 $[\alpha,\, \beta],$ 它定义一个角度 $\theta$，使得

```{math}
:numbered: false
\begin{bmatrix}
\cos(\theta) & \sin(\theta) \\ -\sin(\theta) & \cos(\theta)
\end{bmatrix}
\begin{bmatrix}
\alpha \\ \beta
\end{bmatrix}
=
\begin{bmatrix}
\sqrt{\alpha^2 + \beta^2} \\ 0
\end{bmatrix}.
```

**(a)** ✍ 给定 $\alpha$ 和 $\beta$，说明如何在不计算任何三角函数的情况下求出 $\cos \theta$ 和 $\sin \theta$。

**(b)** ⌨ 给定向量 $\mathbf{z}=[1\;2\;3\;4\;5]^T,$ 求一系列 Givens 旋转，将 $\mathbf{z}$ 变换为向量 $\| \mathbf{z} \|\mathbf{e}_1.$（提示：每次只能对两个元素进行运算，并从底部开始向上处理。）

``````

``````{exercise}
:label: problem-house-flops
✍ 分析 {numref}`Function {number} <function-qrfact>`（不包括更新 $\mathbf{Q}$ 的循环），推导 @theorem-house-flops 的结论。
``````

``````{exercise}
:label: problem-house-speed
✍ 假设当 $m$ 和 $n$ 趋于无穷时，$m=Kn$，其中 $K \ge 1$ 为常数。证明 @theorem-house-flops 和 @theorem-normaleqns-flops 的浮点运算次数之比在 $K=1$ 时为 1，并在 $K\to \infty$ 时趋近于 2。
``````
