---
numbering:
  enumerator: 8.6.%s
---
(section-krylov-minrescg)=

# MINRES 与共轭梯度法

```{index} symmetric matrix
```

我们此前见过，某些矩阵性质有助于求解线性代数问题。其中最重要的性质之一是 $\mathbf{A}^*=\mathbf{A}$，即 $\mathbf{A}$ 是厄米矩阵。Arnoldi 迭代在这种情形下有一个特别有用的特化版本。本节介绍由此得到的算法，但不详细讲解，也不展示具体实现。

## Lanczos 迭代

从 {eq}`arnoldimat` 出发，在等式两边左乘 $\mathbf{Q}_m^*$，得到

```{math}
\mathbf{Q}_m^* \mathbf{A} \mathbf{Q}_m = \mathbf{Q}_m^* \mathbf{Q}_{m+1} \mathbf{H}_m = \tilde{\mathbf{H}}_m,
```

其中，$\tilde{\mathbf{H}}_m$ 是 $\mathbf{H}_m$ 的前 $m$ 行。如果 $\mathbf{A}$ 是厄米矩阵，那么这个等式左侧的矩阵也是厄米矩阵，因此 $\tilde{\mathbf{H}}_m$ 也是厄米矩阵。但它同时还是上 Hessenberg 矩阵，也就是说，当 $i > j+1$ 时，其 $(i,j)$ 元素为零。由对称性可知，当 $j > i+1$ 时，元素也为零。

::::{prf:observation}
对于厄米矩阵（或实对称矩阵），Arnoldi 迭代生成的上 Hessenberg 矩阵 $\mathbf{H}_m$ 是三对角矩阵。
::::

现在，Arnoldi 迭代中的等式 {eq}`arnoldivec` 可简化为一个短得多的表达式：

```{index} Arnoldi iteration, ! Lanczos iteration
```

```{math}
:label: lanczos
\mathbf{A} \mathbf{q}_m = H_{m-1,m} \,\mathbf{q}_{m-1} + H_{mm} \,\mathbf{q}_m + H_{m+1,m}\,\mathbf{q}_{m+1}.
```

与推导 Arnoldi 迭代时一样，给定前 $m$ 个向量后，我们可以先求出 $\mathbf{H}$ 第 $m$ 列的元素，再求出 $\mathbf{q}_{m+1}$。由此得到的过程称为 **Lanczos 迭代**。它最重要的实际优势是：Arnoldi 需要 $O(m)$ 步才能利用已有向量求出 $\mathbf{q}_{m+1}$，而 Lanczos 只需 $O(1)$ 步，因此对称矩阵不需要重启。[^lanczos]

[^lanczos]: 原则上，Lanczos 迭代的实现只比 Arnoldi 迭代略有不同；但要保证数值稳定，还需要额外的分析和工作。这里不介绍具体细节。

## MINRES

```{index} GMRES; relationship to MINRES, ! MINRES
```

当 $\mathbf{A}$ 为厄米矩阵，且 Arnoldi 迭代化为 Lanczos 迭代时，与 GMRES 对应的方法称为 **MINRES**。和 GMRES 一样，MINRES 在不断扩大的 Krylov 子空间中最小化残差 $\|\mathbf{b}-\mathbf{A}\mathbf{x}\|$。

与 GMRES 相比，MINRES 的理论分析也更容易处理。下面的结果依赖一些较深的逼近理论。回顾一下：厄米矩阵的特征值都是实数。

::::{prf:theorem} MINRES 的收敛（不定情形）
:label: theorem-minrescg-indefinite
设 $\mathbf{A}$ 为可逆的不定厄米矩阵。将其特征值分为正特征值集合 $\Lambda_+$ 和负特征值集合 $\Lambda_-$，并定义

$$
\kappa_+ = \frac{ \max_{\lambda \in \Lambda_+}  |\lambda| }{ \min_{\lambda \in \Lambda_+}  |\lambda| }, \qquad
\kappa_- = \frac{ \max_{\lambda \in \Lambda_-}  |\lambda| }{ \min_{\lambda \in \Lambda_-}  |\lambda| }.
$$

那么，$\mathbf{x}_m$（MINRES 的第 $m$ 个解的估计）满足

```{math}
:label: minres-conv
\frac{\|\mathbf{r}_m\|_2}{\|\mathbf{b}\|_2} \le  \left( \frac{\sqrt{\kappa_+\kappa_-} - 1}{\sqrt{\kappa_+\kappa_-} + 1} \right)^{\lfloor m/2\rfloor},
```

其中，$\lfloor m/2\rfloor$ 表示将 $m/2$ 向下取整。
::::

```{index} convergence rate; linear
```

如下一定理所示，定矩阵的误差界更好。残差上界 {eq}`minres-conv` 呈线性收敛。随着乘积 $\kappa_+\kappa_-$ 增大，收敛因子趋近于 1。因此，如果存在接近原点的特征值（相对于最大特征值而言），预期收敛会更慢。

::::{prf:example}
设 $\mathbf{A}$ 的 $\kappa_+=60$、$\kappa_-=15$。若要保证相对残差至少缩小到 $10^{-3}$，则需要

$$
\left( \frac{\sqrt{900} - 1}{\sqrt{900} + 1} \right)^{\lfloor m/2\rfloor} \le 10^{-3},
$$

$$
 {\lfloor m/2\rfloor} \log_{10} \left( \frac{29}{31} \right) \le -3,
$$

$$
m  \ge  2 \lceil \frac{3}{\log_{10}(31/29)} \rceil = 208.
$$

由于定理给出的是上界，MINRES 可能收敛得更快。我们只能断定，迭代 208 次肯定足够。
::::

::::{prf:example} MINRES
:label: demo-minrescg-indefinite

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-minrescg-indefinite-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-minrescg-indefinite-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-minrescg-indefinite-python
:::
````
`````

::::

## 共轭梯度法

除了对称性，还要求正定性，由此便得到求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的一种或许最著名的 Krylov 子空间方法，称为**共轭梯度法**。

现在假设 $\mathbf{A}$ 是厄米正定（HPD）矩阵。那么 $\mathbf{A}$ 存在 Cholesky 分解；在复数情形下，分解为 $\mathbf{A}=\mathbf{R}^*\mathbf{R}$。因此，对任意向量 $\mathbf{u}$，

$$
\mathbf{u}^*\mathbf{A}\mathbf{u} = (\mathbf{R}\mathbf{u})^*(\mathbf{R}\mathbf{u})=\|\mathbf{R} \mathbf{u}\|^2,
$$

该式非负，且仅当 $\mathbf{u}=\boldsymbol{0}$ 时为零，前提是 $\mathbf{A}$（因而 $\mathbf{R}$）非奇异。因此，我们可以定义一个相对于 $\mathbf{A}$ 的特殊向量范数：

```{math}
:label: Anorm
\| \mathbf{u} \|_{\mathbf{A}} = \left( \mathbf{u}^*\mathbf{A}\mathbf{u} \right)^{1/2}.
```

```{index} ! conjugate gradients, symmetric positive definite matrix
```

:::{prf:definition} 共轭梯度法（CG）
:label: definition-cg
对每个 $m=1,2,3,\ldots$，在 Krylov 子空间 $\mathcal{K}_m$ 中选取 $\mathbf{u}$，使 $\|\mathbf{u}-\mathbf{x}\|_{\mathbf{A}}$ 最小，并将所得向量记为 $\mathbf{x}_m$。
:::

## 收敛

```{index} condition number; of a matrix
```

CG 和 MINRES 的收敛取决于 $\mathbf{A}$ 的特征值。在 HPD 情形下，特征值均为实数且为正，并且等于奇异值。因此，条件数 $\kappa$ 等于最大特征值与最小特征值之比。下面的定理表明，MINRES 和 CG 的收敛情况并无太大差别。

::::{prf:theorem} MINRES 和 CG 的收敛（定 definite 情形）
:label: theorem-minrescg-converge
设 $\mathbf{A}$ 是实对称正定（SPD）矩阵，其 2-范数条件数为 $\kappa$。对 MINRES，定义 $R(m)=\|\mathbf{r}_m\|_2/\|\mathbf{b}\|_2$；对 CG，定义 $R(m)=\|\mathbf{x}_m-\mathbf{x}\|_{\mathbf{A}}/\|\mathbf{x}\|_{\mathbf{A}}$，
其中 $\mathbf{r}_m$ 和 $\mathbf{x}_m$ 分别是与子空间 $\mathcal{K}_m$ 对应的残差和解的近似。则

```{math}
:label: cgconv
R(m) \le  2\, \left( \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \right)^m.
```

::::

@theorem-minrescg-converge 对 MINRES 和 CG 的收敛作了类似的刻画，二者的区别仅在于衡量指标：前者看残差，后者看误差的 $\mathbf{A}$-范数。尽管这两个量并不相同，但在实际应用中，未必能发现哪一种方法始终占优。

与不定情形下的 MINRES 一样，在正定情形中，条件数越大，收敛越慢。具体来说，要使 {eq}`cgconv` 中的误差界小于某个数 $\epsilon$，需要满足

```{math}
:numbered: false
\begin{gather*}
  2 \left( \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \right)^m \approx \epsilon, \\
  m \log \left( \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1} \right)
  \approx \log\Bigl( \frac{\epsilon}{2} \Bigr).
\end{gather*}
```

我们估计

```{math}
:numbered: false
\begin{align*}
   \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}
 &=  (1 - \kappa^{-1/2}\,) (1 + \kappa^{-1/2}\,)^{-1}\\
 &= (1 - \kappa^{-1/2}\,)  (1 - \kappa^{-1/2} + \kappa^{-1} + \cdots)\\
 &= 1 - 2\kappa^{-1/2} + O(\kappa^{-1}) \quad \text{ as $\kappa
   \rightarrow \infty$.}
\end{align*}
```

利用泰勒展开 $\log(1+x) = x - (x^2/2) + \cdots$，最后得到

```{math}
\begin{gather*}
  2 m \kappa^{-1/2} \approx -\log\Bigl( \frac{\epsilon}{2} \Bigr),
  \text{ or }
  m = O(\sqrt{\kappa}),
\end{gather*}
```

可据此估算达到给定精度所需的迭代次数。

:::{prf:observation}
经验上，MINRES 或 CG 收敛所需的迭代次数为 $O(\sqrt{\kappa})$，其中 $\kappa$ 是条件数。
:::

不过，当 $\kappa$ 很大时，这个估计就不再适用。

::::{prf:example} MINRES 和 CG 的收敛
:label: demo-minrescg-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-minrescg-converge-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-minrescg-converge-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-minrescg-converge-python
:::
````
`````

::::

## 习题

``````{exercise}
:label: problem-minrescg-guarantee
✍ 对以下各小题，给定矩阵 $\mathbf{A}$ 的特征值。假设用 MINRES 求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$。选用 {eq}`minres-conv` 或 {eq}`cgconv` 中更合适的一个，确定 $m$ 的下界，以保证残差范数至少缩小 $10^{-4}$ 倍。 

**(a)** $-100,-99,\ldots,-1,1,2,\ldots,100$

**(b)** $-100,1,2,\ldots,100$

**(c)** $1,2,\ldots,100$
``````

``````{exercise}
:label: problem-minrescg-indefinite
⌨ 设 $\mathbf{b}$ 是一个长度为 202 的随机单位向量。定义一个对角矩阵，其对角元 $d_k$ 为
\begin{align*}
d_k &= -200 + 1.95k, \quad k=0,1,\ldots,100, \\
d_{k+101} &= 10 + 0.9k, \quad k=0,1,\ldots,100.
\end{align*}

**(a)** 用 MINRES 求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$，迭代 120 次。计算所得解的相对误差，并在对数—线性坐标下绘制残差范数随 $m$ 变化的曲线。

**(b)** 在图中添加表示上界 {eq}`minres-conv` 的直线。（忽略指数中的舍入。）这条直线应始终严格位于误差曲线上方，或与其重合。
``````

``````{exercise}
:label: problem-minrescg-definite
⌨ 设 $\mathbf{b}$ 是一个长度为 501 的随机单位向量。定义一个稀疏对角矩阵 $\mathbf{A}$，其对角元 $d_k$ 为
\begin{align*}
d_k &= 4 + k\cdot\frac{9996}{500}, \quad k=0,1,\ldots,500.
\end{align*}

**(a)** 用 MINRES 求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$，迭代 100 次。计算所得解的相对范数，并绘制残差范数随 $m$ 变化的曲线。

**(b)** 在图中添加表示上界 {eq}`cgconv` 的直线。这条直线应始终严格位于收敛曲线上方，或与其重合。

**(c)** 添加 `cg` 迭代 100 次所得的收敛曲线。
``````

``````{exercise}
:label: problem-minrescg-conditioning
✍ 设一族 SPD 矩阵 $\mathbf{A}$ 由参数 $t$ 确定，且当 $t\to\infty$ 时，这些矩阵的条件数按 $O(t^2)$ 的量级增长。已知当 $t=200$ 时，CG 迭代 60 次可使某个线性系统的误差达到一定的缩减程度。估算当 $t=300$ 时，CG 需要迭代多少次才能达到相同的精度。
``````

``````{exercise}
:label: problem-minrescg-minimize
✍ 给定实对称矩阵 $n\times n$ 矩阵 $\mathbf{A}$ 和向量 $\mathbf{b}=\mathbf{A}\mathbf{x}$，定义标量值函数

```{math}
\varphi(\mathbf{u}) = \mathbf{u}^T \mathbf{A} \mathbf{u} - 2 \mathbf{u}^T \mathbf{b}, \qquad \mathbf{u}\in\real^n.
```

**(a)** 展开并化简表达式 $\varphi(\mathbf{x}+\mathbf{v})-\varphi(\mathbf{x})$，注意 $\mathbf{A}\mathbf{x}=\mathbf{b}$。

**(b)** 利用 (a) 的结果，证明若 $\mathbf{A}$ 是 SPD 矩阵，则 $\varphi$ 在 $\mathbf{x}$ 处取得全局最小值。

**(c)** 证明对任意向量 $\mathbf{u}$，$\|\mathbf{u}-\mathbf{x}\|_{\mathbf{A}}^2-\varphi(\mathbf{u})$ 是常数。

**(d)** 利用 (c) 的结果，证明 CG 在 Krylov 子空间上最小化 $\varphi(\mathbf{u})$。
``````

```{index} Helmholtz equation
```

``````{exercise}
:label: problem-minrescg-helmholtz
⌨  令 $n=50$。将矩阵 $\mathbf{A}_k$ 定义为 `FNC.poisson(n)` 减去 $k^2$ 倍的 $n^2\times n^2$ 单位矩阵，并将向量 $\mathbf{b}$ 定义为由 $n^2$ 个 $-1$ 组成的向量。线性系统 $\mathbf{A}_k\mathbf{x}=\mathbf{b}$ 来自单一频率 $k$ 下描述波传播的 [亥姆霍兹方程](wiki:Helmholtz_equation)。

**(a)** 对 $k=1.3$ 时的亥姆霍兹方程组分别应用 MINRES 和 CG 求解，直到相对残差容差达到 $10^{-5}$。将两种方法的收敛曲线绘制在同一张图中。

**(b)** 对 $k=8$ 重复 (a)。 

**(c)** 对 (b) 中的矩阵使用 `eigs`，证明该矩阵是不定的。（提示：使用额外参数求实部最小和最大的特征值。）这有助于解释为什么该矩阵对应的 CG 收敛曲线看起来颇为奇怪。
``````
