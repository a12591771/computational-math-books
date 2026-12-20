---
numbering:
  enumerator: 8.5.%s
---
(section-krylov-gmres)=

# GMRES

Arnoldi 迭代最重要的用途是求解方阵线性系统 $\mathbf{A}\mathbf{x}=\mathbf{b}$，由此得到一种著名算法，称为 GMRES。[^gmres]

在 @demo-subspace-unstable 中，我们尝试用下面这个低维近似替代线性系统 $\mathbf{A}\mathbf{x}=\mathbf{b}$：

```{math}
\min_{\mathbf{x}\in \mathcal{K}_m} \|  \mathbf{A}\mathbf{x}-\mathbf{b}  \| = \min_{\mathbf{z}\in\mathbb{C}^m} \|   \mathbf{A}\mathbf{K}_m\mathbf{z}-\mathbf{b}  \|,
```

其中，$\mathbf{K}_m$ 是用 $\mathbf{A}$ 和种子向量 $\mathbf{b}$ 生成的 Krylov 矩阵。由于 $\mathbf{K}_m$ 的条件数很差，而且它不能为 $\mathcal{K}_m$ 提供数值上良好的基，因此这种方法不稳定。我们可以改用 Arnoldi 迭代生成的正交归一基 $\mathbf{Q}_m$。

(section-gmres-derivation)=

## 推导

在残差 $\mathbf{b} - \mathbf{A}\mathbf{x}$ 中令 $\mathbf{x}=\mathbf{Q}_m\mathbf{z}$，便可在 $\mathcal{K}_m$ 上最小化残差的范数：

```{math}
:label: gmresproblem
\min_{\mathbf{z}\in\mathbb{C}^m}\, \bigl\| \mathbf{A} \mathbf{Q}_m \mathbf{z} - \mathbf{b}  \bigr\|.
```

根据 Arnoldi 基本恒等式 {eq}`arnoldimat`，这等价于

```{math}
:label: gmresproblem1
\min_{\mathbf{z}\in\mathbb{C}^m}\, \bigl\| \mathbf{Q}_{m+1} \mathbf{H}_m\mathbf{z}-\mathbf{b} \bigr\|.
```

注意，$\mathbf{q}_1$ 是 $\mathbf{b}$ 的单位倍数，因此 $\mathbf{b} = \|\mathbf{b}\| \mathbf{Q}_{m+1}\mathbf{e}_1$。于是，{eq}`gmresproblem1` 可写为

```{math}
:label: gmresproblem2
\min_{\mathbf{z}\in\mathbb{C}^m}\, \bigl\| \mathbf{Q}_{m+1} (\mathbf{H}_m\mathbf{z}-\|\mathbf{b}\|\mathbf{e}_1) \bigr\|.
```

最小二乘问题 {eq}`gmresproblem`、{eq}`gmresproblem1` 和 {eq}`gmresproblem2` 的规模都是 $n\times m$。不过，对任意 $\mathbf{w}\in\mathbb{C}^{m+1}$，有

```{math}
  \|\mathbf{Q}_{m+1}\mathbf{w}\|^2 = \mathbf{w}^*\mathbf{Q}_{m+1}^*\mathbf{Q}_{m+1}\mathbf{w} = \mathbf{w}^*\mathbf{w} = \|\mathbf{w}\|^2.
```

该式中的第一个范数取自 $\mathbb{C}^n$，最后一个范数则取自维数小得多的空间 $\mathbb{C}^{m+1}$。因此，最小二乘问题 {eq}`gmresproblem2` 等价于

```{math}
:label: gmresproblemsmall
  \min_{\mathbf{z}\in\mathbb{C}^m}\, \bigl\| \mathbf{H}_m\mathbf{z}-\|\mathbf{b}\|\, \mathbf{e}_1 \bigr\|,
```

这个问题的规模为 $(m+1)\times m$。我们将该最小化问题的解记为 $\mathbf{z}_m$，于是 $\mathbf{x}_m=\mathbf{Q}_m \mathbf{z}_m$ 就是线性系统 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的第 $m$ 个近似解。

```{index} ! GMRES
```

::::{prf:algorithm} GMRES
给定 $n\times n$ 矩阵 $\mathbf{A}$ 和 $n$ 维向量 $\mathbf{b}$：

对 $m=1,2,\ldots$，令 $\mathbf{x}_m=\mathbf{Q}_m \mathbf{z}_m$，其中 $\mathbf{z}_m$ 是线性最小二乘问题 {eq}`gmresproblemsmall` 的解，$\mathbf{Q}_m,\mathbf{H}_m$ 则由 Arnoldi 迭代得到。

序列 $\mathbf{x}_m$ 收敛到 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的解。[^breakdown]
::::

在精确算术下，当 $m=n$ 时，GMRES 应当得到精确解；但我们的目标是充分减小残差，从而在某个 $m \ll n$ 时停止。

[^gmres]: GMRES 是 Generalized Minimum RESidual（广义最小残差）的缩写。我们将在 {numref}`section-krylov-minrescg` 中介绍它的前身 MINRES。

[^breakdown]: 对于少数特殊的*失效*情形，这个说法并不完全正确；此时 $\mathcal{K}_m$ 的秩小于 $m$。遇到这种情况，还需要采取一些额外步骤，这里不作讨论。

{numref}`函数 {number} <function-gmres>` 给出了 GMRES 的一个基本实现。

``````{prf:algorithm} GMRES
:label: function-gmres

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-gmres-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-gmres-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-gmres-python
:::
````
`````
``````

## 收敛性

在 @demo-subspace-unstable 中，我们尝试用 Krylov 矩阵实现 GMRES 的思想。残差范数起初有所减小，但由于该矩阵的条件很差，改进随后停滞。现在我们回到那个例子中的线性方程组，说明基于 Arnoldi 迭代的稳定实现能够继续减小残差，直到接近机器精度。

::::{prf:example} GMRES
:label: demo-gmres-intro

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-gmres-intro-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-gmres-intro-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-gmres-intro-python
:::
```` 
`````

::::

根据 @theorem-subspace-krylovmult，在 $\mathcal{K}_{m+1}$ 上最小化 $\|\mathbf{b}-\mathbf{A}\mathbf{x}\|$，其中也包括在其子集 $\mathcal{K}_m$ 上进行最小化。因此：

:::{prf:theorem} GMRES 的单调性
对于 GMRES 生成的近似解 $\mathbf{x}_m$，残差 $\mathbf{r}_m = \mathbf{b} - \mathbf{A}\mathbf{x}_m$ 的范数不会随着迭代进行而增大。
:::

```{index} convergence rate; linear
```

遗憾的是，要对 GMRES 的收敛作出其他明确判断并不容易。@demo-gmres-intro 展示了最规整的情形：误差基本上以线性速度收敛，直至达到机器精度的量级。不过，收敛过程也可能经历次线性和超线性收敛阶段。收敛性质在很大程度上取决于矩阵的特征值；下一节将更精确、详细地讨论这一点。

```{index} ! GMRES; restarting
```

(section-gmres-restart)=

## 重启

GMRES 在实际应用中的一个难点是，随着 Krylov 子空间的维数增大，矩阵 $\mathbf{H}_m$ 中需要计算的新元素也会增多，基向量总数也随之增加。因此，计算量和存储需求都随 $m$ 呈二次增长，在某些应用中可能变得难以承受。为此，GMRES 常采用**重启**策略。

设 $\hat{\mathbf{x}}$ 是方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的一个近似解。令 $\mathbf{x}=\mathbf{u}+\hat{\mathbf{x}}$，则有 $\mathbf{A}(\mathbf{u}+\hat{\mathbf{x}}) = \mathbf{b}$，也就是 $\mathbf{A}\mathbf{u} = \mathbf{b} - \mathbf{A}\hat{\mathbf{x}}$。因此，如果先求得一个近似解，再计算其残差 $\mathbf{r}=\mathbf{b} - \mathbf{A}\hat{\mathbf{x}}$，那么只需求解 $\mathbf{A}\mathbf{u} = \mathbf{r}$，就能得到对 $\hat{\mathbf{x}}$ 的修正。[^relativerestart]

[^relativerestart]: 新问题的求解精度应相对于 $\|\mathbf{b}\|$ 来衡量，*而不是*相对于 $\|\mathbf{r}\|$。

重启可以保证 GMRES 每次迭代的计算开销有固定上界，但这也要付出代价。虽然重启会保留前面迭代取得的进展，却会丢弃 Krylov 子空间中的信息，并从低维子空间重新开始残差最小化过程。这可能会显著减慢收敛，甚至导致收敛停滞。

::::{prf:example} 重启 GMRES
:label: demo-gmres-restart

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-gmres-restart-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-gmres-restart-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-gmres-restart-python
:::
```` 
`````

::::

重启在迭代次数与每次迭代的速度之间形成了折中。一般来说，几乎不可能预先判断某个问题的理想重启位置，因此只能凭经验选择，并寄希望于结果不错。

随着 GMRES/Arnoldi 迭代的推进，还有其他方法可以避免计算开销不断增加。较常用的三种变体简称为 CGS、BiCGSTAB 和 QMR。本书不介绍这些方法。

## 练习

``````{exercise}
:label: problem-gmres-permutation
✍（另见 @problem-subspace-permute。）考虑以下线性方程组：

$$
\mathbf{A}=\displaystyle 
\begin{bmatrix}
0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \\ 1 & 0 & 0 & 0
\end{bmatrix}, \qquad \mathbf{b}=\mathbf{e}_1.
$$

**(a)** 直接观察，求出精确解。

**(b)** 求 $m=1,2,3,4$ 时 GMRES 的近似解 $\mathbf{x}_m$。（不要尝试手算 Arnoldi 迭代。请改用 @gmresdef 中的结论，将问题化为一个易于处理的最小二乘问题。）
``````

``````{exercise}
:label: problem-gmres-polynomial
✍（续 @problem-subspace-matrixpolykrylov。）证明：若 $\mathbf{x}_m\in\mathcal{K}_m$，则残差 $\mathbf{b}-\mathbf{A}\mathbf{x}_m$ 等于 $q(\mathbf{A})\mathbf{b}$，其中 $q$ 是次数至多为 $m$ 且满足 $q(0)=1$ 的多项式。（这一事实是许多收敛性结论的关键。）
``````

``````{exercise}
:label: problem-gmres-finite
✍ 说明为什么在精确算术下，若 $\mathbf{K}_n$ 的秩为 $n$，那么对于一个 $n\times n$ 矩阵，GMRES 会在 $n$ 次迭代内收敛到真解。（提示：从算法的基本定义出发思考。） 
``````

``````{exercise}
:label: problem-gmres-tridiagonal
⌨ 设 $\mathbf{A}$ 为 $n\times n$ 三对角矩阵

$$
\begin{bmatrix}
-4 & 1      &        &        &   \\
1  & -4     & 1      &        &   \\
& \ddots & \ddots & \ddots &   \\
&        & 1      & -4     & 1 \\
&        &        & 1      & -4 
\end{bmatrix}
$$

且 $n$ 维向量 $\mathbf{b}$ 的各元素为 $b_i=i/n$。取 $n=8,16,32,64$，运行 {numref}`函数 {number} <function-gmres>`，迭代 $m=n/2$ 次。在同一张半对数图上绘出所有情形下的 $\|\mathbf{r}_k\|/\|\mathbf{b}\|$。GMRES 的收敛速率看起来如何随 $n$ 变化？  
``````

% must stay as #5

``````{exercise}
:label: problem-gmres-surround
⌨  本练习将展示矩阵的特征值可能对 GMRES 的收敛产生显著影响。设 

$$
\mathbf{B}=
\begin{bmatrix}
1 & & & \\
& 2 & & \\
& & \ddots & \\
& & & 100
\end{bmatrix},
$$ 

令 $\mathbf{I}$ 为 $100\times 100$ 单位矩阵，$\mathbf{Z}$ 为 $100\times 100$ 零矩阵。另设 $\mathbf{b}$ 为一个元素全为 1 的 $200\times 1$ 向量。你将使用带重启的 GMRES，如 @demo-gmres-restart 中所示（即不是本书中的 `gmres` 版本）。

**(a)** 设 $\mathbf{A} = \begin{bmatrix} \mathbf{B} & \mathbf{I} \\ \mathbf{Z} & \mathbf{B} \end{bmatrix}.$ 它的特征值是什么？（此处无需计算机。）使用 `gmres`，取容差 $10^{-10}$，不重启，迭代 100 次，并绘制残差收敛图。 

**(b)** 每迭代 20 次重启，重复 (a)。 

**(c)** 现在设 $\mathbf{A} = \begin{bmatrix} \mathbf{B} & \mathbf{I} \\ \mathbf{Z} & -\mathbf{B} \end{bmatrix}.$ 它的特征值是什么？重复 (a)。哪个矩阵对 GMRES 来说更难处理？（注意：尽管这个矩阵是三角矩阵，GMRES 却无法利用这一事实。）
``````

``````{exercise}
:label: problem-gmres-lumpmembrane
⌨（承接 @problem-inviter-lumpmembrane。）我们再次考虑由 `FNC.poisson(n)` 定义的 $n^2\times n^2$ 稀疏矩阵。方程 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的解可解释为集中质量膜在载荷 $\mathbf{b}$ 作用下的挠度。

**(a)** 取 $n=10,15,20,25$，令 $\mathbf{b}$ 为由 $n^2$ 个 1 组成的向量，并应用 {numref}`函数 {number} <function-gmres>` 迭代 50 次。在同一张半对数图上绘出四条收敛曲线 $\|\mathbf{r}_m\|/\|\mathbf{b}\|$。

**(b)** 对于 $n=25$ 的情形，将 `x` 重排为一个 25×25 矩阵后绘制其曲面图。图形在物理上应当合理（不过对于加权膜来说会上下颠倒）。
``````
