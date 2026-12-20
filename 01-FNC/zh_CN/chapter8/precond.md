---
numbering:
  enumerator: 8.8.%s
---
(section-krylov-precond)=

# 预条件

MINRES 和 CG（进而包括 GMRES）的一个重要特点是：随着矩阵条件数增大，Krylov 方法的收敛通常会变慢。即使条件数只是中等偏大，收敛也可能慢到无法实际使用。因此，这些方法通常会配合一种技术，以减小相关的条件数。

```{index} GMRES; preconditioning in, ! preconditioning
```

::::{prf:definition} 预条件器
:label: definition-preconditioner
给定线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$，{term}`预条件器`是一个矩阵 $\mathbf{M}$ 或等价的线性变换，它将方程组改写为

```{math}
:label: precond
(\mathbf{M}^{-1} \mathbf{A}) \mathbf{x} = \mathbf{M}^{-1}\mathbf{b}.
```

::::

更具体地说，{eq}`precond` 称为*左预条件*，这是最简单、最常用的一种预条件方式。

和往常一样，对于给定的 $\mathbf{M}$，我们不希望实际计算 $\mathbf{M}^{-1}$。相反，我们要处理的是系数矩阵为 $\mathbf{M}^{-1}\mathbf{A}$ 的线性方程组。在 Krylov 方法中，操作“令 $\mathbf{v}=\mathbf{A}\mathbf{u}$”变为以下两个步骤：

1. 令 $\mathbf{y}=\mathbf{A}\mathbf{u}$。
2. 求解 $\mathbf{M}\mathbf{v}=\mathbf{y}$，得到 $\mathbf{v}$。

```{index} sparse matrix, LU factorization
```

作为实现细节，通常会向 Krylov 求解器提供执行第 2 步的代码；如果给定矩阵 $\mathbf{M}$，默认做法是使用稀疏分解。

选择 $\mathbf{M}$ 时，需要权衡相互竞争的目标。一方面，我们希望在某种意义下 $\mathbf{M}^{-1}\mathbf{A}\approx \mathbf{I}$，因为这样 Krylov 迭代就容易求解 {eq}`precond`。因此，$\mathbf{M}\approx \mathbf{A}$。另一方面，我们希望求解方程组 $\mathbf{M}\mathbf{v}=\mathbf{y}$ 的速度足够快。

:::{prf:observation}
好的预条件，关键在于找到一个容易求逆（也就是能快速求解）的原矩阵近似。
:::

## 对角预条件

最简单的预条件器选择之一是对角矩阵 $\mathbf{M}$。它无疑满足易于求逆这一要求：求解 $\mathbf{M}\mathbf{v}=\mathbf{y}$ 只需令 $v_i=y_i/M_{ii}$。唯一的问题是，能否恰当地选取 $\mathbf{M}$，使得与 $\mathbf{A}$ 相比，$\mathbf{M}^{-1}\mathbf{A}$ 更适合用 Krylov 迭代求解。当 $\mathbf{A}$ 的各行尺度相差很大，或者 $\mathbf{A}$ 是对角占优矩阵时（见 {eq}`diag-dominant`），这种选择可能有效。

::::{prf:example} 对角预条件
:label: demo-precond-diagonal

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-precond-diagonal-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-precond-diagonal-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-precond-diagonal-python
:::
````
`````

::::

## 不完全分解

```{index} ! LU factorization; incomplete
```

另一种通用技术是**不完全 LU 分解**。对稀疏矩阵作精确分解通常会产生过多的填充，因此不完全 LU 会舍弃绝对值小于可调阈值的元素，以此放弃精确的因子。

::::{prf:example} 不完全 LU 预条件
:label: demo-precond-gmres

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-precond-gmres-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-precond-gmres-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-precond-gmres-python
:::
````
`````

::::

在实际应用中，良好的预条件往往与 Krylov 方法的具体选择同样重要，甚至更重要。不过，要实现有效的预条件，可能需要深入了解具体应用，这限制了我们进一步展开讨论。例如，线性方程组可能是某个连续数学模型的近似；此时，可以通过采用较粗略的近似形式来构造 $\mathbf{M}$。Krylov 方法为利用这类近似逆以及其他近似逆提供了自然途径。

## 练习

``````{exercise}
:label: problem-precond-spd
✍ 设 $\mathbf{M}=\mathbf{R}^T\mathbf{R}$。证明，$\mathbf{R}^{-T}\mathbf{A}\mathbf{R}^{-1}$ 的特征值与 $\mathbf{M}^{-1}\mathbf{A}$ 的特征值相同。（这一观察是 SPD 矩阵预条件变体的基础。）
``````

``````{exercise}
:label: problem-precond-ilu
⌨ `ilu` 返回的对象以便于进行稀疏三角求解的方式存储因子。可以通过以下方式取出因子本身：

```julia
iLU = ilu(A,τ=0.1)   # for example
L, U = I+iLU.L, iLU.U'
```

本题中，使用 `A = 1.5I + sprand(800,800,0.005)`。

**(a)** 对因子分解取 $\tau=0.3$，在并排的子图中绘制 $\mathbf{A}$ 和 $\mathbf{M}^{-1}\mathbf{A}$ 的复平面特征值图。这些图是否支持这样的说法：与 $\mathbf{A}$ 相比，$\mathbf{M}^{-1}\mathbf{A}$「更像」单位矩阵？（提示：矩阵规模足够小，可以转换为标准稠密形式，再使用 `eigvals`。）

**(b)** 对 $\tau=0.03$ 重做 (a)。此时的 $\mathbf{M}$ 比 (a) 中的更准确，还是更不准确？
``````

``````{exercise}
:label: problem-precond-surround
⌨（接续 @problem-gmres-surround。）令 $\mathbf{B}$ 为 `diagm(1:100)`，令 $\mathbf{I}$ 为 `I(100)`，并令 $\mathbf{Z}$ 为一个 $100\times 100$ 的零矩阵。定义

$$
\mathbf{A} = \begin{bmatrix}
\mathbf{B} & \mathbf{I} \\ \mathbf{Z} & -\mathbf{B}
\end{bmatrix}
$$ 

并令 $\mathbf{b}$ 为一个元素全为 1 的 200 维向量。矩阵 $\mathbf{A}$ 对 GMRES 来说很难处理。

**(a)** 设计一个对角预条件器 $\mathbf{M}$，使其所有对角元素均为 $1$ 或 $-1$，且 $\mathbf{M}^{-1}\mathbf{A}$ 的特征值全为正数。使用该预条件器运行不带重启的 `gmres`，容差设为 $10^{-10}$，迭代 100 次。绘制收敛曲线。

**(b)** 再设计一个对角预条件器，使 $\mathbf{M}^{-1}\mathbf{A}$ 的所有特征值均为 $1$，然后再次运行带预条件的 `gmres`。观察上需要迭代多少次才能收敛？
``````

``````{exercise}
:label: problem-precond-bai
⌨ 令 `A = matrixdepot("Bai/rdb2048")`，并令 `b` 为由 2048 个 1 组成的向量。以下各步均使用 GMRES，最多迭代 300 次，不进行重启，停止容差设为 $10^{-4}$。

**(a)** 计时不使用预条件器时 GMRES 求解所需的时间。验证算法是否收敛。 

**(b)** 说明对这个问题使用对角预条件器没有帮助。

**(c)** 将 $\tau$ 精确到两位有效数字，求出 iLU 中的一个取值，使预条件方法从有效且比 (a) 更快转变为无效。

``````
