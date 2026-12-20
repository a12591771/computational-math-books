---
numbering:
  enumerator: 13.3.%s
---

(section-twodim-laplace)=

# 拉普拉斯方程与泊松方程

考虑热方程 $u_t=u_{xx}+u_{yy}$。经过很长时间后，温度分布将不再变化。这个稳态解必满足偏微分方程 $u_{xx}+u_{yy}=0$，这就是第三个也是最后一个典型偏微分方程。

```{index} ! Laplace equation, ! Poisson equation
```

::::{prf:definition} 拉普拉斯方程与泊松方程
:label: definition-laplace
二维的 {term}`泊松方程` 是

```{math}
:label: poispde
u_{xx} + u_{yy} = f(x, y).
```

它的常见记法是 $\Delta u = f$，其中 $\Delta$ 称为**拉普拉斯算子**。

函数 $f$ 有时称为*强迫函数*。如果 $f$ 恒为零，那么 {eq}`poispde` 就是 {term}`拉普拉斯方程`。
::::

```{index} elliptic PDE
```

拉普拉斯方程/泊松方程是**椭圆型偏微分方程**的典型例子，也是二阶线性偏微分方程的第三类、最后一类。我们已经见过抛物型（即扩散）和双曲型（平流与波动）的例子。

```{note}
变量名可以任意选取，不过，在 @poispde 中使用 $x$ 和 $y$，符合椭圆型偏微分方程通常描述不随时间变化的现象这一事实。它们常用于描述长期的稳态行为。
```

要完整确定一个问题，必须为拉普拉斯方程或泊松方程补充边界条件。这里我们只考虑整个边界上的狄利克雷条件 $u(x,y)=g(x,y)$。

## Sylvester 方程

设未知解在矩形网格上的取值组成矩阵 $\mathbf{U}=\mtx(u)$，并设二阶导数的有限差分矩阵或谱微分矩阵为 $\mathbf{D}_{xx}$ 和 $\mathbf{D}_{yy}$，则泊松方程 {eq}`poispde` 化为离散方程

```{math}
:label: poissylvester
   \mathbf{D}_{xx}\mathbf{U} + \mathbf{U} \mathbf{D}_{yy}^T = \mathbf{F},
```

```{index} ! Sylvester equation
```

其中 $\mathbf{F}=\mtx(f)$。方程 {eq}`poissylvester` 的未知矩阵 $\mathbf{U}$ 在不同项中分别从左侧和右侧与矩阵相乘，这类方程称为 **Sylvester 方程**。我们将介绍一种新的矩阵运算来求解它。

```{index} ! Kronecker product
```

::::{prf:definition} Kronecker 积
:label: definition-kron
设 $\mathbf{A}$ 为 $m\times n$ 矩阵，$\mathbf{B}$ 为 $p\times q$ 矩阵。**Kronecker 积** $\mathbf{A}\otimes \mathbf{B}$ 是一个 $mp\times nq$ 矩阵，其定义如下：

```{math}
:label: krondef
    \mathbf{A}\otimes \mathbf{B} =
    \begin{bmatrix}
    A_{11} \mathbf{B} & A_{12}\mathbf{B} & \cdots & A_{1n}\mathbf{B} \\
    A_{21} \mathbf{B} & A_{22}\mathbf{B} & \cdots & A_{2n}\mathbf{B} \\
    \vdots & \vdots &  & \vdots \\
    A_{m1} \mathbf{B} & A_{m2}\mathbf{B} & \cdots & A_{mn}\mathbf{B}
    \end{bmatrix}.
```

::::

::::{prf:example} Kronecker 积
:label: demo-laplace-kron

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-laplace-kron-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-laplace-kron-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-laplace-kron-python
:::
````
`````

::::

Kronecker 积满足若干看起来很自然的恒等式：

::::{prf:theorem} Kronecker 积恒等式
:label: theorem-laplace-kron
对于其中非 Kronecker 运算都有定义的矩阵，以下恒等式成立。

1. $\mathbf{A}\otimes (\mathbf{B} + \mathbf{C})   = \mathbf{A}\otimes \mathbf{B} + \mathbf{A}\otimes \mathbf{C}$
2. $(\mathbf{A} + \mathbf{B}) \otimes \mathbf{C}   = \mathbf{A}\otimes \mathbf{C} + \mathbf{B}\otimes \mathbf{C}$
3. $(\mathbf{A} \otimes \mathbf{B}) \otimes \mathbf{C}   =  \mathbf{A} \otimes (\mathbf{B} \otimes \mathbf{C})$
4. $(\mathbf{A} \otimes \mathbf{B})^T  =  \mathbf{A}^T \otimes \mathbf{B}^T$
5. $(\mathbf{A} \otimes \mathbf{B})^{-1}  =  \mathbf{A}^{-1} \otimes \mathbf{B}^{-1}$
6. $(\mathbf{A} \otimes \mathbf{B})(\mathbf{C}\otimes \mathbf{D})  =  (\mathbf{A}\mathbf{C}) \otimes (\mathbf{B}\mathbf{D})$

对于 {numref}`定义 {number} <definition-diffadv-vec>` 中定义的 vec 运算以及尺寸相容的矩阵，有：

```{math}
:label: vecidentity
\operatorname{vec}(\mathbf{A}\mathbf{B}\mathbf{C}^T) = ({\mathbf{C}}\otimes {\mathbf{A}})\operatorname{vec}(\mathbf{B}).
```

::::

::::{prf:proof}
:enumerated: false

（证明略。）这些结论都可归结为代数运算。例如，对于第 5 条，令 $\mathbf{Z}=\mathbf{A}^{-1}$。于是

```{math}
:numbered: false
\begin{split}
\bigl(\mathbf{A} & \otimes \mathbf{B}\bigr) \bigl(\mathbf{A}^{-1} \otimes \mathbf{B}^{-1}\bigr) \\ 
    &=     \begin{bmatrix}
    A_{11} \mathbf{B} & A_{12}\mathbf{B} & \cdots & A_{1n}\mathbf{B} \\
    A_{21} \mathbf{B} & A_{22}\mathbf{B} & \cdots & A_{2n}\mathbf{B} \\
    \vdots & \vdots &  & \vdots \\
    A_{n1} \mathbf{B} & A_{n2}\mathbf{B} & \cdots & A_{n n}\mathbf{B}
    \end{bmatrix} \,     \begin{bmatrix}
    Z_{11} \mathbf{B}^{-1} & Z_{12}\mathbf{B}^{-1} & \cdots & Z_{1n}\mathbf{B}^{-1} \\
    Z_{21} \mathbf{B}^{-1} & Z_{22}\mathbf{B}^{-1} & \cdots & Z_{2n}\mathbf{B}^{-1} \\
    \vdots & \vdots &  & \vdots \\
    Z_{n1} \mathbf{B}^{-1} & Z_{n2}\mathbf{B}^{-1} & \cdots & Z_{n n}\mathbf{B}^{-1}
    \end{bmatrix}  \\[1ex]
  &= \begin{bmatrix}
    (A_{11} Z_{11} + \cdots +  A_{1n}Z_{n1})\mathbf{I}_n & \cdots & (A_{11} Z_{1n} + \cdots +  A_{1n}Z_{n n})\mathbf{I}_n \\
    \vdots &  & \vdots \\
    (A_{n1} Z_{11} + \cdots +  A_{n n}Z_{n1})\mathbf{I}_n & \cdots & (A_{n1} Z_{1n} + \cdots +  A_{n n}Z_{n n})\mathbf{I}_n
    \end{bmatrix} \\[1ex] 
    & = (\mathbf{A}\mathbf{Z}) \otimes \mathbf{I}_n \\ & = \mathbf{I}_{n^2}.
\end{split}
```

::::

## 将 Poisson 方程写成线性系统

我们可以利用 {eq}`vecidentity`，将离散 Poisson 方程的 Sylvester 形式 {eq}`poissylvester` 写成普通线性系统。首先，在 {eq}`poissylvester` 两侧补上单位矩阵，

$$
\mathbf{D}_{xx}\mathbf{U} \mathbf{I}_{y} + \mathbf{I}_{x} \mathbf{U} \mathbf{D}_{yy}^T = \mathbf{F},
$$

其中，$\mathbf{I}_{x}$ 和 $\mathbf{I}_{y}$ 分别是 $(m+1)\times (m+1)$ 和 $(n+1)\times (n+1)$ 的单位矩阵。对等式两边分别取 vec，并应用 {eq}`vecidentity`，得到

```{math}
:label: poiskronpde
\begin{split}
\underbrace{\bigl[ ({\mathbf{I}_{y}} \otimes {\mathbf{D}_{xx}}) + ({\mathbf{D}_{yy}}\otimes {\mathbf{I}_{x}})\bigr]}_{\mathbf{L}} \, \underbrace{\operatorname{vec}(\mathbf{U})}_{\mathbf{u}} &=
  \underbrace{\operatorname{vec}(\mathbf{F})}_{\mathbf{f}}  \\[1mm] \mathbf{L} \mathbf{u} &= \mathbf{f}.
\end{split}
```

这就是一个含 $(m+1)(n+1)$ 个未知量的标准线性系统。

接下来还要施加 PDE 的边界条件，以修改 {eq}`poiskronpde`。和处理一维边值问题时一样，我们把每个边界点处的 PDE 配点方程替换为一个方程，将该边界点的值设为规定值。不过，在二维几何中，用代数形式表达这些细节，比一维情形要困难一些。

设 $N=(m+1)(n+1)$ 是未知矩阵 $\mathbf{U}$ 中元素的个数，并设 $B$ 是 $\{1,\dots,N\}$ 的一个子集，其中 $i\in B$ 当且仅当按 vec 堆叠顺序排列的第 $i$ 个网格点位于边界上。对于每个 $i\in B$，我们要将系统 $\mathbf{L}\mathbf{u}=\mathbf{f}$ 的第 $i$ 行替换为方程

$$
  %:label: pois2bcrep
  \mathbf{e}_i^T \mathbf{u} = g(x_i,y_i).
$$

因此，应从 $\mathbf{L}$ 中减去它的第 $i$ 行，再加上 $\mathbf{e}_i^T$。对所有 $i\in B$ 都这样处理后，就会把 $\mathbf{A}$ 中相应的行替换为单位矩阵中相应的行：

```{math}
:label: pois2bcrep
  \mathbf{A} = \mathbf{L} - \mathbf{I}_B\mathbf{L} +\mathbf{I}_B,
```

其中，$\mathbf{I}_B$ 是一个方阵，除所有 $(i,i)$（$i\in B$）位置上的元素为 $1$ 外，其余元素均为 $0$。对 $\mathbf{f}$ 作相应修改，可得

```{math}
:label: pois2bcreprhs
  \mathbf{b} = \mathbf{f} + \mathbf{I}_B( \mathbf{g} - \mathbf{f}),
```

其中，$\mathbf{g} = \operatorname{vec}(\operatorname{mtx}(g))$ 是边界函数取值组成的向量。这样得到修改后的线性系统 $\mathbf{A}\mathbf{u}=\mathbf{b}$，其中已纳入所需的边界条件。

虽然 @pois2bcrep 和 @pois2bcreprhs 在代数上是正确的，但照字面直接实现并非最高效的做法。更简便的办法是通过逻辑索引修改相应的行和列。与其继续描述，不如看一个小例子。

::::{prf:example} 泊松方程作为线性系统
:label: demo-laplace-fd

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-laplace-fd-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-laplace-fd-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-laplace-fd-python
:::
````
`````

::::

## 实现

{numref}`函数 {number} <function-poissonfd>` 给出了求解泊松方程的代码。

``````{prf:algorithm} poissonfd
:label: function-poissonfd

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-poissonfd-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-poissonfd-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-poissonfd-python
:::
````
`````
``````

我们在 @demo-laplace-fd 中将边界条件缩放为 $\sigma u(x,y)=\sigma g(x,y)$，其中 $\sigma$ 是 $\mathbf{L}$ 某一行中绝对值最大的元素。这个调整可以改善最终矩阵的条件数。

::::{prf:example} 二维泊松方程
:label: demo-laplace-poisson

我们可以先选定解，再构造一个例子。令 $u(x,y)=\sin(3xy-4y)$。于是可以推得右端项 $f=\Delta u = -\sin(3xy-4y)\bigl(9y^2+(3x-4)^2\bigr)$，并在边界上取 $g=u$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-laplace-poisson-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-laplace-poisson-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-laplace-poisson-python
:::
````
`````

::::

## 精度与效率

在{numref}`函数 {number} <function-poissonfd>`中，我们用二阶有限差分进行离散。为简化讨论，假设 $m=n$。预计解的截断误差为 $O(n^{-2})$。

矩阵 $\mathbf{A}$ 的规模为 $N=O(n^2)$。矩阵 $\mathbf{A}$ 的上下带宽均为 $O(n)$。可以证明，该矩阵对称且负定，因此可以采用带状 Cholesky 分解，计算量为 $O(n^2N)=O(n^4)$ 次运算。

随着 $n$ 增大，截断误差会减小，而运算次数会增加。事实上，运算次数的增长快于误差的相应减小，因此要获得高精度，代价很高。假设我们有固定的运行时间 $T$ 可用，那么 $n=O(T^{1/4})$，误差的收敛速度为 $O(1/\sqrt{T})$。例如，要将误差降低到原来的十分之一，计算量就要增加到原来的 100 倍。

如果改用切比雪夫谱离散，而不是有限差分，情况就不同了。只要解足够光滑，我们预计收敛速度为 $K^{-n}$，其中某个 $K>1$。然而，此时系统矩阵既不稀疏，也不对称；用 LU 分解求解需要 $O(N^3)=O(n^6)$ 次浮点运算。因此，就运行时间 $T$ 而言，我们预计收敛速度约为 $K^{-T^{1/6}}$。要将这一结果与有限差分方法直接比较并不容易。从长远来看，谱方法的效率会高得多；但如果精度要求不高，二阶有限差分可能更快。

```{note}
对于矩形区域上的泊松方程，有一些专门的快速求解方法，这些方法不在本节讨论范围之内。
```

## 习题

``````{exercise}
:label: problem-laplace-kron
✍ 使用一般的 $2\times 2$ 矩阵，验证 @theorem-laplace-kron 中的恒等式 4 和 6。
``````

``````{exercise}
:label: problem-laplace-symmetry
✍ 证明：如果 $\mathbf{D}_{xx}$ 和 $\mathbf{D}_{yy}$ 都是对称矩阵，那么由 {eq}`poiskronpde` 定义的矩阵 $\mathbf{L}$ 也是对称矩阵。
``````

``````{exercise}
:label: problem-laplace-usage
⌨ 使用 {numref}`函数 {number} <function-poissonfd>`，在 $[0,1]\times[0,1]$ 上取 $m=n=50$，求解以下问题。每种情形都要绘制解的图像和误差图。

**(a)** $u_{xx}+u_{yy} = 2x^2[x^2(x-1)+(10x-6)(y^2-y)]$，边界上 $u=0$。

解：$u(x,y) = x^4(1-x)y(1-y)$。

**(b)** $u_{xx}+u_{yy} = \left(16 x^2 + (1-4 y)^2\right) \sinh (4 x y-x)$，边界上 $u=\sinh(4xy-x)$。

解：$u(x,y) = \sinh(4xy - x)$。

**(c)** $u_{xx}+u_{yy} = -(20\pi^2) \sin (4\pi x) \cos (2\pi y)$，边界上 $u = \sin (4\pi x) \cos (2\pi y)$。

解：$u(x,y) = \sin (4\pi x) \cos (2\pi y)$。
``````

``````{exercise}
:label: problem-laplace-convergence
⌨ 对 @problem-laplace-usage 中的每种情形，使用 @function-poissonfd 求解，令 $m=n=20,30,40,\ldots,120$。对每个数值解，计算网格上的最大绝对误差。在双对数图上绘出误差随 $n$ 变化的收敛曲线，并另绘一条直线表示理论上的二阶精度。
``````

``````{exercise}
:label: problem-laplace-chebyshev
⌨ 将 @function-poissonfd 复制为新函数 `poischeb`，并修改它，使其采用切比雪夫离散，而不是有限差分。对 @problem-laplace-usage 中的每一题，使用 `poischeb` 求解，令 $m=n=10,15,20,\ldots,40$。对每个数值解，计算网格上的最大绝对误差。在半对数图上绘出误差随 $n$ 变化的曲线。
``````

``````{exercise}
:label: problem-laplace-piecewise
⌨ 有时，边界条件会用分段定义给出，即在区域的每条边上使用不同的公式。取 $m=n=60$，用 @function-poissonfd 求解 $[0,1]^2$ 上的拉普拉斯方程，边界条件为

$$
u(0,y) = u(1,y) \equiv 0, \quad u(x,0) = \sin(3\pi x), \quad u(x,1) = e^{2x}(x-x^2).
$$

绘制数值解的曲面图或等高线图。
``````