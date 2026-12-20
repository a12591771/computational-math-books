---
numbering:
  enumerator: 10.4.%s
---
(section-bvp-linear)=

# 线性问题的配点法

现在，我们来设计一种基于有限差分法的数值方法，用于求解线性两点边值问题

```{math}
:label: linbvp
  u'' + p(x)u' + q(x)u = r(x), \quad u(a)=\alpha,\; u(b)=\beta.
```

```{index} finite differences; for boundary value problems
```

第一步是选取节点 $x_0=a < x_1< \cdots < x_n=b$。有限差分法通常采用等距节点，谱微分法则采用切比雪夫节点。

我们不直接求解一个函数，而是求它在各节点处的近似值组成的向量：

```{math}
:label: bvpsolndisc
    \mathbf{u} =
    \begin{bmatrix}
        u_0 \\ u_1 \\ \vdots \\ u_{n-1} \\ u_n
    \end{bmatrix} \approx
    \begin{bmatrix}
        \hat{u}(x_0) \\ \hat{u}(x_1) \\ \vdots \\ \hat{u}(x_{n-1}) \\ \hat{u}(x_{n})
      \end{bmatrix},
```

其中，$\hat{u}$ 是 {eq}`linbvp` 的精确解。求出离散解后，如果需要，我们可以对这些值 $(x_i,u_i)$ 进行插值，将它们转化为一个函数。

## 配点法

```{index} ! collocation
```

将节点处的函数值设为未知量后，我们在同一组节点上施加常微分方程的近似形式。这种方法称为**配点法**。我们利用微分矩阵近似计算解的导数。例如，

```{math}
:label: bvpD1
    \begin{bmatrix}
        \hat{u}'(x_0) \\[1mm] \hat{u}'(x_1) \\ \vdots \\ \hat{u}'(x_n)
    \end{bmatrix} \approx \mathbf{u}' = \mathbf{D}_x \mathbf{u},
```

其中，$\mathbf{D}_x$ 是适当选取的微分矩阵。同样，定义

```{math}
:label: bvpD2
    \begin{bmatrix}
        \hat{u}''(x_0) \\[1mm] \hat{u}''(x_1) \\ \vdots \\ \hat{u}''(x_n)
    \end{bmatrix} \approx \mathbf{u}'' = \mathbf{D}_{xx} \mathbf{u},
```

其中，$\mathbf{D}_{xx}$ 根据节点集选取。

在选定的 $n+1$ 个节点上，{eq}`linbvp` 的离散形式为

```{math}
:label: fdlin2
    \mathbf{u}'' + \mathbf{P}\mathbf{u}' + \mathbf{Q}\mathbf{u} = \mathbf{r},
```

其中

```{math}
:label: fdlincoeff
  \begin{split}
  \mathbf{P} = \begin{bmatrix}
        p(x_0) &  & \\
        & \ddots & \\
        & & p(x_{n})
    \end{bmatrix},
    \quad
    \mathbf{Q} =
    \begin{bmatrix}
        q(x_0) &  & \\
        & \ddots & \\
        & & q(x_{n})
    \end{bmatrix}, \quad
    \mathbf{r} = \begin{bmatrix}
        r(x_0) \\ \vdots  \\ r(x_n)
    \end{bmatrix}.
\end{split}
```

代入 $\mathbf{u}'$ 和 $\mathbf{u}''$ 的定义并整理，得到

```{math}
:label: fdlinnobc
  \mathbf{L} \mathbf{u} = \mathbf{r}, \qquad \mathbf{L} =  \mathbf{D}_{xx} + \mathbf{P}\mathbf{D}_x + \mathbf{Q},
```

这是一个含有 $n+1$ 个方程、$n+1$ 个未知量的线性方程组。

```{index} boundary conditions; numerical implementation of
```

我们还没有纳入边界条件。边界条件给出额外的线性约束 $u_0=\alpha$ 和 $u_n=\beta$。我们可以把这种情况看作一个适合用线性最小二乘法求解的超定方程组。不过，通常更希望精确满足边界条件和配点条件，因此需要舍去两个配点方程，以保持方程组为方阵。显然，可以舍去两端点处的配点条件。我们可以用一个矩阵表示这种删减：该矩阵由 $(n+1)\times(n+1)$ 单位矩阵删去第一行和最后一行得到：

```{math}
:label: rowdeletion
  \mathbf{E} =
  \begin{bmatrix}
   0      & 1      & 0      & \cdots & 0      \\
   \vdots &        & \ddots &        & \vdots \\
   0      & \cdots & 0      & 1      & 0
  \end{bmatrix}
  =
  \begin{bmatrix}
    \mathbf{e}_1^T    \\ \vdots \\ \mathbf{e}_{n-1}^T
  \end{bmatrix},
```

其中，和前面一样，$\mathbf{e}_k$ 是单位矩阵的第 $k$ 列（这里从 $k=0$ 开始编号）。乘积 $\mathbf{E} \mathbf{A}$ 删除了 $\mathbf{A}$ 的第一行和最后一行，得到一个 $(n-1)\times(n+1)$ 矩阵。同理，$\mathbf{E}\mathbf{r}$ 删除了 $\mathbf{r}$ 的第一行和最后一行。

最后注意到，$\hat{u}(a)= \mathbf{e}_0^T\mathbf{u}$ 且 $\hat{u}(b)= \mathbf{e}_n^T\mathbf{u}$，因此，同时包含微分方程和边界条件配点方程的线性方程组为

```{math}
:label: fdlinbc
\underbrace{
  \begin{bmatrix}
    \mathbf{e}_0^T \\[1mm] \mathbf{E}\mathbf{L} \\[1mm]  \mathbf{e}_n^T
  \end{bmatrix}
}_{\mathbf{A}}
  \mathbf{u}
  =
  \underbrace{
    \begin{bmatrix}
    \alpha \\[1mm] \mathbf{E}\mathbf{r} \\[1mm]  \beta
  \end{bmatrix}
   }_{\mathbf{b}}.
```

至此，我们得到一个 $(n+1)\times (n+1)$ 线性方程组 $\mathbf{A}\mathbf{u}=\mathbf{b}$，可以用前面介绍的任意一种方法求解 $\mathbf{u}$。

::::{prf:example} 线性边值问题的配点法
:label: example-linbvp

下面考察线性边值问题的离散化：

$$
u'' = u - x u', \quad  u(0)=-2, \; u(2)=3,
$$

在一个含 $n=4$ 个间隔的等距网格上进行离散。此时 $h=(2-0)/4 = 1/2$。

将微分方程写成 $u'' + x u' - u = 0$，可知 $p(x)=x$、$q(x)=-1$ 且 $r(x)=0$。因此，

$$
\mathbf{P} = \begin{bmatrix}
0 & & & & \\ & 1/2 & & & \\ & & 1 & & \\ & & & 3/2 & \\ & & & & 2
\end{bmatrix},
\quad
\mathbf{Q} = -\mathbf{I}_5,
\quad
\mathbf{r} = \begin{bmatrix}
0 \\ 0 \\ 0 \\ 0 \\ 0
\end{bmatrix}.
$$

取 @diffmat12b 和 @diffmat22 作为微分矩阵，得到

$$
\mathbf{L}& =
\frac{1}{1/4} \begin{bmatrix}
2 & -5 & 4      & -1     &        \\
1 & -2 & 1      &        &         \\
& 1  & -2     & 1      &          \\
      &        & 1      & -2 & 1 \\
      &     -1  & 4      & -5 & 2
\end{bmatrix} \\
& + \mathbf{P} \cdot
\frac{1}{1/2} \begin{bmatrix}
-3/2 & 2    & -1/2   &        &    \\  
-1/2 & 0    & 1/2    &        &   \\
 & -1/2 & 0      & 1/2    &      \\
 & & -1/2 & 0      & 1/2      \\
& & 1/2 & -2    & 3/2  
\end{bmatrix} \\
& + \mathbf{Q} \\
& = \begin{bmatrix}
7 & -20 & 16 & -4 & 0 \\ 7/2 & -9 & 9/2 & 0 & 0 \\ 0 & 3 & -9 & 5 & 0 \\
0 & 0 & 5/2 & -9 & 11/2 \\ 0 & -4 & 18 & -28 & 13
\end{bmatrix}.
$$

方程组 $\mathbf{L} \mathbf{u} = \mathbf{r}$ 表示离散化后的常微分方程。将边界条件纳入方程组后，得到

$$
\mathbf{A} = \begin{bmatrix}
1 & 0 & 0 & 0 & 0 \\
7/2 & -9 & 9/2 & 0 & 0 \\
0 & 3 & -9 & 5 & 0 \\
0 & 0 & 5/2 & -9 & 11/2 \\
0 & 0 & 0 & 0 & 1
\end{bmatrix}, \quad
\mathbf{b} = \begin{bmatrix}
-2 \\ 0 \\ 0 \\ 0 \\ 3
\end{bmatrix}.
$$

方程组 $\mathbf{A} \mathbf{u} = \mathbf{b}$ 就是配点边值问题。
::::

## 实现

线性配点法的实现见 {numref}`函数 {number} <function-bvplin>`。该实现使用二阶有限差分，但没有尝试利用矩阵的稀疏性。将此函数改为使用谱微分法也很容易。

``````{prf:algorithm} bvplin
:label: function-bvplin

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-bvplin-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-bvplin-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-bvplin-python
:::
````
`````
``````

::::{prf:example} 求解线性边值问题
:label: demo-linear-solve
我们求解线性边值问题  

$$ u'' - (\cos x) u' + (\sin x) u = 0, \quad u(0)=1, \; u\left(\frac{3\pi}{2}\right)=\frac{1}{e}. $$

其精确解为 $u(x) = e^{\sin x}$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-linear-solve-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-linear-solve-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-linear-solve-python
:::
````
`````

::::

## 精度与稳定性

我们重新考察 @demo-shooting-unstable。该例揭示了打靶法的不稳定性；现在我们用它来验证二阶收敛。

::::{prf:example} 线性边值问题的收敛性
:label: demo-linear-converge
该边值问题为
  
$$
u'' - \lambda^2 u = \lambda^2, \quad  u(0)=-1, \; u(1)=0,
$$

其精确解为 $\sinh(\lambda x)/\sinh(\lambda) - 1$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-linear-converge-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-linear-converge-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-linear-converge-python
:::
````
`````

::::

若将方程 {eq}`fdlinbc` 的解 $\mathbf{u}$ 写成精确解减去误差向量 $\mathbf{e}$，即 $\mathbf{u} = \hat{\mathbf{u}} - \mathbf{e}$，则有

\begin{gather*}
  \mathbf{A} \hat{\mathbf{u}} - \mathbf{A} \mathbf{e} = \mathbf{b}, \\
  \mathbf{e} = \mathbf{A}^{-1} \left[  \mathbf{A} \hat{\mathbf{u}} - \mathbf{b}  \right] = \mathbf{A}^{-1} \boldsymbol{\tau}(n),
\end{gather*}

```{index} stability; of collocation
```

其中，$\boldsymbol{\tau}$ 是导数离散化的截断误差（边界行除外；边界行上的截断误差为零）。因此，如果当 $n\to\infty$ 时 $\|\mathbf{A}^{-1}\|$ 有上界，那么 $\|\mathbf{e}\|$ 会以与截断误差相同的速率趋于零。在当前语境中，这一性质称为**稳定性**。稳定性的证明过于技术化，这里不予展开；不过，只要边值问题满足一些合理条件，就能保证稳定性。

## 习题

``````{exercise}
:label: problem-linearbvp-fdlin1
✍ 对于下列每个边值问题，验证给出的解是否正确。取 $n=3$，并使用 @diffmat12b 和 @diffmat22 中的微分矩阵，写出 @fdlinnobc 中的 $\mathbf{L}$ 和 $\mathbf{r}$，以及 @fdlinbc 中的 $\mathbf{A}$ 和 $\mathbf{b}$。

**(a)** $u'' + u = 0, \quad u(0) =0, \; u(3) = \sin 3$  

解：$u(x) = \sin x$

**(b)** $u'' - \frac{3}{x} u' + \frac{4}{x^2} u = 0, \quad u(1) =0,\; u(4) = 32 \log 2$ 

解：$u(x) = x^2 \log x$

**(c)**
$u'' - \left(x+\frac{1}{2}\right)^{-1}\, u' + 2\left(x+\frac{1}{2}\right)^{-2}\, u = 10\left(x+\frac{1}{2}\right)^{-4}, \quad u\left(\frac{1}{2}\right)=1,\; u\left(\frac{5}{2}\right) = \frac{1}{9}$

解：$u(x) = \left(x+\frac{1}{2}\right)^{-2}$
``````

``````{exercise}
:label: problem-linearbvp-fdlin2
⌨ 对上一题中的每种情况，使用 {numref}`函数 {number} <function-bvplin>`，取 $n=60$ 求解，并绘制误差随 $x$ 变化的图像。然后，对每个 $n=10,20,40,\ldots,640$，求误差的无穷范数。绘制误差关于 $n$ 的双对数图，并在图中与二阶收敛作比较。
``````

``````{exercise}
:label: problem-linearbvp-fdlinspec
⌨ 修改 {numref}`函数 {number} <function-bvplin>`，用谱微分替代二阶有限差分。对于 @problem-linearbvp-fdlin1 中的每种情况，取 $n=5,10,15,\ldots,40$ 求解，并分别求出误差的无穷范数。绘制误差关于 $n$ 的半对数图。
``````

```{index} Bessel equation
```

``````{exercise}
:label: problem-linearbvp-bessel
⌨ 使用 {numref}`Function {number} <function-bvplin>` 求解 *贝塞尔方程*，

$$
x^2 u'' + x u' + x^2 u = 0, \quad u(0.5)=1,\; u(8) = 0.
$$

绘制 $n=100$ 时的解。
``````

```{index} Airy equation
```

``````{exercise}
:label: problem-linearbvp-airy
⌨ *艾里方程*为 $u''=x u$。当 $x>0$ 时，其解呈指数变化；当 $x<0$ 时，其解呈振荡。精确解为 $u=c_1 \operatorname{Ai}(x) + c_2 \operatorname{Bi}(x)$，其中 Ai 和 Bi 是艾里函数。在 Julia 中，分别用 `airyai` 和 `airybi` 计算这两个函数。

**(a)** 设 $u(-10) =-1$，$u(2) =1$。建立并求解一个 $2\times 2$ 线性方程组，求出 $c_1$ 和 $c_2$ 的数值。绘制所得精确解。

**(b)** 使用 {numref}`Function {number} <function-bvplin>`，取 $n=120$，求出满足 (a) 中边界条件的解。用一个 2 行 1 列的子图数组绘制有限差分解及其误差。（该解的精度不高。）

**(c)** 用 $n=800$ 重做 (b)。
``````

``````{exercise}
:label: problem-linearbvp-boundarylayer
考虑边值问题 $\epsilon u''+(1+\epsilon)u'+u =0$，其中 $x\in (0,1)$，且 $u(0)=0$，$u(1)=1$。随着参数 $\epsilon$ 减小，解在 $x=0$ 附近会出现一个变化剧烈的狭窄区域，称为*边界层*。

**(a)** ✍ 验证该问题的精确解为 

$$
u(x) = \frac{e^{-x}-e^{-x/\epsilon}}{e^{\,-1}-e^{\,-1/\epsilon}}.
$$

在同一张图上绘制 $\epsilon=\frac{1}{4},\frac{1}{16},\frac{1}{64}$ 时的 $u(x)$。

**(b)** ⌨ 将 $N(\epsilon)$ 定义为使 {numref}`Function {number} <function-bvplin>` 的结果的最大范数误差小于 $10^{-4}$ 所需的最小整数 $n$。对于 $\epsilon = \frac{1}{2},\frac{1}{4},\frac{1}{8}\ldots,\frac{1}{64}$，从 $n=50$ 开始，每次递增 25，直到测得的误差足够小，以此估算 $N(\epsilon)$。

**(c)** ⌨ 当 $\epsilon=\frac{1}{64}$ 且 $n=N(\epsilon)$ 时，绘制误差关于 $x$ 的图像。将误差峰值与 (a) 小题中的图像进行比较。

**(d)** ⌨ 对 $N(\epsilon)$ 的首项渐近行为提出一个假设。在同一张双对数图上绘制观测到的 $N(\epsilon)$ 和你的假设。

**(e)** ✍ 有限差分误差不仅取决于 $n$，也取决于解。已知该误差以 $O(n^{-2})$ 的速度递减，那么你对 $N(\epsilon)$ 的假设对于固定 $n$ 时误差在 $\epsilon\to 0$ 过程中的行为有何启示？
``````
