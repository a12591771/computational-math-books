---
numbering:
  enumerator: 8.2.%s
---
(section-krylov-power)=

# 幂迭代

```{index} sparse matrix
```

已知稀疏矩阵的矩阵—向量乘法很快，下面来看看仅凭这一操作，我们能做到什么。

::::{prf:example} 幂迭代
:label: demo-power-one

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-power-one-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-power-one-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-power-one-python
:::
````
`````

::::

在 @demo-power-one 中，我们稍微耍了个小花招，让结果看起来整整齐齐（具体来说，就是生成随机矩阵后做了归一化）。不过，这个例子说明了一个重要的一般性事实，下面我们就来探讨它。

## 主特征值

```{index} ! eigenvalue; dominant
```

分析矩阵的幂，在矩阵可对角化时最为直接。设 $\mathbf{A}$ 是任意一个可对角化的 $n\times n$ 矩阵，其特征值为 $\lambda_1,\ldots,\lambda_n$，对应的线性无关特征向量为 $\mathbf{v}_1,\ldots,\mathbf{v}_n$。为便于后续讨论（且不失一般性），我们假设这些特征向量已归一化，从而

```{math}
\twonorm{\mathbf{v}_j} = 1 \quad \text{for } j=1,\ldots,n.
```

我们还对特征值的模作一个重要假设。多数矩阵满足这一假设，但并非所有矩阵都满足。

::::{prf:definition} 主特征值
:label: definition-dominanteigenvalue
若矩阵的特征值满足

```{math}
:label: evorder
|\lambda_1| > |\lambda_2| \ge |\lambda_3| \ge \cdots \ge |\lambda_n|,
```

则称 $\lambda_1$ 为该矩阵的{term}`主特征值`。
::::

例如，在 @demo-power-one 中，$\lambda_1=1$ 是主特征值。

现在设 $\mathbf{x}$ 是一个 $n$ 维向量，$k$ 是正整数，并参见 {eq}`evdpower`：

```{math}
\mathbf{A}^k \mathbf{x} = \mathbf{V}\mathbf{D}^k\mathbf{V}^{-1}\mathbf{x}.
```

令 $\mathbf{z}=\mathbf{V}^{-1}\mathbf{x}$，并回忆 $\mathbf{D}$ 是由特征值构成的对角矩阵。于是

````{math}
:label: powerAkx0
\begin{split}
  \mathbf{A}^k\mathbf{x} &= \mathbf{V}\mathbf{D}^k \mathbf{z} = \mathbf{V}\begin{bmatrix} \lambda_1^kz_1 \\[0.5ex] \lambda_2^kz_2 \\ \vdots \\ \lambda_n^kz_n \end{bmatrix} \\
 &= \lambda_1^k \left[ z_1 \mathbf{v}_{1} +
  z_2 \left(\frac{\lambda_2}{\lambda_1}\right) ^k 
  \mathbf{v}_{2} + \cdots + z_n \left(\frac{\lambda_n}{\lambda_1}\right)^k
  \mathbf{v}_{n} \right].
\end{split}
````

由于 $\lambda_1$ 是主特征值，因此当 $z_1\neq 0$ 时，

```{math}
:label: poweriterconverge
\begin{split}
\twonorm{ \frac{ \mathbf{A}^k\mathbf{x}}{z_1 \lambda_1^k} - \mathbf{v}_1 } 
& \le \underbrace{\left|\frac{z_2}{z_1}\right|}_{c_2} \cdot \underbrace{ \left| \frac{\lambda_2}{\lambda_1} \right|^k}_{r_2^k}  \twonorm{\mathbf{v}_{2}}
+ \cdots + \underbrace{\left|\frac{z_n}{z_1}\right|}_{c_n} \cdot \underbrace{\left|\frac{\lambda_n}{\lambda_1}\right|^k}_{r_n^k}  \twonorm{\mathbf{v}_{n}}  \\[1mm]
& = \sum_{j=2}^n c_j r_j^k  \cdot 1 \\ 
& \rightarrow 0 \text{ as $k\rightarrow \infty$},
\end{split}
```

因为根据 @evorder，当 $j=2,\ldots,n$ 时，$r_j = | \lambda_j / \lambda_1 | < 1$。如果随机选取 $\mathbf{x}$，那么 $z_1=0$ 的概率为零，因此我们不必考虑这种情况。

```{important}
如果 $\mathbf{A}$ 可对角化，且有主特征值 $\lambda_1$，那么当 $k$ 趋于无穷时，$\mathbf{A}^k\mathbf{x}$ 会趋近于主特征向量的一个标量倍数。
```

:::{attention}
从算法角度看，必须将 $\mathbf{A}^k\mathbf{x}$ 理解为 $\mathbf{A}\bigl( \cdots \mathbf{A} (\mathbf{A}\mathbf{x}) \cdots\bigr)$，也就是说，将它看作反复对向量应用 $\mathbf{A}$。这样才能充分利用 $\mathbf{A}$ 的稀疏性；如果先显式计算矩阵幂 $\mathbf{A}^k$，再与 $\mathbf{x}$ 相乘，稀疏性就无法保留（见 @demo-structure-fill）。
:::

## 算法

一个重要的技术细节使我们还不能直接给出算法：除非 $|\lambda_1|=1$，否则因子 $\lambda_1^k$ 会使 $\|\mathbf{A}^k\mathbf{x}\|$ 变得极大或极小。实际计算中，我们无法像在 {eq}`poweriterconverge` 中那样轻易地除以 $\lambda_1^k$，因为事先并不知道 $\lambda_1$。

交替进行矩阵—向量乘法和重新归一化，就能解决这个问题。

```{index} ! power iteration
```

::::{prf:definition} 幂迭代
:label:  definition-poweriteration
给定矩阵 $\mathbf{A}$：

1. 选取 $\mathbf{x}_1$，使得 $\twonorm{\mathbf{x}_1}=1$。
2. 对 $k=1,2,\ldots$，

    a. 令 $\mathbf{y}_k = \mathbf{A} \mathbf{x}_k$。

    b. 令 $\beta_k = \mathbf{x}_k^* \mathbf{y}_k$。（在实数情形下，$\beta_k = \mathbf{x}_k^T \mathbf{y}_k$。）

    c. 令 $\mathbf{x}_{k+1} = \dfrac{\mathbf{y}_k}{\twonorm{\mathbf{y}_k}}$。

将 $\beta_1,\beta_2,\ldots$ 作为主特征值的估计值返回，将 $\mathbf{x}_1,\mathbf{x}_2,\ldots$ 作为相应特征向量的估计值返回。
::::

:::{tip}
定义 @definition-poweriteration 中的向量和标量都以下标标记迭代次数，这样更便于讨论。实际实现时，无须保留这些量的历史记录。
:::

注意，我们可以写成

```{math}
:label: powernorm
\mathbf{x}_{k} = (\alpha_1 \alpha_2 \cdots \alpha_k ) \mathbf{A}^k \mathbf{x}_{1},
```

其中，$\alpha_j = \twonorm{\mathbf{y}_j}^{-1}$ 是第 $j$ 次迭代中的归一化因子。因此，@poweriterconverge 中的论证表明，$\mathbf{x}_k$ 收敛到矩阵 $\mathbf{A}$ 的主特征向量 $\mathbf{v}_1$ 的一个标量倍数。具体来说，假设存在某个数 $\gamma$，满足 $|\gamma|=1$，使得

```{math}
 \mathbf{x}_k - \gamma \mathbf{v}_1 = \epsilon \mathbf{w}, 
 ```

 where $\norm{\mathbf{w}} = 1$ and $\epsilon \ll 1$. Then

```{math}
:label: eq-powereverror
\begin{split}
\beta_k &= \mathbf{x}_k^* \mathbf{y}_k  \\ 
&= \mathbf{x}_k^* \mathbf{A} \mathbf{x}_k \\ 
&= \bigl(\overline{\gamma} \mathbf{v}_1^* + \epsilon \mathbf{w}^*\bigr) \mathbf{A} \bigl(\gamma \mathbf{v}_1 + \epsilon \mathbf{w}\bigr) \\ 
& = |\gamma|^2 \mathbf{v}_1^* (\lambda_1 \mathbf{v}_1) + O(\epsilon) \\
& = \lambda_1 + O(\epsilon).
\end{split}
```

也就是说，幂迭代得到的 $\beta_k$ 对 $\lambda_1$ 的估计，与 $\mathbf{x}_k$ 对主特征向量的估计精度大致相同。

````{note}
如果 $\mathbf{A}$ 是厄米矩阵，那么 $\beta_k$ 等于{term}`Rayleigh 商` $R_{\mathbf{A}}(\mathbf{x}_k)$。根据 @theorem-rayleighquotient， 

```{math}
:label: eq-powersquare
\beta_k = \lambda_1 + O(\epsilon^2),
```

因此，特征值的估计精度会更高。
````

{numref}`函数 {number} <function-poweriter>` 是幂迭代的实现。

``````{prf:algorithm} 幂迭代
:label: function-poweriter

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-poweriter-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-poweriter-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-poweriter-python
:::
````
`````
``````

```{important}
算法中唯一用到 $\mathbf{A}$ 的地方，是计算矩阵—向量乘积 $\mathbf{A}\mathbf{x}$。因此，利用 $\mathbf{A}$ 的稀疏性非常简单。
```

## 收敛速度

现在我们有理由相信，序列 $\{\beta_k\}$ 收敛到主特征值 $\lambda_1$。接下来，我们想知道它收敛得有多快。回顾 @powerAkx0 可知，经过归一化后，

```{math}
:label: eq-powererr
\mathbf{x}_{k} - \gamma \mathbf{v}_1 =  b_2 \left(\frac{\lambda_2}{\lambda_1}\right) ^k \mathbf{v}_{2} 
+ \cdots + b_n \left(\frac{\lambda_n}{\lambda_1}\right)^k \mathbf{v}_{n}
```

其中 $b_2,\ldots,b_n$ 是某些常数。现在进一步假设 $\lambda_2$ 的模大于其余特征值的模，即

```{math}
:label: evorder2
|\lambda_1| > |\lambda_2| > |\lambda_3| \ge \cdots \ge |\lambda_n|,
```

那么，右端表达式的第一项占主导地位，因为

```{math}
\sum_{j=2}^n b_j \left(\frac{\lambda_j}{\lambda_1}\right) ^k \mathbf{v}_{j} 
= \left(\frac{\lambda_2}{\lambda_1}\right)^k \left[ b_2 \mathbf{v}_2 + \underbrace{\sum_{j=3}^n {b_j} \left(\frac{\lambda_j}{\lambda_2}\right) ^k \mathbf{v}_{j} }_{\to 0\, \text{ as } k\to\infty} \right] .
```

因此，由 @eq-powereverror 可知，$|\beta_k - \lambda_1|$ 由 $|\lambda_2 / \lambda_1|^k$ 主导，这属于{term}`线性收敛`。

```{index} convergence rate; linear
```

::::{prf:theorem} 幂迭代的收敛性
:label: theorem-poweriterconv
在 @evorder2 的条件下，特征值近似值 $\beta_k$ 满足 

```{math}
:label: poweriterconv
\frac{\abs{\beta_{k+1} - \lambda_1}}{\abs{\beta_{k}-\lambda_1}} \rightarrow \abs{\frac{\lambda_2}{\lambda_1}} \quad \text{as } k\rightarrow \infty
```

一般情形下，

```{math}
:label: poweriterconvherm
\frac{\abs{\beta_{k+1} - \lambda_1}}{\abs{\beta_{k}-\lambda_1}} \rightarrow \abs{\frac{\lambda_2}{\lambda_1}}^2 \quad \text{as } k\rightarrow \infty
```

若 $\mathbf{A}$ 是厄米矩阵，则
::::

::::{prf:example} 幂迭代的收敛性
:label: demo-power-iter

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-power-iter-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-power-iter-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-power-iter-python
:::
````
`````

::::

{eq}`poweriterconv` 在实践中的用途有限：如果我们知道 $\lambda_1$ 和 $\lambda_2$，一开始就不会运行幂迭代了！有时我们可以估计或界定这两个特征值之比。即便做不到，知道预期会以由主导特征值决定的速度线性收敛，也很有用。

## 练习

``````{exercise}
:label: problem-power-convergence
⌨ 使用 {numref}`函数 {number} <function-poweriter>` 对下列矩阵进行 20 次幂迭代。定量比较实际观察到的收敛情况与 {eq}`poweriterconv` 给出的预测。

**(a)**
$\mathbf{A} = \begin{bmatrix}
1.1 & 1 \\
0.1 & 2.4
\end{bmatrix} \quad$
**(b)** $\mathbf{A} = \begin{bmatrix}
2 & 1 \\
1 & 0
\end{bmatrix} \quad$
**(c)** $ \mathbf{A} = \begin{bmatrix}
6 & 5 & 4 \\
5 & 4 & 3 \\
4 & 3 & 2
\end{bmatrix}$

**(d)** $\mathbf{A} = \begin{bmatrix}
8 & -14 & 0 & -14 \\
-8 & 1 & 1 & 1 \\
-4 & -2 & 0 & 2 \\
8 & -7 & -1 & -7 
\end{bmatrix}$
``````

``````{exercise}
:label: problem-power-stuck
✍ 描述使用矩阵 $\mathbf{A}= \begin{bmatrix} 0 & 1 \\ 1 & 0 \end{bmatrix}$ 和初始向量 $\mathbf{x}=\begin{bmatrix} 0.4\\0.7 \end{bmatrix}$ 进行幂迭代时会发生什么。算法会收敛到一个特征向量吗？这与 {eq}`powerAkx0` 有什么关系？
``````

``````{exercise}
:label: problem-power-lumpmembraneeig
⌨ 在 @problem-linearsystems-lumpstring 中，我们考虑了一个悬挂弦的集中质量模型，并由此得到一个三对角线性方程组。随后，在 @problem-evd-lumpstring 中，我们发现同一个矩阵的特征向量对应于弦的振动模态。这个设置也可以用于研究悬挂在方形框架上的膜。将质量集中到笛卡尔网格上后，每个质点都与北、南、东、西四个方向上的邻点相互作用。若每个坐标方向上有 $n$ 个质点，就得到一个 $n^2\times n^2$ 的稀疏矩阵 $\mathbf{A}$，可用 `FNC.poisson(n)` 构造。

**(a)** 令 $n=10$，绘制 $\mathbf{A}$ 的 `spy` 图。$\mathbf{A}$ 的非零元密度是多少？大多数行的非零元个数相同；求出这个个数。

**(b)** 对 $n=10,15,20,25$，使用 `eigs` 求主特征值 $\lambda_1$。

**(c)** 对 (b) 中的每个 $n$，应用 {numref}`函数 {number} <function-poweriter>` 进行 100 步迭代。在同一张图上，以半对数刻度绘制四条收敛曲线 $|\beta_k-\lambda_1|$。（由于这个矩阵有许多重特征值，会使收敛分析变得复杂，因此这些曲线不会是平滑曲线。） 
``````

``````{exercise}
:label: problem-power-actors
⌨ 复制 @problem-structure-actorsmat 中的指令，得到一个大型稀疏矩阵 $\mathbf{A}$。使用 {numref}`函数编号 <function-poweriter>` 求出 $\mathbf{A}^T\mathbf{A}$ 的主特征值，精度至少达到六位有效数字。
``````

``````{exercise}
:label: problem-power-rayleigh
⌨ 对称矩阵的瑞利商 {eq}`rayleigh` 能将 $O(\epsilon)$ 精度的特征向量估计转化为 $O(\epsilon^2)$ 精度的特征值估计。复制 {numref}`函数编号 <function-poweriter>`，并将副本重命名为 `powersym`。修改这个新函数，使用瑞利商生成 `β` 或 `beta` 的各个元素。函数不应增加任何矩阵—向量乘法。分别对 `MatrixDepot`/`gallery`/`rogues` 中的矩阵 `fiedler(100)` 运行原来的 {numref}`函数编号 <function-poweriter>` 和新的 `powersym`，并在同一张图上绘制收敛曲线。
``````
