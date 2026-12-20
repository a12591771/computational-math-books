---
numbering:
  enumerator: 2.8.%s
---
(section-linsys-condition-number)=

# 线性方程组的条件性

```{index} condition number; of linear system
```

现在我们来讨论求解方阵线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 时的条件性。这个问题的数据是 $\mathbf{A}$ 和 $\mathbf{b}$，解是 $\mathbf{x}$。数据和结果都是多维量，因此我们将用范数度量它们的大小。

第一章中相对条件数的定义，旨在量化数据受到扰动时结果的响应。为简单起见，我们先只考虑 $\mathbf{b}$ 受到扰动而 $\mathbf{A}$ 保持不变的情形。

将 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 扰动为

```{math}
  \mathbf{A}(\mathbf{x}+\mathbf{h}) = \mathbf{b}+\mathbf{d}.
```

条件数应当等于解的相对变化量除以数据的相对变化量，

```{math}
  \frac{\quad\dfrac{\| \mathbf{h} \| }{\| \mathbf{x} \| }\quad}{\dfrac{\| \mathbf{d} \| }{\| \mathbf{b} \|}} 
  = \frac{\| \mathbf{h} \|\;\| \mathbf{b} \| }{\| \mathbf{d} \|\; \| \mathbf{x} \| }.
```

我们可以用 $\| \mathbf{d} \|$ 给出 $\| \mathbf{h} \|$ 的上界：

```{math}
\begin{split}
  \mathbf{A}\mathbf{x} +  \mathbf{A} \mathbf{h} &= \mathbf{b} + \mathbf{d}, \\
  \mathbf{A} \mathbf{h} &= \mathbf{d},\\
  \mathbf{h} &= \mathbf{A}^{-1} \mathbf{d},\\
  \| \mathbf{h} \| &\le \| \mathbf{A}^{-1}\| \,\| \mathbf{d} \|,
\end{split}
```

这里我们用到了 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 和 {eq}`normineq1`。
又因为 $\mathbf{b}=\mathbf{A}\mathbf{x}$，所以 $\| \mathbf{b} \|\le
\| \mathbf{A} \|\, \| \mathbf{x} \|$，由此得到

```{math}
   \frac{\| \mathbf{h} \|\; \| \mathbf{b} \|}{\| \mathbf{d} \|\; \| \mathbf{x} \|} 
   \le \frac{\bigl(\| \mathbf{A}^{-1} \|\, \| \mathbf{d} \|\bigr)
    \bigl(\| \mathbf{A} \|\,\| \mathbf{x} \|\bigr)}{\| \mathbf{d} \|\,\| \mathbf{x} \|} 
    = \| \mathbf{A}^{-1}\| \, \| \mathbf{A} \|.
```

```{index} condition number; of a matrix
```

可以证明，这个上界是紧的，也就是说，对某些 $\mathbf{b}$ 和 $\mathbf{d}$，这些不等式实际上都能取等号。这一结果引出了下面的定义。

::::{prf:definition} 矩阵条件数
:label: definition-matrixcond
可逆方阵 $\mathbf{A}$ 的{term}`矩阵条件数`定义为

```{math}
:label: mxcond
\kappa(\mathbf{A}) = \| \mathbf{A}^{-1}\| \, \| \mathbf{A} \|.
```

这个值取决于范数的选择；必要时，可在 $\kappa$ 上标注下标 $1$、$2$ 或 $\infty$ 以作说明。如果 $\mathbf{A}$ 是奇异矩阵，则定义 $\kappa(\mathbf{A}) = \infty$。
::::

## 主要结果

矩阵条件数 {eq}`mxcond` 等于求解线性方程组这一问题的条件数。虽然上面的推导只考虑了 $\mathbf{b}$ 受到扰动的情形，但当 $\mathbf{A}$ 受到扰动时，也有类似的结论。

采用表示某个量扰动的传统 $\Delta$ 记号，可以写出以下结论。

````{prf:theorem} 线性系统的条件数
If $\mathbf{A}(\mathbf{x} + \Delta \mathbf{x}) = \mathbf{b} + \Delta \mathbf{b}$, then

```{math}
:label: linsyscondb
\frac{\| \Delta \mathbf{x} \|}{\| \mathbf{x} \|} \le \kappa(\mathbf{A}) \frac{\| \Delta \mathbf{b} \|}{\| \mathbf{b} \|}.
```

If $(\mathbf{A}+\Delta \mathbf{A}) (\mathbf{x} + \Delta \mathbf{x}) = \mathbf{b}$, then

```{math}
:label: linsyscondA
\frac{\| \Delta \mathbf{x} \|}{\| \mathbf{x} \|} \le \kappa(\mathbf{A}) \frac{\| \Delta \mathbf{A} \|}{\| \mathbf{A} \|},
```

in the limit $\| \Delta \mathbf{A} \| \to 0$.
````

注意，对于任意诱导矩阵范数，

```{math}
  1 = \| \mathbf{I} \| = \| \mathbf{A} \mathbf{A}^{-1} \| \le \| \mathbf{A} \|\, \| \mathbf{A}^{-1} \| = \kappa(\mathbf{A}).
```

条件数为 $1$ 是我们所能期望的最好情形——此时，解的相对扰动与数据的相对扰动大小相同。条件数约为 $10^t$，表示在浮点运算中，计算解 $\mathbf{x}$ 时大约会损失 $t$ 位数字（也就是说，这些位数会出错）。如果 $\kappa(\mathbf{A}) > \macheps^{-1}$，那么在计算中，这个矩阵实际上就是奇异的。

::::{prf:example} 矩阵条件数
:label: demo-condition-bound

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-condition-bound-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-condition-bound-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-condition-bound-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_p7vpibn6&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_rtbgb3kv%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 残差与后向误差

设 $\mathbf{A}\mathbf{x}=\mathbf{b}$，且 $\tilde{\mathbf{x}}$ 是解 $\mathbf{x}$ 的计算近似值。最自然的研究对象是误差 $\mathbf{x}-\tilde{\mathbf{x}}$。通常我们无法计算这个误差，因为不知道精确解。不过，我们可以计算一个与它相关的量。

```{index} ! residual; of a linear system
```

::::{prf:definition} 线性方程组的残差
:label: definition-linresidual
对于问题 $\mathbf{A}\mathbf{x}=\mathbf{b}$，在解的近似值 $\tilde{\mathbf{x}}$ 处的**残差**为

```{math}
:label: residual
  \mathbf{r} = \mathbf{b} - \mathbf{A}\tilde{\mathbf{x}}.
```

::::

```{index} backward error; in a linear system
```

显然，残差为零意味着 $\tilde{\mathbf{x}}=\mathbf{x}$，也就是说我们得到了精确解。一般情况下又如何呢？注意，$\mathbf{A}\tilde{\mathbf{x}}=\mathbf{b}-\mathbf{r}$。也就是说，$\tilde{\mathbf{x}}$ 解的是右端项变为 $-\mathbf{r}$ 后的线性方程组。这正是后向误差的含义。

因此，在线性方程组中，残差与后向误差是一回事。它们与（前向）误差有什么关系呢？令 $\mathbf{h} = \tilde{\mathbf{x}}-\mathbf{x}$，由此即可回到 {eq}`linsyscondb`，得到

$$\mathbf{d} = \mathbf{A}(\mathbf{x}+\mathbf{h})-\mathbf{b}=\mathbf{A}\mathbf{h} = -\mathbf{r}.$$

因此，{eq}`linsyscondb` 等价于

```{math}
:label: residualcond
  \frac{\| \mathbf{x}-\tilde{\mathbf{x}} \|}{\| \mathbf{x} \|} \le
  \kappa(\mathbf{A}) \frac{\| \mathbf{r} \|}{\| \mathbf{b} \|}.
```

公式 {eq}`residualcond` 表明，相对误差与相对残差之间相差一个矩阵条件数因子。

```{prf:observation}
求解线性方程组时，我们所能期望的只是后向误差较小，而不是误差较小。
```

## 习题

``````{exercise}
:label: problem-cond-hilbert

⌨ 参见 @demo-condition-bound 中希尔伯特矩阵的定义。列表给出 $n=2,3,\ldots,16$ 时 $\kappa(\mathbf{H}_n)$ 在 2-范数下的取值。试推测为什么 $\kappa$ 的增长在 $n=13$ 时似乎开始放缓。
``````

``````{exercise}
:label: problem-cond-verify

⌨ 本题旨在像 @demo-condition-bound 中那样验证误差界

```{math}
:numbered: false
\frac{\| \mathbf{x}-\tilde{\mathbf{x}} \|}{\| \mathbf{x} \|} \le \kappa(\mathbf{A})
\frac{\| \mathbf{h} \|}{\| \mathbf{b} \|}.
```

这里，$\tilde{\mathbf{x}}$ 是精确解 $\mathbf{x}$ 的数值近似，$\mathbf{h}$ 是由机器舍入造成的未知扰动。假设 $\| \mathbf{h} \|/\| \mathbf{b} \|$ 大约等于 `eps()`。

`````{tab-set}
````{tab-item} Julia
:sync: julia

使用 `MatrixDepot` 包。对每个 $n=10,20,\ldots,70$，令 `A = matrixdepot("prolate", n, 0.4)`，并令 $\mathbf{x}$ 的分量为 $x_k=k/n$，其中 $k=1,\ldots,n$。定义 `b = A*x`，并令 `xtilde` 为用反斜杠运算符数值求得的解。
````

````{tab-item} MATLAB
:sync: matlab

对每个 $n=10,20,\ldots,70$，令 `A = gallery("prolate", n, 0.4)`，并令 $\mathbf{x}$ 的分量为 $x_k=k/n$，其中 $k=1,\ldots,n$。定义 `b = A*x`，并令 `xtilde` 为用反斜杠运算符数值求得的解。
````

````{tab-item} Python
:sync: python
你需要从 PyPI 安装并导入 `rogues` 包。对每个 $n=10,20,\ldots,70$，令 `A = rogues.prolate(n, 0.4)`，并令 $\mathbf{x}$ 的分量为 $x_k=k/n$，其中 $k=1,\ldots,n$。定义 `b = A@x`，并令 `xtilde` 为用 `numpy.linalg.solve` 数值求得的解。
```` 
`````

制表列出 $n$、$\mathbf{A}$ 的条件数、$\tilde{\mathbf{x}}$ 的观测相对误差，以及上面不等式右端的值。你应该会发现，所有情形下该不等式都成立。
``````

``````{exercise}
:label: problem-cond-triangular

⌨ @problem-linearsystems-triangillcond 指出，线性方程组的解

```{math}
:numbered: false
\mathbf{A} = \begin{bmatrix} 1 & -1 & 0 & \alpha-\beta & \beta \\ 0 & 1 & -1 &
0 & 0 \\ 0 & 0 & 1 & -1 & 0 \\ 0 & 0 & 0 & 1 & -1  \\ 0 & 0 & 0 & 0 & 1
\end{bmatrix}, \quad
\mathbf{b} = \begin{bmatrix} \alpha \\ 0 \\ 0 \\ 0 \\ 1 \end{bmatrix}
```

会随着 $\beta$ 增大而变得不那么准确。取 $\alpha=0.1$，并令 $\beta=10,10^2,\ldots,10^{12}$，制表列出 $\beta$、$|x_1-1|$ 和矩阵的条件数。
``````

``````{exercise}
:label: problem-cond-vandermonde

⌨ 令 $\mathbf{A}_n$ 表示 @vandersystem 中基于等距插值节点 $t_i=i/n$（$i=0,\ldots,n$）构造的范德蒙德矩阵的 $(n+1)\times(n+1)$ 版本。使用 1-范数，绘制 $\kappa(\mathbf{A}_n)$ 随 $n$ 变化的图像，其中 $n=4,5,6,\ldots,20$，并将 $y$ 轴设为对数刻度。（图像几乎是一条直线。）

``````

``````{exercise}
:label: problem-cond-unpivoted

⌨ {eq}`plu-stab-A` 中的矩阵 $\mathbf{A}$ 的不选主元 LU 分解因子由 {eq}`plu-stab-LU` 给出，它们是参数 $\epsilon$ 的函数。取 $\epsilon = 10^{-2},10^{-4},\ldots,10^{-10}$，制成一张表，列出 $\epsilon$、$\kappa(\mathbf{A})$、$\kappa(\mathbf{L})$ 和 $\kappa(\mathbf{U})$。（这表明，通过不选主元的 LU 分解求解问题会变得任意不稳定。）
``````

``````{exercise}
:label: problem-cond-inverse

✍  定义 $\mathbf{A}_n$ 为 $n\times n$ 矩阵 $\displaystyle\begin{bmatrix}
1 & -2 & & &\\
& 1 & -2 & & \\
& & \ddots & \ddots & \\
& & & 1 & -2 \\
& & & & 1
\end{bmatrix}.$

**(a)** 写出 $\mathbf{A}_2^{-1}$ 和 $\mathbf{A}_3^{-1}$。

**(b)** 写出一般情形 $n>1$ 下的 $\mathbf{A}_n^{-1}$。（如有必要，可以用计算机再查看几个情形，直到确信其中的规律。）清楚地论证该结果为何正确。

**(c)** 使用 $\infty$-范数，求 $\kappa(\mathbf{A}_n)$。
``````

``````{exercise}
:label: problem-cond-product

✍ **(a)** 证明：对于 $n\times n$ 的非奇异矩阵 $\mathbf{A}$ 和 $\mathbf{B}$，有 $\kappa(\mathbf{A}\mathbf{B})\le \kappa(\mathbf{A})\kappa(\mathbf{B})$。

**(b)** 举例说明，(a) 部分的结果一般不一定取等号。
``````

``````{exercise}
:label: problem-cond-diagonal
✍  设 $\mathbf{D}$ 为对角 $n\times n$ 矩阵，不要求它可逆。证明在 1-范数下，

```{math}
:numbered: false
\kappa(\mathbf{D}) = \frac{\max_i |D_{ii}|}{\min_i |D_{ii}|}.
```

（提示：参见 @problem-norms-diagnorm。）
``````