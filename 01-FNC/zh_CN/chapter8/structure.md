---
numbering:
  enumerator: 8.1.%s
---
(section-krylov-structure)=

# 稀疏性与结构

```{index} ! sparse matrix
```

除非矩阵是**稀疏**的，否则计算机无法将非常大的矩阵完整存储在主存中。稀疏矩阵含有*结构零元*，也就是已知恰为零的元素。例如，图的邻接矩阵中，没有边相连的位置对应的元素就是零。为了高效地存储和运算稀疏矩阵，我们不会把它表示成包含所有元素的数组。稀疏矩阵有多种存储格式；大致可以把它想象成由所有非零位置 $(i,j)$ 对应的三元组 $(i,j,A_{ij})$ 组成的存储结构。

## 稀疏矩阵的计算

```{index} adjacency matrix
```

许多实际应用中的图，其边数远少于 $n$ 个节点所能形成的最多 $n^2$ 条边。因此，这些图的邻接矩阵大多是零元素，应采用稀疏格式表示。

::::{prf:example} 稀疏性
:label: demo-structure-sparse

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-sparse-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-sparse-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-sparse-python
:::
````
`````

::::

```{index} fill-in of sparse matrices
```

如果矩阵操作数是稀疏矩阵，那么 `+`、`-`、`*` 和 `^` 等算术运算会保留并利用稀疏性。不过，矩阵运算可能会显著降低稀疏程度，这种现象称为**填充**。

::::{prf:example} 稀疏矩阵的填充
:label: demo-structure-fill

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-fill-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-fill-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-fill-python
:::
````
`````

::::

## 带状矩阵

```{index} banded matrix
```

一种特别重要的稀疏矩阵是带状矩阵。回忆一下 {numref}`section-linsys-structure`：如果 $j-i > p$ 蕴含 $A_{ij}=0$，就称 $\mathbf{A}$ 的**上带宽**为 $p$；如果 $i-j > q$ 蕴含 $A_{ij}=0$，就称其**下带宽**为 $q$。总**带宽**定义为 $p+q+1$。在许多应用中，每个元素只与少数相邻元素直接相互作用，因此自然会出现带状矩阵。

```{index} LU factorization
```

不选主元时，LU 分解会保持带宽；但选主元可能改变带状结构，甚至将其破坏。

::::{prf:example} 带状矩阵
:label: demo-structure-sparseband

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-sparseband-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-sparseband-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-sparseband-python
:::
````
`````

::::

## 线性方程组与特征值

如果矩阵是稀疏矩阵，反斜杠运算符会自动尝试采用适用于稀疏矩阵的 Cholesky 分解，或带选主元的 LU 分解。求解线性方程组所需的时间取决于矩阵的稀疏模式，可能远低于一般情况下所需的 $O(n^3)$。

```{index} eigenvalue decomposition
```

对于非常大的矩阵，你大概不会想求出它的全部特征值和特征向量。在 {numref}`section-krylov-subspace` 中，我们将介绍一种算法背后的一些数学原理。该算法可以求出指定数量的特征值：这些特征值的模最大、位于最左端或最右端，或者最接近给定的复数。

::::{prf:example} 稀疏矩阵的特征值
:label: demo-structure-linalg

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-structure-linalg-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-structure-linalg-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-structure-linalg-python
:::
````
`````

::::

## 练习

``````{exercise}
:label: problem-structure-spdiagm
⌨ 使用 `spdiagm` 构造这几个 $50\times 50$ 矩阵

```{math}
\mathbf{A} =
\begin{bmatrix}
-2 & 1 & & &  \\
1 & -2 & 1 & &  \\
& \ddots & \ddots & \ddots & \\
& & 1 & -2 & 1 \\
& & & 1 & -2
\end{bmatrix}, \qquad
\mathbf{B} =
\begin{bmatrix}
-2 & 1 & & & 1 \\
1 & -2 & 1 & &  \\
& \ddots & \ddots & \ddots & \\
& & 1 & -2 & 1 \\
1 & & & 1 & -2
\end{bmatrix}.
```

对每个矩阵，使用 `spy`，并检查四个角上的 $5\times 5$ 子矩阵，以验证矩阵构造是否正确。
``````

``````{exercise}
:label: problem-structure-factoring
⌨ 本题需要用到 @demo-structure-fill 中的矩阵。
`````{tab-set}
````{tab-item} Julia
:sync: julia
点击链接下载[数据文件](https://raw.github.com/fncbook/fnc/master/chapter8/smallworld.mat)。
``` julia
using MAT
A = matread("smallworld.mat")["A"]
```
```` 

````{tab-item} MATLAB
:sync: matlab
点击链接下载[数据文件](https://raw.github.com/fncbook/fnc/master/chapter8/smallworld.mat)。
``` matlab
load smallworld
```
```` 

````{tab-item} Python
:sync: python
右键单击链接并选择“另存为……”以下载[数据文件](https://raw.github.com/fncbook/fnc/master/chapter8/smallworld.mtx)。
``` python
import scipy.io as spio
A = spio.mmread("smallworld.mtx")
```
```` 
`````

**(a)** 求 $\mathbf{A}$、$\mathbf{A}^2$、$\mathbf{A}^4$ 和 $\mathbf{A}^8$ 的稠密度（非零元素个数除以元素总数）。（你应该会发现，稠密度随 $\mathbf{A}$ 的幂次增加而增大。）

**(b)** LU 分解的因子通常至少会部分保留稀疏性。使用 `lufact` (@function-lufact) 求 $\mathbf{A}$ 的 $\mathbf{L}$ 和 $\mathbf{U}$ 因子的稠密度。（如果出错，请先将矩阵转换为稠密矩阵。）

**(c)** 使用 `qrfact` (@function-qrfact) 对 QR 分解重复 (b)。（如果出错，请先将矩阵转换为稠密矩阵。）
``````

``````{exercise}
:label: problem-structure-roswell
⌨ 邻接矩阵的一种用途是分析一组成员之间的链接。通过以下步骤，从 @demo-structure-sparse 获取邻接矩阵 $\mathbf{A}$：

`````{tab-set}
````{tab-item} Julia
:sync: julia
点击链接下载 [roswell.mat](roswell.mat) 并保存（可能需要修正文件名）。
``` julia
using MAT
A = matread("roswell.mat")["A"]
```
```` 

````{tab-item} MATLAB
:sync: matlab
点击链接下载 [roswell.mat](roswell.mat) 并保存（可能需要修正文件名）。
``` matlab
load roswell
```
```` 

````{tab-item} Python
:sync: python
点击链接下载 [roswell.mtx](roswell.mtx) 并保存（可能需要修正文件名）。
``` python
import scipy.io as spio
A = spio.mmread("roswell.mtx")
```
```` 
`````

该矩阵记录了与新墨西哥州罗斯威尔镇有关的网站之间的链接；当且仅当网站 $i$ 链接到网站 $j$ 时，$A_{ij}=1$。

**(a)** 用数值方法验证该矩阵不包含网站指向自身的链接。

**(b)** 用数值方法验证 $\mathbf{A}$ 不是对称矩阵。（因此，它对应的图是有向图。）

**(c)** 这组网站中有多少个网站没有被组内任何其他网站指向？

**(d)** 哪个网站指向的其他网站最多？

**(e)** 哪个网站被其他网站指向的次数最多？这是一种粗略判断最重要网站的方法。

**(f)** 网站有序对共有 $2790^2$ 种可能的连接方式。通过长度不超过三的链接游走可以连通的有序对，占这些有序对的比例是多少？


```{index} ! graph Laplacian matrix, ! degree matrix
```
``````

``````{exercise}
:label: problem-structure-laplacian
⌨ [图拉普拉斯矩阵](wiki:Laplacian_matrix)定义为 $\mathbf{L}=\mathbf{D}-\mathbf{A}$，其中 $\mathbf{A}$ 是邻接矩阵，$\mathbf{D}$ 是*度矩阵*，即对角矩阵，其对角元为 $d_{jj}=\sum_{i=1}^n a_{ij}$。 

按照 @problem-structure-roswell 中的说明构造邻接矩阵 $\mathbf{A}$。然后求 $\mathbf{L}$ 中绝对值最大的五个特征值。
``````

``````{exercise}
:label: problem-structure-actorsmat
⌨ 参照 @problem-insight-actors 中的说明，载入矩阵 $\mathbf{A}$。该矩阵记录了 [互联网电影数据库](wiki:IMDb) 中 127,823 部电影里 392,400 名演员的出演情况。具体来说，若演员 $j$ 出演了电影 $i$，则 $A_{ij}=1$；其余元素均为零。

**(a)** 任一部电影中出演的演员人数最多是多少？

**(b)** 有多少名演员恰好出演了三部电影？

**(c)** 定义 $\mathbf{C}=\mathbf{A}^T\mathbf{A}$。$\mathbf{C}$ 有多少个非零元素？$C_{ij}$ 有什么含义？
``````

```{index} ! Helmholtz equation
```

``````{exercise}
:label: problem-structure-helmholtz
⌨ 由描述波传播的 [亥姆霍兹方程](wiki:Helmholtz_equation) 得到的矩阵可按下式定义：

```julia
A = FNC.poisson(n) - k^2*I;
```
其中 $k$ 是实参数。令 $n=50$。

**(a)** 令 $k=1$。$\mathbf{A}$ 的大小是多少？它的稠密度是多少？

**(b)** 仍取 $k=1$，使用 `eigs` 求 $\mathbf{A}$ 中绝对值最大的四个特征值和绝对值最小的四个特征值。（示例见 @demo-structure-linalg。）

**(c)** 所有特征值均为实数。求一个 $k$ 值，使得 $\mathbf{A}$ 恰有三个负特征值。
``````