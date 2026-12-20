---
numbering:
  enumerator: 2.6.%s
---
(section-linsys-pivoting)=

# 行主元选取

```{index} matrix factorization; LU
```

如 {numref}`section-linsys-lu` 所述，并非对每个非奇异矩阵 $\mathbf{A}$，分解 $\mathbf{A}=\mathbf{L}\mathbf{U}$ 都是稳定的。事实上，这种分解甚至不一定存在。

::::{prf:example} 朴素 LU 分解失败
:label: demo-pivoting-fail

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pivoting-fail-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pivoting-fail-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pivoting-fail-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_gtnp4zu6&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_qjoq3ml2%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

在 {numref}`section-linsys-lu` 中，我们指出，LU 分解等价于不交换行的高斯消去法。然而，在 @demo-pivoting-fail 这类情形中，为避免除以零，必须交换行。接下来，我们将对外积过程作一项修改，以实现同样的效果。

## 选择主元

```{index} ! pivoting
```

{numref}`Function {number} <function-lufact>` 第 16 行的分母中出现了 $\mathbf{U}$ 的对角元素，这个元素称为其所在列的**主元**。为避免主元为零，我们将在当前处理的列中选取绝对值最大的可用元素作为主元。这种方法称为**行主元选取**。

```{prf:definition} 行主元选取
:label: definition-pivoting
消去第 $j$ 列时，选取第 $j$ 列中绝对值最大的元素作为主元。（若有多个元素并列最大，则选取行索引最小的元素。）
```

::::{prf:example} LU 分解中的行主元选取
:label: demo-pivoting-fix

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pivoting-fix-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pivoting-fix-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pivoting-fix-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_l88h8fov&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_lz7tsi0r%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

稍后我们会再讨论 $\mathbf{L}$ 不再具有三角形结构的问题。不过，首先还有一个问题需要回答：如果某一步中，目标列的所有元素都为零，也就是说没有可用的主元，该怎么办？幸运的是，这个悬而未决的问题很容易解决，不过证明略超出本书的讨论范围。

```{prf:theorem} 行主元选取
:label: theorem-pivot
采用行主元选取的 LU 分解能够完成，当且仅当原矩阵可逆。
```

奇异矩阵对应的线性方程组要么无解，要么有无穷多解。无论哪种情况，都需要采用 LU 分解以外的方法来处理。

## 置换

尽管 @demo-pivoting-fix 中得到的 $\mathbf{L}$ 不再是单位下三角矩阵，但它与这种形式很接近。实际上，只需将它的各行顺序倒转即可。

::::{prf:example} 将主元选取视为行置换
:label: demo-pivoting-permute

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pivoting-permute-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pivoting-permute-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pivoting-permute-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_iapwbhbq&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_25kgtz7h%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

原则上，如果把由主元位置确定的行置换一次性应用于原矩阵 $\mathbf{A}$，就不需要再进行主元选取。但在实际操作中，我们无法立即从原矩阵 $\mathbf{A}$ 确定这个置换；唯一的办法是运行算法来求出它。不过，在算法结束时得到这个置换后，我们就可以用它写出一个简单的关系式。

```{index} ! matrix factorization; pivoted LU, ! PLU factorization
```

::::{prf:definition} PLU 分解
:label: definition-plu
给定一个 $n\times n$ 矩阵 $\mathbf{A}$，其 {term}`PLU 分解`由一个单位下三角矩阵 $\mathbf{L}$、一个上三角矩阵 $\mathbf{U}$，以及整数 $1,\ldots,n$ 的一个排列 $i_1,\ldots,i_n$ 构成，并满足

$$\tilde{\mathbf{A}} = \mathbf{L}\mathbf{U},$$

其中，$\tilde{\mathbf{A}}$ 的第 $1,\ldots,n$ 行依次是 $\mathbf{A}$ 的第 $i_1,\ldots,i_n$ 行。
::::

{numref}`函数 {number} <function-plufact>` 展示了 PLU 分解的实现。[^PLU]

[^PLU]: 不选主元的 LU 分解没有实用价值，因此在实践中，“LU 分解”一词通常指带主元选取的 LU 分解。

``````{prf:algorithm} plufact
:label: function-plufact

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-plufact-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-plufact-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-plufact-python
:::
````
`````
``````

理想情况下，PLU 分解与不选主元的 LU 分解一样，渐近需要约 $\frac{2}{3}n^3$ 次浮点运算。然而，{numref}`函数 {number} <function-plufact>` 中的实现并未达到这一最优运算量。与 {numref}`函数 {number} <function-lufact>` 一样，为了便于理解，它对结构上已知为零的元素也执行了不必要的运算。

## 线性方程组

{numref}`函数 {number} <function-plufact>` 的输出是对行置换后的 $\mathbf{A}$ 所作的分解。因此，给定线性方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$，在进行前代和回代之前，我们必须以相同的方式置换 $\mathbf{b}$。这等价于改变线性方程组中各方程的顺序，不会影响方程组的解。

::::{prf:example} 用 PLU 分解求解线性方程组
:label: demo-pivoting-usage

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pivoting-usage-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pivoting-usage-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pivoting-usage-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_1t0ecgbl&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_9cjlodlb%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

虽然{numref}`函数 {number} <function-plufact>`的实现可以胜任基本工作，但它并非实际求解线性方程组的最佳选择。每种语言都提供了自己的内置 PLU 分解函数。

::::{prf:example} 内置 PLU 分解
:label: demo-pivoting-builtin

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pivoting-builtin-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pivoting-builtin-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pivoting-builtin-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_o256xozz&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_g6v6a9m8%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 稳定性

```{index} stability
```

行主元选取算法有一个细节看起来可能有些随意：为什么要在一列中选取绝对值最大的主元，而不是选取该列中最靠上的非零元素？答案是数值稳定性。

::::{prf:example} PLU 分解的稳定性
:label: demo-pivoting-stable
设

```{math}
:label: plu-stab-A
\mathbf{A} =
  \begin{bmatrix}
    -\epsilon & 1 \\ 1 & -1
  \end{bmatrix}.
```

如果 $\epsilon=0$，那么对 $\mathbf{A}$ 不进行选主元的 LU 分解会失败。但如果 $\epsilon\neq 0$，原则上我们可以不选主元。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pivoting-stable-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pivoting-stable-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pivoting-stable-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_e0k1ky8e&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_t2r0pfm7%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

不进行选主元时，求得这个 $\mathbf{A}$ 的因子为

```{math}
:label: plu-stab-LU
  \mathbf{L} = 
  \begin{bmatrix}
    1 & 0 \\ -\epsilon^{-1} & 1 
  \end{bmatrix}, \qquad 
  \mathbf{U} = 
  \begin{bmatrix}
    -\epsilon & 1 \\ 0 & \epsilon^{-1}-1 
  \end{bmatrix}.
```

出于我们将在 {numref}`section-linsys-condition-number` 中量化的原因，求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 是良态的，但求解 $\mathbf{L}\mathbf{z}=\mathbf{b}$ 和 $\mathbf{U}\mathbf{x}=\mathbf{z}$ 这两个问题的条件数都约为 $1/\epsilon^2$。因此，当 $\epsilon$ 很小时，用不选主元的 LU 分解求解原线性方程组会非常不稳定。

有些令人意外的是，通过 PLU 分解求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$，从严格意义上说也不稳定。事实上，已知一些解不稳定的例子，但在实践中却从未遇到过。关于这种现象为何出现，我们有大量证据，也有一些解释，但仍未完全弄清楚。尽管如此，对于一般线性方程组，PLU 分解仍然是首选算法。

## 练习

``````{exercise}
:label: problem-pivoting-byhand

✍ 手算下列矩阵的带主元 LU 分解。

**(a)** $\quad \displaystyle \begin{bmatrix}
2 & 3 & 4 \\
4 & 5 & 10 \\
4 & 8 & 2
\end{bmatrix},\qquad$
**(b)** $\quad \displaystyle \begin{bmatrix}
1 & 4 & 5 & -5 \\
-1 & 0 & -1 & -5 \\
1 & 3 & -1 & 2 \\
1 & -1 & 5 & -1 
\end{bmatrix}$.
``````

``````{exercise}
:label: problem-pivoting-grouping

✍ 设 $\mathbf{A}$ 是方阵，$\mathbf{b}$ 是长度相容的列向量。 

`````{tab-set}
````{tab-item} Julia
:sync: julia
下面是求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的正确代码：

``` julia
L, U, p = lu(A)
x = U \ (L \ b[p])
```

假设你把上面的最后一行替换为

``` julia
x = U \ L \ b[p]
```
```` 

````{tab-item} MATLAB
:sync: matlab
下面是求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的正确代码：

``` matlab
[L, U, p] = lu(A, 'vector');
x = U \ (L \ b(p));
```

如果把上面最后一行改成

``` matlab
x = U \ L \ b(p);
```
```` 

````{tab-item} Python
:sync: python
下面是求解 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的正确代码：

``` python
from scipy.linalg import lu, solve
p, L, U = lu(A, p_indices=True)
x = solve(U, solve(L, b[p]))
```

如果把上面最后一行改成

``` python
x = solve(solve(U, L), b[p])
```
```` 
`````

用 $\mathbf{L}$、$\mathbf{U}$、$\mathbf{p}$ 和 $\mathbf{b}$ 表示，实际求得的向量是什么？
``````

``````{exercise}
:label: problem-pivoting-flip

✍ 假设 `A` 是一个 $4\times 6$ 矩阵，并定义

`````{tab-set}
````{tab-item} Julia
:sync: julia
``` julia
B = A[end:-1:1, end:-1:1]
```
```` 

````{tab-item} MATLAB
:sync: matlab
``` matlab
B = A(end:-1:1, end:-1:1)
```
````

```{tab-item} Python
:sync: python
``` python
B = A[::-1, ::-1]
```
`````

证明存在矩阵 $\mathbf{P}$ 和 $\mathbf{Q}$，使得 $\mathbf{B} = \mathbf{P} \mathbf{A} \mathbf{Q}$。
```````

``````{exercise}
:label: problem-pivoting-perminverse
✍ 一个 $n\times n$ 的*置换矩阵* $\mathbf{P}$，是对单位矩阵的各行重新排列得到的矩阵。左乘 $\mathbf{P}$ 会将 $\mathbf{A}$ 的第 $1,2,\ldots,n$ 行分别移至新位置 $i_1,i_2,\ldots,i_n$。因此，$\mathbf{P}$ 可以表示为

```{math}
:numbered: false
\mathbf{P} = \mathbf{e}_{i_1}\mathbf{e}_1^T + \mathbf{e}_{i_2}\mathbf{e}_2^T + \cdots + \mathbf{e}_{i_n}\mathbf{e}_n^T.
```

**(a)** 取 $n=4$，且 $i_1=3$、$i_2=2$、$i_3=4$、$i_4=1$。将求和中的四项分别写成矩阵，再把它们相加，求出 $\mathbf{P}$。

**(b)** 利用一般情形下的公式证明 $\mathbf{P}^{-1}=\mathbf{P}^T$。（提示：要证明 $\mathbf{Z}$ 是 $\mathbf{P}$ 的逆，只需证明 $\mathbf{P}\mathbf{Z}=\mathbf{I}$ 或 $\mathbf{Z}\mathbf{P}=\mathbf{I}$。）
``````
