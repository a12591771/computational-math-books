---
numbering:
  enumerator: 2.3.%s
---
(section-linsys-linear-systems)=

# 线性方程组

现在我们来讨论本章的核心问题：给定一个 $n\times n$ 方阵 $\mathbf{A}$ 和一个 $n$ 维向量 $\mathbf{b}$，求一个 $n$ 维向量 $\mathbf{x}$，使得 $\mathbf{A}\mathbf{x}=\mathbf{b}$。将这些方程逐个写出，得到

```{math}
\begin{split}
  A_{11}x_1 + A_{12}x_2 + \cdots + A_{1n}x_n &= b_1, \\
  A_{21}x_1 + A_{22}x_2 + \cdots + A_{2n}x_n &= b_2, \\
  \vdots  \\
  A_{n1}x_1 + A_{n2}x_2 + \cdots + A_{nn}x_n &= b_n.
\end{split}
```

```{index} matrix inverse
```

如果 $\mathbf{A}$ 可逆，那么解的数学表达式为 $\mathbf{x}=\mathbf{A}^{-1}\mathbf{b}$，因为

```{math}
\begin{split}
  \mathbf{A}^{-1}\mathbf{b} = \mathbf{A}^{-1} (\mathbf{A} \mathbf{x}) = (\mathbf{A}^{-1}\mathbf{A}) \mathbf{x} = \mathbf{I} \mathbf{x}
  = \mathbf{x}.
\end{split}
```

如果 $\mathbf{A}$ 是奇异矩阵，那么 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 可能无解，也可能有无穷多个解。

````{prf:example}
:label: example-singmatrix
定义

```{math}
\mathbf{S} =  \begin{bmatrix}
 0 & 1\\0 & 0
\end{bmatrix},
```

那么很容易验证，对任意实数 $\alpha$，都有

```{math}
\mathbf{S}
\begin{bmatrix}
 \alpha \\ 1
\end{bmatrix}
=
\begin{bmatrix}
 1 \\ 0
\end{bmatrix}.
```

因此，当 $\mathbf{b}=\begin{bmatrix} 1\\0\end{bmatrix}$ 时，线性方程组 $\mathbf{S}\mathbf{x}=\mathbf{b}$ 有无穷多个解。对于 $\mathbf{b}$ 的大多数其他取值，该方程组都无解。
````

## 不要用逆矩阵

矩阵逆在数学讨论和推导中不可或缺。不过，你可能还记得线性代数课上讲过，直接根据原矩阵的元素计算逆矩阵并不简单。你或许会惊讶地发现，矩阵逆在科学计算中几乎不起作用。

:::{important}
计算矩阵的逆不是求解线性方程组的好方法。
:::

事实上，在计算中遇到 $\mathbf{x} = \mathbf{A}^{-1} \mathbf{b}$ 这样的表达式时，我们会把它理解为“求解线性方程组 $\mathbf{A} \mathbf{x} = \mathbf{b}$”，并根据已知的 $\mathbf{A}$ 的性质，采用最合适的算法。

```{index} Julia; \\
```

`````{tab-set}
````{tab-item} Julia
:sync: julia
正如 @demo-interp-vander 所示，反斜杠（符号 `\`，不要与网址中使用的斜杠 `/` 混淆）会调用线性方程组求解功能。
````

````{tab-item} MATLAB
:sync: matlab
在 MATLAB 中，使用反斜杠运算符 `\` 求解线性系统。
```` 

````{tab-item} Python
:sync: python
在 Python 中，使用 `numpy.linalg.solve` 函数求解线性系统。
```` 
`````

::::{prf:example} 求解线性系统
:label: demo-systems-backslash

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-systems-backslash-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-systems-backslash-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-systems-backslash-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_azwzzdej&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_tjl8d0za%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
(section-linsys-triangular)=

## 三角系统

```{index} triangular matrix
```

对于**三角矩阵**构成的系统，求解过程尤其容易说明。例如，考虑下三角系统

```{math}
  \begin{bmatrix}
    4 & 0 & 0 & 0 \\
    3 & -1 & 0 & 0 \\
    -1 & 0 & 3 & 0 \\
    1 & -1 & -1 & 2
  \end{bmatrix} \mathbf{x} =
  \begin{bmatrix}
    8 \\ 5 \\ 0 \\ 1
  \end{bmatrix}.
```

这个系统的第一行只是说明 $4x_1=8$，很容易解得 $x_1=8/4=2$。第二行则说明 $3x_1-x_2=5$。由于 $x_1$ 已知，代入后可得 $x_2 = -(5-3\cdot 2)=1$。类似地，第三行给出 $x_3=(0+1\cdot 2)/3 = 2/3$，最后一行给出 $x_4=(1-1\cdot 2 + 1\cdot 1 + 1\cdot 2/3)/2 = 1/3$。因此，解为

```{math}
  \mathbf{x} =
  \begin{bmatrix} 2 \\ 1 \\ 2/3 \\ 1/3
  \end{bmatrix}.
```

```{index} forward substitution
```

刚才介绍的过程称为{term}`前代法`。对于 $4\times 4$ 的下三角系统 $\mathbf{L}\mathbf{x}=\mathbf{b}$，它对应的公式为

```{math}
:label: forwardsub
\begin{split}
  x_1 &= \frac{b_1}{L_{11}}, \\
  x_2 &= \frac{b_2 - L_{21}x_1}{L_{22}}, \\
  x_3 &= \frac{b_3 - L_{31}x_1 - L_{32}x_2}{L_{33}}, \\
  x_4 &= \frac{b_4 - L_{41}x_1 - L_{42}x_2 - L_{43}x_3}{L_{44}}.
\end{split}
```

```{index} backward substitution
```

对于上三角系统 $\mathbf{U}\mathbf{x}=\mathbf{b}$，可以用类似的方法进行{term}`回代`：先求最后一个分量 $x_n=b_n/U_{nn}$，再依次向前求解。对于 $4\times 4$ 的情形，有

```{math}
  \begin{bmatrix}
    U_{11} & U_{12} & U_{13} & U_{14} \\
    0 & U_{22} & U_{23} & U_{24} \\
    0 & 0 & U_{33} & U_{34} \\
    0 & 0 & 0 & U_{44}
  \end{bmatrix} \mathbf{x} =
  \begin{bmatrix}
    b_1 \\ b_2 \\ b_3 \\ b_4
  \end{bmatrix}.
```

从 $x_4$ 开始，按降序依次求解，得到

```{math}
:label: eq-backsub
\begin{split}
  x_4 &= \frac{b_4}{U_{44}}, \\
  x_3 &= \frac{b_3 - U_{34}x_4}{U_{33}}, \\
  x_2 &= \frac{b_2 - U_{23}x_3 - U_{24}x_4}{U_{22}}, \\
  x_1 &= \frac{b_1 - U_{12}x_2 - U_{13}x_3 - U_{14}x_4}{U_{11}}.
\end{split}
```

显然，只有当系统矩阵的某个对角元素为零时，前代或回代才会失败。我们实际上已经证明了下面的定理。

```{prf:theorem} 三角矩阵的奇异性
:label: theorem-triangle-invert

三角矩阵奇异，当且仅当它至少有一个对角元素为零。
```

## 实现

考虑如何实现方程 {eq}`forwardsub` 所描述的顺序计算过程。显然，我们需要按顺序遍历 $\mathbf{x}$ 的各个分量。在循环的每次迭代中，都要计算一个长度随迭代次数变化的表达式。因此，程序会采用嵌套循环结构。

``````{prf:algorithm} forwardsub
:label: function-forwardsub

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-forwardsub-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-forwardsub-matlab
:::
```` 


````{tab-item} Python
:sync: python
:::{embed} #function-forwardsub-python
:::
````
`````
``````

回代的实现与前代非常相似，见 {numref}`函数 {number} <function-backsub>`。

``````{prf:algorithm} backsub
:label: function-backsub

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-backsub-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-backsub-matlab
:::
```` 


````{tab-item} Python
:sync: python
:::{embed} #function-backsub-python
:::
````
`````
``````

::::{prf:example} 三角方程组
:label: demo-systems-triangular

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-systems-triangular-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-systems-triangular-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-systems-triangular-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_8d8y53s0&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_zejrz4ah%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

@demo-systems-triangular 中的例子初步表明，线性方程组问题的条件数可能很大，因此用浮点算术求解时，解出现较大误差在所难免。我们将在 {numref}`section-linsys-condition-number` 中学习如何识别这类问题。不过，在讲到那里之前，我们还需要讨论如何求解一般的线性方程组，而不只是三角方程组。

## 练习

``````{exercise}
:label: problem-linearsystems-singular
✍ 求一个向量 $\mathbf{b}$，使得方程组 $\begin{bmatrix} 0&1\\0&0 \end{bmatrix} \mathbf{x}=\mathbf{b}$ 无解。
``````

``````{exercise}
:label: problem-linearsystems-triangular
✍ 用手算求解下列三角方程组。

**(a)** $\displaystyle \begin{aligned}
-2x_1  &= -4 \\
x_1  - x_2        &= 2 \\
3x_1 + 2x_2  + x_3 &= 1
\end{aligned} \quad$
**(b)** $\displaystyle \begin{bmatrix}
4 & 0 & 0 & 0 \\
1 & -2 & 0 & 0 \\
-1 & 4 & 4 & 0 \\
2 & -5 & 5 & 1
\end{bmatrix} \mathbf{x} = \begin{bmatrix}
-4 \\ 1 \\ -3 \\ 5
\end{bmatrix}\quad$
**(c)** $\displaystyle \begin{aligned}
3x_1 +  2x_2  +  x_3      &= 1 \\
x_2   -  x_3      &= 2 \\
2 x_3    &= -4
\end{aligned}$
``````

``````{exercise}
:label: problem-linearsystems-triangularcomp
⌨ 使用前一道习题中的 {numref}`函数 {number} <function-forwardsub>` 或 {numref}`函数 {number} <function-backsub>`，求解各个线性系统，得到 $\mathbf{x}$。计算 $\mathbf{b} - \mathbf{A}\mathbf{x}$，验证解是否正确。
``````

``````{exercise}
:label: problem-linearsystems-backsub
⌨ 使用 {numref}`函数 {number} <function-backsub>` 求解下列线性系统。计算 $\mathbf{b} - \mathbf{U}\mathbf{x}$，验证解是否正确。

**(a)** $\;\begin{bmatrix}
3 & 1 & 0  \\
0 & -1 & -2  \\
0 & 0 & 3  \\
\end{bmatrix} \mathbf{x} = \begin{bmatrix}
1 \\ 1 \\ 6
\end{bmatrix}\qquad$
**(b)** $\;\begin{bmatrix}
3 & 1 & 0 & 6 \\
0 & -1 & -2 & 7 \\
0 & 0 & 3 & 4 \\
0 & 0 & 0 & 5
\end{bmatrix} \mathbf{x} = \begin{bmatrix}
4 \\ 1 \\ 1 \\ 5
\end{bmatrix}$
``````

``````{exercise}
:label: problem-linearsystems-lumpstring
设一根绳子在水平面内被拉紧，张力为 $\tau$，两端固定在 $x=0$ 和 $x=1$ 处。在 $n-1$ 个等间距位置 $x_k=k/n$（$k=1,\ldots,n-1$）分别挂上小质量块 $m_i$，然后让绳子达到平衡。这会使绳子发生竖直位移。记 $q_k$ 为绳子在 $x_k$ 处的位移。若位移不太大，则力平衡方程可近似写为

```{math}
:numbered: false
n \tau (q_k - q_{k-1}) + n\tau (q_k - q_{k+1}) =
m_k g, \qquad k=1,\ldots,n-1,
```

其中，$g=-9.8$ m/s$^2$ 是重力加速度；由于绳子两端固定，我们定义 $q_0=0$ 和 $q_n=0$。由此得到关于 $q_1,\ldots,q_{n-1}$ 的线性系统。

**(a)** ✍ 证明，力平衡方程可以写成线性系统 $\mathbf{A}\mathbf{q}=\mathbf{f}$，其中 $\mathbf{q}$ 是由未知位移组成的向量，$\mathbf{A}$ 是一个 $(n-1)\times(n-1)$ 的三对角矩阵（即若 $|i-j|>1$，则 $A_{ij}=0$）。

**(b)** ⌨  令 $\tau=10$ N，并对每个 $k$ 取 $m_k=(1/10n)$ kg。使用反斜杠运算符，分别求 $n=8$ 和 $n=40$ 时的位移，并在同一张图上绘出两种情形下 $0\le x \le 1$ 范围内的 $\mathbf{q}$。（作图时别忘了包含 $x=0$ 和 $x=1$ 处的零值。）

**(c)** ⌨  对 $m_k = (k/5n^2)$ kg 的情形重复 (b)。
``````

``````{exercise}
:label: problem-linearsystems-inverse
⌨  若 $\mathbf{B}\in\real^{n \times p}$ 的列为 $\mathbf{b}_1,\ldots,\mathbf{b}_p$，那么可以将 $p$ 个线性方程组写在一起，记为 $\mathbf{A} \mathbf{X} = \mathbf{B}$，其中 $\mathbf{X}$ 是一个 $n\times p$ 矩阵。具体来说，这个方程意味着对 $j=1,\ldots,p$，都有 $\mathbf{A} \mathbf{x}_j = \mathbf{b}_j$。

**(a)** 修改 {numref}`函数 {number} <function-forwardsub>` 和 {numref}`函数 {number} <function-backsub>`，使它们能够处理第二个输入为 $n\times p$ 矩阵、$p\ge 1$ 的情形。

**(b)** 若 $\mathbf{A} \mathbf{X}=\mathbf{I}$，则 $\mathbf{X}=\mathbf{A}^{-1}$。利用这一事实编写函数 `ltinverse`，调用修改后的 **forwardsub** 求下三角矩阵的逆。至少用两个非平凡矩阵测试你的函数。（这里提醒一下：这只是一道练习题；在数值计算实践中，求矩阵的逆很少是个好主意！）
``````

``````{exercise}
:label: problem-linearsystems-triangillcond
⌨ @demo-systems-triangular 展示了如下方程组 $\mathbf{A}\mathbf{x}=\mathbf{b}$ 的解：

```{math}
:numbered: false
\mathbf{A} = \begin{bmatrix} 1 & -1 & 0 & \alpha-\beta & \beta \\ 0 & 1 & -1 &
0 & 0 \\ 0 & 0 & 1 & -1 & 0 \\ 0 & 0 & 0 & 1 & -1  \\ 0 & 0 & 0 & 0 & 1
\end{bmatrix}, \quad
\mathbf{b} = \begin{bmatrix} \alpha \\ 0 \\ 0 \\ 0 \\ 1 \end{bmatrix}.
```

使用 {numref}`函数 {number} <function-backsub>`，取 $\alpha=0.1$，并令 $\beta=10,100,10^3,\ldots,10^{12}$，求解并列表记录 $\beta$ 和 $|x_1-1|$ 的值。（{numref}`section-linsys-condition-number` 将解释这种现象。）
``````
