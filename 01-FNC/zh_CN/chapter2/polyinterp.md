---
numbering:
  enumerator: 2.1.%s
---
(section-linsys-polyinterp)=

# 多项式插值

```{index} interpolation
```

美国每 10 年进行一次人口普查。假设我们想知道两次普查之间的人口，或者估算未来的人口。一种方法是找出一个经过所有数据点的多项式。[^census]

::::{prf:definition} 多项式插值
:label: definition-polyinterp
给定 $n$ 个点 $(t_1,y_1),\ldots,(t_n,y_n)$，其中所有 $t_i$ 均互不相同。**多项式插值**问题是求一个次数小于 $n$ 的多项式 $p$，使得对所有 $i$，都有 $p(t_i)=y_i$。
::::

按照{numref}`定义 {number} <definition-polyinterp>`中的表述，多项式插值问题有唯一解。求出插值多项式后，就可以在任意位置计算它的值，以估算或预测相应的数值。

[^census]: 我们相当确信，美国人口普查局采用的建模方法比这里介绍的方法复杂得多！

## 将插值表示为线性方程组

给定 $i=1,\ldots,n$ 时的数据 $(t_i,y_i)$，我们要找一个多项式

```{math}
:label: vanderinterp
p(t) = c_1 + c_{2} t + c_3t^2 +  \cdots + c_{n} t^{n-1},
```

使得对所有 $i$，都有 $y_i=p(t_i)$。这些条件用来确定系数 $c_1\ldots,c_n$：

```{math}
\begin{split}
 c_1 + c_2 t_1 + \cdots + c_{n-1}t_1^{n-2} + c_nt_1^{n-1} &= y_1, \\
 c_1 + c_2 t_2 + \cdots + c_{n-1}t_2^{n-2} + c_nt_2^{n-1} &= y_2, \\
 c_1 + c_2 t_3 + \cdots + c_{n-1}t_3^{n-2} + c_nt_3^{n-1} &= y_3, \\
 \vdots \qquad & \\
 c_1 + c_2 t_n + \cdots + c_{n-1}t_n^{n-2} + c_nt_n^{n-1} &= y_n.
 \end{split}
```

这些方程构成了一个关于系数 $c_i$ 的线性方程组：

```{math}
:label: vandersystem
  \begin{bmatrix}
    1 & t_1 & \cdots & t_1^{n-2} & t_1^{n-1} \\
    1 & t_2 & \cdots & t_2^{n-2} & t_2^{n-1} \\
    1 & t_3 & \cdots & t_3^{n-2} & t_3^{n-1} \\
    \vdots & \vdots &  & \vdots & \vdots \\
    1 & t_n & \cdots & t_n^{n-2} & t_n^{n-1} \\
  \end{bmatrix}
  \begin{bmatrix}
    c_1  \\
    c_2  \\
    c_3 \\
    \vdots \\
    c_n
  \end{bmatrix}
  =
  \begin{bmatrix}
    y_1  \\
    y_2  \\
    y_3 \\
    \vdots \\
    y_n
  \end{bmatrix},
```

也可以简写为 $\mathbf{V} \mathbf{c} = \mathbf{y}$。矩阵 $\mathbf{V}$ 是一种特殊类型的矩阵。

```{index} ! Vandermonde matrix
```

::::{prf:definition} 范德蒙德矩阵
:label: definition-vandermonde
给定互不相同的数值 $t_1,\ldots,t_n$，由这些数值构成的{term}`范德蒙德矩阵`是{eq}`vandersystem`中出现的 $n\times n$ 矩阵。
::::

因此，多项式插值问题可以表示为一个以范德蒙德矩阵为系数矩阵的线性方程组。

:::{index} ! Julia; \\
:::

:::{index} ! MATLAB; \\
:::

:::{index} ! Python; solve
:::

``````{important}
`````{tab-set}
````{tab-item} Julia
:sync: julia
在 Julia 中，反斜杠运算符 `\` 用于求解线性方程组。从数学上说，这等价于用左侧矩阵的逆矩阵相乘。
```` 

````{tab-item} MATLAB
:sync: matlab
在 MATLAB 中，反斜杠运算符 `\` 用于求解线性方程组。从数学上说，这等价于用左侧矩阵的逆矩阵相乘。

```` 

````{tab-item} Python
:sync: python
在 Python 中，使用函数 `numpy.linalg.solve` 求解线性方程组。从数学上说，这等价于用第一个参数中的矩阵的逆矩阵相乘。
```` 
`````
``````

::::{prf:example} 多项式插值的线性方程组
:label: demo-interp-vander

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{attention}
请注意，本章及后续章节中的演示都省略了运行某些语句所需的以下语句：

```
using FundamentalsNumericalComputation
``` 

。
:::

:::{embed} #demo-interp-vander-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-interp-vander-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-interp-vander-python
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
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_itrr356e&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_r1yqhz87%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 习题

``````{exercise}
:label: problem-polyinterp-conditions

假设要用次数尽可能低的多项式插值点 $(-1,0)$、$(0,1)$、$(2,0)$、$(3,1)$ 和 $(4,2)$。

**(a)** ✍ 写出关于插值多项式系数的线性方程组。

**(b)** ⌨ 数值求解 (b) 中的方程组。
``````

``````{exercise}
:label: problem-polyinterp-hermite

**(a)** ✍ 假设要寻找一个三次多项式 $p$，满足 $p(-1) =-2$、$p'(-1) =1$、$p(1) = 0$ 和 $p'(1) =-1$。（这称为 *Hermite 插值函数*。）写出关于 $p$ 的系数的线性方程组。

**(b)** ⌨ 数值求解 (a) 中的线性方程组，并绘制 $p$ 在 $-1 \le x \le 1$ 上的图像。
``````

``````{exercise}
:label: problem-polyinterp-census

⌨ 下表给出了三个国家在 30 年间的人口数据（单位：百万；数据来源：*联合国《世界人口展望》*，2019 年）。

|          | 1990 年  |  2000 年  | 2010 年 | 2020 年 |
|:------:|:----------:|:---------:|:---------:|:---------:|
| 美国 | 252.120  | 281.711 | 309.011 | 331.003 |
| 印度 | 873.278 | 1,056.576 | 1,234.281 | 1,380.004 |
| 波兰 | 37.960 | 38.557 | 38.330 | 37.847 |

**(a)** 用三次多项式插值估算美国 2005 年的人口。

**(b)** 用三次多项式插值估算这段时期内波兰人口达到峰值的时间。

**(c)** 用三次多项式插值绘制这段时期内印度人口的图像。图像应标注清晰，并同时显示平滑曲线和原始数据点。
``````

``````{exercise}
:label: problem-polyinterp-delaware

⌨ 下面是美国特拉华州从1790年到1900年每隔十年的官方人口数据：59096、64273、72674、72749、76748、78085、91532、112216、125015、146608、168493、184735。本题中，使用 

```{math}
:numbered: false
t = \frac{\text{year} - 1860}{10}
```

作为自变量（时间变量）。

**(a)** 只使用 1860 年至 1900 年的数据，在同一时间范围内绘制插值多项式，并在图中标出原始数据点。

**(b)** 你可能会认为，增加数据总能改善插值效果，但事实并非如此。使用上面的全部数据构造一个 11 次插值多项式，然后在 1860 年至 1900 年的范围内绘制该多项式。与前一个多项式相比，这个拟合明显差在什么地方？[第 9 章](../globalapprox/overview)将讨论这一现象。
``````
