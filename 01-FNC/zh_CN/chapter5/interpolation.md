---
numbering:
  enumerator: 5.1.%s
---
(section-localapprox-interpolation)=

# 插值问题

```{index} ! interpolation
```

:::{prf:definition} 插值问题
:label: definition-interpolation
给定 $n+1$ 个互异点 $(t_0,y_0)$、$(t_1,y_1),\ldots,(t_n,y_n)$，其中 $t_0<t_1<\ldots <t_n$，这些点称为{term}`节点`。**插值问题**是要寻找一个函数 $p(x)$，称为**插值函数**，使得对 $k=0,\dots,n$，都有 $p(t_k)=y_k$。
:::

本章用 $t_k$ 表示节点，用 $x$ 表示连续自变量。

```{index} Julia; indexing arrays
```

:::{attention}
插值节点的编号从 0 到 $n$。这种编号方式便于表述数学结论，但在 Julia 这类向量索引从 1 开始的语言中不太方便。我们采用的做法是：*计算机代码中的索引与数学公式中同名索引含义相同*，因此，在用作索引时必须将其加 1。
:::

## 多项式

```{index} interpolation; by polynomials
```

多项式显然是最先考虑的插值函数。多项式易于处理，而且在 {numref}`section-linsys-polyinterp` 中，我们看到，可以通过求解线性方程组来确定一个多项式的系数，使它经过平面上给定点集中的每一个点。不过，多项式插值并非总能得到可用的结果，这样的例子并不难找到。

::::{prf:example} 多项式插值的问题
:label: demo-interpolation-global

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-interpolation-global-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-interpolation-global-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-interpolation-global-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_hjm7x8nm&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_zny576te%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

```{prf:observation}
随着多项式次数增加，在等距节点上进行多项式插值会变得病态。
```

在第 9 章中，我们将探讨 @demo-interpolation-global 最后一幅图中的大幅振荡；结果表明，对于多项式，必须放弃等距节点或令 $n\to\infty$。本章其余部分将把 $n$ 控制在较小的范围内，而不对节点作任何限制。

## 分段多项式

```{index} interpolation; by piecewise polynomials
```

为了在插值大型数据集时保持多项式次数较低，我们将从**分段多项式**中选取插值函数。具体来说，对于 $k=1,\ldots,n$，插值函数 $p$ 在每个子区间 $[t_{k-1},t_k]$ 上都必须是多项式。

````{prf:example}
节点为 $t_0=-2$、$t_1=0$、$t_2=1$ 和 $t_3=4$ 时，分段多项式的例子包括 $p_1(x)=x+1$、$p_2(x)=\operatorname{sign}(x)$、$p_3(x)=|x-1|^{3}$ 和 $p_4(x)=(\max\{0,x\})^{4}$。注意，$p_{1}$、$p_{2}$ 和 $p_4$ 对节点集 $\{t_0,t_1,t_3\}$ 也都是分段多项式，但 $p_3$ 不是。
````

通常，我们会预先指定 $p(x)$ 的每个多项式片段的最高次数 $d$。次数不超过 $d$ 的分段多项式有一个重要性质：它们构成一个向量空间。也就是说，次数不超过 $d$ 的分段多项式的任意线性组合仍是次数不超过 $d$ 的分段多项式。如果 $p$ 和 $q$ 共用同一组节点，那么它们的线性组合也是关于这组节点的分段多项式。

::::{prf:example} 分段多项式插值
:label: demo-interpolation-pwise

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-interpolation-pwise-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-interpolation-pwise-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-interpolation-pwise-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_irhl0g18&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_enqwiedb%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

我们将在 {numref}`section-localapprox-pwlin` 中更详细地讨论分段线性插值，并在 {numref}`section-localapprox-splines` 中考察分段三次插值。

## 插值的条件性

在插值问题中，给定 $k=0,\ldots,n$ 时的值 $(t_k,y_k)$。我们把问题中的节点 $t_k$ 视为固定，并令 $a=t_0$、$b=t_n$。于是，插值问题的数据由向量 $\mathbf{y}$ 构成，而问题的结果是定义在 $[a,b]$ 上的一个函数。

设 $\mathcal{I}$ 是一种根据数据向量生成插值函数的规则。也就是说，$\mathcal{I}(\mathbf{y})=p$，其中对所有 $k$ 都有 $p(t_k)=y_k$。我们将要讨论的插值方法都是*线性的*，即

```{math}
:label: interp-linearity
\cI(\alpha\mathbf{y} + \beta\mathbf{z}) = \alpha \cI(\mathbf{y}) + \beta \cI(\mathbf{z})
```

对所有向量 $\mathbf{y},\mathbf{z}$ 以及标量 $\alpha,\beta$，上述关系都成立。

线性大大简化了插值分析。首先，对于任意数据向量 $\mathbf{y}$，都有标准表示 $\mathbf{y}=\sum y_k \mathbf{e}_k$；一如既往，$\mathbf{e}_k$ 表示单位矩阵的一列。[^startzero] 因此，由线性可得，

[^startzero]: 更准确地说，我们用 $\mathbf{e}_k$ 表示一个 $(n+1)\times (n+1)$ 单位矩阵的第 $k+1$ 列，因为线性代数中从 1 开始编号。

```{math}
:label: interp-cardinal1
\cI( \mathbf{y} ) = \cI \left( \sum_{k=0}^n y_k \mathbf{e}_k  \right) = \sum_{k=0}^n y_k \cI( \mathbf{e}_k ).
```

上式求和中的函数具有特殊意义。

```{index} ! cardinal function
```

::::{prf:definition} 基函数
:label: definition-cardinalfunction
对于节点集 $t_0,\ldots,t_n$，{term}`基函数` $\phi_k$ 是满足以下插值条件的函数：在 $(t_k,1)$ 处取值为 1，并在所有 $j\neq k$ 时于 $(t_j,0)$ 处取值为 0。
::::

对于任意一组 $n+1$ 个节点，都有 $n+1$ 个基函数 $\phi_0,\ldots,\phi_n$，每个基函数对应这组节点中的一个插值节点。我们用下式完成 {eq}`interp-cardinal1`：

```{math}
:label: interp-cardinal2
\cI( \mathbf{y} ) = \sum_{k=0}^n y_k \phi_k.
```

下面的结果使用无穷范数（也称最大范数），其定义为

```{math}
:label: norm-function-inf
\| f\|_{\infty} = \max_{x \in [a,b]} |f(x)|.
```

```{index} condition number; of interpolation
```

````{prf:theorem} 插值的条件性
:label: theorem-interp-conditioning
设 $\cI$ 是定义在节点 $t_0,\ldots,t_n$ 上的线性插值方法。那么相对于无穷范数，$\cI$ 的绝对条件数满足
  
```{math}
:label: interp-conditioning
\max_{0\le k \le n}\, \bigl\| \phi_k \bigr\|_\infty \le \kappa(\mathbf{y}) \le  \sum_{k=0}^n  \, \bigl\| \phi_k \bigr\|_\infty,
```

其中 $\phi_k$ 是基插值函数。
````

::::{prf:proof}
:enumerated: false

假设数据向量从 $\mathbf{y}$ 扰动为 $\mathbf{y}+ \mathbf{d}$。那么

```{math}
:label: lininterp-perturb
  \cI(\mathbf{y} + \mathbf{d}) - \cI(\mathbf{y}) = \cI(\mathbf{d}) = \sum_{k=0}^n d_k \phi_k.
```

因此

```{math}
\frac{\bigl\|\cI(\mathbf{y} + \mathbf{d}) - \cI(\mathbf{y}) \bigr\|_{\infty}}{\| \mathbf{d} \|_{\infty}} =
\left\|\, \sum_{k=0}^{n} \frac{d_k}{\|\mathbf{d} \|_{\infty}} \phi_k \,  \right\|_{\infty}.
```

绝对条件数是对所有 $\mathbf{d}$ 取上述量的最大值。设 $j$ 满足 $\|\phi_j\|_\infty$ 最大。取 $\mathbf{d}=\mathbf{e}_j$，便得到 {eq}`interp-conditioning` 中的第一个不等式。另一个不等式由三角不等式得出：

$$
\left\| \, \sum_{k=0}^{n} \frac{d_k}{\|\mathbf{d} \|_{\infty}} \phi_k \,  \right\|_{\infty} \le \sum_{k=0}^{n} \frac{|d_k|}{\|\mathbf{d} \|_{\infty}} \| \phi_k \|_\infty.
$$

由于对所有 $k$ 都有 $|d_k|\le \|\mathbf{d}\|_\infty$，至此便证明了 {eq}`interp-conditioning`。
::::

::::{prf:example} 插值的条件性
:label: demo-interp-cond

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-interp-cond-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-interp-cond-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-interp-cond-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_fpxmd8df&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_rxptofov%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-interpolation-spline
⌨ 创建向量 $\mathbf{t}$，其元素为 $-2, -1, 0, \dots, 4$；再创建向量 $\mathbf{y}$，其中对于 $\mathbf{t}$ 的每个元素 $t_i$，都有 $y_i= \tanh(t_i)$。

**(a)** 按照 @demo-interpolation-global 的方法，构造数据的多项式插值函数并绘图，同时叠加数据的散点图。

**(b)** 按照 @demo-interpolation-pwise 的方法，构造数据的三次样条插值函数并绘图，同时叠加数据的散点图。
``````

``````{exercise}
:label: problem-interpolation-life
⌨ 下表给出了美国居民按出生年份划分的预期寿命。

| 1980 | 1985 | 1990 | 1995 | 2000 | 2005 | 2010 |
|:---:|:----:|:-----:|:----:|:----:|:----:|:----:|
| 73.7 | 74.7 | 75.4 | 75.8 | 77.0 | 77.8 | 78.7 |

**(a)** 将“自 1980 年起的年数”定义为自变量，按照 @demo-interpolation-global 的方法构造并绘制数据的多项式插值函数。

**(b)** 按照 @demo-interpolation-pwise 的方法构造并绘制分段三次插值函数。

**(c)** 用这两种方法估算一位 2007 年出生者的预期寿命。哪个估值更可信？
``````

``````{exercise}
:label: problem-interpolation-saucer
⌨ 下面两个向量描述了一个飞碟的形状。

``` julia
x = [ 0, 0.51, 0.96, 1.06, 1.29, 1.55, 1.73, 2.13, 2.61, 
2.19, 1.76, 1.56, 1.25, 1.04, 0.58, 0 ]
y = [ 0, 0.16, 0.16, 0.43, 0.62, 0.48, 0.19, 0.18, 0, 
-0.12, -0.12, -0.29, -0.30, -0.15, -0.16, 0 ]
```
我们可以把 $x$ 和 $y$ 都看作参数 $s$ 的函数，其中给定的点对应于 $s=0,1,\ldots,15$。

**(a)** 按照 @demo-interpolation-pwise 的方法，分别构造两个坐标关于 $s$ 的三次样条插值函数，并绘制飞碟的图形。

**(b)** *（仅限 Julia）* (a) 部分的结果有一个明显的尖角，位于左侧，对应于从上方趋近时的 $s=0$ 和从下方趋近时的 $s=15$。三次样条插值有一种周期变体，只需在调用 `Spline1D` 时添加关键字 `periodic=true` 即可启用。用这种方法重新绘制飞碟。

``````

``````{exercise}
:label: problem-interpolation-quadratic
✍ 定义

```{math}
:numbered: false
q(s) = a\frac{s(s-1)}{2} - b (s-1)(s+1) + c \frac{s(s+1)}{2}.
```

**(a)** 证明 $q$ 是经过点 $(-1,a)$、$(0,b)$、$(1,c)$ 的多项式插值函数。

**(b)** 求变量代换 $s=Ax+B$，使得 $s=-1,0,1$ 分别对应于 $x=x_0-h,x_0,x_0+h$。 

**(c)** 求经过点 $(x_0-h,a)$、$(x_0,b)$、$(x_0+h,c)$ 的二次多项式插值函数 $\tilde{q}(x)=q(s)$。
``````

``````{exercise}
:label: problem-interpolation-conditioning
✍（续）利用上一道习题的结果和 @theorem-interp-conditioning，推导在节点 $x_0-h$、$x_0$、$x_0+h$ 处进行二次多项式插值时条件数的界。
``````
