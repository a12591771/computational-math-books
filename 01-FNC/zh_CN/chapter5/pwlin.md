---
numbering:
  enumerator: 5.2.%s
---
(section-localapprox-pwlin)=

# 分段线性插值

```{index} interpolation; by piecewise polynomials
```

```{index} ! piecewise linear interpolant
```

分段线性插值就是把点连起来。也就是说，将数据点两两用线段连接。

::::{prf:definition} 分段线性插值函数
:label: definition-pwlinear
给定节点 $t_0 < t_1 < \cdots < t_n$，**分段线性**插值函数 $p(x)$ 定义为

```{math}
:label: pwlinear
p(x) = y_k + \frac{y_{k+1}-y_k}{t_{k+1}-t_k}(x-t_k) \quad \text{ for } x\in[t_k,t_{k+1}].
```

::::

从 {eq}`pwlinear` 可以看出，在每个区间 $[t_k,t_{k+1}]$ 上，$p(x)$ 都是一个线性函数，并且经过 $(t_k,y_k)$ 和 $(t_{k+1},y_{k+1})$ 两点。

## 帽函数

实现时，我们不直接依据 {eq}`pwlinear`，而是回到 @demo-interp-vander 中采用的思路：从预先选定的有限个函数的线性组合中选取插值函数。在这里，我们使用 $k=0,\ldots,n$ 时的以下函数：

```{math}
:label: hatfun
  H_k(x) =
  \begin{cases}
    \dfrac{x-t_{k-1}}{t_k-t_{k-1}} & \text{if $x\in[t_{k-1},t_k]$},\\[2.5ex]
    \dfrac{t_{k+1}-x}{t_{k+1}-t_{k}} & \text{if $x\in[t_{k},t_{k+1}]$},\\[2.5ex]
    0 & \text{otherwise}.
  \end{cases} 
```

```{index} hat functions
```

函数 $H_0,\ldots,H_n$ 称为{term}`帽函数`。它们依赖于节点向量 $\mathbf{t}$，但通常不显式标出这种依赖关系。

每个帽函数在整个定义域上连续，并且在每个区间 $[t_k,t_{k+1}]$ 内都是线性的。因此，它们的任意线性组合也具有相同性质。此外，*任何*具有这些性质的函数都可以唯一地表示为帽函数的线性组合，即

```{math}
:label: plbasis
  \sum_{k=0}^n c_k H_k(x)
```

其中系数 $c_0,\ldots,c_n$ 可以任意选取。没有更小的函数集合能具备相同性质。我们将这些事实概括为：帽函数构成相对于 $\mathbf{t}$ 连续分段线性函数集合的一个**基**。从抽象线性代数的角度看，基在所张成的函数空间与更熟悉的空间 $\real^{n+1}$ 之间建立了一一对应；每个函数都由其系数 $c_0,\ldots,c_n$ 表示。

帽函数基有一个很吸引人的特点：它只取决于节点的位置，而 {eq}`plbasis` 中的展开系数只取决于数据值。如果我们想在同一组节点上构造多个插值函数，这种清晰的分离会很有用；它还有更深层的理论用途。

{numref}`函数 {number} <function-hatfun>` 给出了帽函数的一种简单实现。输入是一个已排序的节点向量，以及介于 $0$ 和 $n$ 之间的 $k$ 值，用来表示端点的下标。返回值是一个关于 $x$ 的函数，可以按需求值。注意，我们尚未正式定义节点区间之外的帽函数取值；在 {numref}`函数 {number} <function-hatfun>` 中，我们选择令它在区间外为零。

``````{prf:algorithm} 帽函数
:label: function-hatfun

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-hatfun-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-hatfun-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-hatfun-python
:::
````
`````
``````

::::{prf:example} 看看帽函数
:label: demo-pwlin-hat

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pwlin-hat-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pwlin-hat-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pwlin-hat-python
:::
```` 
`````

::::

## 基数条件

```{index} cardinal function
```

帽函数有一个很方便的性质：它们是分段线性插值的基数函数，因为它们满足基数条件

```{math}
:label: cardinalcond
H_k(t_i) =
\begin{cases}
  1 &\text{if $i=k$,}\\
  0 & \text{otherwise.}
\end{cases}
```

所有候选分段线性（PL）函数都可以写成 {eq}`plbasis` 这样的线性组合，其中系数为某些 $c_0,\ldots,c_n$。但由于基数条件成立，而且 $p(x)$ 必须插值数据值向量 $\mathbf{y}$，用帽函数表示插值函数就很简单：

```{math}
:label: plbasissol
p(x) = \sum_{k=0}^n y_k H_k(x).
```

最终得到的算法十分简洁，这一点也体现在 {numref}`函数 {number} <function-plinterp>` 中。请注意，{numref}`函数 {number} <function-plinterp>` 的输出本身就是一个函数，调用时只需传入一个表示 $x$ 值的参数。从数学角度看，插值过程的结果是一个函数；我们的代码也体现了这一点。

``````{prf:algorithm} plinterp
:label: function-plinterp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-plinterp-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-plinterp-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-plinterp-python
:::
````
`````
``````

::::{prf:example} 分段线性插值的使用
:label: demo-pwlin-usage

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pwlin-usage-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pwlin-usage-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pwlin-usage-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ib700s5j&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_na5unytb%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 条件性与收敛

对于分段线性插值，@theorem-interp-conditioning 给出的条件数界非常简单，因为数据 $\mathbf{e}_k$ 的插值函数就是帽函数 $H_k$。因此，$1\le \kappa \le n+1$。不过，我们还可以得到一个更简单的结果。

```{index} condition number; of interpolation
```

````{prf:theorem} 分段线性插值的条件数
:label: theorem-plcondition
无穷范数下，分段线性插值的绝对条件数等于 1。更具体地说，若 $\mathcal{I}$ 是分段线性插值算子，则 

```{math}
:label: plcondition
\| \mathcal{I}(\mathbf{y}+\mathbf{z}) - \mathcal{I}(\mathbf{y}) \|_\infty = \|\mathbf{z}\|_\infty.
```

（左侧的范数取在函数上，右侧的范数取在向量上。）
````

````{prf:proof}
:enumerated: false


由线性性可得，

```{math}
\mathcal{I}(\mathbf{y}+\mathbf{z}) - \mathcal{I}(\mathbf{y}) = \mathcal{I}(\mathbf{z}) = \sum_{k=0}^n z_k H_k(x).
```

将这个分段线性函数记为 $p(x)$。取 $\mathbf{z}$ 中绝对值最大的元素，即选取满足 $|z_i|=\|\mathbf{z}\|_\infty$ 的 $i$。于是 $|p(t_i)|=\|\mathbf{z}\|_\infty$，从而 $\|p\|_\infty\ge \|\mathbf{z}\|_\infty$。现在考虑

```{math}
|p(x)| = \left|\sum_{k=0}^n z_k H_k(x)\right| \le \sum_{k=0}^n |z_k| H_k(x) \le \|\mathbf{z}\|_\infty \sum_{k=0}^n H_k(x) = \|\mathbf{z}\|_\infty.
```

请证明上面的最后一步，见 @problem-pwlin-partition。由此可得 $\|p\|_\infty\le \|\mathbf{z}\|_\infty$，因此 $\|p\|_\infty = \|\mathbf{z}\|_\infty$，证明完毕。
````

现在设 $f$ 是区间 $[a,b]$ 上的一个“良好”函数，且该区间包含所有节点。我们可以对 $f$ 取样得到数据，即对所有 $k$ 令 $y_k=f(t_k)$，然后对这些数据进行分段线性插值，得到另一个函数——插值函数 $p$。$p$ 与原函数 $f$ 有多接近？

为简明起见，我们只考虑节点等距分布并覆盖整个区间的情形。结果表明，分段线性插值的收敛阶为二，即误差随节点间距的平方缩小。

````{prf:theorem} 分段线性插值的收敛性
:label: theorem-pwlin-converge
设 $f(x)$ 在 $[a,b]$ 上有连续的二阶导数（通常记作 $f\in C^2([a,b])$）。令 $p_n(x)$ 为 $\bigl(t_i,f(t_i)\bigr)$（$i=0,\ldots,n$）的分段线性插值函数，其中 $t_i=a+i h$，且 $h=(b-a)/n$。则
  
```{math}
:label: placcuracy
\bigl\| f - p_n \bigr\|_\infty = \max_{x \in [a,b]} |f(x)-p_n(x)| \le M h^2,
```

其中 $M = \bigl\| f'' \bigr\|_\infty$。
````

证明概要见 @problem-pwlin-placcuracy。

通常我们无法获得 $f''$，因此 @theorem-pwlin-converge 的重要意义在于：当 $h\to 0$ 时，插值函数的误差为 $O(h^2)$。

```{index} ! convergence rate; algebraic, ! order of accuracy; of an approximation
```

::::{prf:definition} 代数收敛
:label: definition-algebraicconvergence
如果某个近似的误差在 $h\to 0$ 时为 $O(h^m)$，其中 $m$ 是整数，$h$ 是离散化尺度参数，那么我们称该近似具有{term}`代数收敛`。如果误差不同时为 $O(h^{m+1})$，那么 $m$ 就是其{term}`精度阶`。
::::

:::{note}
有时用与 $h$ 成反比的数 $n$ 表示收敛速率会更方便；此时代数收敛可写为 $O(n^{-m})$。
:::

因此，@theorem-pwlin-converge 表明，分段线性插值具有二阶精度。例如，如果把等距节点的数量增加到原来的 10 倍，那么分段线性插值函数的精度约提高 100 倍。还要注意，如果 $y \approx C h^m$，那么

$$
\log y \approx m (\log h) + \log C.
$$

```{important}
误差关于 $h$ 的双对数图应近似为一条斜率为 $m$ 的直线。
```

::::{prf:example} 分段线性插值的收敛性
:label: demo-pwlin-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-pwlin-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-pwlin-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-pwlin-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_ocd26mfz&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_akq3lveg%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 练习

``````{exercise}
:label: problem-pwlin-usage
⌨ 对于给定的每个函数和区间，使用 {numref}`函数 {number} <function-plinterp>`，在 $n=10,20,40,80,160,320,640$ 时分别取 $n+1$ 个等距节点进行分段线性插值。对于每个 $n$，估算误差

```{math}
:numbered: false
E(n) = \| f-p \|_\infty = \max_x | f(x) - p(x) |
```

通过在区间内取 1600 个点，分别计算函数值和插值函数值，以估计误差。对每个 $n$，绘制 $E$ 关于 $n$ 的双对数图，并添加直线 $E=Cn^{-2}$，其中常数 $C$ 由你自行选取。

**(a)** $\cos(\pi x^2)$，区间为 $[0,4]$

**(b)** $\log(x)$，区间为 $[1,20]$

**(c)** $\sin\left(\dfrac{1}{x}\right)$，区间为 $\left[\frac{1}{2},7\right]$
``````

``````{exercise}
:label: problem-pwlin-hatfun
✍ 在本题中，令 $H(x)$ 为经过三个点 $(-1,0)$、$(0,1)$ 和 $(1,0)$ 的帽函数。

**(a)** 按照 {eq}`hatfun` 的形式写出 $H$ 的分段定义。

**(b)** 定义函数 $Q$：$Q(x) = \int_{x-1}^x H(t)\, dt$。求 $Q(x)$ 的分段表达式。（提示：分别对 $-1\le x \le 0$、$0\le x \le 1$ 等情形进行积分。）

**(c)** 画出 $Q(x)$ 在 $-2\le x \le 2$ 上的草图。

**(d)** 证明 $Q$ 连续。$Q'$ 和 $Q''$ 呢？
``````

``````{exercise}
:label: problem-pwlin-log
✍ 在电子计算器出现之前，人们常用一张函数值表，通过分段线性插值计算函数 $\ln(x)$。如果表中节点为 $3.0,3.1,3.2,\ldots,3.9,4.0$，那么在区间 $[3,4]$ 上，计算结果的误差上界是多少？ 
``````

``````{exercise}
:label: problem-pwlin-partition
✍ 证明：对于任意节点分布以及任意 $x\in[t_0,t_n]$，

```{math}
:label: plpu
\sum_{k=0}^n H_k(x) = 1.
```

（提示：最简单的方法是应用 {eq}`plbasissol`。）这称为*单位分解*性质。

``````

``````{exercise}
:label: problem-pwlin-placcuracy
✍ 本题中，我们考虑利用初等微积分中的中值定理证明 @theorem-pwlin-converge：如果 $f$ 在 $(a,b)$ 上连续可微，那么存在 $(a,b)$ 中的点 $s$ 和 $t$，使得

```{math}
:numbered: false
\int_a^b f(z) \, dz = (b-a)f(s) \qquad \text{and} \qquad f'(t) = \frac{f(b)-f(a)}{b-a}.
```

在下列各题中，设 $x \in (t_k,t_{k+1})$。

**(a)** 证明存在某个 $s \in (t_k,t_{k+1})$，使得

```{math}
:numbered: false
f(x) = y_k + (x-t_k)f'(s).
```

**(b)** 证明存在另外两个值 $u$ 和 $v$，它们属于 $(t_k,t_{k+1})$，使得

```{math}
:numbered: false
f'(s) -  \frac{y_{k+1}-y_k}{t_{k+1}-t_k} = (s-u) f''(v).
```

**(c)** 利用 {eq}`pwlinear` 完成定理的证明。
``````