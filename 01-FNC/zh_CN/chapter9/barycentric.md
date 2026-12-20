---
numbering:
  enumerator: 9.2.%s
---
(section-globalapprox-barycentric)=

# 重心公式

拉格朗日公式 {eq}`lagrangeinterp` 在理论上很有用，但不适合直接用于计算。每给定一个新的 $x$ 值，都必须计算所有基函数 $\ell_k$ 在 $x$ 处的值，而每个基函数的计算都需要将 $n$ 个因子相乘。因此，对每个 $x$ 值，总计算量为 $O(n^2)$。此外，这个公式在数值上不稳定。另一种形式的公式可以同时改善这两个问题。

## 推导

我们还将用到 {numref}`定义 {number} <definition-polynomial-indicator>` 中的误差指示函数 $\Phi$，

```{math}
  \Phi(x) = \prod_{j=0}^n (x-t_j),
```

以及由节点导出的一组数值。

```{index} ! barycentric weights
```

::::{prf:definition} 重心权重
:label: definition-barycentricweights
节点 $t_0,\dots,t_n$ 的**重心权重**定义为

```{math}
:label: baryweight
w_k = \frac{1}{\displaystyle \prod_{\substack{j=0\\j\neq k}}^n (t_k - t_j)} = \frac{1}{\Phi'(t_k)}, \qquad
k = 0,\ldots,n.
```

::::

下面的公式是高效而稳定地计算多项式插值函数的关键。

```{index} ! barycentric interpolation formula
```

::::{prf:theorem} 重心插值公式
:label: theorem-barycentric-formula
给定点 $(t_k,y_k)$，其中 $k=0,\ldots,n$，且各个 $t_k$ 互不相同。插值于这些点的唯一一个次数不超过 $n$ 的多项式为

```{math}
:label: bary2
  p(x) = \frac{\displaystyle \sum_{k=0}^n \, \dfrac{w_k y_k}{x-t_k}  }{\displaystyle\sum_{k=0}^n \, \dfrac{w_k}{x-t_k}}.
```

::::

::::{prf:proof}
:enumerated: false

拉格朗日基函数 {eq}`lagrange` 可以写成

```{math}
:label: lagrangealt
  \ell_k(x) = \Phi(x) \frac{w_k}{x-t_k},
```

因此，{eq}`lagrangeinterp` 中的插值多项式为

```{math}
:label: bary1
p(x) = \Phi(x) \sum_{k=0}^n \frac{w_k}{x-t_k} y_k.
```

显然，常函数 $p(x)\equiv 1$ 在任何节点集上的多项式插值函数都是它自身。由 @theorem-polyinterp 中证明的插值多项式唯一性可知，在 {eq}`bary1` 中令所有 $y_k=1$，便得到

$$
1 = \Phi(x) \sum_{k=0}^n \frac{w_k}{x-t_k}.
$$

由此解出 $\Phi(x)$，再代回 {eq}`bary1`，即可得到 {eq}`bary2`。
::::

公式 {eq}`bary2` 写成多项式的形式，确实颇为奇特！实际上，当 $x$ 等于某个节点时，这个公式在严格意义上并无定义；不过，实际上 $\lim_{x\to t_k} p(x) = y_k$，因此可以连续延拓到各个节点。（见 @problem-barycentric-limit。）

::::{prf:example}
:label: example-writeoutbary2
我们将为 {numref}`例 %s <example-ClassicalLagrange>` 中的二次情形（$n=2$）写出插值多项式的重心公式。由 {eq}`baryweight` 计算权重：
  
```{math}
w_0 = \frac{1}{(t_0-t_1)(t_0-t_2)} = \frac{1}{\left(0-\frac{\pi}{6}\right)
\left(0-\frac{\pi}{3}\right)} = \frac{18}{\pi^2},
```

类似地，$w_1 = -36/\pi^2$，$w_2=18/\pi^2$。

注意，在 {eq}`bary2` 中，权重的任意公共因子都会约去，不影响结果。因此，取 $w_0=w_2=1$、$w_1=-2$ 会简单得多。于是

```{math}
:numbered: false
\begin{align*}
    p(x) & = \frac{\rule[-1.2em]{0pt}{1em} \dfrac{w_0}{x-t_0} y_0  + \dfrac{w_1}{x-t_1} y_1 + \dfrac{w_2}{x-t_2} y_2 }{ \rule{0pt}{1.5em} \dfrac{w_0}{x-t_0} + \dfrac{w_1}{x-t_1} + \dfrac{w_2}{x-t_2}}\\[2ex]
    & =\frac{ \rule[-1.2em]{0pt}{1em}\left( \dfrac{1}{x} \right) 0 -  \left( \dfrac{2}{x-\pi/6} \right) \dfrac{1}{\sqrt{3}} + \left( \dfrac{1}{x-\pi/3} \right) \sqrt{3} }{
        \rule{0pt}{1.6em} \dfrac{1}{x} - \dfrac{2}{x-\pi/6} + \dfrac{1}{x-\pi/3}  }.
\end{align*}
```
  
进一步进行代数运算，就可以将此表达式化为 {numref}`例 %s <example-ClassicalLagrange>` 中推导出的经典拉格朗日形式。
::::

## 实现

对于某些重要的节点分布，权重 $w_k$ 有简单的公式。否则，实现时首先要计算权重 $w_k$，或者更方便地，计算 $w_k^{-1}$。

先考虑只有一个节点的集合 $\{t_0\}$，此时唯一的权重为 $w_0=1$。我们的思路是利用递推公式，将这个单点集合逐步扩展为包含所有节点的集合。定义 $\omega_{k,m-1}$（其中 $k< m$）为节点 $k$ 在节点集 $\{t_0,\ldots,t_{m-1}\}$ 下的权重的倒数。于是

$$
\omega_{k,m} = \displaystyle \prod_{\substack{j=0\\j\neq k}}^{m} (t_k - t_j)
     = \omega_{k,m-1} \cdot (t_k-t_{m}), \qquad k=0,1,\ldots,m-1.
$$

直接应用 {eq}`baryweight` 即可求出 $\omega_{m,m}$。对 $m=1,\ldots,n$ 依次重复这一过程，即可得到 $w_k=\omega_{k,n}^{-1}$。

{numref}`函数 {number} <function-polyinterp>` 给出了多项式插值重心公式的一种实现。

```{index} ! Julia; isinf
```

``````{prf:algorithm} polyinterp
:label: function-polyinterp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-polyinterp-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-polyinterp-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-polyinterp-python
:::
````
`````
``````

用 {numref}`函数 {number} <function-polyinterp>` 计算全部 $n+1$ 个权重需要 $O(n^2)$ 次运算。幸运的是，权重只取决于节点，与数据无关；一旦权重已知，计算某个给定 $x$ 处的 $p(x)$ 只需 $O(n)$ 次运算。

::::{prf:example} 重心插值
:label: demo-barycentric-example
下面演示重心公式：取函数 $\sin(e^{2x})$ 在区间 $[0,1]$ 上等距节点处的函数值，分别令 $n=3$ 和 $n=6$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-barycentric-example-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-barycentric-example-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-barycentric-example-python
:::
````
`````

::::

## 稳定性

你或许会猜想，当求值点 $x$ 逼近某个节点 $t_k$ 时，重心公式中的 $1/(x-t_k)$ 项会带来相减抵消误差。虽然确实会出现这类误差，但它们并不会造成问题，因为分子和分母中会发生相同的抵消。事实上，重心公式的稳定性已有证明，不过这里不展开证明细节。

## 习题

``````{exercise}
:label: problem-barycentric-weights
✍ **(a)** 求节点 $t_0=0$、$t_1=1$、$t_2=3$ 对应的重心权重。

**(b)** 对于 (a) 中的节点和数据 $y_0=-2$、$y_1=2$、$y_2=1$，计算 $x=2$ 处的插值函数值。
``````

``````{exercise}
:label: problem-barycentric-explicit
✍ 对 @problem-polynomial-lagrange 中的每种情形，写出插值多项式的重心形式。
``````

``````{exercise}
:label: problem-barycentric-limit
✍ 对 {eq}`bary2` 使用洛必达法则，证明对所有 $i=0,\ldots,n$，都有 $p(t_i)=y_i$。
``````

``````{exercise}
:label: problem-barycentric-polyinterp
⌨ 在每种情形下，使用 {numref}`函数 {number}<function-polyinterp>`，在给定区间内取 $n+1$ 个等距节点，对给定函数进行插值。用 $3\times1$ 的绘图网格展示不同 $n$ 对应的插值函数、精确函数以及节点处的函数值。

**(a)** $f(x) = \ln (x), \quad n = 2,3,4, \quad x\in [1,10]$

**(b)** $f(x) = \tanh (x), \quad n = 2,3,4, \quad x \in [-3,2]$

**(c)** $f(x) = \cosh (x), \quad n = 2,3,4, \quad x \in [-1,3]$

**(d)** $f(x) = |x|, \quad n = 3,5,7, \quad x \in [-2,1]$
``````

``````{exercise}
:label: problem-barycentric-weightsequi
⌨ 使用 {numref}`函数 {number}<function-polyinterp>` 中的代码，在 $[-1,1]$ 内取 $n+1$ 个等距节点，分别对 $n=30$、$n=60$ 和 $n=90$ 数值计算重心权重。在同一张图上，按对数—线性坐标绘制 $|w_i|$ 关于 $t_i$ 的图像。（所得图像表明了等距节点存在的问题；{numref}`section-globalapprox-stability` 将对此作进一步探讨。）
``````

``````{exercise}
:label: problem-barycentric-derive
✍ 推导 {eq}`baryweight` 中隐含陈述的这一事实：

$$
\Phi'(t_k) = \prod_{\substack{j=0\\j\neq k}}^n (t_k - t_j).
$$
``````

``````{exercise}
:label: problem-barycentric-derivative
✍ 利用 {eq}`lagrangealt` 证明：若 $j\neq k$，

$$
\ell_k'(t_j) = \frac{w_k}{w_j(t_j-t_k)}.
$$
``````
