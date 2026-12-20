---
numbering:
  enumerator: 9.6.%s
---
(section-globalapprox-integration)=

# 谱精度积分

在 {numref}`section-localapprox-integration` 中，我们推导了二阶、四阶及更高阶的数值积分方法。这些方法都采用如下公式

```{math}
:label: globalquad
\int_{-1}^1 f(x)\, dx \approx \sum_{k=0}^n w_k f(t_k)
```

对 $[-1,1]$ 中的一组节点 $t_0,\ldots,t_n$ 和权重 $w_0,\ldots,w_n$ 使用该公式。（本节中，积分区间均取 $[-1,1]$；一般区间 $[a,b]$ 的情形见 @problem-specint-integrateinterval。）节点和权重与被积函数 $f(x)$ 无关，它们决定了该公式的实现方式和性质。

```{index} convergence rate; spectral
```

推导具体方法的过程是先对被积函数进行插值，再对插值函数积分。例如，在等距节点上作分段线性插值，就得到梯形公式。如果用具有谱精度的全局函数近似被积函数，那么相应的积分公式也具有谱精度。

## 周期函数

对于在 $[-1,1]$ 上周期的函数，最自然的插值函数是三角多项式 {eq}`trigcardinalinterp`。不过，由 {eq}`trigcardinal` 可得

```{math}
:label: trapperiod
\int_{-1}^1 \sum_{k=-n}^n y_k\tau_k(x)\, dx =  \sum_{k=-n}^n y_k\left[ \int_{-1}^1 \tau_k(x)\, dx\right] = \frac{2}{2n+1} \sum_{k=-n}^n y_k.
```

```{index} trapezoid formula; for integration
```

在 @problem-specint-trapperiod 中，请验证这一结果与对 $2n+1$ 个节点使用梯形公式所得的值相同。

```{prf:observation}
对于周期函数，梯形积分公式具有谱精度。
```

::::{prf:example} 椭圆的周长
:label: demo-integration-ellipse
我们用梯形积分公式计算半轴长分别为 1 和 $1/2$ 的椭圆周长。将椭圆参数化为 $x=\cos \pi t$、$y=\frac{1}{2}\sin \pi t$，可得弧长积分

$$\int_{-1}^1 \pi\sqrt{ \cos^2(\pi t) + \tfrac{1}{4}\sin^2(\pi t)}\,dt.$$

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-integration-ellipse-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-integration-ellipse-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-integration-ellipse-python
:::
````
`````

::::

## Clenshaw–Curtis 积分

设 $f$ 光滑但不是周期函数。若我们用全局多项式在 {eq}`chebextreme` 中的第二类切比雪夫点处插值 $f$，

$$
  %:label: chebextremerepeat
  t_k = - \cos\left(\frac{k \pi}{n}\right), \qquad k=0,\ldots,n,
$$

```{index} ! Clenshaw–Curtis integration
```

再对所得的多项式插值函数积分，那么对于光滑被积函数，这种方法应具有谱精度。由此得到的算法称为 **Clenshaw–Curtis 积分**。

在 {eq}`globalquad` 中指定节点后，只需确定权重。插值多项式的拉格朗日形式为

```{math}
:numbered: false
p(x) = \sum_{k=0}^{n} f(t_k) \ell_k(x).
```

由此，

```{math}
:numbered: false
\begin{align*}
  I = \int_{-1}^1 f(x)\, dx \approx \int_{-1}^1 p(x) \, d x &= \int_{-1}^1 \sum_{k=0}^n f(t_k) \ell_k(x) \, d x\\
    &= \sum_{k=0}^n f(t_k) \int_{-1}^1 \ell_k(x) \, d x = \sum_{k=0}^n w_k f(t_k),
\end{align*}
```

其中 $w_k = \int_{-1}^1 \ell_k(x)\,dx.$ 当 $n$ 为偶数时，结果为

```{math}
:label: clencurtweights
  w_k =
\begin{cases}
\dfrac{1}{n^2-1}, & \text{$k=0$ or $k=n$},\\[3mm]
\dfrac{4}{n} \displaystyle \sum_{j=0}^{n/2} \frac{\cos ( 2 \pi j k / n)}{\gamma_j
(1-4 j^2) }, & k=1,\dots,n-1,
\end{cases}
  \quad
\gamma_j =
\begin{cases}
2, & j=0 \text{ or } n/2,\\
1, & j=1,2,\dots,n/2-1.
\end{cases}
```

当 $n$ 为奇数时，公式有所不同。注意，权重也取决于 $n$；例如，$n=4$ 时的 $w_2$ 与 $n=10$ 时的 $w_2$ 不同。还要注意，实际计算时无需构造插值函数。

{numref}`函数 {number} <function-ccint>` 给出了一个对偶数 $n$ 执行 Clenshaw–Curtis 积分的函数。[^clencurt]

[^clencurt]: 此函数参考了 {cite}`trefethenSpectralMethods2000` 中的 `clencurt.m` 函数。

``````{prf:algorithm} ccint
:label: function-ccint

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-ccint-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-ccint-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-ccint-python
:::
````
`````
``````

## Gauss–Legendre 积分

我们重新考察一般数值积分公式 {eq}`globalquad`：

$$
\int_{-1}^1 f(x)\, dx \approx \sum_{k=1}^n w_k f(t_k) = Q_{n}[f],
$$

其中，$Q_n[f]$ 表示将该公式应用于函数 $f$。（为方便后文的记号，求和从 $k=1$ 而非 $k=0$ 开始。）

插值方法促使我们采用切比雪夫节点。但对于计算积分这一具体任务，这些节点是否理想还不明确。我们可以把积分公式定义为对某个多项式插值函数积分所得的公式，同时选择节点和权重，使其满足某个最优性准则。与往常一样，我们用 $\mathcal{P}_m$ 表示所有次数不超过 $m$ 的多项式组成的集合。

::::{prf:definition} 积分公式的次数
:label: definition-specint-degree
积分公式 $Q_n$ 的**次数**是满足下列条件的最大 $d$：

$$
Q_n[p]= \int_{-1}^1 p(x)\, dx
$$

对所有 $p\in \mathcal{P}_d$，上述条件均成立。
::::

由于有 $n$ 个节点和 $n$ 个权重可供选择，因此似乎可以预期 $m=2n-1$；事实证明，这一直觉是正确的。因此，我们现在的目标是求出节点 $t_k$ 和权重 $w_k$，使得

```{math}
:label: gqoptimality
\int_{-1}^1 p(x)\,dx = Q_{n}[p] = \sum_{k=1}^n w_k p(t_k), \qquad p \in \mathcal{P}_{2n-1}.
```

```{index} ! Gaussian integration
```

如果满足这些条件，所得方法称为**高斯–勒让德积分**，或简称**高斯积分**。由于积分公式是线性的，即 $Q_n[\alpha p + q] = \alpha Q_n[p] + Q_n[q]$，只需证明 $Q_n$ 对单项式 $1,x,x^2,\ldots,x^{2n-1}$ 的计算结果精确即可。

::::{prf:example}
:label: example-gquad2
以 $n=2$ 为例。将积分公式分别应用于所有次数小于 $2n$ 的单项式，可得条件：
  
```{math}
:label: gausscond2
\begin{split}
2 &= w_1 + w_2\\
0 &= w_1 t_1 + w_2 t_2 \\
\frac{2}{3} &= w_1 t_1^2 + w_2 t_2^2\\
0 &= w_1 t_1^3 + w_2 t_2^3.
\end{split}
```

解这些方程可得

$$
w_1=w_2=1, \quad t_1 = -\frac{1}{\sqrt{3}}, \quad t_2 =
\frac{1}{\sqrt{3}},
$$

由此便确定了两点高斯积分公式。
::::

若将上述过程推广到一般的 $n$，将会十分棘手，因为节点和权重所满足的条件都是非线性的。幸运的是，我们还有一种更优雅的方法。

::::{prf:theorem}
:label: theorem-specint-gaussquad
勒让德多项式 $P_n(x)$ 的根就是 $n$ 点高斯求积公式的节点。
::::

::::{prf:proof}
:enumerated: false

任取 $p\in\mathcal{P}_{2n-1}$，并令 $\hat{p}_n(x)$ 表示以尚未确定的节点 $t_1,\dots,t_n$ 对 $p$ 作插值所得的最低次数插值多项式。根据定义，

$$
Q_n[p] = \int_{-1}^1 \hat{p}_n(x)\, dx.
$$
  
由于 $\hat{p}_n(x)$ 的次数至多为 $n-1$，当 $p\in\mathcal{P}_{n-1}$ 时，$\hat{p}_n(x)$ 恰好等于 $p$，因此 {eq}`gqoptimality` 显然成立。否则，误差公式 {eq}`interperror` 给出

$$
p(x) - \hat{p}_n(x) = \frac{p^{(n)}(\xi(x))}{n!} \Phi(x),
$$

其中 $\Phi$ 是误差示性函数 $\prod_k (t-t_k).$ 显然，左边是一个次数至少为 $n$、属于 $\mathcal{P}_{2n-1}$ 的多项式，因此右边也必然如此。于是，我们可以写成

$$
p(x) - \hat{p}_n(x) = \Psi(x) \Phi(x),
$$

其中 $\Psi(x)\in \mathcal{P}_{n-1}$ 尚待确定。最优性条件 {eq}`gqoptimality` 化为

$$
0 = \int_{-1}^1 p(x)\,dx - Q_{n}[p]  = \int_{-1}^1 \bigl[p(x) - \hat{p}_n(x)\bigr]\,dx = \int_{-1}^1 \Psi(x) \Phi(x) \, dx.
$$

已知 $\Psi(x)\in \mathcal{P}_{n-1}$，若满足下式，就能保证这一条件成立：

```{math}
:label: gqorthogonality
\int_{-1}^1 q(x)\Phi(x) \,dx = 0 
```

对所有 $q \in {\mathcal{P}}_{n-1}$ 都成立。因此，满足 {eq}`gqorthogonality` 就意味着满足 {eq}`gqoptimality`。然而，根据勒让德多项式的正交性，若 $\Phi(x)=cP_n(x)$，其中 $c$ 为常数，则必然满足 {eq}`gqorthogonality`。因此，$\Phi$ 与 $P_n$ 有相同的根。
::::

由 @theorem-orthogonal-roots 可知，$P_n$ 的根互不相同，且都位于 $(-1,1)$ 内。（的确，若某个函数在积分区间外的取值也会影响其积分，那就太奇怪了！）虽然这些根没有显式公式，但我们可以按需用快速算法计算它们以及求积权重。{numref}`Function {number} <function-glint>` 介绍了最古老的方法之一，实际应用中大约适用于 $n\le 100$。

``````{prf:algorithm} glint
:label: function-glint

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-glint-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-glint-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-glint-python
:::
````
`````
``````

## 收敛性

Clenshaw–Curtis 求积和 Gauss–Legendre 求积都具有谱精度。使用 $n+1$ 个点的 Clenshaw–Curtis 方法具有 $n$ 次代数精度，而使用 $n$ 个点的 Gauss–Legendre 方法具有 ${2n-1}$ 次代数精度。因此，Gauss–Legendre 方法的收敛速度有时会“快一倍”，也就是说，其误差大致是 Clenshaw–Curtis 方法误差的平方。不过，完整的情况并不简单。

::::{prf:example} 比较谱求积方法
:label: demo-integration-compare

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-integration-compare-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-integration-compare-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-integration-compare-python
:::
````
`````

::::

不过，与谱收敛和代数收敛之间的差异相比，Clenshaw–Curtis 方法和 Gauss–Legendre 方法的收敛差异微不足道。但有时确实会遇到对自适应性要求很高的被积函数。方法的选择很大程度上取决于具体问题；一个经验法则是：误差容限较大时，自适应低阶方法往往是不错的选择；而需要高精度时，谱方法通常更占优势。

## 练习

``````{exercise}
:label: problem-specint-trapperiod
✍ 设 $f$ 在 $[-1,1]$ 上是周期函数。证明，在 $2n+1$ 个点上应用梯形公式所得结果与 {eq}`trapperiod` 相同。
``````

``````{exercise}
:label: problem-specint-explicit
✍ 对每个积分，使用 $n=2$ 的 Gauss–Legendre 积分，明确写出各项 $w_1f(t_1)$ 和 $w_2f(t_2)$。 

**(a)** $\displaystyle\int_{-1}^1 e^{-x}\, dx = 2 \sinh(1) \qquad$
**(b)** $\displaystyle\int_{-1}^1 e^{-x^2} \qquad$
**(c)** $\displaystyle\int_{-1}^1 (2+x)^{-1}$
``````

``````{exercise}
:label: problem-specint-ccglcompare
⌨ 对每个积分，使用 {numref}`函数 {number} <function-ccint>` 和 {numref}`函数 {number} <function-glint>`，取 $n=4,6,8,\ldots,40$，计算近似值。在半对数坐标下，将两种方法的误差随 $n$ 变化的曲线绘制在同一张图中。 

**(a)** $\displaystyle\int_{-1}^1 e^{-4x}\, dx = \sinh(4)/2$

**(b)** $\displaystyle\int_{-1}^1 e^{-9x^2} = \sqrt{\pi}\, \operatorname{erf}(3)/3$

**(c)** $\displaystyle\int_{-1}^1 \operatorname{sech}(x) \, dx = 2 \tan^{-1} [ \sinh (1) ]$

**(d)** $\displaystyle\int_{-1}^1 \frac{1}{1+9x^2}\, dx = \frac{2}{3} \tan^{-1}(3)$
``````

``````{exercise}
:label: problem-specint-integrateinterval
**(a)** ✍（另见 @problem-stability-changeinterval。）利用变量代换 

$$
z = \phi(x) = a + (b-a)\frac{(x+1)}{2},
$$

证明 

$$
\int_{a}^b f(z) \, d z= \frac{b-a}{2} \int_{-1}^{1} f( \phi(x) ) \, d x .
$$

**(b)** ⌨ 改写 {numref}`函数 {number} <function-ccint>` 和 {numref}`函数 {number} <function-glint>`，使其接受额外输入 $a$ 和 $b$，并能计算区间 $[a,b]$ 上的积分。

**(c)** ⌨ 对积分重复 @problem-specint-ccglcompare 中的步骤：

$$
\int_{\pi/2}^{\pi} x^2 \sin 8x \, d x = -\frac{3 \pi^2}{32}.
$$
``````

``````{exercise}
:label: problem-specint-orbit
⌨ 一个粒子沿圆周运动，其角速度为 $\omega(\theta)=\sin(\exp(\sin \theta))$。完成一整圈所需的时间为 

$$
T = \int_0^T dt = \int_{0}^{2\pi} \frac{d\theta}{d\theta / dt } = \int_{0}^{2\pi} \frac{d\theta}{\omega(\theta) }.
$$

使用 {numref}`函数 {number} <function-trapezoid>` 求出该运动的周期。给出不同 $n$ 值下的结果，以证明数值收敛到至少 12 位有效数字。
``````

``````{exercise}
:label: problem-specint-linearity
✍ 证明推导 @theorem-specint-gaussquad 时提到的 Gauss–Legendre 积分公式的线性性质。具体来说，证明条件 {eq}`gqoptimality` 成立，当且仅当

$$
\int_{-1}^1 x^j\,dx = \sum_{k=1}^n w_k t_k^j
$$

对所有 $j=0,\ldots,2n-1$ 都成立。
``````