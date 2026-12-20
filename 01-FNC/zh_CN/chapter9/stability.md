---
numbering:
  enumerator: 9.3.%s
---
(section-globalapprox-stability)=

# 多项式插值的稳定性

```{index} stability; of polynomial interpolation
```

有了 {numref}`函数 {number} <function-polyinterp>` 所示的重心插值形式，我们就能用数值稳定的算法研究多项式插值。剩余的误差敏感性来自插值过程本身的条件性。

::::{prf:example} 多项式插值中的病态性
:label: demo-stability-equispaced

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-equispaced-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-equispaced-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-equispaced-python
:::
````
`````

::::

(section-stability-runge)=

```{index} ! Runge phenomenon
```

## 龙格现象

@demo-stability-equispaced 中收敛性的令人失望的损失，表明等距节点会导致病态。我们将以误差公式 {eq}`interperror` 为指引来考察这一现象：

$$
f(x) - p(x) = \frac{f^{(n+1)}(\xi)}{(n+1)!} \Phi(x), \qquad \Phi(x) = \prod_{i=0}^n (x-t_i).
$$

这里误差对 $f$ 的依赖关系很复杂，但可以只把误差指标 $\Phi(x)$ 看作节点的函数来研究。

::::{prf:example} 等距节点的误差指标函数
:label: demo-stability-errfun

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-errfun-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-errfun-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-errfun-python
:::
````
`````

::::

从 @demo-stability-errfun 的结果中可以看出两点。第一，在区间内任意固定位置，$|\Phi|$ 都会随 $n$ 增大而指数下降（注意，$n$ 每增加相同的量，相邻曲线之间的间距也相同）。第二，区间端点处的 $|\Phi|$ 大于区间中部的值，而且两者之比会随 $n$ 指数增长。正是这一差距可能破坏多项式插值的收敛性。

::::{prf:example} 龙格现象
:label: demo-stability-runge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-runge-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-runge-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-runge-python
:::
````
`````

::::

```{index} ! Runge phenomenon
```

@demo-stability-runge 中观察到的不稳定现象称为**龙格现象**。当插值节点等距分布且多项式次数不断增加时，就会出现龙格现象。再次强调，这一现象根源于插值收敛理论，并非所选多项式插值算法造成的。

值得注意的是，@demo-stability-runge 中的收敛在区间中部一段范围内是稳定的。接下来，我们将重新分布插值节点，牺牲区间中部的一点收敛效果，以改善端点附近的收敛，并使整个区间上的插值过程恢复稳定。

## 切比雪夫节点

```{index} ! Chebyshev points; second kind
```

上述观察表明，若在区间端点附近比中部布置更多节点，我们或许就能获得理想效果。虽然这里不展开细节，但事实证明，要让多项式插值在整个区间上奏效，节点必须按一种精确的渐近规律分布。一类特别重要、能使多项式插值稳定收敛的节点是**第二类切比雪夫点**（或称*切比雪夫极值点*），定义如下

```{math}
:label: chebextreme
 t_k = - \cos\left(\frac{k \pi}{n}\right), \qquad k=0,\ldots,n.
```

这些点是单位圆上 $n+1$ 个等间距点在 $x$ 轴上的投影。它们在 $[-1,1]$ 的两端附近密集聚集，这一特点恰好可以克服龙格现象。

::::{prf:example} 切比雪夫节点的误差指示函数
:label: demo-stability-errcheb

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-errcheb-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-errcheb-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-errcheb-python
:::
````
`````

::::

::::{prf:example} 使用切比雪夫节点的插值稳定性
:label: demo-stability-rungefix

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-rungefix-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-rungefix-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-rungefix-python
:::
````
`````

::::

另外，切比雪夫节点对应的重心权重形式简单：

```{math}
:label: weightcheb
  w_k = (-1)^k d_k, \qquad d_k =
  \begin{cases}
    1/2 & \text{if $k=0$ or $k=n$},\\
    1 & \text{otherwise}.
  \end{cases}
```

## 谱收敛

当 $n\rightarrow \infty$，并在切比雪夫节点上进行多项式插值时，收敛速度关于 $n$ 呈指数增长。下面给出一个典型的可证明结果。

::::{prf:theorem} 谱收敛
:label: theorem-spectral
假设 $f(x)$ 在一个包含 $[-1,1]$ 的实开区间上解析。则存在常数 $C>0$ 和 $K>1$，使得
  
```{math}
:label: spectral
\max_{x\in[-1,1]} | f(x) - p(x) | \le C K^{-n},
```

其中，$p$ 是在 $n+1$ 个第二类切比雪夫点上通过插值得到的次数不超过 $n$ 的唯一多项式。
::::

“$f$ 解析”这一条件是指：$f$ 的泰勒级数在一个包含 $[-1,1]$ 的开区间上收敛到 $f(x)$。[^analytic] 解析的必要条件是 $f$ 无限次可微。

[^analytic]: 另一种说法是，函数具有解析性，指它可以延拓为复平面上的可微函数。

```{index} ! convergence rate; spectral
```

在其他语境中，我们把 {eq}`spectral` 称为线性收敛；但这里通常说收敛速率是指数级的，或者称之为{term}`谱收敛`。当 $n$ 每次增加一个固定值时，误差都会缩小固定的倍数。相比之下，若代数收敛的形式为某个 $p>0$ 对应的 $O(n^{-p})$，则必须将 $n$ *乘以*一个固定倍数，才能让误差缩小固定的倍数。从图像上看，在对数—线性坐标下，谱误差呈直线；在双对数坐标下，代数收敛呈直线。

::::{prf:example} 谱收敛
:label: demo-stability-spectral

左图采用双对数坐标，因此四阶代数收敛 $O(n^{-4})$ 呈直线。右图采用对数—线性坐标，因此谱收敛 $O(K^{-n})$ 呈直线。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-stability-spectral-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-stability-spectral-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-stability-spectral-python
:::
````
`````

::::

## 练习

``````{exercise}
:label: problem-stability-rate
⌨ 重看 @demo-stability-equispaced，并确定其中注释提到的常数 $K$ 在收敛阶段的大致取值。
``````

``````{exercise}
:label: problem-stability-chebyshev
⌨ 对每种情形，分别取 $n=4,8,12,\ldots,60$，用 $[-1,1]$ 内 $n$ 个第二类切比雪夫节点计算多项式插值函数。在每个 $n$ 处，计算无穷范数误差（即对至少 4000 个 $x$ 值计算 $|p(x)-f(x)|$ 的最大值）。采用对数—线性坐标绘制误差随 $n$ 变化的图像，然后求出 {eq}`spectral` 中常数 $K$ 的一个较好近似值。
``````

**(a)** $f(x) = 1/(25x^2+1)\qquad$ 
**(b)** $f(x) = \tanh(5 x+2)$

**(c)** $f(x) = \cosh(\sin x)\qquad$
**(d)** $f(x) = \sin(\cosh x)$
``````

``````{exercise}
:label: problem-stability-chebinterp
⌨ 编写函数 `chebinterp(f,n)`，使其返回一个函数，该函数表示在 $[-1,1]$ 上用 $n+1$ 个第二类切比雪夫节点对输入函数 `f` 作出的插值多项式。计算重心权重时，应直接使用 {eq}`weightcheb`，而不是采用 {numref}`Function {number} <function-polyinterp>` 中的方法。修改 @demo-stability-runge，改用切比雪夫节点而非等距节点，并重新运行，以检验你编写的函数。
``````

``````{exercise}
:label: problem-stability-nonsmooth
@theorem-spectral 假设被逼近的函数在 $[-1,1]$ 上有任意阶导数。但现在考虑函数族 $f_m(x)=|x|^m$。

**(a)** ✍ $f_m$ 在 $[-1,1]$ 上有多少阶连续导数？

**(b)** ⌨ 对于 $n=10,20,30,\ldots,100$，用 $[-1,1]$ 上的 $n$ 个第二类切比雪夫节点计算插值多项式。对每个 $n$，计算最大范数误差（即在至少 5000 个 $x$ 值上计算 $\max |p(x)-f_m(x)|$）。在同一张双对数图上，绘出所有六个 $m=1,3,5,7,9$ 对应的误差随 $n$ 变化的曲线。每条收敛曲线都应近似为一条直线。

**(c)** ✍ 根据 (a) 和 (b) 两部分的结果，猜测固定 $m$ 时，误差在 $n\rightarrow \infty$ 下的渐近行为。（提示：求出 (b) 中各直线的斜率。）
``````

``````{exercise}
:label: problem-stability-changeinterval
当插值区间为 $[a,b]$ 而非 $[-1,1]$ 时，可以通过变量代换使用切比雪夫点：

```{math}
:label: changeinterval
z = \psi(x) = a + (b-a)\frac{(x+1)}{2}.
```

**(a)** ✍ 证明 $\psi(-1) = a$、$\psi(1) = b$，并证明 $\psi$ 在 $[-1,1]$ 上严格递增。

**(b)** ✍ 将关系式 {eq}`changeinterval` 反解，求出用 $\psi^{-1}(z)$ 表示的 $x$。

**(c)** ✍ 设 $t_0,\ldots,t_n$ 是标准的第二类切比雪夫点。于是，可以用关于 $x$ 的多项式插值函数值 $f\bigl(\psi(t_i)\bigr)$。这又给出插值函数 $\tilde{P}(z) =P\bigl(\psi^{-1}(z)\bigr)$。证明 $\tilde{P}$ 是关于 $z$ 的多项式。

**(d)** ⌨ 实现 (c) 中的方法，用 $n+1$ 个切比雪夫节点（取 $n=40$），绘制函数 $f(z) =\cosh(\sin z)$ 在区间 $[0,2\pi]$ 上的多项式插值函数。
``````

``````{exercise}
:label: problem-stability-infinite
通过变量代换，切比雪夫点可用于对定义在整个实数轴上的函数进行插值：

```{math}
:label: changeintervalinf
z = \phi(x) = \frac{2x}{1-x^2},
```

该变换将区间 $(-1,1)$ 一一映射到整个实数轴。

**(a)** ✍ 求 $\displaystyle \lim_{x\to 1^-} \phi(x)$ 和 $\displaystyle \lim_{x\to -1^+} \phi(x)$。

**(b)** ✍ 将 {eq}`changeintervalinf` 反解，表示出 $x=\phi^{-1}(z)$。（注意确保 $-1\le x \le 1$。）

**(c)** ⌨ 设 $t_0,\ldots,t_n$ 是标准的第二类切比雪夫点。对所有 $i$，这些点在 $z$ 变量下对应于 $\zeta_i=\phi(t_i)$。设 $f(z)$ 是定义域为整个实数轴的给定函数。于是，函数值 $y_i=f(\zeta_i)$ 可与切比雪夫节点 $t_i$ 对应，从而得到多项式插值函数 $p(x)$。这又给出实数轴上的插值函数，定义为

$$
q(z)=p\bigl(\phi^{-1}(z)\bigr) = p(x).
$$

实现这一方法，使用 $n=30$ 绘制 $f(z)=(z^2-2z+2)^{-1}$ 的插值函数。绘图时，应在 $[-6,6]$ 内均匀取 1000 个点，显示 $q(z)$ 在这些点上的值，并用标记标出节点值（只标出落在 $[-6,6]$ 范围内的节点）。
``````
