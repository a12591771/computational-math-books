---
numbering:
  enumerator: 10.2.%s
---
(section-bvp-shooting)=

# 射击法

求解 TPBVP {eq}`tpbvp` 的一种方法，是将[第 6 章](../ivp/overview.md)中的初值问题（IVP）求解技术加以改造，应用于该问题。这些技术要求我们知道完整的初始状态；不过，我们可以让初始状态取不同的值，直到满足给定条件。

这就是**射击法**的思路。想象一下，你站在罚球线上投篮，不断调整瞄准位置和出手力度，直到投进。每次投失的方式——投得太远、轨迹太平等——都会告诉你下一次该如何调整。

::::{prf:example} 简单射击法
:label: demo-shooting-naive

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-shooting-naive-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-shooting-naive-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-shooting-naive-python
:::
````
`````

::::

对于初始状态中未知的部分，我们可以用比反复试错好得多的方法来处理。和往常一样，我们可以将常微分方程 $u''(x) = \phi(x,u,u')$ 改写为一阶形式：

```{math}
:label: shoot-first
\begin{split}
y_1' &= y_2,\\ 
y_2' &= \phi(x,y_1,y_2).
\end{split}
```

给定 $y(a)=s_1$、$y'(a)=s_2$，即可将其转化为初值问题，其中向量 $\mathbf{s}$ 需要由边界条件确定。定义残差函数 $\mathbf{v}(\mathbf{s})$ 如下：

```{math}
:label: shoot-resid
\begin{split}
v_1(s_1, s_2) &= g_1(y_1(a), y_2(a)) = g_1(s_1, s_2),\\ 
v_2(s_1, s_2) &= g_2(y_1(b), y_2(b)).
\end{split}
```

$v_2$ 对 $\mathbf{s}$ 的依赖是间接的：它通过 $\mathbf{y}(x)$ 的初值问题解体现出来。这样，我们就得到了一个标准的求根问题，可以用[第 4 章](../nonlineqn/overview.md)中的方法求解。

## 实现

{numref}`函数 {number} <function-shoot>` 给出了射击法的实现。注意它的结构：我们使用求根方法，而求根方法又依赖初值问题求解器。正是这种嵌套结构，让我们在求根时格外关注如何减少目标函数的调用次数。

``````{prf:algorithm} shoot
:label: function-shoot

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-shoot-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-shoot-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-shoot-python
:::
````
`````
``````

::::{prf:example} 用打靶法求解边值问题
:label: demo-shooting-mems

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-shooting-mems-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-shooting-mems-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-shooting-mems-python
:::
````
`````

::::

## 不稳定性

打靶法的精度应与其组成部分——求根方法和初值问题求解器——的精度相当。然而，对于某些问题，打靶法并不稳定。下面通过一个例子说明这种困难。

::::{prf:example} 打靶法的不稳定性
:label: demo-shooting-unstable
我们求解以下问题
  
$$
u'' = \lambda^2 u + \lambda^2, \quad 0\le x \le 1, \quad u(0)=-1,\; u(1)=0.
$$

容易验证，精确解为

$$
u(x) = \frac{\sinh(\lambda x)}{\sinh(\lambda)} - 1.
$$

对所有 $x\in[0,1]$，该解都满足 $-1\le u(x) \le 0$。现在，我们针对若干个 $\lambda$ 值计算打靶法的解。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-shooting-unstable-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-shooting-unstable-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-shooting-unstable-python
:::
````
`````

原因很容易解释。满足 $u(0)=-1$ 和 $u'(0)=s_2$ 的常微分方程解为

```{math}
:label: shootinstabshoot
    \frac{s_2}{\lambda}\sinh(\lambda x) - 1.
```

若 $x$ 是 $[0,1]$ 中的固定值，我们可以计算出，{eq}`shootinstabshoot` 关于 $s_2$ 的绝对条件数等于偏导数的绝对值，

$$
  \left| \frac{\sinh (\lambda x)}{\lambda} \right|,
$$

当 $x$ 接近 $1$ 时，该条件数随 $\lambda$ 增大而迅速增长。初值问题的解对 $s_2$ 如此敏感，因此数值求解 $s_2$ 近似值的方法注定会失败。
::::

这种不稳定性的本质在于：误差会从 $x=a$ 处的边界向外呈指数增长，而状态值可以任意设定在该处（参见 @theorem-depIC）。因此，若要用打靶法在 $x=b$ 附近达到可接受的精度，就必须在 $x=a$ 附近达到极高的精度。

我们可以把区间分成更小的子区间，从而限制误差增长的可能性，以此避免打靶法的不稳定性。不过，我们不再详述这些细节。本章余下部分介绍的方法会对称地处理定义域的两端，并一次性求解整个定义域上的问题。

## 习题

``````{exercise}
:label: problem-shooting-usage
⌨ 对于 @problem-tpbvp-verify 中的每个边值问题，使用 {numref}`函数 {number} <function-shoot>` 计算其解。分别绘制解和误差随 $x$ 变化的曲线。 
``````

```{index} pendulum
```

``````{exercise}
:label: problem-shooting-pendulum
⌨ （接续 @problem-tpbvp-pendulum。）考虑 {numref}`例 {number} <example-tpbvp-pendulum>` 中 $g=L=1$ 时的摆。假设我们希望摆从静止状态释放，并满足 $\theta(5)=\pi/2$。使用 @function-shoot，求一个经过 $\theta=0$ 的解，以及另一个不经过 $\theta=0$ 的解。将两种情形下的 $\theta(t)$ 绘制在同一幅图中。
``````

```{index} Allen–Cahn equation
```

``````{exercise}
:label: problem-shooting-allencahn
⌨  （接续 @problem-tpbvp-allencahn。）定常 [Allen–Cahn 方程](wiki:Allen-Cahn_equation)为 

$$
\epsilon u'' = u^3-u, \qquad 0 \le x \le 1, \qquad u(0)=-1, \quad u(1)=1.
$$

当 $\epsilon\rightarrow 0$ 时，解趋于一个从 $-1$ 过渡到 $1$ 的阶跃函数。由对称性，$u'(x)=-u'(1-x)$。

**(a)** 使用 {numref}`函数 {number} <function-shoot>` 求解 $\epsilon=0.2$ 时的方程。画出解的图像，并计算 $u'(0)-u'(1)$ 的数值。

**(b)** 对 $\epsilon=0.02$ 重复上述过程。

**(c)** 对 $\epsilon=0.002$ 重复上述过程。此时会出现多条警告信息。所得结果看起来像一个有效解吗？
``````

``````{exercise}
:label: problem-shooting-linear
✍ 考虑线性 TPBVP 

$$
\begin{split}
u'' &= p(x)u' + q(x)u + r(x),\\ 
u'(a) &= 0, \quad u(b)=\beta.
\end{split}
$$

射击法所用的初值问题采用同一个常微分方程，初始条件为 $u(a)=s_1$、$u'(a)=s_2$，以求得一个试探解 $u(x)$。定义

$$
z(x) = \frac{\partial u}{\partial s_1}.
$$

对初值问题关于 $s_1$ 求导，证明 $z$ 满足初值问题

$$
z'' = p(x)z' + q(x)z, \quad z(a)=1, \; z'(a)=0.
$$

由此可知，$z(x)$ 与 $s_1$ 无关，因此对每个固定的 $x$，$u(x)$ 都是 $s_1$ 的线性函数。用同样类型的论证证明 $u(x)$ 也是 $s_2$ 的线性函数，并说明为什么 {eq}`shoot-resid` 中的残差函数 $\mathbf{v}$ 是 $\mathbf{s}$ 的线性函数。
``````
