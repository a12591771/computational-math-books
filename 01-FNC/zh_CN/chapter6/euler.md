---
numbering:
  enumerator: 6.2.%s
---
(section-ivp-euler)=

# 欧拉方法

给定一个一阶初值问题，其形式为

```{math}
:label: euler-ivp
\begin{split}
  u'(t) &= f\bigl(t,u(t)\bigr), \qquad a \le t \le b,\\
  u(a)& =u_0.
\end{split}
```

我们用有限个节点上的函数值表示初值问题的数值解。这里暂且要求这些节点等距：

```{math}
:label: nodes-euler
t_i = a + ih, \qquad h=\frac{b-a}{n}, \qquad i=0,\ldots,n.
```

数 $h$ 称为**步长**。

由于我们在节点处得到的解值并不完全准确，因此需要谨慎使用记号。从现在起，用 $\hat{u}(t)$ 表示初值问题的精确解。数值方法在节点处计算得到的 $t_i$ 处近似值记为 $u_i\approx \hat{u}(t_i)$。由于初值 $u(a)=u_0$ 是已知的精确值，因此无需区分 $u_0$ 指的是精确解还是数值解。

考虑对（尚未求出的）函数值 $u_0,u_1,\ldots,u_n$ 作分段线性插值。当 $t_i < t < t_{i+1}$ 时，插值函数的斜率为

```{math}
\frac{u_{i+1} - u_{i}}{t_{i+1}-t_i} = \frac{u_{i+1}-u_i}{h}.
```

我们可以仿照模型方程 $u'=f(t,u)$，将这个导数与微分方程联系起来：

```{math}
\frac{u_{i+1}-u_i}{h} = f(t_i,u_i), \qquad i=0,\ldots,n-1.
```

```{index} ! Euler's method
```

左端是在 $t=t_i$ 处对 $u'(t)$ 的向前差分近似。整理这个方程，就得到**欧拉方法**，这是我们介绍的第一个初值问题数值方法。

::::{prf:definition} 初值问题的欧拉方法
:label: definition-eulerivp
给定初值问题 $u'=f(t,u)$、$u(a)=u_0$ 以及节点 {eq}`nodes-euler`，迭代计算序列

```{math}
:label: euler1
  u_{i+1}=u_i + h f(t_i,u_i), \qquad i=0,\ldots,n-1.
```

于是，$u_i$ 近似于解在 $t=t_i$ 处的值。
::::

欧拉方法沿着 $t$ 轴向前推进，显式地用最新的值求出下一个时刻的解。

欧拉方法的一个基本实现见 {numref}`函数 {number} <function-euler>`。

``````{prf:algorithm} euler
:label: function-euler

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-euler-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-euler-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-euler-python
:::
````
`````
``````

## 局部截断误差

设 $\hat{u}(t)$ 是初值问题 {eq}`euler-ivp` 的精确解，并假设我们能够以某种方式得到它在 $t=t_i$ 处的值，即 $u_i=\hat{u}(t_i)$。那么，$u_{i+1}$ 作为 $\hat{u}(t_{i+1})$ 的近似有多好？泰勒级数展开给出了答案：

```{math}
:label: eulerLTE
\begin{split}
  \hat{u}(t_{i+1}) - \bigl[ u_i + hf(t_i,u_i) \bigr]
 &=  \hat{u}(t_{i+1}) - \bigl[ \hat{u}(t_i) + hf\bigl(t_i,\hat{u}(t_i)\bigr) \bigr] \\
 &= \bigl[ \hat{u}(t_i) + h \hat{u}'(t_i) + \tfrac{1}{2}h^2 \hat{u}''(t_i) + O(h^3) \bigr] - \bigl[ \hat{u}(t_i) + h\hat{u}'(t_i) \bigr] \notag \\
  &= \tfrac{1}{2}h^2 \hat{u}''(t_i) + O(h^3),
\end{split}
```

这里用到了 $\hat{u}$ 满足微分方程这一事实。

现在我们引入一些形式化定义。

```{index} ! initial-value problem; one-step method for
```

::::{prf:definition} 单步初值问题方法
:label: definition-ivponestep
初值问题 {eq}`euler-ivp` 的**单步方法**是形如以下公式的方法

```{math}
:label: onestepODE
{u}_{i+1} = u_i + h\phi(t_i,u_i,h), \qquad i=0,\ldots,n-1.
```

::::

欧拉法是 {eq}`onestepODE` 在 $\phi(t,u,h) = f(t,u)$ 时的特例，但我们将在后续章节看到其他单步方法。

```{index} ! truncation error; of a one-step IVP solver
```

与 {numref}`section-localapprox-fd-converge` 中的做法十分相似，我们将截断误差定义为把精确解代入 {eq}`onestepODE` 后得到的残差。

::::{prf:definition} 单步初值问题方法的截断误差
:label: definition-eulerlte
单步方法 {eq}`onestepODE` 的**局部截断误差**（LTE）为

```{math}
:label: onestepLTE
  \tau_{i+1}(h) := \frac{\hat{u}(t_{i+1})-\hat{u}(t_i)}{h} - \phi\bigl(t_i,\hat{u}(t_i),h\bigr).
```

如果 $\tau_{i+1}(h)\to 0$（当 $h\to 0$ 时），则称该方法是**相容的**。
::::

由这些定义可立即得到一个结论：

:::{prf:lemma}
如果对任意函数 $u$ 都有 $\phi(t,u,0)=f(t,u)$，那么方法 {eq}`onestepODE` 是相容的。
::::

## 收敛

局部截断误差可以直接根据定义计算，但它并不是我们真正想要了解和控制的量。

```{index} ! global error
```

::::{prf:definition} 初值问题解的整体误差
:label: definition-globalerror
给定一个精确解为 $\hat{u}(t)$ 的初值问题，在 {eq}`nodes-euler` 中各时刻 $t_i$ 上的近似解值为 $u_0,u_1,\ldots,u_n$，则这些近似解值的**整体误差**是向量 $[ \hat{u}(t_i) - u_i ]_{\,i=0,\ldots,n}$。
::::

有时，“整体误差”也指整体误差向量的无穷范数，或指该向量的最后一个分量。

根据定义，从 $t_i$ 推进一步到 $t_{i+1}$ 时，局部误差为 $h\tau_{i+1}(h)$。要以步长 $h$ 从时刻 $t=a$ 走到 $t=b$，需要取 $n=(b-a)/h$ 步。比如，要走到 $t=(a+b)/2$，就需要取 $n/2$ 步，其他时刻也同理。事实上，要走到区间内任意一个固定时刻，都需要取 $O(n)=O(h^{-1})$ 步。把局部误差写成带有因子 $h$ 的形式后，LTE $\tau$ 本身就计入了取 $O(n)$ 步所造成的误差累积。[^altLTE]

[^altLTE]: 另一种看法是，我们当然可以把 $h$ 减半，从而减小局部误差，但这样就得把步数加倍。因此，关键量是单位步长上的局部误差，这正是 $\tau$ 的定义方式。

然而，整体误差并不能简单地看作局部误差之和。正如 @theorem-depIC 中所解释、@demo-basics-cond 中所示，每一步都会对解造成扰动，而这种扰动会随着 $t$ 的推进而增长。因此，除了考虑误差的简单累积，还必须考虑各步截断误差在流演化中的变化。下面的定理讨论的正是这一问题。

````{prf:theorem}
:label: theorem-euler-onestepGTE
假设单步方法 {eq}`onestepODE` 的单位局部截断误差满足
  
```{math}
:label: ULTEbound
  |\tau_{i+1}(h)| \le C h^p,
```

并且

```{math}
:label: GTELip
\left| \frac{\partial \phi}{\partial u} \right| \le L
```

对所有 $t\in[a,b]$、所有 $u$ 和所有 $h>0$ 都成立。则整体误差满足

```{math}
:label: GTEbound
|\hat{u}(t_i) - u_i| \le \frac{Ch^p}{L} \left[ e^{L(t_i-a)} - 1
\right] = O(h^p),
```

当 $h\rightarrow 0$ 时。
````

````{prf:proof}
:enumerated: false

定义全局误差序列 $ϵ_i=\hat{u}(t_i)-u_i$。利用 {eq}`onestepODE`，得到
  
```{math}
ϵ_{i+1} - ϵ_i = \hat{u}(t_{i+1}) - \hat{u}(t_i) - ( {u}_{i+1} - u_i ) =
\hat{u}(t_{i+1}) - \hat{u}(t_i) - h\phi(t_i,u_i,h),
```

也就是

```{math}
  ϵ_{i+1} = ϵ_i + [\hat{u}(t_{i+1}) - \hat{u}(t_i) - h\phi(t_i,\hat{u}(t_i),h)] +
  h[\phi(t_i,\hat{u}(t_i),h)- \phi(t_i,u_i,h)].
```

利用三角不等式、{eq}`onestepLTE` 和 {eq}`ULTEbound`，可得

```{math}
  |ϵ_{i+1}| \le |ϵ_i| + Ch^{p+1} + h \left| \phi(t_i,\hat{u}(t_i),h)- \phi(t_i,u_i,h)\right|.
```

微积分基本定理表明

```{math}
\begin{split}
  \left| \phi(t_i,\hat{u}(t_i),h)- \phi(t_i,u_i,h)\right|
      & = \left|  \int_{u_i}^{\hat{u}(t_i)} \frac{\partial \phi}{\partial u} \,du  \right|\\
    & \le  \int_{u_i}^{\hat{u}(t_i)} \left|\frac{\partial \phi}{\partial u}\right| \,du \\[1mm]
    & \le L | \hat{u}(t_i)-u_i| = L\, |ϵ_i|.
\end{split}
```

因此

```{math}
\begin{split}
  |ϵ_{i+1}| &\le Ch^{p+1} + (1 + hL) |ϵ_i| \\
  &\le Ch^{p+1} + (1 + hL) \bigl[ Ch^{p+1} + (1 + hL) |ϵ_{i-1}|
  \bigr]\\
  &\;\vdots \\
  &\le Ch^{p+1} \left[ 1 + (1+hL) + (1+hL)^2 + \cdots + (1+hL)^i
  \right].
\end{split}
```

得到最后一行时，我们递归地应用不等式，直到到达 $ϵ_0$；而 $ϵ_0$ 等于零。将 $i+1$ 替换为 $i$，并化简几何级数，得到

```{math}
  |ϵ_i| \le Ch^{p+1}\frac{(1+hL)^i - 1}{(1+hL)-1} = \frac{Ch^p}{L}
  \left[ (1+hL)^i - 1 \right].
```

注意，当 $x\ge 0$ 时，$1+x \le e^x$（见 @problem-euler-inequality）。因此，$(1+hL)^i \le e^{i h L}$，证明完成。
````

```{index} ! order of accuracy; of a one-step IVP method
```

这个定理为另一种更一般的定义提供了依据。

::::{prf:definition} 一步初值问题方法的精度阶
:label: definition-orderonestep
如果一步方法 {eq}`onestepODE` 的局部截断误差满足 $\tau_{i+1}(h)=O(h^p)$，其中 $p$ 是正整数，那么 $p$ 就称为该公式的**精度阶**。
::::

我们也可以将 @theorem-euler-onestepGTE 重新表述为：全局误差的精度阶与局部截断误差（LTE）相同。不过要注意，$O(h^p)$ 收敛阶中隐藏着一个随时间呈指数增长的首项常数。当 $h\to 0$ 时，如果时间区间有界，这不会影响结论；但当 $t\to\infty$ 时，这一结论并无此类保证。

::::{prf:example} 欧拉法的收敛性
:label: demo-euler-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-euler-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-euler-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-euler-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_khq8qnqe&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_yk7jxld9%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

欧拉法是本章将介绍的两大类初值问题方法的先驱。不过，在介绍它们之前，我们先对初值问题本身作一项关键推广。

## 习题

``````{exercise}
:label: problem-euler-byhand
✍ 对下列问题，使用给定的步长 $h$，手算欧拉法的两步结果。然后利用给定的精确解计算误差。

**(a)** $u' = -2t u, \ u(0) = 2;\ h=0.1;\ \hat{u}(t) = 2e^{-t^2}$

**(b)** $u' = u + t, \ u(0) = 2;\ h=0.2;\ \hat{u}(t) = -1-t+3e^t$

**(c)** $t u' + u = 1, \ u(1) = 6, \ h = 0.25;\ \hat{u}(t) = 1+5/t$

**(d)** $u' - 2u(1-u) = 0, \ u(0) = 1/2, \ h = 0.25; \ \hat{u}(t) = 1/(1 + e^{-2t})$
``````

``````{exercise}
:label: problem-euler-usage
⌨ 对每个初值问题，使用 {numref}`函数 {number} <function-euler>` 求解。(i) 绘制 $n=320$ 时的解。(ii) 对 $n=10\cdot2^k$（$k=2,3,\ldots,10$），计算终止时刻的误差，并绘制双对数收敛图，同时标出一阶收敛的参考线。

**(a)** $u' = -2t u, \ 0 \le t \le 2, \ u(0) = 2;\  \hat{u}(t) = 2e^{-t^2}$

**(b)** $u' = u + t, \ 0 \le t \le 1, \ u(0) = 2;\  \hat{u}(t) = -1-t+3e^t$

**(c)** $(1+t^3)uu' = t^2,\ 0 \le t \le 3, \ u(0) =1;\ \hat{u}(t) = [1+(2/3)\ln (1+t^3)]^{1/2}$

**(d)** $u' - 2u(1-u) = 0, \ 0 \le t \le 2, \ u(0) = 1/2; \ \hat{u}(t) = 1/(1 + e^{-2t})$

**(e)** $v' - (1+x^2) v = 0, \ 1 \le x \le 3, \ v(1) = 1, \ \hat{v}(x) = e^{(x^3+3x-4)/3}$

**(f)** $v' + (1+x^2) v^2 = 0, \ 0 \le x \le 2, \ v(0) = 2, \ \hat{v}(x) = 6/(2x^3+6x+3)$

**(g)** $u' = 2(1+t)(1+u^2), \ 0 \le t \le 0.5, \ u(0) = 0,  \ \hat{u}(t) = \tan(2t + t^2)$
``````

``````{exercise}
:label: problem-euler-improved
 ✍ 下面给出一种替代欧拉法的方法：

```{math}
:numbered: false
\begin{split}
v_{i+1} &= u_i + h f(t_i,u_i),\\
u_{i+1} &= u_i + hf(t_{i}+h,v_{i+1}).
\end{split}
```

**(a)** 按一般单步格式 {eq}`onestepODE` 明确写出该方法（也就是说，说明此方法中的 $\phi$ 是什么）。

**(b)** 证明该方法是一致的。
``````

``````{exercise}
:label: problem-euler-bounded
✍ 考虑问题 $u'=ku$、$u(0)=1$，其中 $k$ 为实常数，且 $t>0$。

**(a)** 用 $h$、$k$ 和 $i$ 表示欧拉法解在 $t=ih$ 处的值 $u_i$，求其显式公式。

**(b)** 求出满足下述条件的 $k$ 和 $h$：当 $i\to\infty$ 时，$|u_i|\to\infty$，但精确解 $\hat{u}(t)$ 在 $t\to\infty$ 时有界。

``````

``````{exercise}
:label: problem-euler-inequality
✍ 证明 @theorem-euler-onestepGTE 的证明中用到的事实：对所有 $x\ge 0$，都有 $1+x\le e^x$。
``````

``````{exercise}
:label: problem-euler-roundoff
✍ 假设每一步计算还会产生舍入误差，因此每一步的总局部误差为 $Ch^p + \delta_{i+1} h^{-1}$。假设对所有 $i$ 都有 $|\delta_{i+1}| \le \macheps$，且初始条件已知精确。将 @theorem-euler-onestepGTE 推广到这种情形。
``````
