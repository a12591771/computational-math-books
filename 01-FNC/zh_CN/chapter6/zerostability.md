---
numbering:
  enumerator: 6.8.%s
---
(section-ivp-zerostability)=

# 多步法的零稳定性

```{index} multistep method
```

对于 Runge–Kutta 等单步法，@theorem-euler-onestepGTE 保证该方法收敛，且全局误差的阶与局部截断误差相同。然而，多步法还会遇到一个新的问题。

::::{prf:example} 不稳定性
:label: demo-zs-LIAF
不难验证，下面定义的两步法 LIAF 具有三阶精度：

```{math}
:label: LIAF
  u_{i+1} = -4u_i + 5u_{i-1} + h(4f_i + 2f_{i-1}),
```

我们来用它求解一个极其简单的初值问题 $u'=u$、$u(0)=1$；该问题的解为 $e^t$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-zs-LIAF-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-zs-LIAF-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-zs-LIAF-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_od3whhms&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_yb2mgjs7%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

@demo-zs-LIAF 中指数增长的原因不难找出。回想一下，我们可以利用前向移位算子 $\mathcal{Z}$ 将 {eq}`LIAF` 改写为 $\rho(\mathcal{Z})u_{i-1}=h \sigma(\mathcal{Z})u_{i-1}$：

```{math}
:label: LIAFshift
  (\mathcal{Z}^2 + 4\mathcal{Z} - 5) u_{i-1} = h(4\mathcal{Z} + 2)f_{i-1}.
```

（这里取 $k=2$，参见 {eq}`multistepshift`。）接下来，假设在 {eq}`LIAFshift` 中 $h$ 可以忽略。那么，LIAF 的数值解大致由下式确定：

```{math}
:label: LIAFshiftzero
  (\mathcal{Z}^2 + 4\mathcal{Z} - 5) u_{i-1} = 0.
```

@demo-zs-LIAF 中的图强烈暗示：当 $h$ 很小时，随着 $m$ 增大，$|u_i|\approx c \alpha^i$，其中某个 $\alpha>1$。因此，我们自然会尝试定义

```{math}
:label: zsansatz
u_i = c z^i
```

对所有 $i$ 都成立，并看看能否证明它是一个精确解。这个选择的妙处在于，对所有 $i$，

$$\mathcal{Z} u_i = u_{i+1} = z u_i.$$

因此，{eq}`LIAFshiftzero` 化为

```{math}
:label: LIAFcharzero
  z^2 + 4z - 5 = 0.
```

因此，当 $h\to 0$ 时，$z^2+4z-5$ 的两个根各自对应 LIAF 方法的一个近似解，其形式为 {eq}`zsansatz`。这两个根是 $z=1$ 和 $z=-5$，而 @demo-zs-LIAF 末尾的增长曲线近似为 $|(-5)^i|$。

## 零稳定性

下面介绍 LIAF 所缺少的关键性质。

```{index} stability; of multistep methods
```

```{index} ! zero-stability
```

::::{prf:definition} 多步初值问题方法的零稳定性
:label: definition-zerostability
如果当 $h\to 0$ 时，多步方法产生的每个数值解在整个区间 $a\le t_i \le b$ 上都保持有界，那么称该方法具有{term}`零稳定性`。
::::

如果方法不具备零稳定性，任何截断误差或舍入误差都会被指数放大，最终压过数值解向精确解收敛的趋势。

下面的定理简洁地概括了判断零稳定性的条件。

````{prf:theorem} 根条件
:label: theorem-zerostability-rootcondition
线性多步方法具有零稳定性，当且仅当生成多项式 $\rho(z)$ 的每个根 $r$ 都满足 $|r|\le 1$，并且任意满足 $|r|=1$ 的根都是单根。
````

````{prf:proof}
:enumerated: false

（证明略去重根的情形。）如上所述，数值方法产生的值趋近于差分方程 $\rho(\mathcal{Z})u_{i-k+1}=0$ 的解。我们只考虑 $\rho(z)$ 的根 $r_1,\ldots,r_k$ 都是单根的情形。对每个 $j=1,\ldots,k$，$u_i=(r_j)^i$ 都是 $\rho(\mathcal{Z})u_i=0$ 的一个解。由线性性，

```{math}
  u_i = c_1 (r_1)^i + c_2 (r_2)^i + \cdots + c_k (r_k)^i
```

对任意常数 $c_1,\ldots,c_k$，上式都是一个解。这些常数由初始值 $u_0,\ldots,u_{k-1}$ 唯一确定（证明略）。现在，若所有根都满足 $|r_j|\le 1$，那么

```{math}
  |u_i| \le \sum_{j=1}^k |c_j| |r_j|^i \le \sum_{j=1}^k |c_j|,
```

该上界与 $h$ 和 $i$ 无关。这就证明了零稳定性。反过来，如果某个 $|r_j|>1$，那么 $|u_i|$ 不可能有一个与 $i$ 无关的上界。由于 $b=t_i$，当 $h\to 0$ 时，$t=b$ 对应的 $i\to\infty$，因此零稳定性不成立。
````

多重根会使 {eq}`zsansatz` 作相应修改，详见 @problem-zerostability-nonsimple。

````{prf:example}
一个 $k$ 步 Adams 方法满足 $\rho(z) = z^k - z^{k-1} = z^{k-1}(z-1)$。因此，1 是单根，0 的重数为 $k-1$。所以所有 Adams 方法都是稳定的。
````

::::{prf:example}
方法 $u_{i+1} = 2u_i - u_{i-1} + h(f_i-f_{i-1})$ 是一阶精度的。但 $\rho(z)=(z-1)^2$，它在 $z=1$ 处有一个二重根，因此该方法不是零稳定的。
::::

## Dahlquist 定理

事实证明，对于一致的多步方法，唯一可能出问题的就是缺乏零稳定性。

```{index} Dahlquist theorems
```

```{prf:theorem} Dahlquist 等价定理
:label: theorem-dahlequiv
线性多步方法当且仅当它一致且零稳定时，才会在 $h\to 0$ 时收敛。
```

Dahlquist 等价定理是数值分析史上最重要、最著名的定理之一。更精确地说，对于一大类问题，零稳定且一致的方法会以与 @theorem-euler-onestepGTE 相同的意义收敛，其数值解与精确解之间的误差阶与局部截断误差同阶。

你可能已经注意到，Adams 公式和 BD 公式只使用了过去 $k$ 步中约一半的可用数据，也就是说，许多可能的系数都取为零。例如，一个 $k$ 步 AB 方法只使用 $f_j$ 值，却达到了 $k$ 阶精度。若也使用 $u_j$ 值，精度还可以提高，就像 $k=2$ 时的 LIAF 方法那样。然而，正如 LIAF 方法所示，这类尝试注定会因不稳定而失败。

```{index} Dahlquist theorems
```

````{prf:theorem} Dahlquist 第一道稳定性屏障
:label: theorem-zerostability-dahlquist
稳定的 $k$ 步线性多步法，其精度阶 $p$ 满足

```{math}
p \le
\begin{cases}
  k+2 & \text{if $k$ is even},\\
  k+1 & \text{if $k$ is odd},\\
  k & \text{if the method is explicit.}
\end{cases}
```
````

@theorem-zerostability-dahlquist 告诉我们，精度并非唯一重要的性质；一味追求精度只会导致失败。{numref}`section-diffusion-absstab` 将介绍同一主题下的新启示。

## 习题

``````{exercise}
:label: problem-zerostability-LIAF
✍ 证明 LIAF 方法 {eq}`LIAF` 的精度阶为 3。
``````

``````{exercise}
:label: problem-zerostability-rootcondition
✍ / ⌨ 验证所给多步法的精度阶至少为 1。然后应用 @theorem-zerostability-rootcondition，判断该方法是否零稳定。

**(a)** BD2

**(b)** BD3

**(c)** $u_{i+1}=u_{i-1}+2hf_i$

**(d)** $u_{i+1} = -u_i +u_{i-1} + u_{i-2} + \frac{2h}{3}(4f_i+f_{i-1}+f_{i-2})$

**(e)** $u_{i+1} = u_{i-3} + \frac{4h}{3} ( 2f_i - f_{i-1} + 2f_{i-2})$

**(f)** $u_{i+1} = -2u_i + 3u_{i-1} + h (f_{i+1}+2f_i+f_{i-1})$

``````

``````{exercise}
:label: problem-zerostability-fibonacci
✍ 斐波那契数列由递推关系 $u_{i+1}=u_i+u_{i-1}$ 定义，其中 $u_0$ 和 $u_1$ 是初始值。利用 @theorem-zerostability-rootcondition 的证明，求出 $r_1$ 和 $r_2$，使得对所有 $i$，都有 $u_i=c_1(r_1)^i+c_2(r_2)^i$。
``````

``````

``````{exercise}
:label: problem-zerostability-nonsimple
✍ **(a)** 假设 $\rho(r) = \rho'(r) = 0$。证明 $u_i = i r^i$ 是差分方程 $\rho(\mathcal{Z})u_i=0$ 的一个解。

**(b)** 解释为什么 (a) 的结果意味着：若非单根 $r$ 满足 $|r|=1$，则多步法不可能零稳定。
``````
