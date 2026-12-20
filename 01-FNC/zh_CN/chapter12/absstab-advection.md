---
numbering:
  enumerator: 12.3.%s
---
(section-advection-absstab)=

# 绝对稳定性

CFL 条件给出了收敛的必要条件。它提示我们，在平流方程中，步长取 $O(h)$ 可能足够，但仅凭这一点还不能确认。采用半离散的观点，可以得到更多信息。

```{index} method of lines
```

设平流方程

```{math}
:label: advectioncc
u_t + c u_x = 0
```

定义在 $x \in [0,1]$ 上，并满足周期边界条件。若用 {eq}`trafficdiffmat` 中定义的中心差分矩阵 $\mathbf{D}_x$ 离散空间导数，就得到常微分方程组

$$
  \mathbf{u}' = -c \mathbf{D}_x \mathbf{u}.
$$

要应用初值问题求解器，我们需要像 {numref}`section-diffusion-absstab` 中那样，将求解器的稳定域与 $-c \mathbf{D}_x$ 的特征值进行比较。你可以验证（见 @problem-absstab-d1eigs），对于 $[0,1)$ 中的 $m$ 个点，这些特征值为

```{math}
:label: D1eigs
  \lambda_k = - i\, c m \sin \left( \frac{2\pi k}{m} \right), \qquad k = 0,\ldots,m-1.
```

这些特征值有两个显著特点：它们是纯虚数，这与模长守恒相符；并且它们离原点最远不超过 $O(m)=O(h^{-1})$。这些特点提示我们如何借助稳定域来分析不同时间步进方法的使用。

::::{prf:example} 平流方程的特征值
:label: demo-absstab-advection

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-absstab-advection-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-absstab-advection-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-absstab-advection-python
:::
````
`````

::::

许多守恒量的偏微分方程会有虚特征值，因此无论步长多小，欧拉法和其他一些初值问题求解方法都会失效。扩散问题的特征值为负实数，因而适用于范围更广的积分方法，不过刚性可能导致步长要求十分苛刻。

特征值位于 $\pm ic/h$ 附近，这也印证了 CFL 条件给出的提示。以 RK4 为例，它的稳定域与虚轴的交点约为 $\pm 2.8i$，因此时间步长的稳定性限制为 $\tau c/h \le 2.8$，也就是 $\tau=O(h)$。这比扩散问题有利得多；扩散问题的特征值最大可达 $O(h^{-2})$。

```{important}
与扩散问题相比，显式初值问题方法更适合求解平流问题。
```

## 平流–扩散方程

```{index} ! advection-diffusion equation
```

交通流方程 {eq}`trafficpde` 将非线性平流项与扩散项结合在一起。具有相同特征的最简单线性问题是**平流–扩散方程**

```{math}
:label: eq-advectiondiffusion
u_t+c u_x=\epsilon u_{xx}.
```

参数 $\epsilon$ 控制两种机制的相对强度，因此特征值也相应地在平流对应的纯虚特征值与扩散对应的负实特征值之间变化。

::::{prf:example} 平流–扩散方程的特征值
:label: demo-absstab-advdiff

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-absstab-advdiff-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-absstab-advdiff-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-absstab-advdiff-python
:::
````
`````

如果对这个系统采用固定步长为 $\tau$ 的时间步进方法，那么对任意给定的 $\epsilon$ 和 $m$，都存在 $\tau$ 的最大值 $\hat{\tau}$，使得对所有特征值 $\lambda$，$\hat{\tau} \lambda$ 都落在该方法的稳定域内。因此，全离散方法的稳定性限制为 $\tau \le \hat{\tau}$。（参见 @problem-absstab-advdiff。）

::::

在非线性问题中，特征值来自对精确解作线性化，见 {numref}`section-diffusion-stiffness`。

## 边界效应

边界条件会显著影响半离散系统的特征值。例如，@demo-upwind-direction 在区间 $[0,1]$ 上求解线性平流方程 $u_t=u_x$，并采用齐次流入边界条件 $u(1,t)=0$。从半离散向量 $\mathbf{u}$ 中去掉边界节点，得到内部节点向量 $\mathbf{v}$，这等价于

$$
\mathbf{v} = \mathbf{E} \mathbf{u}, \quad   \mathbf{u} = \begin{bmatrix}  \mathbf{v} \\ 0 \end{bmatrix} = \mathbf{E}^T \mathbf{v},
$$

其中，$\mathbf{E}$ 由一个 $(m+1)\times (m+1)$ 单位矩阵删去最后一行得到。内部节点上的常微分方程为

$$
\frac{d\mathbf{v}}{dt} = \mathbf{E} \left( \mathbf{D}_x \mathbf{u} \right) = \mathbf{E} \mathbf{D}_x \mathbf{E}^T \mathbf{v}.
$$

因此，我们得出结论：要确定半离散系统的特征值，应使用矩阵 $\mathbf{A} = \mathbf{E} \mathbf{D}_x \mathbf{E}^T$。更简单地说，直接从 $\mathbf{D}_x$ 中删去最后一行和最后一列即可。

::::{prf:example} 流入边界的特征值
:label: demo-absstab-inflow

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-absstab-inflow-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-absstab-inflow-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-absstab-inflow-python
:::
````
`````

::::

## 习题

``````{exercise}
:label: problem-absstab-d1eigs
✍（与 @problem-absstab-d2eigs 类似。）设 $\mathbf{D}_{x}$ 为 $m\times m$ 矩阵，其定义见周期端点条件下的 {eq}`cflcentral`。对任意整数 $k \in \{0,\ldots,m-1\}$，定义 $\omega = \exp(2ik\pi/m)$，并令向量 $\mathbf{v}$ 的分量为 $v_j = \omega^j$，其中 $j=0,\ldots,m-1$。

**(a)** 证明 $\omega^m = 1$。 

**(b)** 令 $\mathbf{v}' = \mathbf{D}_x \mathbf{v}$。证明对 $j=1,\ldots,m-2$，

$$
v_j' = \frac{1}{2h} \omega^{j} \left( \omega - \omega^{-1} \right). 
$$

**(c)** 证明 (b) 中的结论对 $j=0$ 和 $j=m-1$ 也成立。

**(d)** 解释为什么上述结果证明了 $\mathbf{v}$ 是 $\mathbf{D}_x$ 的一个特征向量，其对应的特征值为

$$
\lambda =  i\, m  \sin \left( \frac{2k\pi}{m} \right).
$$
``````

``````{exercise}
:label: problem-absstab-advdiff
⌨ 在 @demo-absstab-advdiff 中，我们看到，对于周期端点条件，@eq-advectiondiffusion 的半离散化的特征值位于复平面的左半部。假设我们要应用欧拉时间步进公式。给定一个特征值 $\lambda$，存在一个 $\tau$ 值，使得 $\zeta=\tau \lambda$ 落在稳定域的边界上。

**(a)** ✍ 证明：若 $\lambda = x + iy$ 且 $|\zeta + 1|^2 = 1$，则  
```{math}
:label: eq-absstab-eulerperiodic
\tau = -\frac{2x}{x^2 + y^2}.
```
**(b)** ⌨ 取 $c=1,$ $\epsilon=0.001,$ 和 $m=100$，求出这些特征值。对于每个特征值，利用 @eq-absstab-eulerperiodic 求出使其缩放后落在稳定域边界上的 $\tau$ 值。然后求所有特征值对应的 $\tau$ 值中的最小值。（这就是欧拉方法的最大稳定时间步长 $\hat{\tau}$。）

``````{exercise}
:label: problem-absstab-inflow
⌨（承接 @problem-absstab-advdiff。）在 @demo-absstab-inflow 中，我们发现，施加入流边界条件后，@advectioncc 的特征值会发生很大变化。

取 $c=1$ 和 $m=40$，利用 @problem-absstab-advdiff 中的推理，求出欧拉方法的最大稳定时间步长 $\hat{\tau}$。
``````

``````{exercise}
:label: problem-absstab-outflow
⌨ 修改 @demo-absstab-inflow，使其求出问题 $u_t+u_x=0$ 在出流条件 $u(1,t)=0$ 下的特征值。当 $t\to\infty$ 时，解会呈现怎样的行为？
``````
