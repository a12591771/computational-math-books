---
numbering:
  enumerator: 4.6.%s
---
(section-nonlineqn-quasinewton)=

# 拟牛顿法

牛顿法是求解方程和最小化函数值的算法的基础。不过，直接使用牛顿法并不理想。具体来说，它最不讨人喜欢的地方是：计算雅可比矩阵既麻烦又耗费计算资源，而且迭代从许多初始点出发时会发散。为克服这些问题，人们提出了多种{term}`拟牛顿法`，对牛顿法的基本思想加以改进。

## 用有限差分近似雅可比矩阵

```{index} Jacobian matrix, finite differences
```

在标量情形下，我们找到了一种简单的方法来避免直接计算导数。现在回过头来看，可以把割线公式 {eq}`secant` 理解为牛顿公式 {eq}`newton`，只不过其中的 $f'(x_k)$ 被差商替代了：

```{math}
:label: secantfd
  \frac{f(x_k)-f(x_{k-1})}{x_k-x_{k-1}}.
```

如果 $x_k$ 序列收敛到根 $r$，那么这个差商就收敛到 $f'(r)$。

在方程组情形下，要替代雅可比矩阵的计算就复杂得多：我们需要关于 $n$ 个变量的导数，而不只是一个变量。由 {eq}`jacobian` 可知，雅可比矩阵的第 $j$ 列为

```{math}
  \mathbf{J}(\mathbf{x}) \mathbf{e}_j =
  \begin{bmatrix}
    \frac{\partial{f_1}}{\partial x_j} \\[2mm] \frac{\partial{f_2}}{\partial x_j}
    \\ \vdots \\ \frac{\partial{f_n}}{\partial x_j}
  \end{bmatrix}.
```

（和往常一样，$\mathbf{e}_j$ 表示单位矩阵的第 $j$ 列，这里单位矩阵是 $n$ 维的。）受 {eq}`secantfd` 启发，我们可以用一个差商代替求导；计算这个差商时，只改变 $x_j$，其余变量保持不变：

```{math}
:label: jacobianfd
  \mathbf{J}(\mathbf{x}) \mathbf{e}_j \approx
  \frac{\mathbf{f}(\mathbf{x}+\delta \mathbf{e}_j) - \mathbf{f}(\mathbf{x})}{\delta}, \qquad j=1,\ldots,n.
```

```{index} machine epsilon
```

第五章将解释，通常把 $\delta$ 选为接近 $\sqrt{\epsilon}$ 的值，其中 $\epsilon$ 表示计算 $\mathbf{f}$ 时预期的噪声水平或不确定度。如果噪声只来自浮点舍入误差，那么 $\delta \approx \sqrt{\macheps}$。

有限差分公式 {eq}`jacobianfd` 的实现见{numref}`函数 {number} <function-fdjac>`。

``````{prf:algorithm} fdjac
:label: function-fdjac

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-fdjac-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-fdjac-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-fdjac-python
:::
````
`````
``````

## Broyden 更新

有限差分雅可比矩阵很容易理解和使用。但从 {eq}`jacobianfd` 可以看出，每次迭代都需要额外计算系统函数 $n$ 次；在某些应用中，这会慢得让人无法接受。从概念上看，这些函数计算尤其浪费，因为随着迭代收敛，根的估计值理应变化不大，因此雅可比矩阵想必也变化不大。此时正适合运用“近似的近似”这一原则：寻找一种捷径，以廉价但足够好的方式，从一次迭代到下一次迭代更新雅可比矩阵。

回忆一下，牛顿迭代是通过求解 {eq}`multitaylor` 所隐含的线性模型得到的：

```{math}
  \mathbf{f}(\mathbf{x}_{k+1}) \approx \mathbf{f}(\mathbf{x}_k) + \mathbf{J}(\mathbf{x}_k)\,(\mathbf{x}_{k+1}-\mathbf{x}_k) = \boldsymbol{0}.
```

令 $\mathbf{s}_k=\mathbf{x}_{k+1}-\mathbf{x}_k$ 为牛顿步。令 $\mathbf{y}_k=\mathbf{f}(\mathbf{x}_k)$，现在用矩阵 $\mathbf{A}_{k}$ 代替 $\mathbf{J}(\mathbf{x}_k)$，并以此近似雅可比矩阵。因此，如 {numref}`Algorithm {number} <definition-newtonsmethodsys>` 所示，牛顿步定义为

```{math}
:label: quasinewton-step
  \mathbf{A}_k \mathbf{s}_k = -\mathbf{y}_k.
```

得到 $\mathbf{x}_{k+1}$ 后，我们应将近似雅可比矩阵更新为新的 $\mathbf{A}_{k+1}$。先暂时从一维情形来考虑：割线法会假设 $A_{k+1}=(f_{k+1}-f_k)/(x_{k+1}-x_k)$。向量之间不容易推广分式，但如果改写成下面的形式，就可以做到

```{math}
  \mathbf{y}_{k+1}-\mathbf{y}_k = \mathbf{A}_{k+1} (\mathbf{x}_{k+1}-\mathbf{x}_k) = \mathbf{A}_{k+1} \mathbf{s}_k.
```

据此可提出以下要求：

```{math}
:label: secantsys
  \mathbf{A}_{k+1} \mathbf{s}_k = \mathbf{y}_{k+1}-\mathbf{y}_k.
```

```{index} ! Broyden update
```

这还不足以唯一确定 $\mathbf{A}_{k+1}$。不过，如果再要求 $\mathbf{A}_{k+1}-\mathbf{A}_k$ 是秩为 1 的矩阵，就会得到下面的结果。

::::{prf:definition} 布罗伊登更新公式
:label: definition-broyden
根据上述定义，

```{math}
:label: broyden
  \mathbf{A}_{k+1} = \mathbf{A}_k + \frac{1}{\mathbf{s}_k^T \mathbf{s}_k}(\mathbf{y}_{k+1} - \mathbf{y}_k -\mathbf{A}_k \mathbf{s}_k)\, \mathbf{s}_k^T.
```

::::

```{index} outer product
```

注意，$\mathbf{A}_{k+1}-\mathbf{A}_k$ 与两个向量的外积成比例，而且计算它不需要额外求值 $\mathbf{f}$。值得注意的是，在合理的假设下，采用布罗伊登更新得到的 $\mathbf{x}_k$ 序列会超线性收敛，尽管矩阵 $\mathbf{A}_k$ 未必收敛到 $\mathbf{f}$ 的雅可比矩阵。

实际计算中，通常在第 $k=1$ 次迭代时用有限差分初始化雅可比矩阵。如果某次迭代中，更新公式算出的步长未能充分减小残差，就用有限差分重新初始化 $\mathbf{A}_k$，再重新计算步长。

## 勒文伯格方法

许多求根问题中，最困难的部分是找到一个能使迭代收敛的初始点。牛顿迭代中隐含构造的线性模型——无论使用精确雅可比矩阵、有限差分雅可比矩阵，还是迭代更新的雅可比矩阵——都会随着迭代点远离最近一次的根估计而变得越来越不准确，最终可能与原函数相去甚远。

我们固然可以设想，在每一步中详细分析各线性模型的精度，但实际计算中，简单的策略往往很有用。假设我们根据线性模型算出一个步长后，先问一个是非问题：采取这一步能否改善当前情况？既然我们的目标是求 $\mathbf{f}$ 的根，就可以用一个定量指标来提出这个问题：后向误差 $\|\mathbf{f}\|$ 是否减小？如果没有减小，就应拒绝这一步，另寻办法。

寻找标准步长替代方案的方法有好几种，这里我们只介绍其中一种，它基于参数化方程

```{math}
:label: levenberg
  (\mathbf{A}_k^T \mathbf{A}_k + \lambda \mathbf{I})\,\mathbf{s}_k = -\mathbf{A}_k^T \mathbf{f}_k.
```

```{index} ! Levenberg's method
```

::::{prf:algorithm} 勒文伯格方法
:label: algorithm-nonlineqn-levenberg
给定 $\mathbf{f}$、初始值 $\mathbf{x}_1$ 和标量 $\lambda$，对 $k=1,2,3,\ldots$，执行以下步骤：

1. 计算 $\mathbf{y}_k = \mathbf{f}(\mathbf{x}_k)$，并令 $\mathbf{A}_k$ 为精确或近似的雅可比矩阵。
2. 求解线性系统 {eq}`levenberg`，得到 $\mathbf{s}_k$。
3. 令 $\hat{\mathbf{x}} = \mathbf{x}_k + \mathbf{s}_k$。
4. 如果在 $\hat{\mathbf{x}}$ 处残差减小，则令 $\mathbf{x}_{k+1}=\hat{\mathbf{x}}$。
5. 更新 $\lambda$，并将 $\mathbf{A}_k$ 更新为 $\mathbf{A}_{k+1}$。
::::

考察 $\lambda$ 的极端取值，可以为方程 {eq}`levenberg` 提供一些依据。若 $\lambda=0$，则

```{math}
  \mathbf{A}_k^T \mathbf{A}_k \mathbf{s}_k = -\mathbf{A}_k^T \mathbf{f}_k,
```

在方阵情形下，这等价于通常线性模型（即牛顿或拟牛顿）步长的定义 {eq}`quasinewton-step`。另一方面，当 $\lambda\to\infty$ 时，方程 {eq}`levenberg` 趋近于

```{math}
:label: steepest
  \lambda \mathbf{s}_k = - \mathbf{A}_k^T \mathbf{f}_k.
```

为了理解这个方程，定义标量残差函数

$$
\phi(\mathbf{x})=\mathbf{f}(\mathbf{x})^T\mathbf{f}(\mathbf{x}) = \|\mathbf{f}(\mathbf{x})\|^2.
$$

求解 $\mathbf{f}$ 的根等价于极小化 $\phi$。计算可得，$\phi$ 的梯度为

```{math}
:label: nlsgradient
   \nabla \phi(\mathbf{x}) = 2 \mathbf{J}(\mathbf{x})^T \mathbf{f}(\mathbf{x}).
```

```{index} steepest descent
```

因此，若 $\mathbf{A}_k=\mathbf{J}(\mathbf{x}_k)$，那么由 {eq}`steepest` 得到的 $\mathbf{s}_k$ 与梯度向量方向相反。在向量微积分中你会学到，这个方向就是函数下降最快的方向，即**最速下降方向**。除病态情形外，沿此方向取足够小的步长，就能保证 $\phi$ 减小；这正是我们希望备用方案做到的。

实际上，方程 {eq}`levenberg` 中的参数 $\lambda$ 让我们能够在纯牛顿步长和梯度下降方向上的小步长之间平滑过渡。前者在根附近收敛非常快，后者则能保证迭代在远离根时继续取得进展。

## 实现

在很大程度上，有限差分、雅可比矩阵更新和 Levenberg 步的引入是彼此独立的选择。{numref}`函数 {number} <function-levenberg>` 展示了如何将它们结合起来。到目前为止，我们遇到的函数中，这个函数的逻辑复杂度最高。

每次循环开始时，先用 {eq}`levenberg` 提出一个步长 $\mathbf{s}_k$。然后，函数判断采用这一步是否会使 $\|\mathbf{f}\|$ 从当前值减小。如果会，就接受新的根近似；由于进展顺利，减小 $\lambda$，让算法更接近牛顿法；并应用 Broyden 公式，以较低成本更新雅可比矩阵。如果提议的步长没有带来进展，就增大 $\lambda$，让算法更接近梯度下降法；此外，如果当前雅可比矩阵是通过低成本更新得到的，就用有限差分重新计算它。  

``````{prf:algorithm} Levenberg 方法
:label: function-levenberg

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-levenberg-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-levenberg-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-levenberg-python
:::
````
`````
``````

有时，{numref}`函数 {number} <function-levenberg>` 中简单的逻辑会导致 $\lambda$ 在较小值和较大值之间振荡。已有几种更好的策略来控制 $\lambda$，但它们也更复杂。此外，通常还会修改线性方程组 {eq}`levenberg`，得到著名的 **Levenberg–Marquardt** 算法。当 $\lambda\to \infty$ 时，该算法在某些问题上的表现更好。

::::{prf:example} 使用 Levenberg 方法
:label: demo-quasi-levenberg

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-quasi-levenberg-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-quasi-levenberg-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-quasi-levenberg-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_rqensl3c&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_jepdamtt%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-quasinewton-plane
⌨（改编自 @problem-newtonsys-spherepotential。）在 $(u,v)$ 平面上，两条曲线由以下方程隐式定义：$u\log u + v \log v = -0.3$ 和 $u^4 + v^2 = 1$。

**(a)** ✍ 将这两条曲线的交点写成形式为 $\mathbf{f}(\mathbf{x}) = \boldsymbol{0}$ 的方程，其中 $\mathbf{f}$ 和 $\mathbf{x}$ 均为二维向量。

**(b)** ⌨ 使用 {numref}`函数 {number} <function-levenberg>`，从 $u=1$、$v=0.1$ 出发求一个交点。

**(c)** ⌨ 使用 {numref}`函数 {number} <function-levenberg>`，从 $u=0.1$、$v=1$ 出发求一个交点。
``````

``````{exercise}
:label: problem-quasinewton-orbits
⌨（改编自 @problem-newtonsys-orbitintersect。）两条椭圆轨道 $(x_1(s),y_1(s))$ 和 $(x_2(t),y_2(t))$ 由以下方程描述：

```{math}
:numbered: false
\begin{bmatrix}
x_1(t) \\ y_1(t)
\end{bmatrix}
=
\begin{bmatrix}
-5+10\cos(t) \\ 6\sin(t)
\end{bmatrix}, \qquad
\begin{bmatrix}
x_2(t)\\y_2(t)
\end{bmatrix} =
\begin{bmatrix}
8\cos(t) \\ 1+12\sin(t)
\end{bmatrix},
```

其中，$t$ 表示时间。

**(a)** ✍ 写出一个 $2\times 2$ 非线性方程组，用来描述这两条轨道的交点。（注意：交点不等于碰撞——它们不必在同一时刻占据同一位置。）

**(b)** ⌨ 使用 {numref}`函数 {number} <function-levenberg>` 求出所有不同的交点。
``````

``````{exercise}
:label: problem-quasinewton-ellipsoid
⌨（参见 @problem-newtonsys-ellipsemin 的变式。）假设要找出椭球面 $x^2/25 + y^2/16 + z^2/9 = 1$ 上距离点 $(5,4,3)$ 最近和最远的点。拉格朗日乘数法表明，任何这样的点都满足

```{math}
:numbered: false
\begin{split}
x-5 &= \frac{\lambda x}{25}, \\[1mm]
y-4 &= \frac{\lambda y}{16}, \\[1mm]
z-3 &= \frac{\lambda z}{9}, \\[1mm]
1 &=  \frac{1}{25}x^2 + \frac{1}{16}y^2 + \frac{1}{9}z^2
\end{split}
```

其中 $\lambda$ 是未知数。

**(a)** 将这个方程组写成 $\mathbf{f}(\mathbf{u}) = \boldsymbol{0}$ 的形式。（注意，这个方程组有四个方程和四个变量。）

**(b)** 用 {numref}`Function {number} <function-levenberg>`，从不同的初始猜测出发，求出这个方程组的两个根。哪个根对应距离 $(5,4,3)$ 最近的点？哪个对应最远的点？

``````

``````{exercise}
:label: problem-quasinewton-shermanmorrison
✍ Broyden 更新公式 {eq}`broyden` 只是所谓秩一更新的一个例子。验证 *Sherman–Morrison 公式*：

```{math}
:numbered: false
(\mathbf{A}+\mathbf{u}\mathbf{v}^T)^{-1} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\frac{\mathbf{u}\mathbf{v}^T}{1+\mathbf{v}^T\mathbf{A}^{-1}\mathbf{u}}\mathbf{A}^{-1},
```

当 $\mathbf{A}$ 可逆且上式中的分母非零时，该公式成立。（提示：证明 $\mathbf{A}+\mathbf{u}\mathbf{v}^T$ 与上式中的矩阵相乘后会化简为单位矩阵。）
``````

``````{exercise}
:label: problem-quasinewton-gradient
✍ 推导方程 {eq}`nlsgradient`。
``````

``````{exercise}
:label: problem-quasinewton-stepsize
⌨（另见 @problem-newtonsys-byhand。）设

```{math}
:numbered: false
\mathbf{f}(\mathbf{x}) =
\begin{bmatrix}
x_1x_2+x_2^2-1 \\[1mm] x_1x_2^3 + x_1^2x_2^2 + 1
\end{bmatrix}.
```

令 $\mathbf{x}_1=[-2,1]^T$，并令 $\mathbf{A}_1=\mathbf{J}(\mathbf{x}_1)$ 为精确雅可比矩阵。

**(a)** 取 $\lambda=0$，求解方程 {eq}`levenberg`，得到 $\mathbf{s}_1$；这就是“纯”牛顿步。用数值验证 $\|\mathbf{f}(\mathbf{x}_1+\mathbf{s}_1)\| > \|\mathbf{f}(\mathbf{x}_1)\|$。（因此，牛顿步把我们带到了一个看似比起点离根更远的位置。）

**(b)** 现在令 $\lambda=0.01j$，其中 $j=1,2,3,\ldots$，重复 (a)。使 $\|\mathbf{f}(\mathbf{x}_1+\mathbf{s}_1)\| < \|\mathbf{f}(\mathbf{x}_1)\|$ 成立的最小 $j$ 是多少？
``````

``````{exercise}
:label: problem-quasinewton-penalty
✍ 证明当 $\lambda>0$ 时，方程 {eq}`levenberg` 等价于以下线性最小二乘问题

```{math}
:numbered: false
\min_{\mathbf{v}} \Bigl(  \bigl\|\mathbf{A}_k\mathbf{v} + \mathbf{f}_k\bigr\|_2^2 +
\lambda \bigl\| \mathbf{v} \bigr\|_2^2 \Bigr).
```

（提示：用分块矩阵表示最小二乘残差，使 {eq}`levenberg` 成为该问题的正规方程。）

因此，对 Levenberg 方法还可以作如下解释：它是在牛顿步上加上一个惩罚项，该惩罚项按权重 $\lambda$ 惩罚较大的步长。
``````
