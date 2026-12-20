---
numbering:
  enumerator: 11.3.%s
---
(section-diffusion-absstab)=

# 绝对稳定性

```{index} stability; of IVP solvers
```

在 {numref}`section-diffusion-methodlines` 中，我们将几种不同的时间步进方法应用于如下形式的线性常系数问题：

$$
\mathbf{u}'(t)=\mathbf{A}\mathbf{u}(t).
$$

当时间步长 $\tau \to 0$ 时，按照 {numref}`section-ivp-zerostability` 中的定义，所有这些方法都是零稳定的。[^h2tau] 但在某些实验中，当 $\tau$ *固定*时（例如 @demo-methodlines-heatFE），我们观察到在另一种极限 $n\to\infty$ 下，解会呈指数增长。

[^h2tau]: 第 6 章中我们用 $h$ 表示时间步长，但现在将 $h$ 保留用于表示 $x$ 方向上的网格间距。

```{index} eigenvalue decomposition
```

注意，若 $\mathbf{A}$ 有特征值分解 $\mathbf{A}=\mathbf{V}\mathbf{D}\mathbf{V}^{-1}$，则

```{math}
\begin{split}
  \mathbf{u}'&=(\mathbf{V}\mathbf{D}\mathbf{V}^{-1})\mathbf{u},\\
  (\mathbf{V}^{-1} \mathbf{u}') &= \mathbf{D} (\mathbf{V}^{-1} \mathbf{u}), \\
  \mathbf{y}' &= \mathbf{D} \mathbf{y},
\end{split}
```

其中 $\mathbf{y}(t)=\mathbf{V}^{-1}\mathbf{u}(t)$。由于 $\mathbf{D}$ 是对角矩阵，$\mathbf{y}$ 各分量的演化完全解耦：每一行都是一个独立的方程，形式为 $y_j'=\lambda_j y_j$，其中 $\lambda_j$ 是 $\mathbf{A}$ 的一个特征值。

对角化论证提示我们，可以考察由这些特征值导出的标量问题：

```{math}
:label: absstabmodel
y' = \lambda y, \quad y(0)=1,
```

这些特征值可能不是实数，因此本节中 $i$ 表示虚数单位，而不是整数下标。将 $\lambda$ 写成实部与虚部之和，即 $\lambda=\alpha + i\beta$。根据欧拉公式，{eq}`absstabmodel` 的精确解的模为

$$
   \bigl |e^{(\alpha+i\beta)t} \bigr| = \bigl |e^{\alpha t} \bigr| \cdot \bigl |e^{i \beta t} \bigr| = e^{\alpha t}.
$$

::::{prf:observation}
当且仅当 $\alpha = \operatorname{Re} \lambda \le 0$ 时，{eq}`absstabmodel` 的解在 $t\to\infty$ 时有界。
::::

现在我们来考察这一观察在数值初值问题求解器所产生的数值解中的对应结论。

```{index} ! absolute stability
```

::::{prf:definition} 绝对稳定性
:label: definition-absolutestability
设 $\lambda$ 是一个复数，并设 $y_0,y_1,y_2,\ldots,y_n$ 是用固定步长 $\tau$ 的 Runge–Kutta 方法或多步法求解 {eq}`absstabmodel` 后，在时刻 $0,\tau,2\tau,\ldots,n\tau$ 得到的数值解。若 $|y_n|$ 在 $n\to\infty$ 时有上界，则称该方法在 $\zeta = \tau\lambda$ 处具有{term}`绝对稳定性`。
::::

绝对稳定性只取决于乘积 $\zeta = \tau\lambda$，而不分别取决于这两个因子；这一点源于初值问题求解器的定义，下面就会看到。根据 {eq}`absstabmodel`，$\lambda$ 的单位是时间的倒数，因此 $\zeta$ 是无量纲量。

## 稳定区域

每种数值初值问题求解器都有一组使其绝对稳定的 $\zeta$ 值。

```{index} ! stability region
```

::::{prf:definition} 稳定区域
:label: definition-stabilityregion
初值问题求解器的{term}`稳定区域`是所有使该方法绝对稳定的 $\zeta\in\complex$ 所组成的集合。
::::

::::{prf:example}
:label: example-absstab-euler
考虑对 $y'=\lambda y$ 使用欧拉法离散：
  
$$
  y_{k+1} = y_k + \tau( \lambda y_k) =   (1+ \zeta ) y_k.
$$

由 {eq}`absstabmodel` 可知 $y_0=1$，于是容易推出，对所有 $k$，都有 $y_k = (1+\zeta)^k$，因此

$$
|y_k| = |1+\zeta|^k.
$$

所以，当且仅当 $|1+\zeta| \le 1$ 时，$|y_k|$ 在 $k\to \infty$ 时有界。由于 $\zeta$ 是复数，最容易从几何上理解这个条件：

$$
  |\zeta + 1 | = |\zeta - (-1) | \le 1.
$$

也就是说，在复平面上，$\zeta$ 到点 $-1$ 的距离小于或等于 1。这个描述所确定的是一个闭圆盘，其半径为 1，圆心为 $(-1,0)$。
::::

::::{prf:example}
:label: example-absstab-AM1
后向欧拉法将 {eq}`absstabmodel` 离散为

$$
y_{k+1} = y_k + \tau( \lambda y_{k+1}) \quad \Rightarrow \quad y_{k+1} =  \frac{1}{1-\zeta} y_k.
$$

因此，对所有 $k$，都有 $y_k=(1-\zeta)^{-k}$。绝对稳定要求 $|1-\zeta|^{-1} \le 1$，即

$$
|\zeta-1|\ge 1.
$$

这个不等式描述的是复平面实轴上以 1 为圆心、半径为 1 的开圆盘之外的区域。
::::

::::{prf:example}
:label: example-absstab-IE2
{eq}`IE` 中定义的改进欧拉法 IE2 将 {eq}`absstabmodel` 离散为

```{math}
{y}_{i+1} = y_i +  \zeta \left( y_i + \tfrac{1}{2}\zeta y_i \right) = (1 + \zeta + \tfrac{1}{2}\zeta^2) y_i.
```

稳定区域由所有满足 $| 1 + \zeta + \tfrac{1}{2}\zeta^2 | \le 1$ 的 $\zeta$ 组成。虽然用初等方法难以从几何上描述这个区域，但其边界点满足

$$
1 - e^{i\theta} + \zeta + \tfrac{1}{2}\zeta^2 = 0
$$

其中 $\theta$ 为某个实数，因此我们可以利用求根公式求出所有边界点。
::::

常见初值问题积分方法的稳定域见 {numref}`figure-stabreg_ab_am` 和 {numref}`figure-stabreg_bd_rk`。注意，隐式 Adams–Moulton 方法的稳定域大于同阶显式 Adams–Bashforth 方法的稳定域。对于隐式后向微分方法，曲线外部构成较大的稳定域，但虚轴上有相当大的一部分可能不在稳定域内。最后，单步 Runge–Kutta 方法的稳定域虽然较小，但三阶和四阶方法的稳定域都包含虚轴上相当大的一部分。

```{figure} figures/stabreg_ab_am.svg
:name: figure-stabreg_ab_am
一至四阶 Adams–Bashforth 方法（左）和二至五阶 Adams–Moulton 方法（右）的稳定域。图像绘制在复数 $\zeta$ 平面上。
```

```{figure} figures/stabreg_bd_rk.svg
:name: figure-stabreg_bd_rk
一至四阶后向微分方法（左，曲线外部）和一至四阶 Runge–Kutta 方法（右）的稳定域。图像绘制在复数 $\zeta$ 平面上。
```

对于方程 {eq}`absstabmodel` 中给定的某种方法和某个 $\lambda$，我们可以利用稳定域推断哪些时间步长 $\tau$（如果存在）会产生有界解。$\lambda$ 的模和辐角（角度）都会影响这些限制。

::::{prf:example}
:label: example-absstab-FEBE
设 $\lambda=-4$，并使用 Euler 方法。由于时间步长始终为正，$\zeta=-4\tau$ 始终位于负实轴上。根据 {numref}`例 {number} <example-absstab-euler>` 中推导的 Euler 方法稳定域，这条直线上落在稳定域内的部分只有实区间 $[-2,0]$。因此，必须有 $\zeta\ge -2$，即 $\tau \le 1/2$。相比之下，后向 Euler 方法的稳定域包含整个负实轴，因此它无条件绝对稳定，也就是说，无论 $\tau$ 取何值，稳定性都有保证。

现在改设 $\lambda=i$，于是 $\zeta=i\tau$。显然，$\zeta$ 总在正虚轴上。但除原点外，这条轴上没有任何点属于欧拉方法的稳定域，因此在这种情况下，欧拉方法无条件地*不稳定*。后向欧拉法的结论正好相反：任意 $\tau$ 都可以，因为整个虚轴都在其稳定域内。
::::

{numref}`例 %s <example-absstab-FEBE>` 并不与我们先前关于欧拉方法一般情形下的零稳定性和收敛性的论述矛盾，即使在 $\lambda=i$ 时也是如此。不过，这些论述基于这样的极限：当 $t$ 取有限区间 $[a,b]$ 中的值时，令 $\tau\to 0$。这两个极限——$\tau\to 0$ 和 $t\to\infty$——都会导致步数 $n$ 趋于无穷，但两种极限的表现不同。

隐式方法的稳定域比对应的显式方法更大，这是采用隐式方法的主要理由。虽然隐式方法每步的计算量更大，但有时它们可以采用比显式方法大几个数量级的步长，同时仍保持稳定。

在大多数初值问题软件中使用自适应时间步进方法时，程序会自动选取满足绝对稳定性要求的步长（否则误差会呈指数增长）。@demo-methodlines-auto 中就体现了这一现象：在显式初值问题方法 `rk23` 中，误差控制迫使步长取得很小；而基于隐式方法的 `Rodas4P` 所用的步长则大得多。

## 热方程

```{index} heat equation, method of lines
```

现在回到热方程的半离散形式 {eq}`heatMOL`。我们已分别在 @demo-methodlines-heatFE 和 @demo-methodlines-heatBE 中用欧拉法和后向欧拉法求解了该方程。

::::{prf:example} 稳定域与热方程
:label: demo-absstab-regions

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-absstab-regions-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-absstab-regions-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-absstab-regions-python
:::
````
`````

::::

热方程半离散化 {eq}`heatMOL` 中出现的矩阵 $\mathbf{D}_{xx}$ 的特征值可以显式求出。假设 $x\in[0,1)$，并采用周期边界条件，且 $h=1/m$，则特征值为（见 @problem-absstab-d2eigs）

```{math}
:label: D2eigs
\lambda_j =  -4m^2 \sin^2 \left( \frac{j\pi}{m} \right), \qquad j = 0,\ldots,m-1.   
```

这一结果与 @demo-absstab-regions 中观察到的现象一致：特征值都是实数且为负数。此外，它们都落在区间 $[-4m^2,0]$ 内。使用 Euler 法进行时间积分时，这意味着 $-4\tau m^2\ge -2$，即 $\tau\le 1/(2m^2)=O(m^{-2})$。而对后向 Euler 法，时间步长不受限制，因此我们称后向 Euler 法对这个问题无条件稳定。

总之，$h\to 0$ 时会发生三件事：

1. 空间离散的精度按 $O(h^2)$ 的速度提高。
2. 矩阵的规模按 $O(h^{-1})$ 增长。
3. 如果采用显式时间步进方法，绝对稳定性就要求使用 $O(h^{-2})$ 个时间步。

随着 $h\to 0$，也就是空间离散精度不断提高，最后这项限制会变得相当棘手。因此，求解扩散问题时通常优先采用隐式方法。任何收敛的初值问题求解器都会在 $\tau\to 0$ 时得到正确解；但在 $\tau$ 小到满足绝对稳定性条件之前，计算结果都会是指数级增长的胡乱数值。

## 练习

``````{exercise}
:label: problem-absdiff-diagonalize

✍ 利用特征值分解，将下列系统写成一个与之等价的对角系统：

$$
\mathbf{u}'(t) =
\begin{bmatrix}
0 & 4 \\
-4 & 0
\end{bmatrix} \mathbf{u}(t)
$$


``````

``````{exercise}
:label: problem-absdiff-bounded

✍ 对每个系统，判断其解在 $t\to \infty$ 时是否有界。

**(a)** $\mathbf{u}'(t) =
\displaystyle \begin{bmatrix}
1 & 3 \\
3 & 1
\end{bmatrix} \mathbf{u}(t)$

**(b)** $\mathbf{u}'(t) =
\displaystyle \begin{bmatrix}
-1 & 3 \\
-3 & -1
\end{bmatrix} \mathbf{u}(t)$

**(c)** $\mathbf{u}'(t) =
\displaystyle \begin{bmatrix}
0 & 4 \\
-4 & 0
\end{bmatrix} \mathbf{u}(t)$
``````

``````{exercise}
:label: problem-absdiff-system1

✍ 利用 {numref}`figure-stabreg_ab_am` 和 {numref}`figure-stabreg_bd_rk`，估计下列初值问题方法的步长限制（如果存在）：

$$
\mathbf{u}'(t) =
\begin{bmatrix}
-4 & 0 & 0 \\
0 & -2 & 0 \\
0 & 0 & -0.5
\end{bmatrix} \mathbf{u}(t)
$$

所用方法为：

**(a)** RK4 $\qquad$
**(b)** AM4 $\qquad$
**(c)** AB2
``````

``````{exercise}
:label: problem-absdiff-system2

✍ 利用 {numref}`figure-stabreg_ab_am` 和 {numref}`figure-stabreg_bd_rk`，求下列初值问题方法的步长限制（如果存在）：

$$
\mathbf{u}'(t) =
\begin{bmatrix}
-1 & 0 & 0 \\
0 & 0 & 4 \\
0 & -4 & 0
\end{bmatrix} \mathbf{u}(t)
$$

所用方法为：

**(a)** RK4 $\qquad$
**(b)** AM4 $\qquad$
**(c)** AB3
``````

``````{exercise}
:label: problem-absdiff-imaginary

✍ 下列方法中，哪些不适用于特征值位于虚轴上的问题？请说明理由。

**(a)** AM2 $\qquad$
**(b)** AB2 $\qquad$
**(c)** RK2 $\qquad$
**(d)** RK3
``````

``````{exercise}
:label: problem-absdiff-negativereal

✍ 在实负特征值问题中，下列哪些方法会受到步长限制？请说明理由。

**(a)** AM2 $\qquad$
**(b)** AM4 $\qquad$
**(c)** BD4 $\qquad$
**(d)** RK4

``````

``````{exercise}
:label: problem-absstab-d2eigs
✍ 设 $\mathbf{D}_{xx}$ 是一个 $m\times m$ 矩阵，由周期端点条件下的 {eq}`heatFD22` 给出。对任意整数 $k \in \{0,\ldots,m-1\}$，定义 $\omega = \exp(2ik\pi/m)$，并设向量 $\mathbf{v}$ 的分量为 $v_j = \omega^j$，其中 $j=0,\ldots,m-1$。

**(a)** 证明 $\omega^m = 1$。 

**(b)** 设 $\mathbf{v}' = \mathbf{D}_x \mathbf{v}$。证明对 $j=1,\ldots,m-2$，

$$
v_j' = \frac{1}{h^2} \omega^{j} \left( \omega - 2 + \omega^{-1} \right).
$$

**(c)** 证明 (b) 中的结论对 $j=0$ 和 $j=m-1$ 也成立。

**(d)** 解释为什么上述结果证明了 $\mathbf{v}$ 是 $\mathbf{D}_x$ 的特征向量，其对应的特征值为

```{math}
:label: eq-d2eigs
\lambda =  -4 m^2 \sin^2\left( \frac{k\pi}{m} \right).
```
``````

``````{exercise}
✍ **(a)** 推导一个与 AM2（梯形公式）绝对稳定性等价的代数不等式。

✍ **(b)** 说明 (a) 中的不等式等价于条件 $\operatorname{Re} \zeta\le 0$。（提示：复数的模对应于复平面上的距离。）

``````
