---
numbering:
  enumerator: 10.5.%s
---
(section-bvp-nonlinear)=

# 非线性与边界条件

```{index} Newton's method
```

非线性微分方程的配点法与线性问题遵循相同的原理：用向量替代函数，用微分矩阵替代导数。但由于微分方程是非线性的，得到的代数方程组也同样是非线性的。因此，求解时还需要使用拟牛顿法或类似方法。

我们考虑 TPBVP {eq}`tpbvp`，这里重述如下：

```{math}
:label: nonlinbvp
\begin{split}
u''(x) &= \phi(x,u,u'), \qquad a \le x \le b,\\
g_1(u(a),u'(a)) &= 0,\\
g_2(u(b),u'(b)) &= 0.
\end{split}
```

与 {numref}`section-bvp-linear` 中一样，我们用向量 $\mathbf{u}$ 表示函数 $u(x)$ 在节点 $x_0,x_1,\ldots,x_n$ 处的近似值（见公式 {eq}`bvpsolndisc`）。我们按照 {eq}`bvpD1` 和 {eq}`bvpD2` 定义采样函数的导数，并使用适当的微分矩阵 $\mathbf{D}_x$ 和 $\mathbf{D}_{xx}$。

暂不考虑边界条件，配点方程为

$$
 \mathbf{D}_{xx} \mathbf{u} - \mathbf{r}(\mathbf{u}) = \boldsymbol{0},
$$

其中

```{math}
:label: fdresid
r_i(\mathbf{u}) = \phi(x_i,u_i,u_i'), \qquad i=0,\ldots,n.
```

且 $\mathbf{u}'=\mathbf{D}_x\mathbf{u}$。

我们采用与 {numref}`section-bvp-linear` 中基本相同的方法施加边界条件。再次按照 {eq}`rowdeletion` 的定义，构造矩形边界行删除矩阵 $\mathbf{E}$，并用边界条件替换这两行中的方程：

```{math}
:label: fdbvp
\mathbf{f}(\mathbf{u}) =
  \begin{bmatrix}
    \mathbf{E} \bigl( \mathbf{D}_{xx}\mathbf{u}  - \mathbf{r}(\mathbf{u}) \bigr) \\[1mm]
    g_1(u_0,u_0') \\[1mm]
    g_2(u_n,u_n')
  \end{bmatrix}
  = \boldsymbol{0}.
```

{eq}`fdbvp` 的左端是未知向量 $\mathbf{u}$ 的非线性函数，因此 {eq}`fdbvp` 是一个 $(n+1)\times 1$ 的非线性方程组，可以用[第 4 章](../nonlineqn/overview.md)介绍的方法求解。

::::{prf:example}
:label: example-fdresidual
给定边值问题
  
$$
u'' - \sin(xu) + \exp(xu')=0, \quad u(0)=-2, \; u'(3/2)=1,
$$

将它与标准形式 {eq}`nonlinbvp` 对照，可得
  
$$
\phi(x,u,u') = \sin(xu)-\exp(xu').
$$

设等距网格上 $n=3$，于是 $h=\frac{1}{2}$，$x_0=0$，$x_1=\frac{1}{2}$，$x_2=1$，且 $x_3=\frac{3}{2}$。共有四个未知数。计算得

```{math}
:numbered: false
\begin{gather*}
  \mathbf{D}_{xx} = \frac{1}{1/4}
  \begin{bmatrix}
    2    & -5   & 4   & -1    \\
    1    & -2   & 1   & 0     \\
    0    & 1    & -2  & 1     \\
   -1    &  4   &  -5 & 2
  \end{bmatrix}, \quad
  \mathbf{D}_x = \frac{1}{1}
  \begin{bmatrix}
    -3 & 4 & -1 & 0         \\
    -1 & 0  & 1 & 0       \\
    0  & -1 & 0  & 1     \\
    0 & 1 & -4 & 3
  \end{bmatrix},
  \\[3mm]
  \mathbf{E} \mathbf{r}(\mathbf{u}) =
  \begin{bmatrix}
    \sin\left(\frac{u_1}{2}\right) - \exp\left(\frac{u_2-u_0}{2}\right)      \\[1mm]
    \sin(u_2) - \exp\left( u_3-u_1 \right)
  \end{bmatrix},
  \\[3mm]
  \mathbf{f}(\mathbf{u}) =
  \begin{bmatrix}
    (4u_0 -8u_1 + 4u_2) - \sin\left(\frac{u_1}{2}\right) + \exp\left(\frac{u_2-u_0}{2}\right) \\[1mm]
    (4u_1 -8u_2 + 4u_3) - \sin(u_2) + \exp\left( u_3-u_1 \right) \\[1mm]
    u_0 + 2                                             \\[1mm]
    (u_1 - 4u_2 + 3u_3) - 1
  \end{bmatrix}.
\end{gather*} 
```

::::

## 实现

我们用二阶有限差分实现的方法见 {numref}`函数 {number} <function-bvp>`。考虑到它的通用性，这段实现出奇地简短，因为前面已经做了大量准备工作。

``````{prf:algorithm} 边值问题
:label: function-bvp

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-bvp-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-bvp-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-bvp-python
:::
````
`````
``````

要解一个具体问题，我们必须编写一个函数：对于向量值输入 $\mathbf{x}$、$\mathbf{u}$ 和 $\mathbf{u}'$，该函数计算 $\phi$；此外，还要编写边界条件函数。我们还必须提供 `init`，它是用于初始化拟牛顿迭代的解的估计。由于这个参数是一个长度为 $n+1$ 的向量，它决定了离散化中的 $n$ 值。

::::{prf:example} 非线性摆的边值问题
:label: demo-nonlinear-pendulum

设一个阻尼摆满足非线性方程 $\theta'' + 0.05\theta'+\sin \theta =0$。我们希望摆从 $\theta=2.5$ 开始，并给它恰当的初速度，使其恰好在 $t=5$ 时到达 $\theta=-2$。这是一个带有 Dirichlet 条件 $\theta(0)=2.5$ 和 $\theta(5)=-2$ 的边值问题。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nonlinear-pendulum-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nonlinear-pendulum-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-nonlinear-pendulum-python
:::
````
`````

::::

初始解的估计会显著影响找到解的速度，甚至会决定拟牛顿迭代能否收敛。如果问题有多个解，初始值还可能决定最终找到哪一个解。

::::{prf:example} 非线性 MEMS 器件的边值问题
:label: demo-nonlinear-mems
我们来求解 {numref}`示例 {number} <example-tpbvp-mems>` 中的参数化膜挠度问题，

$$
w''+ \frac{1}{r}w'= \frac{\lambda}{w^2},\quad w'(0)=0,\; w(1)=1.
$$

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nonlinear-mems-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nonlinear-mems-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-nonlinear-mems-python
:::
````
`````

::::

## 参数延拓

```{index} ! parameter continuation
```

有时，获得合适初值的最佳方法是借助一个相关的、较容易求解的问题的解。这种方法称为**参数延拓**。具体做法是先在一个容易处理的参数值下求解问题，再逐步将参数值调整到目标值。每次调整后，都用最近得到的解作为新参数值下迭代的初值。

```{index} Allen–Cahn equation
```

::::{prf:example} Allen–Cahn 方程
:label: demo-nonlinear-allencahn
我们求解稳态 **Allen–Cahn 方程**，
  
$$
\epsilon u'' = u^3-u, \quad 0 \le x \le 1, \quad u'(0)=0, \; u(1)=1.
$$

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nonlinear-allencahn-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nonlinear-allencahn-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-nonlinear-allencahn-python
:::
```` 
`````

::::

## 练习

``````{exercise}
:label: problem-nonlinearbvp-byhand
✍ 本题讨论非线性边值问题

$$
u'' = \frac{3(u')^2}{u} , \quad u(-1) = 1, \; u(2) = \frac{1}{2}.
$$

**(a)** 验证精确解为 $u(x) =  ( x+2 )^{-1/2}$。

**(b)** 写出只有一个内点（$n=2$）时有限差分近似 {eq}`fdbvp` 的具体形式。

**(c)** 求解 (b) 中的方程，得到唯一内点处的函数值 $u_1$。
``````

``````{exercise}
:label: problem-nonlinearbvp-convergence
 ⌨
**(a)** 使用 {numref}`函数 {number} <function-bvp>` 求解 @problem-nonlinearbvp-byhand 中的问题，取 $n=80$。在一个 2 行 1 列的子图布局中，绘制有限差分解及其误差。

**(b)** ⌨ 对同一个问题，分别取 $n=10,20,40,\ldots,640$，计算误差的无穷范数。绘制误差关于 $n$ 的双对数图，并在图中与二阶收敛作图形比较。
``````

``````{exercise}
:label: problem-nonlinearbvp-multiple
⌨（改编自 {cite}`ascherComputerMethods1998`。）取 $n=200$，两次使用 {numref}`Function {number} <function-bvp>` 求解

$$
u'' +  e^{u+0.5} = 0, \quad u(0) = u(1) = 0,
$$

初值分别取 $7 \sin(x)$ 和 $\frac{1}{4} \sin(x)$。将两个解画在同一张图上。
``````

``````{exercise}
:label: problem-nonlinearbvp-allencahn
⌨ 使用 {numref}`Function {number} <function-bvp>` 计算 @demo-nonlinear-allencahn 中的 [Allen–Cahn 方程](wiki:Allen-Cahn_equation)在 $\epsilon=0.02$ 时的解。通过数值计算判断该解是否关于直线 $x=0.5$ 反对称——也就是说，是否满足 $u(1-x)=-u(x)$。请提供证据，说明你的结论与 $n$ 无关。
``````

``````{exercise}
:label: problem-nonlinearbvp-pendulum
⌨ 考虑 {numref}`Example {number} <example-tpbvp-pendulum>` 中的摆问题，取 $g=L=1$。假设我们希望摆从静止状态释放，且满足 $\theta(5)=\pi/2$。取 $n=200$，使用 {numref}`Function {number} <function-bvp>` 求出一个经过 $\theta=0$ 的解，以及另一个不经过 $\theta=0$ 的解。将两种情况下的 $\theta(t)$ 画在同一张图上。
``````

``````{exercise}
:label: problem-nonlinearbvp-jump
⌨ 边值问题

$$
u'' = x \operatorname{sign}(1-x) u, \quad u(-6)=1, \; u'(6)=0,
$$

使 $u''$ 在 $x=1$ 处不连续，因此有限差分法可能无法以其名义精度阶收敛到该问题的解。

**(a)** 取 $n=1400$，使用 {numref}`Function {number} <function-bvp>` 求解该问题，并绘制解的图像。保存 $x=6$ 处的解值，供后续用作高精度参考解。

**(b)** 对每个 $n=100,200,300,\ldots,1000$，使用 {numref}`Function {number} <function-bvp>` 求解，并计算 $x=6$ 处的误差。通过图形与二阶收敛作比较。

``````

```{index} Carrier equation
```

``````{exercise}
:label: problem-nonlinearbvp-carrier
⌨  下面这个非线性边值问题由 Carrier 提出（对应 {cite}`carrierSingularPerturbation1970` 中的特殊情形 $b=1$）：

$$
\epsilon u'' + 2(1-x^2)u +u^2 = 1, \quad u(-1) = u(1) = 0.
$$

为了平衡残差的各个分量，最好在数值计算中将每个边界条件写成 $u/\epsilon=0$。

**(a)** 使用 {numref}`函数 {number} <function-bvp>` 求解该问题，取 $\epsilon=0.003$、$n=200$，并以全零向量作为初值。绘制所得解；应得到一个有 9 个局部极大值的解。

**(b)** 以 (a) 部分所得结果为初值，按以下序列延拓参数：

$$
\epsilon = 3\times 10^{-3}, 3\times 10^{-2.8}, 3\times 10^{-2.6},\ldots, 3\times 10^{-1}.
$$

每取一个新的 $\epsilon$ 值，都应以前一个解作为初值。绘制 $\epsilon=0.3$ 时的最终结果；该解应有一个内部局部极大值。

**(c)** 以 (b) 部分最后得到的解为起点，反向执行延拓步骤，回到 $\epsilon=0.003$。绘制所得结果；它与 (a) 部分的解完全不同。
``````

``````{exercise}
:label: problem-nonlinearbvp-mems
⌨  @demo-nonlinear-mems 在 $\lambda=0.5$ 时找到两个解。分别延拓这两个解，从 $\lambda=0.5$ 到 $\lambda=0.79$，共取 50 步。作图时以 $\lambda$ 为横轴、$w(0)$ 为纵轴，并用一个点表示找到的每个解。应得到两条路径；当 $\lambda$ 从下方趋近 $0.79$ 时，两条路径会逐渐汇合。
``````