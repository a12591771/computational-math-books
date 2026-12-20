---
numbering:
  enumerator: 4.5.%s
---
(section-nonlineqn-newtonsys)=

# 非线性方程组的牛顿法

涉及多个变量和方程时，求根问题会困难得多。

```{index} ! rootfinding problem; multidimensional
```

````{prf:definition} 多维求根问题
:label: definition-vectorroot
给定一个从 $\real^n$ 映射到 $\real^n$ 的连续向量值函数 $\mathbf{f}$，求一个向量 $\mathbf{r}$，使得

```{math}
:label: rootvector
\begin{split}
  f_1(r_1,\dots,r_n) &= 0,\\
  f_2(r_1,\dots,r_n) &= 0,\\
  &\vdots\\
  f_n(r_1,\dots,r_n) &= 0.
\end{split}
```
````

具体问题通常用标量变量和方程来表述。

::::{prf:example}
:label: example-newtonsys-predprey
捕食物种的种群数量 $w(t)$ 与被捕食物种的种群数量 $h(t)$ 之间的相互作用，其稳态可以用下式建模：

$$
\begin{split}
ah - b h w &= 0, \\
-cw + d w h &= 0,
\end{split}
$$

其中参数 $a,b,c,d$ 均为正数。为了将这个问题写成 {eq}`rootvector` 的形式，可以定义 $\mathbf{x}=[h,w]$、$f_1(x_1,x_2) = ax_1 - bx_1x_2$ 和 $f_2(x_1,x_2)= -c x_2 + d x_1 x_2$。
::::

虽然 {numref}`例 {number} <example-newtonsys-predprey>` 中的方程很容易手工求解，但在实际问题中，即使只是确定某个特定方程组的解是否存在且唯一，通常也相当困难。

## 线性模型

为了将求根方法推广到方程组，我们将沿用基本思路：构造易于处理的精确函数模型。和以往一样，我们从线性模型入手。首先需要定义向量变量的向量值函数的导数。

```{index} ! derivative; vector-valued function
```

```{index} ! Jacobian matrix
```

::::{prf:definition} 雅可比矩阵
:label: definition-jacobian
设 $\mathbf{f}(\mathbf{x})$ 是一个 $m$ 维函数，$\mathbf{x}$ 是一个 $n$ 维变量，则 $\mathbf{f}(\mathbf{x})$ 的{term}`雅可比矩阵`是一个 $m\times n$ 矩阵：

```{math}
:label: jacobian
\mathbf{J}(\mathbf{x}) =
  \begin{bmatrix}
    \rule[2mm]{0pt}{1em}\frac{\partial f_1}{\partial x_1} & \frac{\partial f_1}{\partial x_2} & \cdots & \frac{\partial f_1}{\partial x_n}\\[2mm]
    \frac{\partial f_2}{\partial x_1} & \frac{\partial f_2}{\partial x_2} & \cdots & \frac{\partial f_2}{\partial x_n}\\[1mm]
    \vdots & \vdots & & \vdots\\[1mm]
    \rule[-3mm]{0pt}{1em} \frac{\partial f_m}{\partial x_1} & \frac{\partial f_m}{\partial x_2} & \cdots & \frac{\partial f_m}{\partial x_n}
  \end{bmatrix} = \left[ \frac{\partial f_i}{\partial x_j} \right]_{\,i=1,\ldots,m,\, j=1,\ldots,n.}
```

::::

(example-nonlinsystem)=

````{prf:example}
设
  
```{math}
\begin{split}
    f_1(x_1,x_2,x_3) &= -x_1\cos(x_2) - 1\\
    f_2(x_1,x_2,x_3) &= x_1x_2 + x_3\\
    f_3(x_1,x_2,x_3) &= e^{-x_3}\sin(x_1+x_2) + x_1^2 - x_2^2.
\end{split}
```

则
  
```{math}
    \mathbf{J}(x) =
    \begin{bmatrix}
       -\cos(x_2) & x_1 \sin(x_2) & 0\\
      x_2 & x_1 & 1\\
       e^{-x_3}\cos(x_1+x_2)+2x_1 & e^{-x_3}\cos(x_1+x_2)-2x_2 &
       -e^{-x_3}\sin(x_1+x_2)
    \end{bmatrix}.
```

如果开始展开 {eq}`multitaylor` 中的各项，我们会先写出
  
```{math}
\begin{split}
    f_1(x_1+h_1,x_2+h_2,x_3+h_3) &= -x_1\cos(x_2)-1 -\cos(x_2)h_1 +
    x_1\sin(x_2)h_2 + O\bigl(\| \mathbf{h} \|^2\bigr) \\
    f_2(x_1+h_1,x_2+h_2,x_3+h_3) &= x_1x_2 + x_3 + x_2h_1 +x_1h_2 +
    h_3 + O\bigl(\| \mathbf{h} \|^2\bigr),
  \end{split}
```

等等。
````

多维泰勒级数从线性近似开始

```{math}
:label: multitaylor
\mathbf{f}(\mathbf{x}+\mathbf{h}) = \mathbf{f}(\mathbf{x}) + \mathbf{J}(\mathbf{x})\mathbf{h} + O(\| \mathbf{h} \|^2),
```

其中，$\mathbf{J}$ 是 $\mathbf{f}$ 在 $\mathbf{x}$ 处的雅可比矩阵，$\mathbf{h}$ 是对 $\mathbf{x}$ 的一个小扰动。  

{eq}`multitaylor` 中的 $\mathbf{f}(\mathbf{x})+\mathbf{J}(\mathbf{x})\mathbf{h}$ 是 $\mathbf{f}$ 在 $\mathbf{x}$ 附近的线性部分，而 $O(\| \mathbf{h} \|^2)$ 项表示泰勒级数中省略的高阶项。如果 $\mathbf{f}$ 实际上是线性的，即 $\mathbf{f}(\mathbf{x})=\mathbf{A}\mathbf{x}-\mathbf{b}$，那么雅可比矩阵就是常矩阵 $\mathbf{A}$，且 {eq}`multitaylor` 中的高阶项消失。

:::{note}
由于雅可比矩阵在 {eq}`multitaylor` 中的作用，我们也可以将 $\mathbf{J}(\mathbf{x})$ 写作 $\mathbf{f}{\,}'(\mathbf{x})$。和任何导数一样，它是自变量 $\mathbf{x}$ 的函数。
:::

## 多维牛顿迭代

```{index} Newton's method
```

有了为向量方程组 $\mathbf{f}(\mathbf{x})$ 构造线性模型的方法，我们就可以推广牛顿法。具体来说，在根的估计值 $\mathbf{x}_k$ 处，我们在 {eq}`multitaylor` 中令 $\mathbf{h} = \mathbf{x}-\mathbf{x}_k$，得到

```{math}
\mathbf{f}(\mathbf{x}) \approx \mathbf{q}(\mathbf{x})  = \mathbf{f}(\mathbf{x}_k) + \mathbf{J}(\mathbf{x}_k)(\mathbf{x}-\mathbf{x}_k).
```

我们要求 $\mathbf{q}(\mathbf{x}_{k+1})=\boldsymbol{0}$，以此定义下一次迭代值 $\mathbf{x}_{k+1}$：

```{math}
\begin{split}
  \boldsymbol{0} &=  \mathbf{f}(\mathbf{x}_k) + \mathbf{J}(\mathbf{x}_k)(\mathbf{x}_{k+1}-\mathbf{x}_k),\\
\end{split}
```

整理后可得

```{math}
:label: newtonsys
\mathbf{x}_{k+1} = \mathbf{x}_k - \bigl[\mathbf{J}(\mathbf{x}_k)\bigr]^{-1} \mathbf{f}(\mathbf{x}_k).
```

注意，$\mathbf{J}^{-1}\mathbf{f}$ 在这里起到的作用，与标量情形中的 $f/f'$ 相同；事实上，在一维情形下，两者相同。不过在计算实践中，我们不会计算矩阵的逆。

```{index} ! Newton's method; multidimensional
```

::::{prf:algorithm} 多维牛顿法
:label: definition-newtonsmethodsys
给定 $\mathbf{f}$ 和初始值 $\mathbf{x}_1$，对每个 $k=1,2,3,\ldots$：

1. 计算 $\mathbf{y}_k = \mathbf{f}(\mathbf{x}_k)$ 和 $\mathbf{A}_k=\mathbf{f\,}'(\mathbf{x}_k)= \mathbf{J}(\mathbf{x}_k)$。
2. 求解线性方程组 $\mathbf{A}_k\mathbf{s}_k = -\mathbf{y}_k$，得到**牛顿步** $\mathbf{s}_k$。
3. 令 $\mathbf{x}_{k+1} = \mathbf{x}_k + \mathbf{s}_k$。
::::

对标量牛顿法作级数分析，并将其推广到向量情形，可以证明：在适当条件下，只要迭代确实收敛，向量版本在任意向量范数下也具有二次收敛性。

## 实现

```{index} Julia; \\
```

{numref}`函数 {number} <function-newtonsys>` 给出了求解方程组的牛顿法实现。除了用反斜杠求牛顿步，并用 `norm` 计算向量的模以外，{numref}`函数 {number} <function-newtonsys>` 与前面介绍的标量版本 {numref}`函数 {number} <function-newton>` 几乎完全相同。

``````{prf:algorithm} newtonsys
:label: function-newtonsys

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-newtonsys-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-newtonsys-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-newtonsys-python
:::
````
`````
``````

::::{prf:example} 方程组牛顿法的收敛性
:label: demo-newtonsys-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-newtonsys-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-newtonsys-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-newtonsys-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_vjaon1tm&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_1f55nya7%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-newtonsys-byhand
✍ 设

```{math}
:numbered: false
\mathbf{f}(\mathbf{x}) =
\begin{bmatrix}
x_1x_2 + x_2^2 - 1 \\[1mm] x_1 x_2^3 + x_1^2 x_2^2 + 1
\end{bmatrix}.
```

令 $\mathbf{x}_1=[-2,1]^T$。用牛顿法求出 $\mathbf{x}_2$。
``````

``````{exercise}
:label: problem-newtonsys-linear
✍ 设 $\mathbf{f}(\mathbf{x}) = \mathbf{A}\mathbf{x} - \mathbf{b}$，其中 $\mathbf{A}$ 是常数 $n\times n$ 矩阵，$\mathbf{b}$ 是常数 $n\times 1$ 向量。证明牛顿法经过一次迭代即可收敛到精确根。
``````

``````{exercise}
:label: problem-newtonsys-spherepotential
$(u,v)$ 平面上的两条曲线由下列方程隐式定义：$u\log u + v \log v = -0.3$ 和 $u^4 + v^2 = 1$。

**(a)** ✍ 将这两条曲线的交点问题写成 $\mathbf{f}(\mathbf{x}) = \boldsymbol{0}$ 的形式，其中 $\mathbf{f}$ 和 $\mathbf{x}$ 都是二维向量。

**(b)** ✍ 求 $\mathbf{f}$ 的雅可比矩阵。

**(c)** ⌨ 从 $u=1$、$v=0.1$ 开始，使用 {numref}`函数 {number} <function-newtonsys>` 求一个交点。

**(d)** ⌨ 从 $u=0.1$、$v=1$ 开始，使用 {numref}`函数 {number} <function-newtonsys>` 求一个交点。

``````

``````{exercise}
:label: problem-newtonsys-orbitintersect
两条椭圆轨道 $(x_1(t),y_1(t))$ 和 $(x_2(t),y_2(t))$ 由下列方程描述：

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
8\cos(t) \\ 3+12\sin(t)
\end{bmatrix},
```

其中 $t$ 表示时间。

**(a)** ⌨ 用以下代码绘制这两条轨道：

`````{tab-set}
````{tab-item} Julia
:sync: julia
``` julia
x1(t) = -5 + 10cos(t);   y1(t) = 6sin(t);
plot(x1, y1, 0, 2pi, aspect_ratio=1, label="Orbit 1")
x2(t) = 8cos(t);   y2(t) = 3 + 12sin(t);
plot!(x2, y2, 0, 2pi, label="Orbit 2")
```
````
````{tab-item} MATLAB
:sync: matlab
``` matlab
t = linspace(0, 2*pi, 500)';
x1 = -5 + 10*cos(t);   y1 = 6*sin(t);
clf
plot(x1, y1); hold on;  
x2 = 8*cos(t);   y2 = 3 + 12*sin(t);
plot(x2, y2);
axis equal; grid on;
```
````
````{tab-item} Python
:sync: python
``` python
import numpy as np
import matplotlib.pyplot as plt
t = np.linspace(0, 2*np.pi, 100)
x1 = -5 + 10*np.cos(t);   y1 = 6*np.sin(t)
plt.plot(x1, y1, label='Orbit 1')
x2 = 8*np.cos(t);   y2 = 3 + 12*np.sin(t)
plt.plot(x2, y2, label='Orbit 2')
plt.axis('equal'); plt.grid(True); plt.legend()
plt.show()
```
````
`````

**(b)** ✍ 写出一个描述这两条轨道交点的 $2\times 2$ 非线性方程组。（注意：交点不等于碰撞——两条轨道上的点不必在同一时刻重合。）

**(c)** ✍ 写出这个非线性方程组的雅可比矩阵。

**(d)** ⌨ 使用 {numref}`函数 {number} <function-newtonsys>` 找出所有不同的交点，并将它们添加到 (a) 部分的图中。

``````

``````{exercise}
:label: problem-newtonsys-ellipsemin
⌨  假设要找出椭球面 $x^2/25 + y^2/16 + z^2/9 = 1$ 上离点 $(5,4,3)$ 最近和最远的点。拉格朗日乘数法表明，这些点都满足

```{math}
:numbered: false
\begin{split}
x-5 &= \frac{\lambda x}{25}, \\[1mm]
y-4 &= \frac{\lambda y}{16}, \\[1mm]
z-3 &= \frac{\lambda z}{9}, \\[1mm]
1 &=  \frac{1}{25}x^2 + \frac{1}{16}y^2 + \frac{1}{9}z^2
\end{split}
```

其中 $\lambda$ 为未知数。

**(a)** 将这个方程组写成 $\mathbf{f}(\mathbf{u}) = \boldsymbol{0}$ 的形式。（注意，这个方程组有四个变量，对应四个方程。）

**(b)** 写出这个方程组的雅可比矩阵。

**(c)** 使用不同的初始猜测调用 {numref}`函数 {number} <function-newtonsys>`，找出这个方程组的两个根。哪个根对应离 $(5,4,3)$ 最近的点？哪个对应最远的点？
``````

``````{exercise}
:label: problem-newtonsys-circlefit
⌨  平面上任意三个不共线的点唯一确定一个圆。设这三个点为 $(x_i,y_i)$，其中 $i=1,2,3$。我们可以用圆心 $(a,b)$ 和半径 $r$ 来定义这个圆。于是，

$$f_i(a,b,r) = (a-x_i)^2 + (b-y_i)^2 - r^2$$ 

对所有 $i=1,2,3$，上述表达式都应为零。由此得到关于 $\mathbf{v}=[a,b,r]$ 的非线性方程组 $\mathbf{f}(\mathbf{v})=\boldsymbol{0}$。

使用 {numref}`函数 {number} <function-newtonsys>` 求出经过 $(-5,0)$、$(1,-3)$ 和 $(4,2)$ 的圆。绘图验证求得的圆是否正确。
``````