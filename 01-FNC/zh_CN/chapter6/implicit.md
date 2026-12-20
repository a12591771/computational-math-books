---
numbering:
  enumerator: 6.7.%s
---
(section-ivp-implicit)=

# 多步法的实现

```{index} multistep method; implementation of
```

现在讨论用多步公式求解初值问题时会遇到的一些实际问题。本节重点考虑向量初值问题 $\mathbf{u}'=\mathbf{f}(t,\mathbf{u})$，并在差分公式 {eq}`multistep` 中也使用粗体表示向量。

## 显式方法

以 AB4 方法为例，它由下列公式定义：

```{math}
:label: ab4
\mathbf{u}_{i+1} = \mathbf{u}_i + h\, ( \tfrac{55}{24}\mathbf{f}_i - \tfrac{59}{24} \mathbf{f}_{i-1} + \tfrac{37}{24}\mathbf{f}_{i-2} - \tfrac{9}{24}\mathbf{f}_{i-3}), \quad i=3,\ldots,n-1.
```

{numref}`函数 {number} <function-ab4>` 展示了 AB4 方法的一种基本实现。

注意，迭代公式开始使用之前，需要先得到初始值 $\mathbf{u}_1,\mathbf{u}_2,\mathbf{u}_3$；为此，{numref}`函数 {number} <function-rk4>` 会被调用。就 RK4 而言，它需要求解（步长与 AB4 迭代中的步长相同）。随后利用这些结果求出 $\mathbf{f}_0,\ldots,\mathbf{f}_3$，从而启动主迭代。

``````{prf:algorithm} ab4
:label: function-ab4
`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-ab4-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-ab4-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-ab4-python
:::
````
`````
``````

::::{prf:example} Adams–Bashforth 方法的收敛性
:label: demo-implicit-ab4

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-implicit-ab4-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-implicit-ab4-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-implicit-ab4-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_nloyxcts&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_38akiwhr%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 隐式方法

```{index} implicit IVP solver
```

隐式多步方法的实现比较困难。考虑二阶隐式公式 AM2，也称为梯形法。要从第 $i$ 步推进到第 $i+1$ 步，我们需要求解

```{math}
:label: AM2solve
  \mathbf{z} - \tfrac{1}{2} h \mathbf{f}(t_{i+1},\mathbf{z})  = \mathbf{u}_i + \tfrac{1}{2} h \mathbf{f}(t_i,\mathbf{u}_i)
```

关于 $\mathbf{z}$ 的方程。这个方程可以写成 $\mathbf{g}(\mathbf{z})=\boldsymbol{0}$，因此可以使用第 4 章介绍的求根方法。新的值 $\mathbf{u}_{i+1}$ 就是这个方程的根。  

{numref}`Function {number} <function-am2>` 展示了使用 {numref}`section-nonlineqn-quasinewton` 中的 {numref}`Function {number} <function-levenberg>` 实现 AM2 的方法。

``````{prf:algorithm} am2
:label: function-am2
`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-am2-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-am2-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-am2-python
:::
````
`````
``````

## 刚性问题

在 {numref}`Function {number} <function-am2>` 以及任何隐式初值问题求解器中，每个时间步都需要进行一次开销难以预料的求根迭代，这需要多次调用函数并计算 $\mathbf{f}$。因此，隐式方法每步的开销远高于显式方法。既然有这个缺点，你不免会想：隐式方法真的有竞争力吗？答案是肯定的，@demo-implicit-stiff 就展示了这一点。

```{index} stiff differential equation
```

::::{prf:example} 刚性
:label: demo-implicit-stiff

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-implicit-stiff-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-implicit-stiff-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #demo-implicit-stiff-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_4ckagpv4&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_wlnrjcev%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

@demo-implicit-stiff 的结果看起来或许有悖直觉，但两者并不矛盾。当 $h\to 0$ 时，四阶显式公式比二阶隐式公式更准确。但我们还可以考察另一个极限：固定 $h$，令 $t\to \infty$。在这个极限下，隐式方法更胜一筹。

```{prf:definition}
隐式方法远比相应的显式方法高效的问题称为**刚性问题**。 
```

完整的数学描述要等到第 11 章再给出，不过，刚性问题的一个明显特征是存在时间尺度相差很大的现象。例如在 @demo-implicit-stiff 中，解在两个较长时段内几乎不变，期间却夹杂着一次状态的快速转变。显式方法会“认为”步长始终必须由快速转变的时间尺度决定，而隐式方法在较慢的时段内则可以采用较大的步长。

```{index} adaptivity; in IVP solver
```

## 自适应

和 RK 方法一样，我们可以同时运行两种时间步进方法，以估计误差并调整步长。例如，我们可以几乎不增加计算量地将 AB3 与 AB4 配对，因为这两种方法的区别仅在于如何利用已知的近期历史信息。精度更高的 AB4 值应当能准确估计 AB3 值的局部误差，依此类推。

不过，多步法依赖解的历史值，因此改变步长在代数处理上比 RK 方法更复杂。若改变 $h$，历史值 $\mathbf{u}_{i-1},\mathbf{u}_{i-2}\ldots$ 和 $\mathbf{f}_{i-1},\mathbf{f}_{i-2}\ldots$ 就不再对应迭代公式所需的时刻。通常的补救办法是用插值在适当时刻重新计算这些历史值。具体细节很重要，但并不特别值得深入阐述，因此这里不作介绍。

## 习题

% 必须保留为 #1

``````{exercise}
:label: problem-implicit-ab4tests
⌨ 对每个初值问题，使用 {numref}`函数 {number} <function-ab4>`（取 $n=100$）求解，并分别绘制数值解和误差 $u-\hat{u}$。


**(a)** $u' = -2t u, \ 0 \le t \le 2, \ u(0) = 2;\  \hat{u}(t) = 2e^{-t^2}$

**(b)** $u' = u + t, \ 0 \le t \le 1, \ u(0) = 2;\  \hat{u}(t) = -1-t+e^{3t}$

**(c)** $u' = x^2/[u(1+x^3)],\ 0 \le x \le 3, \ u(0) =1;\ \hat{u}(x) =[1+(2/3)\ln (1+x^3)]^{1/2}$

**(d)** $u''+ 9u = 9t, \: 0< t< 2\pi, \: u(0) =1,\: u'(0) = 1; \: \hat{u}(t) = t+\cos (3t)$

**(e)** $u''+ 9u = \sin(2t), \: 0< t< 2\pi, \: u(0) =2,\: u'(0) = 1$;
$\quad \hat{u}(t) = (1/5) \sin(3t) + 2 \cos (3t)+ (1/5) \sin (2t)$

**(f)** $u''- 9u = 9t \: 0< t< 1, \: u(0) =2,\: u'(0) = -1; \: \hat{u}(t) = e^{3t} + e^{-3t}-t$

**(g)** $u''+ 4u'+ 4u = t, \: 0< t< 4, \: u(0) =1,\: u'(0) = 3/4; \: \hat{u}(t) = (3t+5/4)e^{-2t} + (t-1)/4$

**(h)** $x^2 u'' +5xu' + 4u = 0,\: 1<x<e^2, \: u(1) =1, \: u'(1) = -1; \: \hat{u}(x) = x^{-2}( 1 + \ln x)$

**(i)** $2 x^2 u'' +3xu' - u = 0,\: 1<x<16, \: u(1) =4, \: u'(1) = -1$;
$\quad \hat{u}(x) = 2(x^{1/2} + x^{-1})$

``````

``````{exercise}
:label: problem-implicit-ab4converge
⌨ 对 @problem-implicit-ab4tests 中的每个初值问题，使用 {numref}`函数 {number} <function-ab4>`，令 $n=10\cdot2^d$（$d=1,\ldots,10$）。绘制终点误差 $|u_n-\hat{u}(t_n)|$ 关于 $n$ 的双对数收敛图，并添加一条表示四阶收敛的直线。
``````

``````{exercise}
:label: problem-implicit-am2
⌨ 使用 {numref}`函数 {number} <function-am2>` 重做 @problem-implicit-ab4tests。
``````

``````{exercise}
:label: problem-implicit-am2converge
⌨ 使用 {numref}`函数 {number} <function-am2>` 重做 @problem-implicit-ab4converge，并将收敛阶改为二阶而非四阶。
``````

``````{exercise}
:label: problem-implicit-bd2
⌨ 参照 {numref}`函数 {number} <function-am2>`，编写函数 `bd2`，用 BD2 方法求解初值问题。先用一步后向欧拉法求出所需的初始值 $u_1$。在 @problem-implicit-ab4tests 的 (c) 部分所给的初值问题上，检验该函数的收敛性。
``````

``````{exercise}
:label: problem-implicit-stiff
⌨ 在机器精度范围内，@demo-implicit-stiff 中初值问题的精确解满足 $\hat{u}(400)\approx 1$。取 $n=600,800,1000,\ldots,2000$，分别用 {numref}`函数 {number} <function-ab4>` 和 {numref}`函数 {number} <function-am2>` 求解该初值问题，并记录每种情形下的误差 $|u_n-1|$。在同一张双对数图上，分别绘出误差随 $n$ 变化的曲线。（两种方法的表现差异极大，原因将在第 11 章讨论。）
``````

``````{exercise}
:label: problem-implicit-ivpimag
考虑初值问题

```{math}
\mathbf{u}'(t) = \mathbf{A} \mathbf{u}(t), \quad \mathbf{A}=
\begin{bmatrix}
0&-4\\4&0
\end{bmatrix}, \quad \mathbf{u}(0) =
\begin{bmatrix}
1\\0
\end{bmatrix}.
```

**(a)** ✍ 定义 $E(t) = \bigl\|\mathbf{u}(t)\bigr\|_2^2$。证明 $E(t)$ 为常数。（提示：对 $\mathbf{u}^T\mathbf{u}$ 关于时间求导并化简。）

**(b)** ⌨ 用 {numref}`函数 {number} <function-ab4>` 求解该初值问题，令 $t\in[0,20]$，并分别取 $n=100$ 和 $n=150$。在同一张半对数图上绘出两种数值解的 $|E(t)-E(0)|$ 随时间的变化。你应当会看到误差随时间指数增长。（在这种情况下，AB4 在某种意义上表现得不稳定；详见 {numref}`section-diffusion-absstab`。）

**(c)** ⌨ 将 (b) 中的计算改为取 $n=400$ 和 $n=600$，并使用线性坐标图。此时你应当只看到 $|E(t)-E(0)|$ 线性增长。（在这种情况下，AB4 完全稳定。）

**(d)** ⌨ 将 (b) 中的 AB4 换成 AM2，并使用线性坐标图。你会发现，AM2 与精确解一样守恒能量。 
``````

``````{exercise}
:label: problem-implicit-ab2
⌨ **(a)** 修改 {numref}`函数 {number} <function-ab4>`，实现 AB2 方法。

**(b)** 用 AB2 替代 AB4，重复 @problem-implicit-ivpimag 的 (b) 小题。

**(c)** 用 AB2 替代 AB4，重复 @problem-implicit-ivpimag 的 (c) 小题。
``````

``````{exercise}
:label: problem-implicit-am1
⌨ **(a)** 修改 {numref}`函数 {number} <function-am2>`，实现后向欧拉法（AM1）。

**(b)** 用 AM1 替代 AM2，并取 $n=400,800$，重复 @problem-implicit-ivpimag 的 (d) 小题。AM1 方法是否守恒能量？
``````
