---
numbering:
  enumerator: 6.4.%s
---
(section-ivp-rk)=

# 龙格–库塔方法

```{index} ! Runge–Kutta method
```

下面介绍初值问题中一类重要且应用最广泛的方法：**龙格–库塔**（RK）方法。[^RK] 从 {eq}`onestepODE` 的意义上说，它们属于单步方法，不过通常不会写成那种形式。RK 方法在每个时间步内多次计算微分方程右端函数 $f(t,u)$，从而将精度提高到一阶以上。

[^RK]: 美国人通常把这些德语姓氏读作“run-ghuh kut-tah”。

## 二阶方法

考虑 $u'=f(t,u)$ 的精确解的级数展开：

```{math}
:label: taylor2
\hat{u}(t_{i+1}) = \hat{u}(t_i) + h \hat{u}'(t_i) + \frac{1}{2}h^2 \hat{u}''(t_i) + O(h^3) .
```

如果用 $f$ 替换 $\hat{u}'$，并且只保留右端的前两项，就得到欧拉方法。若要提高精度，我们还需要计算或估计第三项。注意，

```{math}
\hat{u}'' = f' = \frac{d f}{d t} = \frac{\partial f}{\partial t} + \frac{\partial f}{\partial u} \frac{d u}{d t} = f_t + f_u f,
```

这里对导数使用了多元链式法则，因为 $f$ 的两个自变量都依赖于 $t$。将这个表达式代入 {eq}`taylor2`，得到

```{math}
:label: rkexactexpand
\begin{split}
  \hat{u}(t_{i+1}) &= \hat{u}(t_i) \\ 
  & + h\left[f\bigl(t_i,\hat{u}(t_i)\bigr) +
    \frac{h}{2}f_t\bigl(t_i,\hat{u}(t_i)\bigr) +
    \frac{h}{2}f\bigl(t_i,\hat{u}(t_i)\bigr)\,f_u\bigl(t_i,\hat{u}(t_i)\bigr)\right] \\
  &+ O(h^3).
\end{split}
```

我们并不想直接计算并编写 $f$ 的这些偏导数；因此需要一个近似的近似。注意，

```{math}
:label: mvtaylor2
\begin{split}
  f\bigl(t_i+\alpha,\hat{u}(t_i)+\beta\bigr) & = f\bigl(t_i,\hat{u}(t_i)\bigr) \\ 
  & +
  \alpha f_t\bigl(t_i,\hat{u}(t_i)\bigr) + \beta f_u\bigl(t_i,\hat{u}(t_i)\bigr) \\ 
  & + O\bigl(\alpha^2 + |\alpha\beta| + \beta^2\bigr).
\end{split}
```

将这个表达式与 {eq}`rkexactexpand` 中方括号内的项比较，选取 $\alpha = h/2$ 和 $\beta = \frac{1}{2}h f\bigl(t_i,\hat{u}(t_i)\bigr)$ 似乎很自然。这样得到

```{math}
  \hat{u}(t_{i+1}) = \hat{u}(t_i) + h\left[f\bigl(t_i+\alpha,\hat{u}(t_i)+\beta\bigr)\right] +
  O(h\alpha^2 + h|\alpha \beta| + h\beta^2 + h^3).
```

截断这里的级数，就得到一个新的单步方法。

::::{prf:definition} 改进欧拉方法（IE2）
:label: definition-ie2
改进欧拉方法的单步公式为

```{math}
:label: IE
{u}_{i+1} = u_i +  hf\left(t_i+\tfrac{1}{2}h,u_i+\tfrac{1}{2}h f(t_i,u_i)\right).
```

::::

根据上面对 $\alpha$ 和 $\beta$ 的定义，被省略项的量级为

```{math}
  O(h\alpha^2 + h|\alpha \beta| + h\beta^2 + h^3) = O(h^3).
```

因此，$h\tau_{i+1}=O(h^3)$，改进欧拉方法的精度阶为二。

## 实现

龙格–库塔方法称为*多阶段*方法。从内向外解读 {eq}`IE`，就能看出原因。第一阶段，方法先用欧拉法走半步，到达时刻 $t_i+\frac{1}{2}h$：

```{math}
\begin{split}
  k_1 &= h f(t_i,u_i), \\
  v &= u_i + \tfrac{1}{2}k_1.
\end{split}
```

第二阶段采用类似欧拉法的策略，跨越整个时间步，但用第一阶段得到的值来计算斜率：

```{math}
\begin{split}
  k_2 &= h f\left(t_i+\tfrac{1}{2}h,v\right),\\
  {u}_{i+1} &= u_i + k_2.
\end{split}
```

{numref}`函数 {number} <function-ie2>` 展示了 IE2 的实现。

``````{prf:algorithm} ie2
:label: function-ie2
`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-ie2-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-ie2-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-ie2-python
:::
````
`````
``````

## 更多龙格–库塔方法

把 IE2 看成两步类似欧拉法的计算过程，固然很有意思；但只有通过泰勒级数推导，才能看出它比欧拉法更准确，而这也是推导其他方法的途径。要提高精度阶数，就需要引入更多阶段，并为每个阶段设置自由参数，以便匹配级数中更多的项。不过，代数运算的规模和复杂度会迅速增长，尽管已有一套精妙的理论来梳理这些运算。这里不再给出推导细节。

一般的 $s$ 阶段 RK 方法具有如下形式：

```{math}
:label: rk
  \begin{split}
    k_1 &= h f(t_i,u_i),\\
    k_2 &= h f(t_i+c_1h,u_i + a_{11}k_1),\\
    k_3 &= h f(t_i+c_2h, u_i + a_{21}k_1 + a_{22}k_2),\\
    &\vdots\\
    k_s &= h f(t_i + c_{s-1}h, u_i + a_{s-1,1}k_1 + \cdots +
    a_{s-1,s-1}k_{s-1}),\\
    u_{i+1} &= u_i + b_1k_1 + \cdots + b_s k_s.
  \end{split}
```

这一计算方案完全由阶段数 $s$ 和常数 $a_{ij}$、$b_j$、$c_i$ 确定。RK 方法通常只用一张列出这些数值的表来表示，例如：

```{math}
  \begin{array}{r|ccccc}
    0 &  &  & & & \\
    c_1 & a_{11} & & &\\
    c_2 & a_{21} & a_{22} & & &\\
    \vdots & \vdots & & \ddots & &\\
    c_{s-1} & a_{s-1,1} & \cdots & & a_{s-1,s-1}&\\[1mm] \hline
    \rule{0pt}{2.25ex}    & b_1 & b_2 & \cdots & b_{s-1} & b_s
  \end{array}
```

例如，IE2 的系数表为：

```{math}
  \begin{array}{r|cc}
    \rule{0pt}{2.75ex}0 &  &  \\
    \rule{0pt}{2.75ex}\frac{1}{2} & \frac{1}{2} &\\[1mm] \hline
    \rule{0pt}{2.75ex}& 0 & 1
  \end{array}
```

下面再给出两种二阶段二阶方法，分别是**修正欧拉法**和**Heun 法**：

```{math}
  \text{ME2: }\quad  \begin{array}{r|cc}
    \rule{0pt}{2.75ex}0 &  &  \\
    \rule{0pt}{2.75ex}1 & 1 &\\[1mm] \hline
    \rule{0pt}{2.75ex}& \frac{1}{2} & \frac{1}{2}
  \end{array}
  \qquad \qquad
   \text{Heun: } \quad \begin{array}{r|cc}
   \rule{0pt}{2.75ex} 0 &  &  \\
   \rule{0pt}{2.75ex} \frac{2}{3} & \frac{2}{3} &\\[1mm] \hline
   \rule{0pt}{2.75ex} & \frac{1}{4} & \frac{3}{4}
  \end{array}
```

::::{attention}
欧拉法、改进欧拉法（IE2）和修正欧拉法（ME2）是三种不同的数值方法。[^heun]
::::

[^heun]: 有些资料（包括 2026 年的维基百科）把我们称为 Heun 方法的算法称为 Ralston 方法，也把我们称为改进欧拉法的算法称为 Heun 方法。数学发现的归属往往是[一件棘手的事](https://en.wikipedia.org/wiki/Stigler%27s_law_of_eponymy)。在找到权威的历史论述之前，我们沿用以往的命名约定。  

最常用的 Runge–Kutta 方法，或许也是最受欢迎的初值问题方法，是下面这个四阶方法：

```{math}
:label: rk4
  \begin{array}{r|cccc}
    \rule{0pt}{2.75ex}0 &  & & & \\
    \rule{0pt}{2.75ex}\frac{1}{2} & \frac{1}{2} & & &\\
    \rule{0pt}{2.75ex}\frac{1}{2} & 0 & \frac{1}{2} & &\\
    \rule{0pt}{2.75ex}1 & 0 & 0 & 1\\[1mm] \hline
    \rule{0pt}{2.75ex}& \frac{1}{6} & \frac{1}{3} & \frac{1}{3} & \frac{1}{6}
  \end{array}
```

这个公式常被称为*四阶 Runge–Kutta 方法*，尽管四阶方法还有很多种；我们称它为 **RK4**。将公式展开后，计算步骤如下。

::::{prf:definition} 四阶 Runge–Kutta 方法（RK4）

```{math}
:label: rk4def
  \begin{split}
    k_1 &= hf(t_i,u_i), \\
    k_2 &= hf(t_i+h/2,u_i+k_1/2),\\
    k_3 &= hf(t_i+h/2,u_i+k_2/2),\\
    k_4 &= hf(t_i+h,u_i+k_3),\\
    u_{i+1} &= u_i + \frac{1}{6} k_1 + \frac{1}{3} k_2 + \frac{1}{3} k_3 + \frac{1}{6} k_4.
  \end{split}
```

::::

我们的实现见 {numref}`函数 {number} <function-rk4>`。

``````{prf:algorithm} rk4
:label: function-rk4
`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-rk4-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-rk4-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-rk4-python
:::
````
`````
``````

::::{prf:example} Runge–Kutta 方法的收敛性
:label: demo-rk-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-rk-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-rk-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-rk-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_w43m116e&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_8vzn1mx8%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 效率

与求根和数值积分一样，通常认为对 $f$ 的求值是唯一重要的计算，因此应尽量减少求值次数。多阶段方法最重要的特点之一是每个阶段都需要对 $f$ 求值；也就是说，一个 $s$ 阶段方法每前进一步，都需要对 $f$ 求值 $s$ 次。

随着 $s$ 增大，误差按几何级数递减，因此用一个阶段换取阶数的提高很划算。但当 $s=5$、$6$ 或 $7$ 时，最高精度阶数为 $s-1$；当 $s=8$ 或 $9$ 时，最高精度阶数则降为 $s-2$，依此类推。对许多应用来说，四阶通常已足够，也是效果与代价之间的最佳折中。

## 习题

% must stay as #1

``````{exercise}
:label: problem-rk-byhand
✍ 对每个初值问题，写出改进欧拉法的第一个时间步（可以使用计算器），取 $h=0.2$。

**(a)** $u' = -2t u, \ 0 \le t \le 2, \ u(0) = 2;\  \hat{u}(t) = 2e^{-t^2}$

**(b)** $u' = u + t, \ 0 \le t \le 1, \ u(0) = 2;\  \hat{u}(t) = -1-t+3e^t$

**(c)** $(1+x^3)uu' = x^2,\ 0 \le x \le 3, \ u(0) = 1;\ \hat{u}(x) = [1+(2/3)\ln (1+x^3)]^{1/2}$
``````

``````{exercise}
:label: problem-rk-eulermod
✍ 用修正欧拉法求解 @problem-rk-byhand 中的问题。
``````

``````{exercise}
:label: problem-rk-emimplement
⌨ 修改 {numref}`函数 {number} <function-rk4>`，以实现修正欧拉法。在 @problem-rk-byhand 的 (a) 部分所给初值问题上测试该函数：取 $n=30,60,90,\ldots,300$ 求解，并绘制终端时刻误差的收敛图，同时画出一条表示 $O(n^{-2})$ 的直线。
``````

``````{exercise}
:label: problem-rk-heun
✍ 用海恩法求解 @problem-rk-byhand 中的问题。
``````

``````{exercise}
:label: problem-rk-heunimplement
⌨ 修改 {numref}`函数 {number} <function-rk4>`，实现 Heun 方法。对 @problem-rk-byhand 第 (a) 部分中的初值问题，用 $n=30,60,90,\ldots,300$ 求解并测试函数，绘制终止时刻误差的收敛图，同时画出一条表示 $O(n^{-2})$ 的参考线。
``````

``````{exercise}
:label: problem-rk-rk4
✍ 用 RK4 求解 @problem-rk-byhand 中的问题。
``````

``````{exercise}
:label: problem-rk-meorder
✍ 利用 {eq}`rkexactexpand` 和 {eq}`mvtaylor2`，证明改进欧拉方法的精度阶至少为 2。
``````

``````{exercise}
:label: problem-rk-heunorder
✍ 利用 {eq}`rkexactexpand` 和 {eq}`mvtaylor2`，证明 Heun 方法的精度阶至少为 2。

``````

``````{exercise}
:label: problem-rk-converge
⌨ 对每个初值问题，使用 {numref}`函数 {number} <function-rk4>` 计算解。(i) 绘制 $n=300$ 时的解。(ii) 对 $n=100,200,300,\ldots,1000$，计算终止时刻的误差并绘制双对数收敛图，同时加入一条表示四阶收敛的参考线。

**(a)** $u''+ 9u = 9t, \: 0< t< 2\pi, \: u(0) = 1,\: u'(0) = 1; \: \hat{u}(t) = t+\cos (3t)$

**(b)** $u''+ 9u = \sin(2t), \: 0< t< 2\pi, \: u(0) = 2,\: u'(0) = 1$;

$\quad \hat{u}(t) = (1/5) \sin(3t) + 2 \cos (3t)+  (1/5) \sin (2t)$

**(c)** $u''- 9u = 9t, \: 0< t< 1, \: u(0) = 2,\: u'(0) = -1; \: \hat{u}(t) = e^{3t} + e^{-3t}-t$

**(d)** $u''+ 4u'+ 4u = t, \: 0< t< 4, \: u(0) = 1,\: u'(0) = 3/4; \: \hat{u}(t) = (3t+5/4)e^{-2t} + (t-1)/4$

**(e)** $x^2 y'' +5xy' + 4y = 0,\: 1<x<e^2, \: y(1) = 1, \: y'(1) = -1, \: \hat{y}(x) = x^{-2}( 1 + \ln x)$

**(f)** $2 x^2 y'' +3xy' - y = 0,\: 1<x<16, \: y(1) = 4, \: y'(1) = -1, \: \hat{y}(x) = 2(x^{1/2} + x^{-1})$

**(g)** $x^2 y'' -xy' + 2y = 0,\: 1<x<e^{\pi}, \: y(1) = 3, \: y'(1) = 4$;
$\quad \hat{y}(x) = x \left[ 3 \cos \left( \ln x \right)+\sin \left( \ln x \right) \right]$

``````

``````{exercise}
:label: problem-rk-SIR
⌨ 做 @problem-systems-SIR，但使用 {numref}`函数 {number} <function-rk4>` 求解初值问题。
``````

``````{exercise}
:label: problem-rk-bounded
✍ 考虑问题 $u'=c u$，$u(0) = 1$，其中 $c$ 为实常数，且 $t>0$。

**(a)** 用 $h$ 和 $c$ 写出改进欧拉法中 $u_{i+1}/u_i$ 的显式公式。

**(b)** 证明：若 $ch=-3$，则当 $i\to\infty$ 时，$|u_i|\to\infty$；而精确解 $\hat{u}(t)$ 在 $t\to\infty$ 时趋于零。
``````