---
numbering:
  enumerator: 6.5.%s
---
(section-ivp-adaptive)=

# 自适应 Runge–Kutta 方法

```{index} Runge–Kutta method
```

初值问题数值方法的推导与分析通常假设步长 $h$ 固定。根据 @theorem-euler-onestepGTE，当 $h\rightarrow 0$ 时，误差满足 $O(h^p)$；但这个误差界中的常数无法预先知道，因此无法据此估算某个具体 $h$ 对应的误差数值。此外，正如我们在数值积分一节 {numref}`section-localapprox-adaptive` 中所见，许多问题采用固定步长远非最高效的策略。

为此，我们将采用 {numref}`section-localapprox-adaptive` 中的基本策略：估计误差，并调整步长以达到精度目标。不过，与积分问题不同，初值问题的“被积函数”取决于解本身，因此具体做法大不相同。

## 步长预测

假设从给定的值 $u_i$ 出发，采用步长 $h$，同时执行两种不同的 Runge–Kutta 方法各一步：一种方法的阶数为 $p$，得到 $u_{i+1}$；另一种方法的阶数为 $p+1$，得到 $\tilde{u}_{i+1}$。在大多数情况下，我们可以预期 $\tilde{u}_{i+1}$ 对解的近似要比 $u_{i+1}$ 好得多。因此，用下式估计 $p$ 阶方法产生的实际局部误差，似乎是合理的

$$E_i(h)=|\tilde{u}_{i+1} - u_{i+1}|$$

对于向量初值问题，我们使用范数而不是绝对值。

<!-- 如果目标是将全局误差控制在某个预先设定的值以内，我们可以在 $E_i$ 足够小时接受新的解值，否则就拒绝它。[^extrap]

[^extrap]: 虽然估计量 $E_i$ 是针对精度较低的候选值 $u_{i+1}$ 给出的，但我们很难抗拒保留精度更高的那个值的诱惑；实际中这种做法也很常见。 -->

现在回过头来想一想：为了达到大小为 $\epsilon$ 的误差目标，我们本来应该取多大的步长？根据 $h\rightarrow 0$ 时局部截断误差的表现，我们不妨推测 $E_i(h)\approx C h^{p+1}$，其中常数 $C$ 未知。若步长取为某个 $q>0$ 乘以 $h$，即 $qh$，那么显然有

$$E_i(qh)\approx C q^{p+1}h^{p+1}.$$

因此，我们对 $q$ 的最佳猜测是令 $E_i(qh)\approx \epsilon$，即

```{math}
:label: adaptRKlocal
  q \approx \left(\frac{\epsilon}{E_i}\right)^{1/(p+1)}.
```

不过，我们也许应该控制对*全局*误差的贡献；它更接近 $E_i(qh)/(q h)$。这样得到

```{math}
:label: adaptRKglobal
  q \approx \left(\frac{\epsilon}{E_i}\right)^{1/p}.
```

专家们对于应该采用 {eq}`adaptRKlocal` 还是 {eq}`adaptRKglobal`，意见不一。尽管 {eq}`adaptRKglobal` 看起来更符合我们关于全局误差的假设，但现代实践似乎更倾向于采用 {eq}`adaptRKlocal`。

```{index} adaptivity; in IVP solver
```

现在我们已经勾勒出算法的框架。

::::{prf:algorithm} 初值问题的自适应步长
:label: algorithm-adaptive-adapt
给定 $t=t_i$ 时的解近似 $u_i$ 和步长 $h$，执行以下步骤：

1. 计算近似值 ${u}_{i+1}$ 和 $\tilde{u}_{i+1}$，并估计误差。
2. 如果误差足够小，就将 $\tilde{u}_{i+1}$ 作为 $t=t_i+h$ 时的解值，然后令 $i$ 增加 $1$。
3. 将 $h$ 替换为 $q h$，其中 $q$ 由 {eq}`adaptRKlocal` 或 {eq}`adaptRKglobal` 给出。
4. 重复以上步骤，直到 $t=b$。
::::

目前还有许多细节尚未说明；我们先讨论步骤 1。

## 嵌入式公式

例如，假设我们选择一对二阶和三阶 RK 方法，来计算 {numref}`算法 {number} <algorithm-adaptive-adapt>` 中所需的 $u_{i+1}$ 和 $\tilde{u}_{i+1}$。这样，每次尝试推进一个时间步似乎至少需要计算 $f(t,u)$ 共 $2+3=5$ 次。这比不采用自适应步长的二阶方法所需的计算量多出一倍以上。

幸运的是，使用**嵌入式 Runge–Kutta**公式可以大幅降低自适应步长带来的额外成本。嵌入式 RK 公式由一对 RK 方法组成；两种方法共用相同的内部 $f$ 求值，再以不同方式组合这些求值结果，从而得到精度阶不同的两个估计值。

Bogacki–Shampine（BS23）公式是嵌入式方法的一个典型例子，其系数表如下：

```{math}
:label: bs23
\begin{array}{r|cccc}
0                  & \rule{0pt}{2.75ex} &                    &                    &                    \\
\frac{1}{2}        & \frac{1}{2}        & \rule{0pt}{2.75ex} &                    &                    \\
\frac{3}{4}        & 0                  & \frac{3}{4}        & \rule{0pt}{2.75ex} &                    \\
1                 & \frac{2}{9}        & \frac{1}{3}        & \frac{4}{9}        & \rule{0pt}{2.75ex} \\[2pt] \hline
\rule{0pt}{2.75ex} & \frac{2}{9}        & \frac{1}{3}        & \frac{4}{9}        & 0                  \\[2pt] \hline
\rule{0pt}{2.75ex} & \frac{7}{24}       & \frac{1}{4}        & \frac{1}{3}        & \frac{1}{8}
\end{array}
```

表格上半部分按通常的 RK 形式列出了四个阶段。最后两行说明如何以不同方式组合这些阶段，构造三阶估计值 $\tilde{u}_{i+1}$ 和二阶估计值 $u_{i+1}$。

## 实现

嵌入式二/三阶 RK23 方法的实现见 {numref}`函数 {number} <function-rk23>`。

``````{prf:algorithm} rk23
:label: function-rk23
`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-rk23-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-rk23-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #function-rk23-python
:::
````
`````
``````

::::{prf:example} 自适应步长
:label: demo-adapt-basic

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-adapt-basic-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-adapt-basic-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-adapt-basic-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_zi5zvbi1&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_p8kh9snk%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

::::{prf:example} 奇点附近的自适应步长
:label: demo-adapt-sing

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-adapt-sing-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-adapt-sing-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-adapt-sing-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_1kk0zsn9&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_a7pyc7b8%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

```{index} stiff differential equation
```

通常，自适应选取的步长显然对应于解中可以辨认的特征。不过，有一类所谓的*刚性问题*，其时间步长相对于解的可观测行为似乎小得不合理。这类问题适合用一种特殊的求解器来处理，详见 {numref}`section-ivp-implicit`。

## 练习

``````{exercise}
:label: problem-adaptiverk-rk23
⌨ 使用 {numref}`函数 {number} <function-rk23>`，取误差容限 $10^{-8}$，求解方程 $y'' +(1+y')^3 y = 0$，区间为 $0 \le t \le 4 \pi$，并采用下列初始条件。分别绘制 $y(t)$ 和 $y'(t)$ 关于 $t$ 的图像，再单独绘制步长关于 $t$ 的图像。

**(a)** $y(0) = 0.1, \quad y'(0) = 0$

**(b)** $y(0) = 0.5, \quad y'(0) = 0$

**(c)** $y(0) = 0.75, \quad y'(0) = 0$

**(d)** $y(0) = 0.95, \quad y'(0) = 0$
``````

``````{exercise}
:label: problem-adaptiverk-fh
⌨ 使用误差容限 $10^{-2}$、$10^{-3}$ 和 $10^{-4}$，通过 {numref}`函数 {number} <function-rk23>` 求解 @problem-systems-fitznag 中 $I=0.05740$ 时的 FitzHugh–Nagumo 系统。（这说明误差容限只是一个目标，并非保证！）
``````

``````{exercise}
:label: problem-adaptiverk-global
✍ 在控制全局误差而非局部误差这一给定假设下，推导方程 {eq}`adaptRKglobal`。
``````

``````{exercise}
:label: problem-adaptiverk-flame
⌨ 使用误差容限 $10^{-6}$，通过 {numref}`函数 {number} <function-rk23>` 求解问题 $u'=100u^2-u^3$、$u(0)=0.0002$，其中 $0\le t \le 100$。采用 2 行 1 列的绘图布局：上图绘制解，下图绘制时间步长（使用半对数坐标）。解在两个近乎恒定的状态之间迅速转变。在这两个状态期间，步长的变化情况相同吗？
``````
