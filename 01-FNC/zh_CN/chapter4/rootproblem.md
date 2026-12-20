---
numbering:
  enumerator: 4.1.%s
---
(section-nonlineqn-rootproblem)=

# 求根问题

暂时，我们将聚焦于单变量函数的**求根问题**。

```{index} ! rootfinding problem
```

```{prf:definition} 求根问题
:label: definition-rootproblem
给定一个以标量为自变量的连续标量函数 $f$，求一个实数 $r$，称为**根**，使得 $f(r)=0$。
```

方程 $f(x)=0$ 的形式足够一般，可以用来求解任意方程。若要解方程 $g(x)=h(x)$，可定义 $f=g-h$，再求 $f$ 的一个根。

与前面几章中的线性问题不同，这里通常无法通过有限次运算求出根，即使在精确算术下也是如此。我们转而寻找一个近似序列，该序列在形式上收敛到根；当序列中的某个近似看起来已经足够好时，我们就停止计算。至于“足够好”的含义，我们稍后再作说明。

```{index} Bessel function
```

::::{prf:example} 贝塞尔函数的求根问题
:label: demo-rootproblem-bessel
在圆形鼓的振动理论中，鼓面的位移可以表示为一系列纯谐波模态之和，

$$J_m(\omega_{k,m} r) \cos(m\theta) \cos(c \omega_{k,m} t),$$

其中，$(r,\theta)$ 为极坐标，$0\le r\le 1$，$t$ 表示时间，$m$ 为正整数，$c$ 为材料参数，$J_m$ 为_第一类贝塞尔函数_。$\omega_{k,m}$ 是一个共振频率，也是下列方程的一个正根：  

$$J_m(\omega_{k,m}) = 0,$$

该方程表明鼓面沿边缘固定。贝塞尔函数常出现在具有径向对称性的物理问题中。在计算机出现以前，数学家们曾花费无数时间编制贝塞尔函数零点近似值的表格。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-rootproblem-bessel-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-rootproblem-bessel-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-rootproblem-bessel-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_1k17r3pb&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_vo0fh6ay%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 条件性、误差与残差

在求根问题中，数据是连续函数 $f$，结果是一个根。（这里沿用本章的记号约定，与第 1 章中把 $f$ 记作从数据到结果的映射不同。）当 $f$ 受到扰动时，结果会如何变化？我们将计算绝对条件数，而不是相对条件数。

你可能会问，把函数作为数据来扰动，与这个问题有什么关系。即便没有其他原因，$f$ 的取值也要用浮点数表示，因此会受到舍入误差的影响。此外，在许多应用中，$f$ 可能不是一个简单的公式，而是用一个不精确的算法计算得到的结果。虽然函数可能有无穷多种扰动方式，但只考虑常数扰动就足以说明主要思想。

假设在某个根 $r$ 的邻域内，$f$ 至少有一个连续导数。设 $f$ 受到扰动，变为 $\tilde{f}(x) = f(x) + \epsilon$。因此，根（如果仍然存在）也会受到扰动，变为 $\tilde{r} = r + \delta$，并满足 $\tilde{f}(\tilde{r})=0$。现在我们来计算绝对条件数 $\kappa_r$。它是比值 $\left | \frac{\delta}{\epsilon} \right|$ 在 $\epsilon\to 0$ 时的极限。

根据泰勒定理，

```{math}
  0 = f(r+\delta) + \epsilon \approx f(r) + f'(r) \delta + \epsilon.
```

由于 $r$ 是一个根，所以 $f(r)=0$。由此可以建立 $\delta$ 与 $\epsilon$ 的关系，而它们的比值就是条件数。

```{index} condition number; of rootfinding
```

````{prf:theorem} 求根问题的条件数
若 $f$ 在根 $r$ 处可微，则根 $r$ 关于 $f$ 的常数扰动的绝对条件数为

```{math}
:label: rootcondnum
  \kappa_r = \bigl| f'(r) \bigr|^{-1}.
```

若 $f'(r)=0$，则称 $\kappa_r=\infty$。
````

等价地，{eq}`rootcondnum` 就是反函数 $f^{-1}$ 在零点处导数的绝对值。

::::{prf:example} 求根问题的条件数
:label: demo-roots-cond

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-roots-cond-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-roots-cond-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-roots-cond-python
:::
```` 
`````

::::

```{index} ! residual; of rootfinding
```

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_k982s4c6&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_ejn4ngp1%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

我们必须接受这样一个事实：当根处的 $|f'|$ 很小时，计算得到的根近似值未必能达到较小的误差。和往常一样，如果不知道精确解，就无法计算误差。不过，还有其他量可以测量。

::::{prf:definition} 求根残差
:label: definition-residual
若 $\tilde{r}$ 是函数 $f$ 的根 $r$ 的近似值，则称 $f(\tilde{r})$ 为 $\tilde{r}$ 处的{term}`残差`。
::::

直观上，较小的残差可能意味着较小的误差。为了定量描述二者的关系，设 $\tilde{r}$ 是根 $r$ 的近似值，并定义新函数 $g(x)=f(x)-f(\tilde{r})$。显然，$g(\tilde{r})=0$，这意味着 $\tilde{r}$ 是 $g$ 的一个精确根。由于 $g(x)-f(x)$ 等于残差值 $f(\tilde{r})$，因此残差就是与一个已精确求解的求根问题之间的距离。

```{index} backward error
```

```{prf:observation}
根近似值的后向误差等于残差。
```

一般来说，当条件数 {eq}`rootcondnum` 很大时，不应指望根近似值具有较小的误差。不过，我们可以根据残差估计后向误差。

## 多重根

```{index} ! roots; multiplicity of
```

条件数 {eq}`rootcondnum` 自然引出一个问题：如果根 $r$ 处有 $f'(r)=0$，会发生什么？下面的定义与多项式代数重数的概念一致，并将其推广到更一般的可微函数的根。

::::{prf:definition} 根的重数
:label: definition-rootproblem-simple
如果 $f(r)=f'(r)=\cdots=f^{(m-1)}(r)=0$，但 $f^{(m)}(r)\neq 0$，那么我们称 $f$ 在 $r$ 处有一个**重数**为 $m$ 的根。特别地，如果 $f(r)=0$ 且 $f'(r)\neq 0$，那么 $m=1$，我们称 $r$ 为**单根**。
::::

还有一种描述重数 $m$ 的实用方式：若存在可微函数 $q$，满足 $q(r)\neq 0$ 且 $f(x)=(x-r)^m q(x)$，那么 $r$ 的重数为 $m$。

当 $r$ 是多重根时，条件数 {eq}`rootcondnum` 实际上是无穷大。[^​infcond] 不过，即使 $r$ 是单根，如果条件数非常大，求根也会很困难。当 $|f'(r)|$ 非常小时，就会出现这种情况；这意味着商函数 $q$ 满足 $q(r)\approx 0$，而 $f$ 的另一个根与 $r$ 非常接近。我们早在 @demo-stability-roots 中讨论多项式的根时，就已经指出过这一点。

[^infcond]: 根据我们的定义，这意味着当 $f$ 受到大小为 $\epsilon$ 的扰动时，根的变化量在 $\epsilon\to 0$ 时并不是 $O(\epsilon)$。

## 练习

⌨  对于下列方程及给定区间，完成以下步骤。
  
**(a)** 将方程改写为求根的标准形式 $f(x) = 0$。在给定区间上绘制 $f$ 的图像，并确定该区间内有几个根。
  
**(b)** 按照 @demo-rootproblem-bessel 中的示例求出每个根。

**(c)** 计算 (b) 中求得的每个根的条件数。

``````{exercise}
:label: problem-rootproblem-basic1
$x^2=e^{-x}$，区间为 $[-2,2]$
``````

``````{exercise}
:label: problem-rootproblem-basic2
$2x = \tan x$，区间为 $[-0.2,1.4]$
``````

``````{exercise}
:label: problem-rootproblem-basic3
$e^{x+1}=2+x$，区间为 $[-2,2]$

``````

---

``````{exercise}
:label: problem-rootproblem-annuity
⌨ 一种基本而安全的投资方式是年金：以固定年利率 $r$，每月存入金额为 $P$ 的款项，持续 $n$ 个月，到期时领取金额

```{math}
:numbered: false
\frac{12 P}{r} \left( \Bigl(1+\frac{r}{12}\Bigr)^n - 1\right).
```

假设你想设立一份期限为 300 个月、最终金额为 \$1,000,000 的年金。参照 @demo-rootproblem-bessel，制表列出在不同的每月缴款额 $P=500,550,\ldots,1000$ 下所需的利率。  
``````

``````{exercise}
:label: problem-rootproblem-kepler
⌨ 天体绕太阳运行时，最容易观测到的轨道特征是周期 $\tau$ 和椭圆偏心率 $\epsilon$。（圆的偏心率为 $\epsilon=0$。）根据这两个量，可以求出任意时刻 $t$ 天体的位置与椭圆长轴之间的夹角 $\theta(t)$。具体方法如下：

```{math}
:label: kepler1
\tan \frac{\theta}{2} = \sqrt{\frac{1+\epsilon}{1-\epsilon}}\,
\tan \frac{\psi}{2},
```

其中，偏近点角 $\psi(t)$ 满足开普勒方程：

```{math}
:label: kepler2
\psi - \epsilon \sin \psi - \frac{2\pi t}{\tau} = 0.
```

必须数值求解方程 {eq}`kepler2`，得到 $\psi(t)$；然后可以解析求解方程 {eq}`kepler1`，得到 $\theta(t)$。

小行星爱神星的 $\tau=1.7610$ 年，$\epsilon=0.2230$。参照 @demo-rootproblem-bessel，求解方程 {eq}`kepler2`，并绘制 $\theta(t)$ 随 $t$ 变化的图像，其中 $t$ 在 $0$ 到 $\tau$ 之间取 100 个值，这对应一个完整的轨道周期。（注意：如果想让结果成为连续函数，可能需要使用 `mod(theta, 2*pi)` 将角度限制在 $0$ 到 $2\pi$ 之间。）
``````

``````{exercise}
:label: problem-rootproblem-lambertW
⌨ 兰伯特 $W$ 函数定义为 $x e^x$ 的反函数。也就是说，当且仅当 $x=ye^y$ 时，$y=W(x)$。编写函数 `lambertW` 来计算 $W$，并绘制 $0\le x \le 4$ 时的 $W(x)$ 图像。  
``````

``````{exercise}
:label: problem-rootproblem-multiplicity
✍ 对于下列每个函数，求给定根的重数。若该根为单根，求其绝对条件数。

**(a)** $f(x) = x^3-2x^2+x-2,$ 根 $r=2$

**(b)** $f(x) = (\cos x  + 1)^2,$ 根 $r=\pi$

**(c)** $f(x) = \frac{\sin^2 x}{x},$ 根 $r=0$（定义 $f(0) =0$）

**(d)** $f(x) =(x-1)\log(x),$ 根 $r=1$
``````