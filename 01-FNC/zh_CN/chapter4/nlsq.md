---
numbering:
  enumerator: 4.7.%s
---
(section-nonlineqn-nlsq)=

# 非线性最小二乘

求解方形线性方程组之后，我们将讨论推广到约束条件多于可用变量的情形。接下来，我们对非线性方程做同样的推广，从而补全下表：

|                    | **线性** | **非线性** |
|:---------------:|:---------:|:--------------:|
| **方形**         | $\mathbf{A}\mathbf{x}=\mathbf{b}$ |$\mathbf{f}(\mathbf{x})=\boldsymbol{0}$ |
| **超定** | $\min\, \bigl\|\mathbf{A}\mathbf{x} - \mathbf{b}\bigr\|_2$ | $\min\, \bigl\|\mathbf{f}(\mathbf{x}) \bigr\|_2$ |

```{index} ! nonlinear least squares
```

```{prf:definition} 非线性最小二乘问题
:label: definition-nlsq
给定一个从 $\real^n$ 映射到 $\real^m$ 的函数 $\mathbf{f}(\mathbf{x})$，{term}`非线性最小二乘问题`是求 $\mathbf{x}\in\real^n$，使 $\bigl\|\mathbf{f}(\mathbf{x})\bigr\|_2$ 最小。
```

与线性情形一样，我们只考虑超定问题，即 $m>n$。最小化一个正量等价于最小化它的平方，因此也可以将目标定义为最小化 $\phi(\mathbf{x})=\mathbf{f}(\mathbf{x})^T\mathbf{f}(\mathbf{x})$。

## 高斯–牛顿法

我们可以用线性模型函数替代 $\mathbf{f}$ 来构造算法，这并不令人意外。给定当前估计 $\mathbf{x}_k$，定义

```{math}
  \mathbf{q}(\mathbf{x})  = \mathbf{f}(\mathbf{x}_k) + \mathbf{A}_k(\mathbf{x}-\mathbf{x}_k),
```

其中，$\mathbf{A}_k$ 是精确的 $m\times n$ 雅可比矩阵 $\mathbf{J}(\mathbf{x}_k)$，也可以是 {numref}`section-nonlineqn-quasinewton` 中所述的近似矩阵。

在方形情形下，我们令 $\mathbf{q}=\boldsymbol{0}$，以此确定 $\mathbf{x}$ 的新值，从而得到条件 $\mathbf{A}_k\mathbf{s}_k=-\mathbf{f}_k$，其中 $\mathbf{s}_k=\mathbf{x}_{k+1}-\mathbf{x}_k$。现在，由于 $m>n$，我们不能指望求解 $\mathbf{q}=\boldsymbol{0}$，因此改为将 $\mathbf{x}_{k+1}$ 定义为使 $\| \mathbf{q} \|_2$ 最小的值。

```{index} ! Gauss–Newton method
```

::::{prf:definition} 高斯–牛顿法
:label: definition-gaussnewton
给定 $\mathbf{f}$ 和初始值 $\mathbf{x}_1$，对每个 $k=1,2,3,\ldots$，

1. 计算 $\mathbf{y}_k = \mathbf{f}(\mathbf{x}_k)$，以及 $\mathbf{x}_k$ 处的精确或近似雅可比矩阵 $\mathbf{A}_k$。
2. 求解线性最小二乘问题 $\argmin \| \mathbf{A}_k\mathbf{s}_k  + \mathbf{y}_k\|_2$，得到 $\mathbf{s}_k$。
3. 令 $\mathbf{x}_{k+1} = \mathbf{x}_k + \mathbf{s}_k$。

在适当条件下，序列 $\mathbf{x}_{1}, \mathbf{x}_{2},\dots$ 收敛到 $\|\mathbf{f}(\mathbf{x})\|_2$ 的一个局部极小点。
::::

简言之，高斯–牛顿法通过求解一系列线性最小二乘问题，来求解一个非线性最小二乘问题。

令人意外的是，针对 $m=n$ 个非线性方程的情形介绍的 {numref}`函数 {number} <function-newtonsys>` 和 {numref}`函数 {number} <function-levenberg>`，在超定情形下无需任何修改，就能用作高斯–牛顿法！原因在于，反斜杠运算符既能处理线性方程组，也能处理线性最小二乘问题；而这两个函数的其他部分都没有显式引用 $n$。

## 收敛性

对于求解非线性方程组的多维牛顿法，我们通常预期它以二次收敛速度收敛到一个解。高斯–牛顿法的情况则更复杂。

和所有最小二乘问题一样，$\|\mathbf{f}\|$ 取最小值时，残差 $\mathbf{f}(\mathbf{x})$ 不一定为零。设 $\|\mathbf{f}\|$ 的最小值为 $R>0$。一般来说，当迭代点 $\mathbf{x}_k$ 到某个真正极小点的距离大于 $R$ 时，我们可能会观察到类似二次收敛的过程；此后则呈线性收敛。当 $R$ 不够小时，收敛可能会相当缓慢。

::::{prf:example} 非线性最小二乘的收敛
:label: demo-nlsq-converge

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nlsq-converge-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nlsq-converge-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-nlsq-converge-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_g7r47hbh&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_61kwmvow%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 非线性数据拟合

```{index} data fitting; nonlinear
```

在 {numref}`section-leastsq-fitting` 中，我们看到，只要候选拟合函数对待定系数呈线性依赖，就可以将函数拟合到数据值上。现在，我们有了一个工具，可以把这一过程推广到对未知参数呈非线性依赖的拟合函数。

设给定点 $(t_i,y_i)$，其中 $i=1,\ldots,m$。我们希望用函数 $g(t,\mathbf{x})$ 对数据建模，其中 $g$ 以任意方式依赖于未知参数 $x_1,\ldots,x_n$。一种标准做法是以最小二乘意义最小化模型与观测值之间的偏差。定义

```{math}
:label: nlsq-misfit
\mathbf{f}(\mathbf{x}) = \Bigl[\, g(t_i,\mathbf{x})-y_i  \, \Bigr]_{\,i=1,\ldots,m}.
```

我们称 $\mathbf{f}$ 为**失配函数**。通过最小化 $\bigl\| \mathbf{f}(\mathbf{x}) \bigr\|^2$，可以得到对数据的最佳拟合。如果最小化过程中需要显式的雅可比矩阵，我们可以计算

```{math}
\mathbf{f}{\,}'(\mathbf{x}) = \left[ \frac{\partial}{\partial x_j} g(t_i,\mathbf{x}) \right]_{\,i=1,\ldots,m;\;j=1,\ldots,n.}
```

$g$ 的形式由建模者决定。理论上可能存在很有说服力的选择；也可能只是希望有足够的代数表达能力来准确描述数据。当然，在 $g$ 对 $\mathbf{x}$ 呈线性依赖的特殊情形下，即

```{math}
  g(t,\mathbf{x}) = x_1 g_1(t) + x_2 g_2(t) + \cdots + x_n g_n(t),
```

那么失配函数也关于 $\mathbf{x}$ 呈线性，拟合问题便归结为线性最小二乘问题。

::::{prf:example} 非线性数据拟合
:label: demo-nlsq-MM
抑制酶反应通常遵循所谓的 *Michaelis–Menten* 动力学，其反应速率 $w$ 满足如下形式的定律

$$w(s) = \frac{V s}{K_m + s},$$

其中，$s$ 表示底物浓度。实数 $V$ 和 $K_m$ 是可自由拟合数据的参数。在这个例子中，我们构造一组人工数据，其中 $V=2$、$K_m=1/2$。

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-nlsq-MM-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-nlsq-MM-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-nlsq-MM-python
:::
```` 
`````

::::

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_qub65dst&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_xz0u0hu3%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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
:label: problem-nlsq-onevar
✍ 定义 $\mathbf{f}(x)=[ x-8, \; x^2-4 ]$。

**(a)** 写出 $\mathbf{f}$ 在 $x=2$ 处的线性模型。

**(b)** 从 $x=2$ 出发，用高斯–牛顿法迭代一步，求所得估计。
``````

``````{exercise}
:label: problem-nlsq-quadratic
✍ （续 @problem-nlsq-onevar。）高斯–牛顿法用线性模型替代 $\mathbf{f}(\mathbf{x})$，并最小化该模型的残差范数。另一种做法是用标量二次模型 $q(\mathbf{x})$ 替代 $\| \mathbf{f}(\mathbf{x}) \|_2^2$，然后最小化 $q$。

**(a)** 令 $\mathbf{f}(x) = [ x-8, \; x^2-4 ]$，并定义 $q(x)$ 为 $\phi(x) = \| \mathbf{f}(x) \|_2^2$ 在 $x=2$ 处泰勒级数的前三项。

**(b)** 求使 $q(x)$ 取最小值的唯一 $x$。所得结果与高斯–牛顿法给出的估计相同吗？
``````

``````{exercise}
:label: problem-nlsq-epidemic
⌨  Kermack 和 McKendrick 于 1927 年提出的一项著名结果 {cite}`kermackContributionMathematical1927` 表明，对于只导致易感人群中少数人死亡的流行病，死亡率随时间的变化可以很好地用下式建模：

```{math}
w'(t) = A \operatorname{sech}^2[B(t-C)]
```

其中参数 $A,B,C$ 均为常数。由于双曲正割函数的最大值为 $\operatorname{sech}(0)=1$，所以 $A$ 是最高死亡率，$C$ 是死亡高峰出现的时间。请用这个模型拟合 1906 年孟买每周记录的瘟疫死亡人数：

``` julia
5, 10, 17, 22, 30, 50, 51, 90, 120, 180, 292, 395, 445, 775, 780,
700, 698, 880, 925, 800, 578, 400, 350, 202, 105, 65, 55, 40, 30, 20
```

**(a)** 使用 {numref}`函数 {number} <function-levenberg>`，用 $\operatorname{sech}^2$ 模型求数据的最佳最小二乘拟合。绘制模型拟合曲线与数据点的叠加图。 

**(b)** 只使用前 15 个数据值，重复 (a)。（拟合效果不会那么好。）
``````

``````{exercise}
:label: problem-nlsq-circlefit
⌨  （改编自 @problem-newtonsys-circlefit。）设给定点 $(x_i,y_i)$，其中 $i=1,\ldots,m$。目标是求一个圆，使其中心为 $(a,b)$、半径为 $r$，并且对这些点的拟合效果最佳。定义 

$$f_i(a,b,r) = (a-x_i)^2 + (b-y_i)^2 - r^2, \qquad i=1,\ldots,m.$$ 

于是，可以把使 $\|\mathbf{f}\|$ 最小的圆定义为最佳拟合圆。  

如下定义数据点：

`````{tab-set}
````{tab-item} Julia
:sync: julia
``` julia
m = 30
t = 2π * rand(m)
x = @. -2 + 5 * cos(t) + 0.2 * randn(m)
y = @.  1 + 5 * sin(t) + 0.2 * randn(m);
```
```` 

````{tab-item} MATLAB
:sync: matlab
``` matlab
m = 30; 
t = 2*pi * rand(m, 1);
x = -2 + 5 * cos(t) + 0.2 * randn(m, 1);
y =  1 + 5 * sin(t) + 0.2 * randn(m, 1);
```
````
````{tab-item} Python
:sync: python
``` python
import numpy as np
m = 30;
t = 2*np.pi * np.random.rand(m)
x = -2 + 5 * np.cos(t) + 0.2 * np.random.randn(m)
y =  1 + 5 * np.sin(t) + 0.2 * np.random.randn(m)
```
````
`````

使用 {numref}`函数 {number} <function-levenberg>` 找出最拟合的圆，并绘制圆与数据点的叠加图。
``````

``````{exercise}
:label: problem-nlsq-blink
⌨ 通过高速视频可以测量眨眼时上眼睑的位置 {cite}`wuEffectsMild2014`，并且有可能部分依据对眼睑位置的拟合结果对眨眼进行分类 {cite}`broschBlinkCharacterization2017`。为拟合眨眼而提出的眼睑位置函数，是单项式或多项式与衰减指数函数的乘积 {cite}`berkeKineticsLid1998`。在本题中，你将生成有代表性的数据，向数据中添加少量噪声，然后对数据进行非线性最小二乘拟合。

**(a)** 考虑拟合函数 $y(\mathbf{a}) = a_1 t^2 \exp \left( -a_2 t^{a_3} \right)$，其中系数向量为 $\mathbf{a} = [a_1,a_2,a_3]$。按照以下方法创建合成眼睑位置数据：

`````{tab-set}
````{tab-item} Julia
:sync: julia
``` julia
N = 20;                                # t 值的个数
t = (1:N) / N;                         # 等间距取值，直到 t=1
a = [10, 10, 2];                       # 基准值
y = @. a(1) * t^2 * exp(-a(2)*t^a(3)); # 理想数据
noise = 0.03;                          # 噪声幅值
ym = y + noise * rand(N);              # 添加噪声
```
```` 

````{tab-item} MATLAB
:sync: matlab
``` matlab
N = 20;                              % t 值的个数
t = (1:N)' / N;                      % 等间距取值，直到 t=1    
a = [10, 10, 2];                     % 基准值
y = a(1) * t.^2.*exp(-a(2)*t.^a(3)); % 理想数据
noise = 0.03;                        % 噪声幅值
ym = y + noise * rand(N, 1);         % 添加噪声
```
````
````{tab-item} Python
:sync: python
``` python
import numpy as np
N = 20                                  # t 值的个数
t = (np.arange(1, N+1)) / N;            # 等间距取值，直到 t=1
a = [10, 10, 2]                         # 基准值
y = a[0] * t**2 * np.exp(-a[1]*t**a[2]) # 理想数据
noise = 0.03                            # 噪声幅值
ym = y + noise * np.random.rand(N)      # 添加噪声
```
````
`````

**(b)** 使用数据 `(t,ym)`，利用 {numref}`函数 {number} <function-levenberg>` 求非线性最小二乘拟合。

**(c)** 在 $t\in[0,1]$ 上取 300 个点绘制拟合曲线，并同时画出测量数据点 `ym`。

**(d)** 将噪声增大到 5% 和 10%。你可能需要增加测量点数 `N`，和/或增大最大迭代次数。系数有多接近？分别绘制每种情况下的数据和所得拟合曲线。
``````

``````{exercise}
:label: problem-nlsq-blink2
⌨ 使用拟合函数 $y(\mathbf{a}) = (a_1+a_2 t + a_3 t^2) t^2 \exp \left( -a_4 t^{a_5} \right)$，重复上一题，其中系数向量为 $\mathbf{a} = [a_1,\ldots,a_5]$。（Brosch 等人 {cite}`broschBlinkCharacterization2017` 采用了这一形式。）使用 `a = [20, -10, -8, 7, 2]` 生成数据，并将其作为对含噪数据进行拟合时的系数初始猜测。
``````
