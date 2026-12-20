---
numbering:
  enumerator: 1.3.%s
---
(section-intro-algorithms)=

# 算法

```{index} ! algorithm
```

理想化的数学问题 $f(x)$ 通常只能通过有限精度下的有限步计算来近似求解。把数据转换为结果的一套完整指令称为**算法**。在大多数情况下，我们可以把算法表示为另一个数学函数，记作 $\tilde{f}(x)$。

即使是简单的问题，也可能有多种算法可供选择。

```{index} ! Horner's algorithm
```

````{prf:example}
假设我们要寻找一种算法，把给定的 $x$ 映射到多项式 $f(x)= 5x^3 + 4x^2 + 3x + 2$ 的值。将 $x^2$ 写成 $(x)(x)$，只需一次乘法即可算出。接着再用一次乘法算出 $x^3=(x)(x^2)$。然后乘上所有系数（再做三次乘法），并把各项相加（三次加法），总共需要 8 次算术运算。

不过，还有一种更高效的算法：按照**霍纳算法**整理多项式，

```{math}
f(x) = 2 + x \bigl( 3 + x( 4 + 5x) \bigr).
```

从这种形式可以看出，计算只需 3 次加法和 3 次乘法。与原来的算法相比，运算量减少了 25%；如果要重复计算数十亿次，这种节省就可能相当可观。
````

## 将算法写成代码

算法可以用数学、文字和类似计算机指令的描述混合表达，这种描述称为*伪代码*，其语法和形式化程度各不相同。本书用伪代码说明算法的总体思路，具体细节通常则以可运行的代码呈现。

在代码的各种优点中，除了正确性，我们最看重清晰易懂。我们并不声称自己的程序总是最短、最快或最优雅的。我们的首要目标是阐明并补充其数学基础，同时偶尔指出关键的实现细节。

作为第一个例子，{numref}`函数 {number} <function-horner>` 实现了一个算法：它利用恒等式，将霍纳算法应用于一般多项式。

```{math}
:label: horner
\begin{split}
p(x) &= c_1 + c_2 x + \cdots + c_n x^{n-1} \\
&= \Bigl( \bigl( (c_n x  + c_{n-1}) x + c_{n-2} \bigr) x + \cdots +c_{2} \Bigr)x + c_{1}.
\end{split}
```

```{warning}
本书涉及的三种语言都用系数向量表示多项式。不过，Julia 中的系数按次数从低到高排列，这种顺序在编程时最方便；MATLAB 和 NumPy 中则按次数从高到低排列，这也是我们通常书写多项式时采用的顺序。
```

``````{prf:algorithm} 霍纳算法
:label: function-horner

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #function-horner-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #function-horner-matlab
:::
````

````{tab-item} Python
:sync: python
:::{embed} #function-horner-python
:::
````
`````
``````

``````{prf:example} 使用函数
:label: demo-algorithms-horner

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-algorithms-horner-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-algorithms-horner-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-algorithms-horner-python
:::
```` 
`````
``````

::::{aside}

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{div}
:width: 100%
```{iframe} https://cdnapisec.kaltura.com/p/2358381/embedPlaykitJs/uiconf_id/57659783?iframeembed=true&entry_id=1_v2qb7bwr&config%5Bprovider%5D=%7B%22widgetId%22%3A%221_d8t5n87f%22%7D&config%5Bplayback%5D=%7B%22startTime%22%3A0%7D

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

## 编写自己的函数

围绕解决某类问题组织起来的一组语句，通常应封装在函数中。一个判断线索是：如果你发现自己在复制粘贴代码，而且每次粘贴后还要稍作修改，那么你很可能应该改写成函数。

`````{tab-set}
````{tab-item} Julia
:sync: julia

```{index} ! Julia; functions
```
可以在扩展名为 `.jl` 的文本文件中、命令行（称为 *REPL 提示符*）下，或在笔记本中定义函数。

如 {numref}`函数 {number} <function-horner>` 所示，定义函数的一种方式是先写关键字 `function`，再写函数名，并在括号中列出输入参数。例如，要表示数学函数 $e^{\sin x}$，可以这样写：

``` julia
function myfun(x)
    s = sin(x)
    return exp(s)
end
```

```{index} ! Julia; return
```

`return` 语句用于结束函数的执行，并将一个或多个（以逗号分隔的）值返回给调用该函数的代码。如果函数执行到 `end` 语句时仍未遇到 `return` 语句，就会返回最近一条语句的结果；不过，这种写法被认为不够规范。

像上面这样定义较短的函数时，可以用更简洁的语法实现同样的功能：

``` julia
myfun(x) = exp(sin(x))
```

```{index} ! Julia; anonymous functions
```
你还可以定义**匿名函数**或 **lambda 函数**。这类函数通常很简单，常作为输入传给其他函数。定义时可以使用箭头记号。例如，要在 `Plots` 包中绘制上面的函数，而不永久创建它，可以输入：

``` julia
plot(x -> exp(sin(x)), 0, 6)
```

和大多数编程语言一样，输入参数以及在函数内部定义的变量，其作用域仅限于该函数。不过，它们可以访问外层作用域中定义的值。例如：

``` julia
mycfun(x) = exp(c*sin(x))
c = 1;  mycfun(3)   # 返回 exp(1*sin(3))
c = 2;  mycfun(3)   # 返回 exp(2*sin(3))
```

关于 Julia 中的函数，还有很多内容可以介绍，不过这些已经足以让我们入门。

```` 

````{tab-item} MATLAB
:sync: matlab

```{index} ! MATLAB; functions
```
函数可以定义在扩展名为 `.m` 的文本文件中，也可以在命令行或 Live Script 中定义。

如 {numref}`函数 {number} <function-horner>` 所示，定义函数的一种方式是先写关键字 `function`，再在方括号中列出一个或多个输出参数，接着写函数名，并在圆括号中列出输入参数。例如，要表示数学函数 $e^{\sin x}$，可以在名为 `myfun.m` 的文件中写入：

``` matlab
function [y] = myfun(x)
    s = sin(x);
    y = exp(s);
end
```

函数结束时赋给 `y` 的值，就是该函数的输出。

对于上面这样定义简短的函数，可以用更紧凑的语法实现相同的功能：

``` matlab
myfun = @(x) exp(sin(x));
```

```{index} ! MATLAB; anonymous functions
```

上面等号右侧的语法定义了一个**匿名函数**（计算机科学中称为**lambda 函数**）。正如这里所示，可以不为它命名，直接使用。后面我们会举例说明这种用法。

与大多数语言一样，输入参数和函数内部定义的变量，其作用域仅限于函数本身。不过，函数可以访问外层作用域中定义的值；这些值会在函数创建时固定下来。例如：

``` matlab
c = 1;
mycfun = @(x) exp(c*sin(x));
mycfun(3)   % 返回 exp(1*sin(3))
c = 2;  
mycfun(3)   % 仍返回 exp(1*sin(3))
mycfun = @(x) exp(c*sin(x));   % 重新定义 mycfun
mycfun(3)   % 此时返回 exp(2*sin(3))

```

关于函数，还有很多内容可以讲；不过，以上这些已经足以让我们开始使用函数了。

```` 

````{tab-item} Python
:sync: python

可以在扩展名为 `.py` 的文本文件、命令行（称为 *REPL 提示符*）或笔记本中定义函数。

如{numref}`函数 {number} <function-horner>`所示，定义函数的一种方式是使用关键字 `def`，接着写函数名和括号中的输入参数，最后加上冒号。函数体中的语句都必须缩进。例如，要表示数学函数 $e^{\sin x}$，可以写成：

``` python
def myfun(x):
    s = np.sin(x)
    return np.exp(s)
```

```{index} ! Python; return
```

`return` 语句用于结束函数的执行，并将一个或多个值（以逗号分隔）返回给调用该函数的程序。

```{tip}
如果函数执行到 `end` 语句时仍未遇到 `return` 语句，那么输出结果未定义；这是常见的错误来源。
```

对于上面这种定义很短的函数，可以用更简洁的语法实现相同功能：

``` python
myfun = lambda x : np.exp(np.sin(x))
```

上面 `=` 右侧的语法定义了一个**匿名函数**（计算机科学中称为 **lambda 函数**）。就像这里这样，可以不为它命名，直接使用。后面我们会看到这样的例子。

与大多数编程语言一样，函数的输入参数和在函数内部定义的变量，其作用域仅限于函数本身。不过，它们可以访问外层作用域中定义的值。例如：

``` python
mycfun = lambda x : np.exp(c * np.sin(x))
c = 1;  print(mycfun(3))   # exp(1*sin(3))
c = 2;  print(mycfun(3))   # exp(2*sin(3))
```

关于 Python 函数，还有很多内容可以讲；不过，以上这些已经足以让我们开始使用函数了。

```` 
`````

## 练习

``````{exercise}
:label: problem-algorithms-poly1

⌨ 编写函数 `poly1(p)`，计算多项式 $p(x) = c_1 + c_2 x + \cdots + c_n x^{n-1}$ 在 $x=-1$ 处的值。请直接计算，不要调用或仿照 {numref}`函数 {number} <function-horner>`。用 $r(x)=3x^3-x+1$ 和 $s(x)=2x^2-x$ 测试你的函数。
``````

``````{exercise}
:label: problem-algorithms-samplevar
⌨  在统计学中，样本值 $x_1,\ldots,x_n$ 的方差定义为

```{math}
:label: samplevar
s^2 = \frac{1}{n-1} \sum_{i=1}^n (x_i - \overline{x})^2,
\qquad \overline{x} = \frac{1}{n} \sum_{i=1}^n x_i.
```

编写函数 `samplevar(x)`，输入任意长度的向量 `x`，并按该公式计算和返回 $s^2$。请分别用含有 100 个 1 的向量和含有 200 个正态分布随机数的向量测试你的函数。
``````

``````{exercise}
:label: problem-algorithms-area

⌨  设 `x` 和 `y` 是两个向量，其分量按逆时针顺序给出一个多边形的 $n$ 个顶点的坐标。编写函数 `polygonarea(x, y)`，利用下列基于格林公式的公式计算并返回该多边形的面积：

```{math}
:numbered: false
A = \frac{1}{2} \left| \sum_{k=1}^n x_k y_{k+1} - x_{k+1}y_k \right|.
```

这里 $n$ 是多边形顶点的个数，并约定 $x_{n+1}=x_1$、$y_{n+1}=y_1$。（注：函数 `abs` 用于计算绝对值。）请用正方形和等边三角形测试你的函数。
``````
