.. default-role:: math

.. _quadrature:

数值求积
========

.. only:: html

    .. dropdown:: 以下内容的录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495171130"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=62cf7d17-d154-4450-b540-ac9f00c206d6>`__

有限元方法中，我们关注的核心计算操作是在已知参考单元上对函数积分。因此，这一操作自然会成为有限元实现的核心。

数值计算一般积分时，通常使用数值求积来提高效率。你在本科数学课（甚至可能在高中微积分课）上已经接触过这个基本思想：数值求积是梯形公式和辛普森公式在积分问题上的推广。

求积的核心思想是，将函数 `f(X)` 在单元 `e` 上的积分近似为在特定点处取值的加权和：

.. math::
   :label: quadrature

   \int_e f(X)  = \sum_{q} f(X_q) w_q + O(h^n)

我们把点集 `\{X_q\}` 称为*求积点*集，把相应的集合 `\{w_q\}` 称为*求积权重*集。求积点及其相应的求积权重共同构成单元 `e` 的一个*求积公式*。对于任意函数 `f`，求积所得结果都只是积分的近似。这种近似的全局截断误差总是具有 `O(h^n)` 的形式，其中 `h` 是单元的直径。

如果 `f` 是 `X` 上次数为 `p` 的多项式，且
`p\leq n-2`，那么容易证明，使用次数为 `n` 的求积公式进行积分时，误差恰为零。 

.. _degree-of-precision:
.. proof:definition::

   求积公式的*精度阶数*是指这样一个最大的 `p`：该求积公式对所有次数不超过 `p`
   的多项式都能精确积分。


精确求积与不完全求积
-------------------------------

在有限元方法中，被积函数通常是多项式。如果某个区间所用求积公式的精度阶数足够高，积分时不会产生求积误差，我们就称这种求积为*精确求积*或*完全求积*。其他情况下，我们称之为*不完全求积*。

通常，精度阶数较高的求积公式所用的求积点比精度阶数较低的公式更多。因此，求积公式的精度与函数求值次数之间存在权衡；函数求值次数也决定了采用该公式进行积分的计算成本。完全求积产生的误差较小；但如果不完全求积造成的误差与模拟中的其他误差相比很小，尤其是与离散误差相比很小，那么采用不完全求积可能更有优势。

一维示例
-------------------------

.. only:: html

    .. dropdown:: 以下内容的录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495171317"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=74f63ac3-31ab-457d-9f45-ac9f00c1c738>`__

我们在上文提到，初等积分课程通常会讲授几种一维求积公式。第一种是中点公式：

.. math::
   :label: midpoint

   \int_0^h f(X) \mathrm{d} X = hf(0.5h) + O(h^3)

换句话说，只要将 `f` 在区间中点处的函数值乘以区间长度，就可以近似计算 `f` 在该区间上的积分。这相当于用一个常数近似积分区间上的函数。

如果把对 `f` 的近似改进为区间上的一条直线，就得到梯形公式（也称梯形求积公式）：

.. math::
   :label: trapezoidal

   \int_0^h f(X) \mathrm{d} X = \frac{h}{2}f(0) + \frac{h}{2}f(h) + O(h^4)

而如果采用二次函数，就得到辛普森公式：

.. math::
   :label: 

   \int_0^h f(X) \mathrm{d} X = \frac{h}{6}f(0) + \frac{2h}{3}f\left(\frac{h}{2}\right) + \frac{h}{6}f(h) + O(h^5)


参考单元
---------------

.. only:: html

    .. dropdown:: 此处提供以下内容的视频录像。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495171380"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        Imperial 的学生也可以在 `Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=b2e8bfb6-89c2-4d92-8e3a-ac9f00c1c7a3>`__

实际应用中，我们希望把求积公式写成一组与 `h` 无关的数。为此，我们将在一个*参考单元*上写出求积公式。需要计算函数在某个单元上的积分时，再通过坐标变换映射到参考单元。稍后我们会详细讨论这一过程；目前只需考虑我们选定的参考单元上的求积公式。

常用的一维参考单元是单位区间 `[0,1]`，本章也采用这一选择（另一种常见选择是区间 `[-1, 1]`；有些人更喜欢它，因为它关于原点对称）。

在二维情形中，最常用的单元是三角形和四边形。为简单起见，本课程只讨论如何在三角形上实现有限元方法。选定参考区间后，参考三角形也就自然确定了。对于单位区间，与之自然对应的是顶点为 `[(0,0), (1,0), (0,1)]` 的三角形，不过顶点编号也可以采用其他方式。

参考单元的拓扑
~~~~~~~~~~~~~~~~~~~~~~~

单元由*拓扑实体*组成，也就是顶点、边、面等。单元的拓扑由其拓扑实体之间的连接关系确定，例如每条边由哪些顶点组成。下面定义一些用于描述单元拓扑的术语：

.. proof:definition:: 
   
   单元的*维数*是构成该单元的拓扑实体的最高维数。

.. proof:definition::

   余维为 `n` 的拓扑实体，是维数为 `d-n` 的拓扑实体，其中 `d` 是单元的维数。


根据这些定义，我们可以为不同维数和余维的拓扑实体命名：

=========== ========= ===========
实体名称     维数      余维
=========== ========= ===========
顶点         0
边           1
面           2
侧面                   1
单元                   0
=========== ========= ===========

单元可以是任意形状的多边形或多面体，但本课程只讨论区间和三角形。除此之外，常用的二维单元只有四边形。

参考单元的拓扑实体
~~~~~~~~~~~~~~~~~~~~~~~

通过为每个单元中各维数的拓扑实体分别指定唯一编号，可以将它们区分开来。我们用一对索引 `(d, i)` 标记拓扑实体，其中 `i` 是该实体在所有 `d` 维实体中的编号。

我们采用的具体编号方式见 :numref:`figreferenceentities`。编号方式属于约定；这里采用的约定是：边的编号与其对顶点的编号相同。图中还标出了边的定向；边总是从编号较小的顶点指向编号较大的顶点。

:class:`~fe_utils.reference_elements.ReferenceCell` 类存储参考单元的局部拓扑。请`阅读源代码
<_modules/fe_utils/reference_elements.html>`__，并确保理解这些信息的编码方式。

.. only:: html

  下面这个动画展示了参考单元上拓扑实体的编号方式，或许有助于理解。
          
  .. container:: youtube

    .. youtube:: 7A7JU7bGw0E?modestbranding=1;controls=0;rel=0
       :width: 600px

.. _figreferenceentities:

.. figure:: entities.*
   :width: 50%

   参考实体的局部编号与定向。

.. _secadjacency:


参考单元的 Python 实现
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:class:`~fe_utils.reference_elements.ReferenceCell` 类提供了用于编码参考单元几何与拓扑信息的 Python 对象。在本阶段，我们关心的信息是参考单元的维数和顶点列表。拓扑将在后续章节中变得重要。本课程需要用到的参考单元是
:data:`~fe_utils.reference_elements.ReferenceInterval` 和
:data:`~fe_utils.reference_elements.ReferenceTriangle`。

参考单元上的求积公式
--------------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495171523"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=adcb767d-5c36-4a7e-92d2-ac9f00c1c7d3>`__

采用参考单元的约定后，我们只需将求积公式写成求积点及其对应权重的列表即可。例如，辛普森公式可写为：

.. math::
   :label:
   
   w = \left[ \frac{1}{6}, \frac{2}{3}, \frac{1}{6} \right]

   X = \left[ (0), (0.5), (1)\right].

为与 `n` 维情形保持一致，我们将求积点写成 1 元组；在 `n` 维情形下，求积点将写成 `n` 元组。

参考三角形上最低阶的求积公式是单点求积：

.. math::
   :label:

   w = \left[ \frac{1}{2} \right]

   X = \left[ \left(\frac{1}{3}, \frac{1}{3}  \right) \right] 

该公式的精度为 1。

.. hint::

   求积公式的权重之和总是等于参考单元的体积。为什么？


一维勒让德–高斯求积
-----------------------------------------

有限元方法会产生次数各不相同的多项式被积函数，因此，能够按需使用任意次数的求积公式会很方便。在一维情形下，`勒让德–高斯求积公式
<http://mathworld.wolfram.com/Legendre-GaussQuadrature.html>`__ 是一族精度任意的公式，可用于此目的。值得庆幸的是，numpy 提供了`一种实现
<http://docs.scipy.org/doc/numpy/reference/generated/numpy.polynomial.legendre.leggauss.html>`__，我们可以直接采用。勒让德–高斯求积公式通常定义在区间 `[-1, 1]` 上，因此我们需要作坐标变换，得到适用于参考区间的求积公式：

.. math::
   :label:
      
   X_q = \frac{X'_q + 1}{2}

   w_q = \frac{w'_q}{2}

其中，`(\{X'_q\}, \{w'_q\})` 是区间 `[-1, 1]` 上的求积公式，`(\{X_q\}, \{w_q\})` 是单位区间上的求积公式。

区间上的 Legendre–Gauss 求积在这样的意义下是最优的：对于每个精度阶，它使用的求积点数最少。

将 Legendre–Gauss 求积推广到二维
----------------------------------------------------

取两个单位区间的笛卡尔积 `(0, 1)\otimes (0, 1)`，即可得到单位正方形。类似地，取两个区间求积公式的乘积，即可得到单位正方形上的求积公式：

.. math::
   :label: squarequad

   X_\textrm{sq} = \left\{ (x_p, x_q)\ \middle|\ x_p, x_q \in X \right\}

   w_\textrm{sq} = \left\{ w_p w_q\ \middle|\ w_p, w_q \in w \right\}

其中，`(X, w)` 是区间求积公式。此外，`(X_\textrm{sq}, w_\textrm{sq})` 的精度阶与一维求积公式相同。

不过，我们需要的是单位三角形上的求积公式。可以把三角形看作一条边长度为零的正方形。Duffy 变换将单位正方形映射到单位三角形：

.. math::
   :label:

   (x_\textrm{tri},\ y_\textrm{tri}) = 
     \left(x_\textrm{sq},\ y_\textrm{sq}(1 - x_\textrm{sq})\right)

.. _figduffy:

.. figure:: duffy.*
   :width: 60%

   Duffy 变换将正方形的一条边压缩为一点，从而把正方形映射到三角形。

将 Duffy 变换与 :eq:`squarequad` 复合，即可得到三角形上的求积公式：

.. math::
   :label: triquad

   X_\textrm{tri} =\left\{ \left(x_p, x_q(1 - x_p)\right)\ \middle|\ x_p \in X_h, x_q \in X_v \right\}

   w_\textrm{tri} = \left\{ w_p w_q(1 - x_p)\ \middle|\ w_p \in w_h, w_q \in w_v \right\}

其中，`(X_v, w_v)` 是精度阶为 `n` 的参考区间求积公式，`(X_h, w_h)` 是精度阶为 `n+1` 的参考区间求积公式。于是，组合得到的求积公式 `(X_\textrm{tri}, w_\textrm{tri})` 的精度阶为 `n`。`(X_h, w_h)` 需要多一阶精度，是因为 Duffy 变换实际上会使被积函数的多项式次数增加一阶。

在 Python 中实现求积公式
---------------------------------------

.. only:: html

    .. dropdown:: 关于如何完成这道练习的视频讲解可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495171661"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e5f1084f-c163-46d3-b317-ac9f00c1c772>`__

:mod:`fe_utils.quadrature` 模块提供了
:class:`~fe_utils.quadrature.QuadratureRule` 类，用于记录给定
:class:`~fe_utils.reference_elements.ReferenceCell` 上的求积点和权重。
:func:`~fe_utils.quadrature.gauss_quadrature` 函数根据指定的精度阶数和参考单元生成求积公式。

.. _ex-integrate:

.. proof:exercise::

   :meth:`~fe_utils.quadrature.QuadratureRule.integrate` 方法尚未实现。请利用 :eq:`quadrature` 实现此方法。

   ``test`` 目录中提供了一个测试脚本 ``test_01_integrate.py``，可运行以下命令测试你的代码：

      py.test test/test_01_integrate.py

   在 Bash 命令行中运行上述命令。请确保提交所做的修改，并将其推送到课程仓库的个人派生仓库中。

.. hint::

   使用 `列表推导式
   <https://docs.python.org/3/tutorial/datastructures.html#list-comprehensions>`__ 和 :func:`numpy.dot`，只需一行代码即可实现
   :meth:`~fe_utils.quadrature.QuadratureRule.integrate`。

.. hint::

   别忘了激活 Python 虚拟环境！

.. only:: html

    .. dropdown:: 此练习的解答视频可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495171917"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=a2b1c67a-a9d3-485b-8784-ac9f00c1dad5>`__
