.. default-role:: math

引言
============

.. dropdown:: 以下内容的视频录制可在此处观看。

    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490698097"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=6aca04a5-7fd9-4d9d-9178-ac2b0115718d>`__

本节将介绍有限元方法的基本思想，初步说明它的工作原理及其研究内容。

有限元方法用于求解复杂区域上的偏微分方程（PDE）。它灵活多变，可以构造精度阶数更高的离散化，也可以根据所建模的物理问题调整数值离散化。有限元方法的数学表述优美，既便于数学分析，也便于灵活地编写代码。本课程将把这两个方向结合起来。


单位正方形上的泊松方程
-------------------------------------

.. dropdown:: 以下内容的视频录制可在此处观看。

    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490697959"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=c6be8b35-aa19-4e33-8d25-ac2b011caba3>`__

本节引言聚焦于单位正方形上的泊松方程这一具体模型问题。

.. proof:definition:: 单位正方形上的泊松方程

   令 `\Omega=[0,1]\times[0,1]`。给定函数 `f`，我们要求函数 `u` 满足
   
   .. math::
       :label: eq:strong_Poisson

       -\left(\frac{\partial^2}{\partial x^2}+\frac{\partial^2}{\partial y^2}\right)u:=-\nabla^2 u = f, \quad
       u(0,y)=u(1,y)=0, \, \frac{\partial u}{\partial y}(x,0)=\frac{\partial u}{\partial y}(x,1)=0.

这个问题的思路是：给定一个具体的已知函数 `f`（例如，`f = sin(2\pi x)sin(2 \pi y)`），求相应的未知函数 `u`，使其满足方程（包括边界条件）。这里我们结合了两类边界条件：狄利克雷边界条件规定函数 `u` 的取值，诺伊曼边界条件规定法向导数 `\partial u/\partial n` 的取值。这是因为有限元方法对这两类边界条件的处理方式不同，而我们希望在同一个例子中展示这两种处理方式。处理边界条件是有限元方法的优势之一。

三角剖分
--------------

.. dropdown:: 此处提供了本部分内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490697890"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=db13f3fa-b3cb-41d1-b888-ac2b011f11e3>`__

介绍有限元方法时，我们先考虑三角剖分。

.. proof:definition:: 三角剖分

   设 `\Omega` 是 `\mathbb{R}^2` 的一个多边形子域。`\Omega` 的一个三角剖分 `\mathcal{T}` 是由三角形 `\{K_i\}_{i=1}^N` 构成的集合，并满足：

   #. `\mathrm{int}\, K_i \cap \mathrm{int}\, K_j = \emptyset, \quad i\neq j`，其中 `\mathrm{int }` 表示集合的内部（各三角形内部互不重叠）。
   #. `\cup K_i = \bar{\Omega}`，即 `\Omega` 的闭包（这些三角形覆盖整个 `\Omega`）。
   #. 任一三角形的顶点都不落在另一个三角形某条边的内部（一个三角形的顶点只能与其他三角形的顶点重合）。

我们的第一个有限元空间
------------------------------

.. dropdown:: 此处提供以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490697877"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=2a222f38-92ce-478e-946c-ac2b0120bf58>`__

我们的思路是：在每个三角形上，将函数近似为多项式（次数预先选定），并在三角形之间施加选定的连续性条件。按这些选择得到的所有可能函数构成的空间，称为有限元空间。本节导论中，我们只考虑下面这个空间。

.. proof:definition:: \(P1\) 有限元空间

  设 `\mathcal{T}` 是 `\Omega` 的一个三角剖分。P1 有限元空间是包含所有满足以下条件的函数 `v` 的空间 `V_h`：

  #. `v\in C^0(\Omega)`，
  #. 对每个 `K_i\in \mathcal{T}`，`v|_{K_i}` 都是线性函数。

  我们还定义以下子空间：

  .. math::
    :label: eq:bcs_subspace

    \mathring{V}_h = \left\{
      v\in V_h: v(0,y)=v(1,y)=0
      \right\}.

这是 P1 有限元空间 `V_h` 的一个子空间，其中的函数满足狄利克雷边界条件。我们只在 `\mathring{V}_h` 中寻找泊松方程的近似解。这称为强边界条件。注意，我们不考虑与诺伊曼条件相关的任何子空间；这些子空间将在后文中出现。

积分形式与 `L_2`
-------------------------------

.. dropdown:: 此处提供以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490697738"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=10377186-f51a-49e2-8b0b-ac2b012265df>`__

有限元方法以偏微分方程的积分形式为基础。我们不再通过逐点检查两个函数的取值是否相等来判断它们是否相等，而只检查它们在积分意义下是否相等。为此，我们引入 `L^2` 范数，用来度量函数的“大小”。

.. proof:definition::

   对于定义在区域 `\Omega` 上的实值函数 `f`，若其勒贝格积分

   .. math::

      \int_\Omega f(x)\,dx,

   我们定义 `f` 的 `L^2` 范数为

   .. math::

      \|f\|_{L^2(\Omega)} = \left(\int_\Omega |f(x)|^2\,dx \right)^{1/2}.

这启发我们将两个函数之差的 `L^2` 范数为零作为它们相等的判据。只有当这两个函数各自的 `L^2` 范数都有限时，这种做法才有意义；这也促使我们引入 `L^2` 函数空间。
  
.. proof:definition::

   我们将 `L^2(\Omega)` 定义为函数集合

   .. math::
   
      L^2(\Omega) = \left\{ f:\|f\|_{L^2(\Omega)}<\infty\right\},

  并将满足 `\|f-g\|_{L^2(\Omega)}=0` 的两个函数 `f` 和 `g` 视为相同，此时记作 `f\equiv g`（在 `L^2` 中）。

.. proof:example::
  
   考虑定义在 `\Omega=[0,1]\times[0,1]` 上的两个函数 `f` 和 `g`，它们满足

   .. math::
   
      f(x,y) = \left\{\begin{array}{cc}
      1 & x\geq 0.5, \\
      0 & x < 0.5, \\
      \end{array}\right. \,
      g(x,y) = \left\{\begin{array}{cc}
      1 & x> 0.5, \\
      0 & x \leq 0.5. \\
      \end{array}\right.
  
   由于 `f` 和 `g` 只在直线 `x=0.5` 上不同，而这条直线的面积为零，因此 `\|f-g\|_{L^2(\Omega)}=0`，所以 `f\equiv g` 在 `L^2` 中成立。

有限元导数
-------------------------

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490697597"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=897d8372-11bd-4904-a1db-ac2c00fc7835>`__

`V_h` 中的函数并非处处可导。因此，我们需要采用更一般的定义（之后还会学习这种定义何时适用、何时不适用）。

.. proof:definition:: 有限元偏导数

   有限元偏导数
   `\frac{\partial^{FE}}{\partial x_i}u` 在 `L^2(\Omega)` 中定义，并且限制在每个三角形 `K \in \mathcal{T}` 上时，满足

   .. math::
   
      \frac{\partial^{FE}u}{\partial x_i}|_{K}= \frac{\partial u}{\partial x_i}|_K, \quad \forall K \in \mathcal{T}.

这里可以看出我们为什么需要引入 `L^2`：这个定义在两个相邻三角形的公共边上没有唯一的取值。下面的练习将验证这一点。

.. proof:exercise::

   设 `V_h` 是区域 `\Omega` 的三角剖分
   `\mathcal{T}` 上的 P1 有限元空间。证明对所有 `u\in V_h`，上述定义在 `L^2(\Omega)` 中唯一确定了 `\frac{\partial^{FE}u}{\partial
   x_i}`。

.. proof:exercise::

   设 `u\in C^1(\Omega)`（即偏导数在 `\Omega` 中每一点都连续的函数空间）。证明有限元偏导数与通常的导数在 `L^2(\Omega)` 中相等。
  
根据第二道练习，本节将所有导数都视为有限元导数。后续章节将考虑一种更一般的导数定义，它同时包含这两种定义。


迈向有限元离散化
-----------------------------------------

.. dropdown:: 此处可观看下文内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490697493"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=7740df4e-bc02-4997-8c75-ac2c00fe54eb>`__

现在，我们将利用有限元导数来推导有限元离散化。假设方程 :eq:`eq:strong_Poisson` 有一个足够光滑的解 `u`（例如，此处可假设 `u\in C^1`）。（稍后我们会讨论这类方程的更一般解；目前作此假设只是为了说明思路。）

取 `v\in \mathring{V}_h`，将其乘以方程 :eq:`eq:strong_Poisson`，并在整个区域上积分。随后在每个三角形上分部积分，得到

.. math::

   \sum_{i}\left(\int_{K_i} \nabla
   v\cdot \nabla u \, d x
   - \int_{\partial K_i} vn\cdot \nabla u \, d S\right)  =
   \int_\Omega vf \, d x,

其中，`n` 是 `K_i` 的单位外法向量。
  
接下来，考虑剖分中的每条内部边 `f`。它是两个相邻三角形 `K_i\cap
K_j` 的交集。若 `i>j`，则将 `f` 上属于 `K_i` 的一侧标记为 `+`，属于 `K_j` 的一侧标记为 `-`。记 `\Gamma` 为所有这类内部边的并集，则可将方程改写为

.. math::

   \int_\Omega \nabla v \cdot \nabla u \, d x - \int_\Gamma vn^+\cdot\nabla u
   + vn^-\cdot\nabla u \, d S
   - \int_{\partial\Omega} vn\cdot \nabla u \, d S 
    = \int_\Omega vf \, d x,

其中，`n^{\pm}` 是 `f` 上的单位法向量，方向从 `\pm` 侧指向 `\mp` 侧。由于 `n^-=-n^+`，内部边上的积分相互抵消。
  
此外，在边界上，要么 `v` 为零（当 `x=0` 或 `x=1` 时），要么 `n\cdot\nabla u` 为零（当 `y=0` 或 `y=1` 时），因此得到

.. math::
   
   \int_\Omega \nabla v \cdot \nabla u \, d x 
   = \int_\Omega vf \, d x. 

有限元近似的定义是：要求该等式对所有 `v\in \mathring{V}_h` 都成立，并用
`u_h\in \mathring{V}_h` 近似 `u`。

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693961"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=099aeda2-0a23-4c88-ad0b-ac2c01051715>`__

.. _def-discrete-poisson:

.. proof:definition::
  
   泊松方程解 `u` 的有限元近似 `u_h \in \mathring{V}_h` 定义如下：
   
   .. math::
      :label: eq:fe_poisson
	    
      \int_\Omega \nabla v \cdot \nabla u_h \, d x =
      \int_\Omega vf \, d x, \quad \forall v\in \mathring{V}_h.

..
   第 1 周内容到此结束

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693998"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=f4cb8c0c-4664-4a21-8043-ac2c010738da>`__
      
现在，我们给出 `f = 2\pi^2\sin(\pi
x)\sin(2\pi y)` 时的一些数值结果。

.. _figplots:

.. figure:: _static/level2.png
   :width: 60%

   `4\times 4` 网格上的数值解。

.. figure:: _static/level4.png
   :width: 60%

   `16\times 16` 网格上的数值解。

.. figure:: _static/level7.png
   :width: 60%

   `128\times 128` 网格上的数值解。

.. figure:: _static/poisson_error.png
   :width: 60%

   误差随网格分辨率变化的图像。可以看到，误差与 `h^2` 成正比地减小，其中 `h` 是三角剖分中三角形边长的最大值。

对于这个例子，在所考察的网格上，随着三角形数量增加，误差逐渐减小。

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693824"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=8319e621-155a-43a1-b181-ac8d00aed113>`__

一般来说，我们的建模形式会引出一系列问题。

#. `u_h` 是否唯一？
#. 误差 `u-u_h` 的大小是多少？
#. 网格加密时，这个误差是否趋于零？
#. 对于哪类函数 `f`，我们能够回答这些问题？
#. 还有哪些类型的有限元空间？
#. 如何将这种方法推广到其他偏微分方程？
#. 如何用计算机计算 `u_h`？

本课程后续内容将尝试部分回答这些问题。现在，我们先从总体上讨论最后一个问题。

本课程主要讨论椭圆型偏微分方程的有限元方法，泊松方程就是其中一个例子；我们使用连续有限元空间，`P1` 空间就是一个例子。偏微分方程有限元方法的设计、分析与实现是一个庞大的前沿研究领域，涵盖抛物型、椭圆型及其他偏微分方程，应用领域包括弹性力学、流体力学、电磁学、数学生物学、数理金融、天体物理学和宇宙学等。本课程旨在介绍可应用于所有这些领域的一般概念，为后续学习打下基础。

.. proof:exercise::

   为下列问题推导有限元近似。

   求 `u`，使得

      .. math::


   边界条件为整个边界上 `u=0`。

.. proof:exercise::

   推导下列问题的有限元近似。

   求满足以下条件的 `u`：

      .. math::

	 -\nabla^2 u = \exp(xy),

   在上述 `1\times 1` 正方形区域内，边界条件为整个边界上
   `u=x(1-x)`。

.. _def-robin:
   
.. proof:exercise::

   推导下列问题的有限元近似。

   求满足以下条件的 `u`：

      .. math::

	 -\nabla^2 u = \frac{1}{1 + x^2 + y^2},

   在 `1\times 1` 正方形区域内，边界条件为整个边界上
   `u+\frac{\partial u}{\partial n}=x(1-x)`。
   
实际实现
--------

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693738"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=11e55d12-a0fc-42ed-b609-ac8d00af7068>`__

只有能够实际计算有限元近似，前面的构造才有用。为此，我们需要为 `P1` 构造一组高效的基，称为节点基。

.. proof:definition:: P1 节点基

   设 `\{z_i\}_{i=1}^{M}` 表示三角剖分 `\mathcal{T}` 中的各个顶点。对于每个顶点 `z_i`，定义基函数 `\phi_i\in V_h`：

   .. math::
      \phi_i(z_j) = \delta_{ij} :=
      \left\{
      \begin{array}{cc}
      1 & i=j, \\
      0 & i\ne j.
      \end{array}
      \right.

   类似地，我们可以为 `\mathring{V}_h` 定义一组基：去掉对应于 Dirichlet 边界 `x=0` 和 `x=1` 上顶点 `z_i` 的基函数 `\phi_i` 即可；所得基的维数为 `\bar{M}`。

将 `u_h` 和 `v` 按 `\mathring{V}_h` 的基展开，

 .. math::

    u_h(x) = \sum_{i=1}^{\bar{M}}u_i\phi_i(x), \quad v(x) = \sum_{i=1}^{\bar{M}}v_i\phi_i(x),

代入方程 :eq:`eq:fe_poisson`，得到

.. math::
   \sum_{i=1}^{\bar{M}}v_i\left(\sum_{j=1}^{\bar{M}}\int_\Omega \nabla \phi_i\cdot \nabla \phi_j
   \,dx u_j - \int_\Omega \phi_if\,dx\right) = 0.

由于该方程对所有 `v\in \mathring{V}_h` 都必须成立，因此它对所有基系数 `v_i` 都必须成立。于是得到如下矩阵—向量方程组：

.. math::
   
   K\mathrm{u} = \mathrm{f},

其中

.. math::

   K_{ij} = \int_\Omega \nabla\phi_i\cdot\nabla\phi_j\, d x,
   
   \mathrm{u}  = \left(u_1,u_2,\ldots,u_{\bar{M}}\right)^T,
   
   \mathrm{f}  = \left(f_1,f_2,\ldots,f_{\bar{M}}\right)^T, \quad f_i = \int_\Omega \phi_i f\, d x.

求出 `\mathrm{u}` 后，我们便可以利用这些基系数重构解 `u_h`。这个方程组是方阵系统，但目前我们尚不知道 `K` 是否可逆。这等价于有限元近似是否有唯一解 `u_h`；我们将在后面的章节证明这一点。这也说明了为什么我们关心 `u_h` 是否存在且唯一。

.. dropdown:: 此处提供了以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693615"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    Imperial 的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=9be9b911-c291-4c90-b3ac-ac8d00c0e814>`__

暂且不考虑可解性，本课程有关实现的章节旨在说明如何高效地构造 `K` 和 `\mathrm{f}`，并求解这个线性系统。目前，我们先指出以下几个方面，它们表明这件事是有可能做到的。首先，矩阵 `K` 和向量 `\mathrm{f}` 可以写成对各个单元求和的形式，

.. math::
   K_{ij} = \sum_{K\in\mathcal{T}}\int_K \nabla \phi_i\cdot\nabla \phi_j \, d x,
   
   \mathrm{where}\,f_i = \sum_{K\in\mathcal{T}}\int_K \phi_i f \, d x.

`K_{ij}` 的求和式中，每一项的被积函数都由多项式构成（实际上，在这个特定例子中它们是常数；不过我们很快就会讨论使用更高次多项式的有限元空间）。因此，我们从介绍计算机实现入手，先讲如何用求积公式计算三角形上的多项式积分。这个思路也将帮助我们高效地构造在求积点处计算的多项式导数。此外，我们很快会构造一个插值算子 `\mathcal{I}`，使得 `\mathcal{I}_f\in V_h`。如果在上述近似中用 `\mathcal{I}_f` 代替 `f`，那么也可以通过求积公式计算 `f_i`。

此外，矩阵 `K` 非常稀疏，因为在大多数三角形上，`\phi_i` 和 `\phi_j` 至少有一个为零。任何高效的实现都必须利用这一点，避免计算结果为零的积分。这引出了全局组装的概念：遍历各个单元，只计算该单元对 `K` 的非零贡献。最后，由于 `K` 是稀疏矩阵，求解这个线性系统时应使用能够利用稀疏性的数值线性代数算法。

介绍了计算实现中的主要难点之后，我们现在转而定义并讨论范围更广的有限元空间。

