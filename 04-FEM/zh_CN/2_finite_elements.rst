.. default-role:: math

.. _secfinitelement:

有限元的构造
============================

.. only:: html

    .. dropdown:: 此处提供以下内容的视频录像。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495194208"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=2de78b50-5995-43b4-aef5-ac9f00e100b9>`__

有限元方法的核心，是在各个单元上表示有限维函数空间。这一概念由 :cite:`Ciarlet2002` 加以形式化：

.. _def-ciarlet:

.. proof:definition:: 

   *有限元*是一个三元组 `(K, P, N)`，其中 `K` 是一个单元，`P` 是由函数 `K\rightarrow\mathbb{R}^n` 组成的空间，而 `N`（即*节点*集）是 `P^*` 的一组基。`P^*` 是 `P` 的`对偶空间 <http://mathworld.wolfram.com/DualVectorSpace.html>`__。

注意，这个定义包含 `P^*` 的一组基，却不包含 `P` 的一组基。事实证明，先指定一个单元的节点集，再由此导出 `P` 的一组合适基，是最方便的做法。具体来说：

.. _nodalbasis:

.. proof:definition::

   设 `N = \{\phi^*_j\}` 是 `P^*` 的一组基。`P` 的一组*节点基* `\{\phi_i\}` 是满足下列性质的 `P` 的一组基：`\phi^*_j(\phi_i) = \delta_{ij}`。

一个例子
----------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495194350"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=7b99c0c7-a6df-4b3d-b574-ac9f00e0075c>`__

为了说明如何构造节点基，我们来考虑三角形上的线性多项式。首先需要定义参考单元。显而易见的选择是顶点为 `\{(0,0), (1,0), (0,1)\}` 的三角形。

这个函数空间中的函数具有 `a + bx + cy` 的形式。因此，函数空间有三个未知参数，其基（以及对偶基）也各有三个元素。为了保证单元之间的连续性，我们需要采用的对偶基是对函数在各单元顶点处取值。也就是说：

.. math::
  :label:

  \phi^*_0(f) = f\left((0,0)\right)

  \phi^*_1(f) = f\left((1,0)\right)

  \phi^*_2(f) = f\left((0,1)\right)

我们知道 `\phi_i((x,y))` 具有 `a_i + b_ix + c_iy` 的形式，因此现在可以利用节点基的定义确定未知系数：

.. math::
  :label:

  \begin{pmatrix}
  \phi^*_0(\phi_i)\\
  \phi^*_1(\phi_i)\\
  \phi^*_2(\phi_i)
  \end{pmatrix}
  =
  \begin{pmatrix}
  \delta_{i,0}\\
  \delta_{i,1}\\
  \delta_{i,2}
  \end{pmatrix}

对于 `\phi_0`，有：

.. math::
  :label: phimat

  \begin{pmatrix}
  \phi^*_0(\phi_0)\\
  \phi^*_1(\phi_0)\\
  \phi^*_2(\phi_0)
  \end{pmatrix}
  =
  \begin{pmatrix}
  \phi_0((0,0))\\
  \phi_0((1,0))\\
  \phi_0((0,1))\\
  \end{pmatrix}
  =
  \begin{pmatrix}
  a_0 + b_0(0) + c_0(0)\\
  a_0 + b_0(1) + c_0(0)\\
  a_0 + b_0(0) + c_0(1)\\
  \end{pmatrix}
  =
  \begin{bmatrix}
  1 & 0 & 0\\
  1 & 1 & 0\\
  1 & 0 & 1\\
  \end{bmatrix}
  \begin{bmatrix}
  a_0\\
  b_0\\
  c_0\\
  \end{bmatrix}
  = 
  \begin{bmatrix}
  1 \\
  0 \\
  0
  \end{bmatrix}

解得 `\phi_0 = 1 - x - y`。我们可以将所有基函数对应的方程写成一个矩阵方程：

.. math::
  :label: phimat2

  \begin{bmatrix}
  1 & 0 & 0\\
  1 & 1 & 0\\
  1 & 0 & 1\\
  \end{bmatrix}
  \begin{bmatrix}
  a_0 & a_1 & a_2\\
  b_0 & b_1 & b_2\\
  c_0 & c_1 & c_2\\
  \end{bmatrix}
  =
  \begin{bmatrix}
  1 & 0 & 0\\
  0 & 1 & 0\\
  0 & 0 & 1
  \end{bmatrix}

由此可得整组基为：

.. math::
   :label:

   \phi_0 = 1 - x - y
   
   \phi_1 = x

   \phi_2 = y


节点的类型
-------------

我们刚刚介绍了通过在给定点处取函数值来定义的节点。其他形式的泛函也适合作为有限元节点。例如，可以取函数在单元或某个子实体上的积分，也可以取函数在某点处的梯度。对于某些向量值函数空间，节点可以由函数在单元边界某点处沿法向或切向的分量值给出。

本课程只讨论点值节点。其他几种节点形式的实现见 :cite:`Kirby2004`。

拉格朗日元的节点
--------------------------

.. .. only:: html

..     .. dropdown:: 以下内容的视频录像可在此处观看。

..         .. container:: vimeo

..             .. raw:: html

..                 <iframe src="https://player.vimeo.com/video/495194534"
..                 frameborder="0" allow="autoplay; fullscreen"
..                 allowfullscreen></iframe>

..         帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=d845a6c8-017b-4b50-92f0-ac9f00e00796>`__

`d` 维空间中 `p` 次多项式的系数个数为组合数 `\binom{p+d}{d}`。最简单的节点选取方式，就是在参考单元上布置一个规则网格。鉴于二项式系数与 `帕斯卡三角形 <http://mathworld.wolfram.com/PascalsTriangle.html>`__ 之间的经典关系（以及三项式系数与帕斯卡金字塔之间的关系），这种布置恰好给出正确数量的节点也就不足为奇了。

三角形上次数为 `p` 的等距点集如下：

.. math::
   :label: lattice

   \left\{\left(\frac{i}{p}, \frac{j}{p}\right)\middle| 0 \leq i+j \leq p\right\}
  
采用这组节点的有限元称为*等距 Lagrange 元*，在阶数相对较低的计算中最为常用。

虽然这种节点编号方式最容易构造，但在 :numref:`secfunctionspaces` 中构造整个计算网格上的有限元空间时，按拓扑顺序为节点编号会方便得多。也就是说，先为与顶点关联的节点编号，再为与边关联的节点编号，最后在二维情形下为与单元关联的节点编号。考虑有限元空间的连续性时，我们会看到，与边关联的节点必须按边的定向顺序编号。也就是说，沿箭头方向移动时，节点编号逐渐增大。在二维情形下，单元内部节点的编号顺序可以任意选取。

.. _figlagrange-nodes:

.. figure:: lagrange_nodes.*
   :width: 70%

   三角形上 1、2、3 阶等距 Lagrange 元的节点编号。黑色节点与顶点关联，红色节点与边关联，蓝色节点与单元（面）关联。注意，边上节点的编号顺序与 :numref:`figreferenceentities` 中边的编号顺序一致。

.. note::

   阶数较高时，等距 Lagrange 基的条件较差，并会在解中产生不必要的振荡。不过，本课程中使用 Lagrange 元已经足够。

.. _ex-lagrange-points:

.. proof:exercise::
   
   实现
   :func:`~fe_utils.finite_elements.lagrange_points`。请确保你的算法也能处理一维单元。代码的一些基本测试见
   ``test/test_02_lagrange_points.py``。你也可以通过运行以下命令，在三角形上测试你的 Lagrange 点:: 

     plot_lagrange_points degree
   
   其中，:data:`degree` 是要绘制的点的次数。

.. note::

   代码不应需要针对不同维数的单元作特殊处理：同一段代码应能生成区间和三角形上的点。

.. _sec-vandermonde:

求解基函数
---------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495194663"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=0a419515-add2-4ea0-a39c-ac9f00e007ff>`__

:eq:`phimat` 中的矩阵是一个*广义范德蒙德矩阵* [#vandermonde]_。给定一组点 `(x_i,y_i) \in \mathbb{R}^2, 0\leq i< m`，相应的 `n` 次广义范德蒙德矩阵定义为：

.. math::
    :label: Vandermonde

    \mathrm{V} = 
    \begin{bmatrix}
    1 & x_0 & y_0 & x_0^2 & x_0y_0 & y_0^2 & \ldots & x_0^n & x_0^{n-1}y_0 & \ldots & x_0y_0^{n-1} & y_0^n \\
    1 & x_1 & y_1 & x_1^2 & x_1y_1 & y_1^2 & \ldots & x_1^n & x_1^{n-1}y_1 & \ldots & x_1y_1^{n-1} & y_1^n \\
    \vdots \\
    1 & x_m & y_m & x_m^2 & x_my_m & y_m^2 & \ldots & x_m^n & x_m^{n-1}y_m & \ldots & x_my_m^{n-1} & y_m^n \\
    \end{bmatrix}

如果我们针对有限元的节点构造范德蒙德矩阵，那么完整基函数组的多项式系数满足：

.. math::
   :label: vdm-equation

   \mathrm{V}\mathrm{C} = \mathrm{I}

其中，`C` 的第 `j` 列包含与第 `j` 个节点对应的基函数的多项式系数。要使:eq:`vdm-equation`适定，节点数必须等于 `n` 次多项式的系数个数。若满足这一条件，则可立即得到：

.. math::
   :label: coef-definition
   
   \mathrm{C} = \mathrm{V}^{-1}

构造一维或三维单元的基函数时，也采用相同的步骤。不同之处在于，必须修改范德蒙德矩阵：一维情形要去掉 `y` 的幂，三维情形则要加入 `z` 的幂。 

.. note::

   这里我们用单项式基表示多项式空间：任意多项式都可以写成单项式（如 `x`、`xy` 或 `x^2`）的线性组合。阶数越高，这个基的条件数就越差，因此构造范德蒙德矩阵时，采用其他基可能更有利。相关示例见 :cite:`Kirby2004`。

.. _ex-vandermonde:

.. proof:exercise::

   使用 :eq:`Vandermonde` 实现
   :func:`~fe_utils.finite_elements.vandermonde_matrix`。仔细考虑如何遍历每一行，以构造正确的 `x` 和 `y` 的幂。本练习中请忽略 ``grad`` 参数。

   此函数的测试位于 ``test/test_03_vandermonde_matrix.py``

.. hint::

   可以使用 numpy 数组运算一次性构造矩阵的整列。 
 

用 Python 实现有限元
--------------------------------------

.. only:: html

    .. dropdown:: 此处提供了以下内容的视频录像。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495194889"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

帝国理工学院的学生也可以在 Panopto 上`观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=9e0ed94f-2a1f-4b7d-8be6-ac9f00e007ce>`__

:ref:`Ciarlet 三元组 <def-ciarlet>` `(K, P, N)` 也为实现与有限元对应的软件对象提供了很好的抽象。在这里，`K` 将是一个 :class:`~fe_utils.reference_elements.ReferenceCell`。本课程只实现由完整多项式空间组成的有限元空间，因此我们用空间中多项式的最高次数来指定 `P`。由于我们只处理点求值节点，因此可以用一组点来表示 `N`，这些点就是需要进行求值的位置。

.. _ex-finite-element:

.. proof:exercise::

   完成 :class:`~fe_utils.finite_elements.FiniteElement` 的
   :meth:`__init__` 方法的其余部分。你需要为这些节点构造范德蒙德矩阵，并将其求逆，以得到基函数的系数。将这些系数存储在
   ``self.basis_coefs`` 中。

   ``test/test_04_init_finite_element.py`` 中包含一些用于测试你的实现的基本测试。

.. hint::
   可以使用 :func:`numpy.linalg.inv` 函数对矩阵求逆。


拉格朗日元的实现
----------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录像见此处。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495195941"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以在 Panopto 上`观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=d78e85a7-fa59-433c-ac4c-ac9f00e02668>`__

:class:`~fe_utils.finite_elements.FiniteElement` 类实现了通用有限元对象，前提是我们已提供单元、多项式、次数和节点。
:class:`~fe_utils.finite_elements.LagrangeElement` 类是
:class:`~fe_utils.finite_elements.FiniteElement` 的`子类
<https://docs.python.org/3/tutorial/classes.html#inheritance>`__，用于实现等距拉格朗日元这一特例。

.. _ex-lagrange-element:

.. proof:exercise::

   实现 :class:`~fe_utils.finite_elements.LagrangeElement` 的
   :meth:`__init__` 方法。使用
   :func:`~fe_utils.finite_elements.lagrange_points` 获取节点。本练习中可以忽略
   ``entity_nodes`` 参数。

   在下一个练习中实现
   :meth:`~fe_utils.finite_elements.FiniteElement.tabulate` **之后**，
   可以使用 ``plot_lagrange_basis_functions`` 可视化拉格朗日基函数。

基函数制表
--------------------------

.. only:: html

    .. dropdown:: 以下内容的录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495447930"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以在 `Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=7126cc73-ff67-48a0-b84b-aca000b63478>`__

有限元方法中的一项核心操作，是对含有有限元空间中函数的表达式进行积分。这通常通过 :doc:`数值求积
<1_quadrature>` 实现。因此，我们需要能够在一组求积点处计算基函数的值。将一组基函数在一组点处求值的操作称为*制表*。

回忆一下，基函数的系数是相对于 :eq:`coef-definition` 中的单项式基定义的。因此，要在一组给定点上列表求值基函数，就需要在这些点上计算单项式基。换句话说，需要在求积点处计算范德蒙德矩阵。设有一组点 `\{X_i\}` 和一组基函数 `\{\phi_j\}`，它们相对于单项式基的系数组成矩阵 `C`。那么，列表求值矩阵为：

.. math::
   :label:

      T_{ij} = \phi_j(X_i) = \sum_b V(X_i)_b C_{bj} = (V(X_:) \cdot C)_{ij}

.. _ex-tabulate:

.. proof:exercise::
   
   实现 :meth:`~fe_utils.finite_elements.FiniteElement.tabulate`。
   可以利用范德蒙德矩阵计算多项式项，再将结果与基函数系数矩阵相乘。该方法最多应包含两行可执行代码。在本练习中，请忽略 ``grad`` 参数。

   测试文件 ``test/test_05_tabulate.py`` 会检查：对有限元节点进行列表求值时，是否得到单位矩阵。

基函数的梯度
------------

.. only:: html

    .. dropdown:: 此处提供了以下内容的视频录制。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495196047"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=45826405-6d18-45d9-a935-ac9f00e04883>`__

定义在单个有限元上的函数 `f` 可用基函数 `\{\phi_i\}` 的加权和表示：

.. math::
   :label:

   f = \sum_i f_i\phi_i

为了能够表示并求解偏微分方程，我们自然还需要包含导数的项。由于系数 `f_i` 在空间上为常数，微分算子可以移到基函数上作用：

.. math::
   :label:

   \nabla f  = \sum_i f_i\nabla\phi_i

这意味着我们需要能够在求积点处计算基函数的梯度。再回顾一下，基函数的取值是通过将相关点处的范德蒙德矩阵与基函数系数矩阵相乘得到的。因此：

.. math::
   :label:

      \nabla\phi(X) = \nabla\left( V(X) \cdot C \right) = \left(\nabla V(X)\right) \cdot C

最后一步成立，是因为 `C` 与 `X` 无关，因此可以移到 `\nabla` 的外面。由此可知，要计算有限元场中某个函数的梯度，只需计算范德蒙德矩阵的梯度。

.. proof:exercise::
   
   扩展 :meth:`~fe_utils.finite_elements.vandermonde_matrix`，使其在
   ``grad`` 设为 ``True`` 时返回一个三阶广义范德蒙德张量，其各个下标分别表示点、单项式基函数
   和梯度分量。也就是说：

   .. math::
      :label:

         \nabla V_{ijk} = \frac{\partial V_j(X_i)}{\partial x_k}

   换句话说，`V` 中的每个元素都替换为相应多项式项的梯度向量。
   例如，元素 `x^2y^3` 应替换为向量 `[ 2xy^3, 3x^2y^2 ]`。

   ``test/test_06_vandermonde_matrix_grad.py`` 文件中包含对此扩展的测试。你还应确保仍能通过
   ``test/test_03_vandermonde_matrix.py`` 中的测试。

.. hint:: 

   numpy 数组的 :meth:`~numpy.ndarray.transpose` 方法支持广义转置，可以交换任意维度。

.. hint::

   至少有一种自然的实现方式会导致广义范德蒙德矩阵中出现大量 :data:`nan` 值。遇到这种情况时，可以考虑使用
   :func:`numpy.nan_to_num`。

.. proof:exercise::

   扩展 :meth:`~fe_utils.finite_elements.FiniteElement.tabulate`，将 ``grad`` 参数传递给
   :meth:`~fe_utils.finite_elements.vandermonde_matrix`。然后
   推广 :meth:`~fe_utils.finite_elements.FiniteElement.tabulate` 中的矩阵乘法，使该函数在 ``grad`` 为 true 时返回一个三阶张量：

   .. math::
      :label:

      \mathrm{T}_{ijk} = \nabla(\phi_j(X_i))\cdot \mathbf{e}_k

   其中 `\mathbf{e}_0\ldots\mathbf{e}_{\dim -1}` 是参考单元上的坐标基。

   ``test/test_07_tabulate_grad.py`` 脚本会测试这一扩展。再
   次确认 ``test/test_05_tabulate.py`` 仍能通过。

.. only:: html

    .. dropdown:: 本练习的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495196228"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=5666bc7b-db54-4acd-a711-ac9f00e064c1>`__

.. hint::

   :func:`numpy.einsum` 函数使用`爱因斯坦求和记号
   <http://mathworld.wolfram.com/EinsteinSummation.html>`__ 实现广义张量
   缩并。例如::

     A = numpy.einsum("ijk,jl->ilk", T, C)

   等价于 `A_{ilk} = \sum_j T_{ijk} C_{jl}`。

将函数插值到有限元节点上
---------------------------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495445487"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=6f7d5b2f-4995-4cd2-9d38-ac9f00e0a666>`__

再一次回顾，单个有限元上的函数可以表示为：

.. math::
   :label:

   f = \sum_i f_i\phi_i

由于 `\{\phi_i\}` 是节点基，因此可立即得到：

.. math::
   :label:
   
   f_i = \phi_i^*(f)

其中，`\phi_i^*` 是与基函数 `\phi_i` 关联的节点。我们这里只考虑由函数在某点处取值定义的节点，因此有：

.. math::
   :label:

   f_i = f(X_i)

其中，`X_i` 是与第 `i` 个节点关联的点。

.. _ex-interpolate:

.. proof:exercise::

   实现 :meth:`~fe_utils.finite_elements.FiniteElement.interpolate`。

完成后，你可以使用提供的脚本，将所选函数插值到你能够构造的任意有限元上，并绘制结果::

  plot_interpolate_lagrange "sin(2*pi*x[0])" 2 5

.. hint::

   可以通过以下命令查看此函数参数的说明::
      
     plot_interpolate_lagrange -h

.. rubric:: 脚注

.. [#vandermonde] `范德蒙德矩阵
                  <http://mathworld.wolfram.com/VandermondeMatrix.html>`__
                  是广义范德蒙矩阵在一维情形下的特例。
