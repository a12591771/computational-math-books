.. default-role:: math

.. _secfunctions:

有限元空间中的函数
==================

回顾一下，有限元空间中的函数一般具有如下形式：

.. math::
   :label: function
   
   f(x) = \sum_i f_i \phi_i(x)

其中，`\phi_i(x)` 现在是全局基函数，它们由 :ref:`有限元 <secfinitelement>` 中定义的局部基函数拼接而成。

有限元空间中函数的 Python 实现
-------------------------------------------------------------

.. only:: html

    .. dropdown:: 此处提供以下内容的视频录像。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495447092"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=6e7570e9-cc2c-49d2-908b-aca000b63449>`__

:class:`~fe_utils.function_spaces.Function` 类提供了一种简单的函数存储实现。输入是一个 :class:`~fe_utils.function_spaces.FunctionSpace`，它定义了要使用的网格和有限元；:class:`~fe_utils.function_spaces.Function` 则为其添加一个自由度值数组，其中每个节点对应一个值。

将值插值到有限元空间中
-----------------------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495447659"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=6d13d669-dc8c-43d1-8aae-aca000b634ed>`__

设函数 `g(x): \mathbb{R}^n \rightarrow \mathbb{R}`，我们希望在某个有限元空间 `V` 中找一个函数 `f(x)` 来近似它。换句话说，我们要找出满足下式的 `f_i`：

.. math::
   :label:

   \sum_i f_i \phi_i(x) \approx g(x)

最简单的方法是将 `g(x)` *插值*到 `V` 中。换句话说，计算：

.. math::
   :label:

   f_i = n_i(g(x))

其中，`n_i` 是与 `\phi_i` 关联的节点，这里是在整个网格上（即*全局地*）考察。由于我们只关心点求值节点，这等价于：

.. math::
   :label:

   f_i = g(x_i)

其中，`x_i` 是定义节点 `n_i` 的点的坐标向量。这看起来很直接，但 `x_i` 是*全局*节点的位置；到目前为止，我们只在参考单元的*局部*坐标中定义了节点位置。

.. _coordinates:

参考空间与物理空间之间的坐标变换
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

我们把全局网格上的坐标称为*物理空间*坐标，把参考单元上的坐标称为*局部空间*坐标。我们用大小写区分局部对象与全局对象，因此局部坐标记为 `X`，全局坐标记为 `x`。关键在于，在每个单元内，全局坐标由单元顶点处的全局坐标值线性插值得到。换句话说，设 `\{\Psi_j\}` 为参考单元上线性拉格朗日元的局部基函数，`\hat{x}_j` 为单元 `c` 上对应的全局顶点位置，则：

.. math::
   :label: change

   x = \sum_j \hat{x}_j \Psi_j(X) \quad \forall x \in c.

请记住，我们已知节点的局部坐标，并且可以使用
:meth:`~fe_utils.finite_elements.FiniteElement.tabulate` 方法，计算有限元在给定点集上的所有基函数值。因此，写成：

.. math::
   :label: foo0

   A_{i,j} = \Psi_j(X_i)

其中 `\{X_i\}` 是有限元的局部节点，则对应的全局节点 `\{x_i\}` 为：

.. math::
   :label: foo1

   x = A\cdot \hat{x}

其中，`\hat{x}` 是一个 `(\dim+1, \dim)` 数组，每一行对应当前单元一个顶点的坐标。具体来说，`x` 是一个 `(\textrm{nodes}, \dim)` 数组，每一行是当前单元中一个节点的全局坐标。接下来，我们依次对 `x` 的每一行应用 `g()`，并将结果记录为该节点对应的 :class:`~fe_utils.function_spaces.Function` 值。

.. hint:: 

   细心的读者会发现，这个算法效率不高，因为位于单元边界上的节点，其函数值会被重复计算。通过一些繁琐的记录工作可以避免这种情况，但这里我们不作讨论。

查询单元坐标和值
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. only:: html

    .. dropdown:: 以下内容的视频讲解可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495715631"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=eb8b0e40-b476-4caa-a961-aca1009f6172>`__

上一节中，我们利用单元顶点的坐标求出了节点坐标，随后计算了这些点处的 :class:`~fe_utils.function_spaces.Function` 值。坐标保存在与 :class:`~fe_utils.mesh.Mesh` 关联的一个长列表中，而 :class:`~fe_utils.function_spaces.Function` 则包含一个由函数值组成的长列表。要访问这些值，我们需要使用*间接寻址*。下面用一些 Python 代码来说明这一点。

假设 ``f`` 是一个 :class:`~fe_utils.function_spaces.Function`。
为简洁起见，记 ``fs = f.function_space``，即与 ``f`` 关联的
:class:`~fe_utils.function_spaces.FunctionSpace`。现在，我们先定义一个一次元及其对应的
:class:`~fe_utils.function_spaces.FunctionSpace`::

  cg1 = fe_utils.LagrangeElement(fs.mesh.cell, 1)
  cg1fs = fe_utils.FunctionSpace(fs.mesh, cg1)

那么，单元 ``c`` 的顶点索引按一次拉格朗日元所需的顺序排列为::

  cg1fs.cell_nodes[c, :]

因此，单元 ``c`` 各顶点的坐标向量为::

  fs.mesh.vertex_coords[cg1fs.cell_nodes[c, :], :]

也就是说，我们利用 ``cg1fs.cell_nodes`` 数组查找相应的顶点坐标。用类似的方法，可以访问与单元 ``c`` 的节点关联的函数值::

  f.values[fs.cell_nodes[c, :]]

插值的 Python 实现
~~~~~~~~~~~~~~~~~~

.. only:: html

    .. dropdown:: 以下内容的录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495718032"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e74afdcc-7727-49cb-bf3d-aca100a2ec68>`__

结合坐标变换和适当的间接寻址，我们可以为
:class:`~fe_utils.function_spaces.Function` 类添加
:meth:`~fe_utils.function_spaces.Function.interpolate` 方法，将用户提供的函数插值到
:class:`~fe_utils.function_spaces.Function` 上。

.. proof:exercise::
   
   阅读并理解
   :meth:`~fe_utils.function_spaces.Function.interpolate` 方法。使用
   ``plot_sin_function``，研究在不同分辨率和多项式次数的有限元空间上对不同函数进行插值的效果。

.. hint::

   本练习不涉及实现工作，但实现积分时会用到
   :meth:`~fe_utils.function_spaces.Function.interpolate` 中的编程结构。

.. _integration:

积分
-----------

.. only:: html

    .. dropdown:: 可在此观看以下内容的视频录制。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495447232"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=4b2f4755-0682-4e36-ad3e-aca000b634b9>`__

现在我们来讲有限元方法的一项基本运算：在区域上对
:class:`~fe_utils.function_spaces.Function` 积分。完整的有限元方法实际上需要对未知的检验函数和试探函数表达式进行积分，但我们先从更简单的情形入手：在区域 `\Omega` 上对一个已知的
:class:`~fe_utils.function_spaces.Function` 积分：

.. math::
   :label:

   \int_\Omega f \mathrm{d} x \quad f \in V

其中，`\mathrm{d}x` 应理解为与定义域维数相匹配的体积测度，`V` 是定义在 `\Omega` 上的某个有限元空间。我们可以把这个积分写成对各个单元上的积分之和：

.. math::
   :label: integral_sum

   \int_\Omega f \mathrm{d} x = \sum_{c\in\Omega} \int_c f \mathrm{d} x.

因此，积分问题实际上已化为在每个单元上对 `f` 积分。在本模块的 :doc:`前一部分 <1_quadrature>` 中，我们实现了求积公式，可以在指定的参考单元上进行积分。只要能将任意单元 `c` 上的积分表示为参考单元 `c_0` 上的积分，问题就解决了。实际上，只需使用积分的变量替换公式即可：

.. math::
   :label:

   \int_{c} f(x) \mathrm{d} x = \int_{c_0} f(X) |J|\mathrm{d} X

其中，`|J|` 是雅可比矩阵行列式的绝对值。`J` 定义如下：

.. math::
   :label: jacobian_def 

   J_{\alpha\beta} = \frac{\partial x_\alpha}{\partial X_\beta}.

.. hint::

   通常，我们用希腊字母表示空间维度的指标，用罗马字母序列 `i,j,\ldots` 表示基函数指标。求积点的指标仍用 `q` 表示。

计算 :eq:`jacobian_def` 需要知道 `x` 关于 `X` 的表达式。幸运的是，:eq:`change` 恰好给出了这个表达式；按照有限元空间中函数求导的通常规则，可得：

.. math::
   :label: jacobian

   J_{\alpha\beta} = \sum_j (\tilde{x}_j)_\alpha \nabla_\beta\Psi_j(X)

其中，`\{\Psi_j\}` 再次表示一次拉格朗日基函数，`\{\tilde{x}_j\}` 是单元 `c` 对应顶点的坐标。:eq:`jacobian` 中出现了 `X`，这表明雅可比矩阵在参考单元上随位置变化。然而，由于 `\{\Psi_j\}` 是一次拉格朗日基函数，其梯度在单元上为常数，因此雅可比矩阵取自单元内哪个点都无关紧要。例如，可以在单元原点 `X=0` 处计算雅可比矩阵。

.. hint::

   使用边为曲线的单纯形网格，以及除最简单情形外的四边形或六面体网格时，坐标变换都不是仿射变换。在这种情况下，为了保持完整精度，必须在每个求积点计算雅可比矩阵。不过，非仿射坐标变换超出了本课程的范围。

在有限元基下表示函数
~~~~~~~~~~~~~~~~~~~

.. only:: html

    .. dropdown:: 以下内容的视频讲解可在此观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495444345"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=005f670f-28ac-47c3-9cf1-aca000b7133d>`__

设 `\{\Phi_i(X)\}` 是参考单元 `c_0` 上空间 `V` 的一个**局部**基。于是积分可写为：

.. math::
   :label:

   \int_c f(x)\mathrm{d}x  = \int_{c_0} \sum_i F(M(c,i))\,\Phi_i(X)\, |J|\,\mathrm{d} X

where `F` is the vector of global coefficient values of `f`, and `M` is :ref:`the cell node map <cell-node>`.

数值求积
~~~~~~~~

实际计算该积分时，将用到我们在 :doc:`前一节 <1_quadrature>` 讨论过的求积公式。设 `\{X_q\}, \{w_q\}` 是一个精度足够高、能够精确计算该积分的求积公式。那么：

.. math::
   :label: integration

   \int_c f(x)\mathrm{d}x  = \sum_q \sum_i F(M(c,i))\,\Phi_i(X_q)\, |J|\,w_q

实现积分
~~~~~~~~

.. proof:exercise::

   使用 :eq:`jacobian` 实现
   :class:`~fe_utils.mesh.Mesh` 的
   :meth:`~fe_utils.mesh.Mesh.jacobian` 方法。你可以使用 ``test/test_09_jacobian.py``
   测试实现结果。

.. hint::

   :eq:`jacobian` 中的 `\nabla_\beta\Psi_j(X)` 因子对网格中的每个单元都相同。你可以在 :class:`~fe_utils.mesh.Mesh` 的 :meth:`__init__` 方法中预先计算这一项，从而提高实现效率。

.. proof:exercise:: 

   使用 :eq:`integral_sum` 和 :eq:`integration` 实现
   :meth:`~fe_utils.function_spaces.Function.integrate`。
   你可以使用 ``test/test_10_integrate_function.py`` 测试实现结果。

.. hint::

   你的方法需要：

   #. 构造合适的 :class:`~fe_utils.quadrature.QuadratureRule`。
   #. 在每个求积点处调用 :meth:`~fe_utils.finite_elements.FiniteElement.tabulate`，计算基函数的值。
   #. 依次遍历每个单元。
   #. 构造该单元对应的 :meth:`~fe_utils.mesh.Mesh.jacobian`，并计算其行列式的绝对值（这里可以使用 :data:`numpy.absolute` 和 :func:`numpy.linalg.det`）。
   #. 沿正确的指标对已构造的所有数组求和，得到积分的一项贡献（这里可以使用 :func:`numpy.einsum`）。

.. hint::
   
   在实现 :meth:`~fe_utils.function_spaces.Function.integrate` 之前，不妨先往后读一读；:func:`~fe_utils.utils.errornorm` 函数与它非常相似，可以为你的实现提供有用的参考。