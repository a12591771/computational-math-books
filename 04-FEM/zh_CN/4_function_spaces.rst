.. default-role:: math

.. _secfunctionspaces:

函数空间：将数据与网格关联
=============================================

在网格上构造有限元空间的方法是：为网格的每个单元关联一个有限元。我们把这个有限元空间的基函数称为*全局*基函数，把有限元自身的基函数称为*局部*基函数。通过将有限元的节点（因而也就是局部基函数）与网格的拓扑实体关联起来，我们可以确定有限元与网格中各单元之间的关系。这个过程分为两步。首先，将有限元的节点与参考单元的局部拓扑实体关联起来。这通常称为*局部编号*。然后，为每个全局网格实体分配相应数量的自由度（即基函数个数）。这就是*全局编号*。

局部编号与连续性
------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495269291"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=69f99985-13ba-4151-8e5a-ac9f01303711>`__

哪些节点应当与哪些拓扑实体关联？答案取决于相邻单元之间所要求的连续性。位于单元边界上的拓扑实体（在一维中是顶点，在二维中是顶点和边，在三维中是顶点、边和面）所关联的节点由多个单元共享。因此，与单元边界上的节点关联的基函数，在共享该边界的单元之间连续。  

对于拉格朗日有限元族，我们要求全局 `C_0`
连续性。这意味着基函数处处连续。由此，基函数与局部拓扑实体的关联方式需要满足以下条件：

顶点
  在函数顶点处，只要要求每个网格顶点都关联一个节点，就能保证连续性。因此，与该节点关联的基函数是连续的。由于我们使用节点基，其他所有基函数在该顶点处都为零，所以全局函数空间在此处连续。

边
  当有限元空间的维数至少为 2 时，我们需要确保沿边连续。将一个 `d` 维单元上的 `p` 次多项式限制到该单元的一条边上，得到的是一个一维 `p` 次多项式。要完全确定这个多项式，需要 `p+1` 个节点。不过，边的两个顶点已经各关联了一个节点，因此还需在边上关联 `p-1` 个节点。 

面
  对于三维（四面体）单元，基函数还必须跨面连续。为此，面上必须有足够多的节点，以完全确定一个二维 `p` 次多项式。不过，面的顶点和边已经关联了节点，因此面本身实际需要关联的节点数，等于在二维中表示一个 `p-2` 次多项式所需的节点数，即组合数 `\binom{p-1}{2}`。

这一规律更普遍地成立：对于 `C_0` 函数空间，必须与维数为 `d` 的局部拓扑实体关联的节点数为 `\binom{p-1}{d}`。

:numref:`figlagrange-nodes-association` 展示了三角形拉格朗日有限元中节点与参考实体的关联关系。

.. _figlagrange-nodes-association:

.. figure:: lagrange_nodes.*
   :width: 70%

   三角形上次数为 1、2 和 3 的等距拉格朗日有限元中，节点与参考实体的关联关系。黑色节点与顶点关联，红色节点与边关联，蓝色节点与单元（面）关联。此图与 :numref:`figlagrange-nodes` 相同。
   
实现局部编号
----------------------------

.. only:: html

    .. dropdown:: 此处可观看以下内容的视频录制。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495269640"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=ea5c76aa-db4c-45b8-a0f9-ac9f01303687>`__

可以在 :class:`~fe_utils.finite_elements.FiniteElement` 类中添加一个数据结构来实现局部编号。该结构必须记录与每个局部实体关联的局部节点。可以用字典嵌套字典的结构来实现。例如，采用 :numref:`figlagrange-nodes` 中的节点局部编号，三角形上三次等距拉格朗日有限元的 ``entity_node`` 字典如下::

  entity_node = {0: {0: [0],
                     1: [1],
                     2: [2]},
                 1: {0: [3, 4],
                     1: [5, 6],
                     2: [7, 8]},
                 2: {0: [9]}}

注意，每个列表中节点的顺序很重要：必须始终与相应实体的定向保持一致，才能让所有共享该实体的单元对节点的理解一致。在这个例子中，边上的节点按各边定向所指示的顺序排列。 

.. .. only:: html

..   以下动画演示了 ``entity_node`` 字典的构造过程。
          
..   .. container:: youtube

..     .. youtube:: dTWoTjARi2w?modestbranding=1;controls=0;rel=0
..        :width: 100%

.. _ex-local:

.. proof:exercise::

   扩展 :class:`~fe_utils.finite_elements.LagrangeElement` 的
   :meth:`__init__` 方法，使其将正确的 ``entity_node`` 字典传递给
   它所创建的 :class:`~fe_utils.finite_elements.FiniteElement`。

   ``test/test_08_entity_nodes.py`` 脚本会测试此功能。

.. .. hint::

..    你可以推导出生成节点索引正确的 ``entity_nodes`` 的算法，也可以修改
..    :func:`~fe_utils.finite_elements.lagrange_points`，使其按实体顺序生成节点，
..    从而简化 ``entity_nodes`` 的构造。

..    你可能会发现 :class:`~fe_utils.reference_elements.ReferenceCell`
..    类的 :meth:`~fe_utils.reference_elements.ReferenceCell.point_in_entity`
..    方法很有用。

全局编号
--------

.. only:: html

    .. dropdown:: 此处可观看以下内容的视频录像。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495269832"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=930f2ddb-fe7b-4286-b82b-ac9f013036e5>`__

给定一个网格和一个有限元，全局编号任务是为每个全局实体唯一分配适当数量的全局节点编号。一种全局编号方案 [#globalnumbering]_ 是：按实体维数递增的顺序分配全局编号，并在每个维数内按各全局拓扑实体的索引顺序分配。于是，与实体 `(d, i)` 关联的第一个全局节点编号为：

.. math::
   :label:
   
   G(d, i) = \left(\sum_{\delta < d} N_\delta E_\delta\right) + iN_d

其中，`N_d` 是该有限元与一个维数为 `d` 的实体关联的节点数，`E_d` 是网格中维数为 `d` 的实体数。因此，与实体 `(d, i)` 关联的全部节点编号为：

.. math::
   :label:

   [G(d, i), \ldots, G(d,i) + N_d - 1]

.. _cell-node:

单元—节点映射
-----------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495271441"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=bddd29be-60eb-43f3-b487-ac9f013036b7>`__

我们构造有限元空间，主要是为了求解有限元问题。因此，首先需要支持的操作是：对网格上的数学表达式积分，其中表达式涉及有限元空间中的函数。具体做法是依次在每个单元上积分，再对所有单元的积分求和。因此，我们需要的一项关键操作是找出与给定单元关联的节点。

在有限元软件中，通常会显式存储从单元到相邻节点的映射，并将其表示为一个二维数组：每行对应一个单元，每列对应一个局部节点编号。该映射的条目取值如下：

.. math::
   :label: eqcellnode

   M[c, e(\delta, \epsilon)] = [G(\delta, i), \ldots, G(\delta,i) + N_\delta - 1] \qquad\forall 0\leq\delta\leq\dim(c), \forall 0\leq\epsilon < \hat{E}_\delta

其中：

.. math::
   :label:

   i = \operatorname{Adj}_{\dim(c), \delta}[c, \epsilon],

`e(\delta, \epsilon)` 是该有限元在 `(\delta, \epsilon)` 局部实体上的局部实体—节点列表，
`\operatorname{Adj}` 的含义见 :ref:`secadjacency` 下的说明，
`\hat{E}_\delta` 是每个单元中维数为 `\delta` 的实体数，`G` 和 `N` 的含义同上。该算法只需对邻接关系作一个简单扩展：

.. math::
   :label:

   \operatorname{Adj}_{\dim(c),\dim(c)}[c, 0] = c

.. hint::
   
   注意，在 :eq:`eqcellnode` 中，对每个 `\delta` 和 `\epsilon` 的取值，`e(\delta, \epsilon)` 都是一个索引向量。因此，对于每个 `\delta` 和 `\epsilon`，该方程会为 `M` 的第 `c` 行中零个、一个或多个已定义条目赋值。
   
在 Python 中实现函数空间
--------------------------------------

.. only:: html

    .. dropdown:: 以下内容的录像见此处。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495272295"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=55f96f95-c934-4756-b75e-ac9f01305188>`__

如上所述，有限元空间由一个网格和一个有限元构成，并以某种形式包含节点的全局编号。

.. _ex-function-space:

.. proof:exercise::
   
   实现 :class:`fe_utils.function_spaces.FunctionSpace` 的
   :meth:`__init__` 方法。关键操作是根据 :eq:`eqcellnode` 设置
   :attr:`~fe_utils.function_spaces.FunctionSpace.cell_nodes`。

   你可以用 ``plot_function_space_nodes`` 脚本绘制所创建的编号。和往常一样，运行脚本时加上 ``-h`` 选项，即可查看所需参数。

.. hint::

   :eq:`eqcellnode` 中的许多项都已在 :mod:`fe_utils` 的对象中实现。例如：

   * `\operatorname{Adj}_{\dim(c), \delta}` 由
     :class:`~fe_utils.mesh.Mesh` 的
     :meth:`~fe_utils.mesh.Mesh.adjacency` 方法实现。

   * `e(\delta, \epsilon)` 对应
     :data:`~fe_utils.finite_elements.FiniteElement.entity_nodes`。注意，这里每个索引都需要单独使用一对方括号：

           element.entity_nodes[delta][epsilon]

.. hint::

   :attr:`~fe_utils.function_spaces.FunctionSpace.cell_nodes` 的元素必须是整数。如果你使用 :func:`numpy.zeros` 创建矩阵，再向其中填入数值，就必须显式指定矩阵的数据类型为整数。可以向 :func:`numpy.zeros` 传入 ``dtype`` 参数来指定。例如：``numpy.zeros((nrows, ncols), dtype=int)``。

.. rubric:: 脚注

.. [#globalnumbering]  全局编号有许多种正确方案。这里介绍的方案简单且正确，但从所得数据的内存布局来看，并非最优。