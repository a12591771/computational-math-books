.. default-role:: math

网格
======

.. only:: html

    .. dropdown:: 以下材料的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495204015"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=6965d603-79d9-43be-a9e6-ac9f00eb4b73>`__

采用有限元方法时，我们用网格表示要求解偏微分方程的区域。要处理网格，我们需要对网格有一个较为正式的数学定义。这里采用的网格概念大致基于 :cite:`Logg2009`，也是有限元方法中常见的网格表示方式。

网格实体
-------------

与单元类似，网格由*拓扑实体*组成，例如顶点、边、多边形和多面体。不同之处在于，网格由多个单元组成，并包含相应数量的低维实体。

.. proof:definition:: 

   网格的*（拓扑）维数*是网格中所有拓扑实体的最高维数。

本课程不讨论浸入高维空间的流形网格（例如浸入 `\mathbb{R}^3` 的球面），因此网格的拓扑维数总是与所在空间的几何维数相同。为简便起见，我们将其简称为网格的*维数*。

网格实体的编号方式与单元实体类似，不同的是，索引遍历网格中该维数的所有实体。例如，实体 `(0, 10)` 是编号为 10 的顶点，实体 `(1, 10)` 是编号为 10 的边。:numref:`figmesh` 展示了一个标注了拓扑实体的网格示例。

.. _figmesh:

.. figure:: mesh.*
   :width: 80%

   三角形网格及其拓扑实体的标号：顶点（黑色）、边（红色）和单元（蓝色）。

邻接关系
---------

.. only:: html

    .. dropdown:: 以下内容的视频录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495204218"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e524a811-b08b-4379-b821-ac9f00eb4b0e>`__

为了实现有限元方法，我们需要在单元上对函数积分，这就要求我们知道哪些基函数在给定单元上非零。对于有限元方法所用的函数空间，这些基函数对应的节点位于与该单元邻接的拓扑实体上，也就是构成该单元的顶点、边和（在三维中）面，以及单元本身。因此，网格的一项作用是提供查询功能，以便找出与给定单元邻接的低维网格实体。

.. proof:definition::

   给定网格 `M`。对于每个 `\dim(M) \geq d_1 > d_2 \geq 0`，
   *邻接*函数
   `\operatorname{Adj}_{d_1,d_2}:\, \mathbb{N}\rightarrow \mathbb{N}^k` 
   定义如下：

   .. math::

      \operatorname{Adj}_{d_1,d_2}(i) = (i_0, \ldots i_k)

   其中 `(d_1, i)` 是一个拓扑实体，`(d_2, i_0), \ldots, (d_2, i_k)` 是与之邻接的 `d_2` 维拓扑实体，且按相应参考单元中的顺序编号。如果网格中的所有单元拓扑相同，那么对每一对 `(d_1, d_2)`，`k` 都是固定的。实体 `(d_1, i)` 的定向与 `d_1` 维参考单元之间的对应关系，通过规定顶点按升序编号来确定 [#simplexnumbering]_。也就是说，对于任意实体 `(d_1, i)`：
   
   .. math::

    (i_0, \ldots i_k) = \operatorname{Adj}_{d_1,0}(i) \quad \Longrightarrow \quad i_0 < \ldots <i_k

   按照这一约定，一个单元所包含的所有实体，其全局定向也与局部定向一致。
   
.. proof:example::

   在:numref:`figmesh`所示的网格中：
   
   .. math::

      \operatorname{Adj}_{2,0}(3) = (1,5,8).

   换句话说，顶点 1、5 和 8 都与单元 3 相邻。同样：

   .. math::

      \operatorname{Adj}_{2,1}(3) = (11,5,9).
   
   边 11、5 和 9 分别是单元 3 的局部边 0、1 和 2。

网格几何
-------------

.. only:: html

    .. dropdown:: 以下内容的视频录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495204381"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=aa4f119b-c23e-487d-aa38-ac9f00eb4ae0>`__

到目前为止，我们讨论的网格特征都只是拓扑特征：它们描述拓扑实体之间的邻接关系，却没有说明这些实体在空间中的位置。只要我们考虑的网格中单元边都是直线（即不是曲线），就可以只记录顶点的坐标来表示网格几何。较高维实体的位置则由其组成顶点的位置插值得到。后面我们会看到，这等价于在向量值分片线性有限元空间中表示几何。


Python 中的网格实现
-------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495204532"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=8cc7003a-5e13-4be3-b853-ac9f00eb4b40>`__

:class:`~fe_utils.mesh.Mesh` 类实现了一维和二维网格对象。给定组成每个单元的顶点列表后，它会构造其余的邻接函数，并记录顶点坐标。

:class:`~fe_utils.mesh.UnitSquareMesh` 类创建一个 :class:`~fe_utils.mesh.Mesh` 对象，对应于单位正方形的规则三角网格。类似地，:class:`~fe_utils.mesh.UnitIntervalMesh` 类也能为单位一维网格完成相应的（相当简单的）工作。

你可以使用 ``plot_mesh`` 脚本查看这些网格中网格实体的编号。运行::

  plot_mesh -h

查看使用说明。


.. rubric:: 脚注

.. [#simplexnumbering] 这里采用的编号约定非常方便，但只适用于由单纯形（顶点、区间、三角形和四面体）组成的网格。若要支持四边形网格，则需要采用更复杂的约定。
