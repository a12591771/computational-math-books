.. default-role:: math

.. _secdirichlet:

=============================
狄利克雷边界条件
=============================

上一部分求解的亥姆霍兹问题采用齐次诺伊曼边界条件，也称为*自然边界条件*；只需消去表面积分项，就能实现这种边界条件。现在我们来考虑狄利克雷边界条件，也称为*本质边界条件*。我们不再求解之前的亥姆霍兹问题，而是考虑一个带齐次狄利克雷边界条件的泊松问题：在某个有限元空间 `V` 中求 `u`，使得

.. math::
   :label: poisson

   -\nabla^2 u = f

   u = 0  \textrm{ on }\Gamma 

为了实现狄利克雷边界条件，我们需要将 `V` 分解为两部分：

.. math::
   :label:

   V = V_0 \oplus V_\Gamma

其中，`V_\Gamma` 是由 `V` 的基函数中在 `\Gamma` 上不为零的那些函数张成的空间；`V_0` 则由其余基函数张成（也就是说，这些基函数在 `\Gamma` 上为零）。由于基函数具有节点性质，`V_\Gamma` 的基函数对应于 `\Gamma` 上的节点，而 `V_0` 的基函数则是其余所有基函数。

现在，我们写出 :eq:`poisson` 的弱形式：求 `u=u_0 + u_\Gamma`，其中 `u_0 \in V_0` 且 `u_\Gamma \in V_\Gamma`，使得

.. math::
   :label:

   \int_\Omega \nabla v_0 \cdot \nabla (u_0+u_\Gamma) \, \mathrm{d} x
   - \underbrace{\int_\Gamma v_0 \nabla (u_0+u_\Gamma) \cdot
   \mathbf{n}\, \mathrm{d} s}_{=0} = \int_\Omega v_0\, f\, \mathrm{d} x
   \qquad \forall v_0 \in V_0

   u_\Gamma = 0 \qquad \textrm{ on } \Gamma

这个方程有几点需要解释：

#. 我们只用 `V_0` 中的函数作检验函数。这是因为微分方程只需在区域内部成立；在区域边界上，只需满足边界条件。
#. 现在表面积分项消去了，因为 `v_0` 在整个边界上都为零。
#. 根据 `u_\Gamma` 的定义，实际上有 `u_\Gamma=0` 处处成立，因为 `V_\Gamma` 中的所有节点都位于边界上。

这意味着，弱形式实际上是：

.. math::
   :label: weakpoisson

   \int_\Omega \nabla v_0 \cdot \nabla u \, \mathrm{d} x
    = \int_\Omega v_0\, f\, \mathrm{d} x
   \qquad \forall v_0 \in V_0

   u_\Gamma = 0 


齐次狄利克雷条件的算法
-------------------------

齐次狄利克雷条件的实现其实相当直接。

#. 组装整个方程组时完全忽略狄利克雷条件。
   这样得到的全局矩阵和向量，在对应于 `V_0` 中测试函数的行上是正确的，但在 `V_\Gamma` 对应的行上不正确。
#. 将对应于边界节点的全局向量各行置为 0。
#. 将对应于边界节点的全局矩阵各行置为 0。
#. 将矩阵中对应于每个边界节点的行的对角元置为 1。

这样做会将方程组中不正确的边界行替换为方程 `u_i = 0`，其中 `i` 遍历所有边界节点编号。

.. hint::

   这种算法有一个不理想的副作用：它会使全局矩阵变得不对称。如果需要对称矩阵（例如，为了使用对称求解器），可以用前向代入将矩阵中的边界列置零，但这超出了本模块的讨论范围。

边界条件的实现
----------------

设：

.. math::

   f = \left(16 \pi^2 (x_1 - 1)^2 x_1^2 - 2 (x_1 - 1)^2 - 8 (x_1 - 1) x_1 - 2 x_1^2\right) \sin(4 \pi x_0)

根据这个定义，:eq:`weakpoisson` 的解为：

.. math::

   u = \sin(4 \pi x_0) (x_1 - 1)^2 x_1^2

.. proof:exercise::

   ``fe_utils/solvers/poisson.py`` 中包含这个问题的部分实现。你需要实现 :func:`assemble`
   函数。可以参考 ``fe_utils/solvers/helmholtz.py`` 中的实现，但要考虑方程和边界条件的区别。实现边界条件时，``fe_utils/solvers/poisson.py`` 中的 :func:`fe_utils.solvers.poisson.boundary_nodes` 函数可能会有帮助。和之前一样，运行::

     python fe_utils/solvers/poisson.py --help
     
   查看使用说明（与 ``fe_utils/solvers/helmholtz.py`` 的说明相同）。同样，``test/test_12_poisson_convergence.py`` 中包含针对这个问题的收敛测试。


非齐次 Dirichlet 条件
------------------

将全局向量中各项设为相应边界节点处的边界条件值，就可以把这里介绍的算法扩展到非齐次系统。精通练习需要这一步，下一节会进一步说明。