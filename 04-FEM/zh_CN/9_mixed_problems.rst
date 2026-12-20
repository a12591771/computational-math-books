.. default-role:: math

.. _mixed:

==============
综合问题
==============

.. note::

   本节是本模块的综合掌握练习。本练习旨在检验你能否融会贯通本模块其余部分所学的内容，并在此基础上进一步探索课堂和实验课尚未涉及的内容。

   本练习不属于本模块的三年级版本。

作为综合问题的一个例子，我们来考虑斯托克斯方程。为了让边界条件的处理稍微简单一些，我们采用一种与课程分析部分 :numref:`stokes` 中介绍的形式略有不同的方程形式。我们不采用方程的对称梯度形式，而采用拉普拉斯形式：

.. math::
    :label: stokes_ch9

    -\mu\nabla\cdot\nabla u + \nabla p = f, \quad \nabla\cdot u = 0,

其中，`u` 是速度，`p` 是压力，`\mu` 是黏度，`f` 是一个向量值体力项。我们考虑两种边界条件。第一种是速度的狄利克雷条件：

.. math::

    u = g(x) \quad \textrm{on}\ \Gamma_D

其中 `g` 是给定的空间向量值函数。该条件可用于施加无滑移条件或给定的流入条件。第二种是自然流出条件：

.. math::

    (pI - \mu\nabla u)\cdot n = 0 \quad \textrm{on}\ \Gamma\setminus\Gamma_D

该方程的弱形式为：求
`(u,p)\in V\times Q`，使得：

.. math::
    :label: weak_stokes_ch9

    a(u,v) + b(v, p) & = \int_\Omega f\cdot v\,\mathrm{d}\, x,
      
    b(u,q) & = 0, \quad \forall (v,q) \in V_0\times Q,

其中

.. math::
    :label:

    a(u,v) & = \mu\int_\Omega \nabla u:\nabla v\,\mathrm{d}\, x,

    b(v,q) & = \int_\Omega q \nabla\cdot v\,\mathrm{d}\, x,

    u &= g\quad \textrm{on}\ \Gamma_D,

    V & = V_0 \oplus V_D = H^1(\Omega)^d,

    Q & = L^2(\Omega),

并且 `V_0` 是 `H^1(\Omega)^d` 的子空间，其所有分量在 `\Gamma` 上都为零。流出条件是“什么也不做”条件：构造弱形式时，对速度方程分部积分所产生的边界项不予保留，即可施加该条件。

只要 `\Gamma\setminus \Gamma_D \neq
\emptyset`，这些方程就是适定的。也就是说，必须存在一部分流出边界。如果 `\Gamma
=\Gamma_D`，那么所有常数压力函数构成的空间就是零空间。我们将实现二维情形（`d=2`），并为简单起见假设 `\mu=1`。

冒号（`:`）表示内积，因此：

.. math::
    :label:

    \nabla u:\nabla v = \sum_{\alpha\beta} \nabla_{\alpha} u_{\beta}\nabla_{\alpha} v_{\beta}

选择 `V \times Q` 的有限元子空间时，我们同样会选用比 :numref:`Analysis Section %s <stokes>` 中所选空间更易实现、但仍然稳定的空间。我们将采用最低阶 Taylor–Hood 空间 :cite:`Taylor1973`。该空间满足：

.. math::
    :label:

    V^h & = P2(\Omega)^2

    Q^h & = P1(\Omega)

也就是说，每个单元上的速度为二次函数，压力为一次函数。注意，`Q^h\in H^1(\Omega)`，但由于 `H^1(\Omega) \subset L^2(\Omega)`，这本身并不会造成问题。我们还会通过施加狄利克雷边界条件对这些空间作进一步约束，以确保求得的解确实属于 `V \times Q`。

除了已经实现的有限元功能外，我们还需要应对两个挑战。第一，实现向量值空间 `P2(\Omega)^2`；第二，实现定义在混合空间 `V^h \times Q^h` 上的函数和矩阵。

向量值有限元
-----------------------------

考虑 `P2(\Omega)^2` 在一个单元上的局部表示。三角形上的标量 `P2` 元有 6 个节点，分别位于每个顶点和每条边上。若以 `\{\Phi_i\}_{i=0}^{5}` 表示标量基，则向量值空间的一组基 `\{\mathbf{\Phi}_i\}_{i=0}^{11}` 为：

.. math::
    :label: vector_basis

    \mathbf{\Phi}_i(X) = \Phi_{i\,//\,2}(X)\,\mathbf{e}_{i\,\%\,2}

其中，`//` 是整除运算符，`\%` 是取模运算符，`{\mathbf{e}_0, \mathbf{e}_1}` 是 `\mathbb{R}^2` 的标准基。也就是说，我们将 `x` 分量和 `y` 分量的基函数交错排列。

.. figure:: p2vec.*
    
    向量自由度的局部编号。

我们可以通过实现一个新的类 :class:`fe_utils.finite_elements.VectorFiniteElement`，来实际构造向量函数空间。这个新类的构造函数（:meth:`~object.__init__`）应接收一个 :class:`~fe_utils.finite_elements.FiniteElement`，并构造相应的向量元。目前，我们可以假设向量元的向量维数总是等于单元的几何维数和拓扑维数（例如，若单元定义在三角形上，该维数为 2）。我们将这个维数记为 `d`。

实现 :class:`VectorFiniteElement`
.........................................

:class:`VectorFiniteElement` 应尽可能实现与 :class:`~fe_utils.finite_elements.FiniteElement` 相同的接口。下面来考虑如何做到这一点。

:data:`cell`, :data:`degree`
    与输入的 :class:`~fe_utils.finite_elements.FiniteElement` 相同。
:data:`entity_nodes`
    节点数将变为原来的两倍，节点的排列方式是将每个节点替换为一个 `d` 元组。例如，标量三角形 P1 元素的实体节点列表为：

    .. code-block:: python3

        {
            0 : {0 : [0], 1 : [1], 2 : [2]},
            1 : {0 : [], 1 : [], 2 : []},
            2 : {0 : []}
        }
    
    对标量版本逐项循环，并用 `2n, 2(n+1)` 这一对替换节点 `n`，即可得到向量版本；返回值是一个映射：

    .. code-block:: python3

        {
            0 : {0 : [0, 1], 1 : [2, 3], 2 : [4, 5]},
            1 : {0 : [], 1 : [], 2 : []},
            2 : {0 : []}
        }
:data:`nodes_per_entity`:
    每个条目都是输入 :class:`~fe_utils.finite_elements.FiniteElement` 中对应条目的 `d` 倍。

制表
..........

为了对该元素进行制表，可以使用 :eq:`vector_basis`。首先调用输入 :class:`~fe_utils.finite_elements.FiniteElement` 的 tabulate 方法，再利用该方法的结果和 :eq:`vector_basis` 生成要返回的数组。注意，数组的基函数维度将变为输入元素的 `d` 倍；此外，还会多出一个维度，用来表示乘以 `\mathbf{e}_{i\,%\,d}`。因此，:data:`grad=False` 时，制表数组的秩为 3；:data:`grad=True` 时，秩为 4。请务必分清各个维度的含义！
为了便于制表，:class:`VectorFiniteElement` 需要保存对输入 :class:`~fe_utils.finite_elements.FiniteElement` 的引用。

节点
.....

虽然构造 :class:`VectorFiniteElement` 的基函数时不需要它的节点，但实现插值时需要这些节点。在 :numref:`Definition %s <nodalbasis>` 中，我们了解到有限元的节点与相应的节点基函数之间有如下关系：

.. math::
    :label:

    \mathbf{\Phi}^*_i(\mathbf{\Phi}_j) = \delta_{ij}

由 :eq:`vector_basis`，并假设与本课程前面一样，标量有限元的节点由点值给出：

.. math::
    :label:

    \Phi_i(v) = v(X_i),

可得：

.. math::
    :label: vectornodes

    \mathbf{\Phi}^*_i(v) & = \Phi^*_{i\,//\,d}(\mathbf{e}_{i\,\%\,d}\cdot v)

    & = \mathbf{e}_{i\,\%\,d}\cdot v(X_{i\,//\,d})

.. hint::

    要验证这确实是正确的节点基，取 :math:`v=\mathbf{\Phi}_j` 代入 :eq:`vectornodes`，并用 :eq:`vector_basis` 中的表达式替换 :math:`\mathbf{\Phi}_j`。

这意味着正确的 :data:`VectorFiniteElement.nodes` 属性应当是输入 :class:`~fe_utils.finite_elements.FiniteElement` 的节点列表，并将每个节点重复 `d` 次。我们还需要添加另一个属性，例如 :data:`node_weights`。它是一个二阶数组，第 `i` 行是与第 `i` 个节点处的函数值作缩并时应使用的标准基向量（`\mathbf{e}_{i\,\%\,d}`）。


向量值函数空间
-----------------------------

如果我们正确实现了 :class:`VectorFiniteElement`，那么 :class:`~fe_utils.function_spaces.FunctionSpace` 应当无需改动即可正常工作。特别是，全局编号算法只依赖于正确的局部编号，因此可以原样使用。

向量值函数空间中的函数
---------------------------------

向量值函数空间中的函数一般具有如下形式：

.. math::
    :label:

    f = f_i \mathbf{\Phi}_i(X).

也就是说，基函数是向量值的，而它们的系数仍然是标量。这意味着，只要 :class:`VectorFiniteElement` 中的实体—节点列表正确，现有 :class:`~fe_utils.function_spaces.Function` 的核心功能就会自动正确。特别是，值数组的范围也会正确。不过，对向量值场进行插值和绘图时，还需要作一些调整。

向量值函数空间中的插值
.......................................

由于 :class:`VectorFiniteElement` 的节点形式与标量单元不同，:meth:`~fe_utils.function_spaces.Function.interpolate()` 方法也需要作相应修改。具体来说：

.. code-block:: python3

    self.values[fs.cell_nodes[c, :]] = [fn(x) for x in node_coords]

这一行需要考虑与 :eq:`vectornodes` 中的规范基的点积。你已将该规范基实现为 :data:`VectorFiniteElement.node_weights`。这一修改需要根据传入的有限元类别有条件地执行，以免代码在标量单元情形下出错。

向量值空间中的函数绘图
..........................................

到目前为止，我们用彩色曲面图绘制二维标量函数，但这种方法不容易推广到向量量。相反，一种常用的可视化方法是箭矢图，它用一组箭头表示函数在一组点上的取值。对于这里的用途，相关函数空间的节点是很好的取值点。:numref:`qplot` 给出了所需的代码。注意，在第 3 行，我们将函数 `f(x)=x` 插值到函数空间中，从而得到节点位置的全局坐标列表。在第 6 行和第 7 行，我们利用对节点排序方式的了解，从基函数系数列表中还原向量值。

.. _qplot:

.. code-block:: python3
    :caption: Code implementing quiver plots to visualise functions in vector
        function spaces. This code should be added to
        :meth:`~fe_utils.function_spaces.Function.plot()` immediately after the
        definition of :data:`fs`.
    :linenos:

    if isinstance(fs.element, VectorFiniteElement):
        coords = Function(fs)
        coords.interpolate(lambda x: x)
        fig = plt.figure()
        ax = fig.add_subplot()
        x = coords.values.reshape(-1, 2)
        v = self.values.reshape(-1, 2)
        plt.quiver(x[:, 0], x[:, 1], v[:, 0], v[:, 1])
        plt.show()
        return

插入这段代码后，运行 :numref:`quiverplotcode` 中的代码，就会得到类似 :numref:`quiverplot` 的图。

.. _quiverplotcode:

.. code-block:: python3
    :caption: Creation of a vector function space, interpolation of a given
        function into it, and subsequent plot creation. 
    :linenos:

    from fe_utils import *
    from math import cos, sin, pi

    se = LagrangeElement(ReferenceTriangle, 2)
    ve = VectorFiniteElement(se)
    m = UnitSquareMesh(10,10)
    fs = FunctionSpace(m, ve)
    f = Function(fs)
    f.interpolate(lambda x: (2*pi*(1 - cos(2*pi*x[0]))*sin(2*pi*x[1]),
                             -2*pi*(1 - cos(2*pi*x[1]))*sin(2*pi*x[0])))
    f.plot()

.. _quiverplot:

.. figure:: _static/quiver.png
    :width: 70%
    
    运行 :numref:`quiverplotcode` 得到的箭矢图。

求解向量值系统
.............................

在向量值空间中求解有限元问题，本质上与已经求解过的标量问题类似。不过，在引入混合系统带来的额外复杂性之前，这也是检验代码是否正确的一种有效方法。作为一个非常简单的例子，考虑计算一个已知函数的梯度所对应的向量场。对于某个合适的有限元空间 `V\subset H^1(\Omega)^2` 和函数 `f:\Omega\rightarrow \mathbb{R}`，求 `u\in V`，使得：

.. math::
    :label:

    \int_\Omega u\cdot v\,\mathrm{d}x = \int_\Omega \nabla f\cdot v\,\mathrm{d}x\quad \forall v\in V.

如果选取 `f` 使得 `\nabla f\in V`，那么除舍入误差外，这个投影是精确的，下面的计算应当得到一个接近零的结果：

.. math::
    :label:

    e = \int_\Omega (u -\nabla f)\cdot(u -\nabla f)\,\mathrm{d}x

.. note::

    本小节中的计算并非完成掌握练习所必需。不过，我们强烈建议你完成这些计算，以检查目前为止的实现。

混合函数空间
---------------------

Stokes 方程定义在混合函数空间 `W = V \times Q` 上。这里的“混合”仅仅意味着有两个解变量，因此也有两个解空间。`W` 中的函数是有序对 `(u, p)`，其中 `u\in V` 且 `p\in Q`。如果 `\{\phi_i\}_{i=0}^{m-1}` 是 `V` 的一组基，且 `\{\psi_j\}_{j=0}^{n-1}` 是 `Q` 的一组基，那么 `W` 的一组基为：

.. math::
    :label:

    \{\omega_i\}_{i=0}^{m+n-1}=\{(\phi_i, 0)\}_{i=0}^{m-1} \cup \{(0,
    \psi_{j-n})\}_{j=m}^{m+n-1}.
    
于是，我们可以像预期的那样，将 `w\in W` 写成 `w=w_i\omega_i`，这与有限元空间中的函数写法相同。混合空间 `W` 的笛卡尔积结构意味着，前 `m` 个系数就是 `V` 的基函数对应的系数，后 `n` 个系数则对应 `Q` 的基函数。因此，完整的混合有限元系统就是一个由分块矩阵和分块向量构成的线性系统。暂且不考虑边界条件（包括压力约束），该系统具有如下形式：

.. math::
    :label:

    \begin{bmatrix}
        A & B^\mathrm{T} \\
        B & 0 
    \end{bmatrix}
    \begin{bmatrix}
        U \\
        P
    \end{bmatrix}
    =
    \begin{bmatrix}
        F \\ 
        0
    \end{bmatrix}

其中：

.. math::
    :label: blocks

    A_{ij} = a(\phi_j, \phi_i),

    B_{ij} = b(\phi_j, \psi_i),

    F_i = \int_\Omega f\cdot v\, d\, x,

    U_i = u_i = w_i,

    P_i = p_i = w_{i+m}.

因此，组装混合问题，就是组装若干我们已经遇到过的有限维算子，再将它们组合成完整的分块矩阵和右端向量。求解系统后，还需将所得解向量拆分，并将各部分解释为 `u` 和 `p` 的系数。注意，在 :eq:`blocks` 中，等式右端的指标 `i` 和 `j` 顺序与左端相反。这反映了矩阵指标与双线性形式自变量的约定不同，也是在这个领域里令人困惑不已的一个根源。

组装分块系统
........................

组装分块矩阵和分块向量中各个块的步骤与你熟悉的步骤相同，但要组装这些分块结构，我们还需要做些新的工作。矩阵与向量所需的处理略有不同。

对于向量，只需知道，对 :class:`numpy.ndarray` 进行切片会返回一个视图，它与完整向量共享同一块内存。通过下面的例子最容易理解这一点：

.. code-block:: ipython3

    In [1]: import numpy as np

    In [2]: a = np.zeros(10)

    In [3]: b = a[:5]

    In [4]: b[2] = 1

    In [5]: a
    Out[5]: array([0., 0., 1., 0., 0., 0., 0., 0., 0., 0.])

这意味着，我们可以先创建一个长度为 `n+m` 的完整向量，再对它切片，得到可用于组装的子向量。

反过来，:mod:`scipy.sparse` 提供了 :func:`~scipy.sparse.bmat` 函数，可将各个块拼接成一个更大的稀疏矩阵。为了能够使用施加边界条件时可能需要的全部索引选项，你可能需要指定结果矩阵采用 :data:`"lil"` 格式。

边界条件
...................

在 `V_0` 中施加解在边界上为零这一约束，属于你以前见过的狄利克雷条件。注意，该条件会改变试验空间，因此会影响分块系统的整行；所以应当在组装完分块矩阵 *之后* 再施加边界条件。还要确保该约束同时作用于空间的 `x` 分量和 `y` 分量。

求解矩阵系统
.........................

最终得到的分块矩阵系统会比我们此前遇到的许多系统更大，而且离对角线较远处也会有非零元素。这可能会增加矩阵求解器在时间和内存上的开销。幸运的是，:mod:`scipy.sparse.linalg` 现在已集成了 `SuperLU <https://portal.nersc.gov/project/sparse/superlu/>`__ 的接口；这是一个高性能直接稀疏求解器。因此，推荐采用以下求解策略：

1. 将块矩阵转换为 :class:`scipy.sparse.csc_matrix`；SuperLU 要求使用这种格式。
2. 使用 :func:`scipy.sparse.linalg.splu` 对矩阵进行因式分解。
3. 最后，使用得到的 :class:`~scipy.sparse.linalg.SuperLU` 对象求解方程组。

计算误差
........

我们希望用 `L^2` 范数计算解的收敛性。对 `w\in W`，该范数为：

.. math::
    :label:

    \|w\|_{L^2} = \sqrt{\int_\Omega w\cdot w\,\mathrm{dx}}

将其按 `W` 的基展开时，需要注意，来自不同分量空间的基函数彼此正交。也就是说：

.. math::
    :label:

    (\phi, 0) \cdot (0, \psi) = 0 \quad \forall \phi\in V,\, \psi \in Q.

由此可直接得到：若 `w = (u, p)`，则

.. math::
    :label:

    \|w\|_{L^2}^2 = \|u\|_{L^2}^2 + \|p\|_{L^2}^2.

平面泊肃叶流
------------

平面泊肃叶流是斯托克斯方程具有唯一解的一种情形。在这种情形下，计算区域是一个矩形，其上、下边界均为无滑移边界（即速度为零）。右侧边界为流出边界，左侧边界则给定抛物线形的流入条件（狄利克雷条件）；该流入速度在上、下边界处为零，在中点处达到最大值。

我们可以对问题重新缩放，使区域成为单位正方形。此时，边界条件为：

.. math::
    :label:

    u(0, y) = \begin{bmatrix}c y(1-y) \\ 0\end{bmatrix}

    u(x, 0) = u(x, 1) = \begin{bmatrix} 0 \\ 0\end{bmatrix}

    (pI - \nabla u)\cdot n = 0 \quad \textrm{on}\ x = 1

常数 `c` 任意。

.. figure:: poiseuille_bcs.*
    
    平面泊肃叶流的边界条件示意图。

不难证明，该解的速度部分为：

.. math::
    :label:

    u(x, y) = \begin{bmatrix}c y(1-y) \\ 0\end{bmatrix}

压力部分则是 `x` 的线性函数。

.. hint::

    检查泊肃叶解是否正确时，别忘了确认它满足流出边界条件。

.. _stokes_mms:

构造斯托克斯方程的解
------------------------------------------------

由于泊肃叶流解中的 `u` 是二次函数，`p` 是一次函数，因此该解恰好属于有限元空间。由此，我们预期数值有限元解除舍入误差外是精确的。这听起来很方便，但实际上，这意味着该情形不足以充分检验实现。

避免这一问题的最简单改动，是为 `u` 选取另一个解函数，但仍采用以下形式：

.. math::
    :label:

    u(x, y) = \begin{bmatrix} h(y) \\ 0\end{bmatrix}

不过，`h(y)` 不再是二次函数，因此该解不再恰好属于有限元空间。这种解的形式保证 `\nabla\cdot u = 0`，并且能够满足流出边界条件。必须相应地修改狄利克雷边界条件，使其与所选解一致。与之前一样，利用制造解方法计算体力项 `f`。

实现斯托克斯问题
-------------------------------

.. proof:exercise::

    本练习旨在实现一个单位正方形上的斯托克斯方程求解器。实现
    :func:`~fe_utils.solvers.mastery.solve_mastery`，使其能够对按
    :ref:`stokes_mms` 节所述方法构造的体力函数和边界条件求解
    :eq:`weak_stokes_ch9`。

    完整的解答应当：

    1. 实现 :class:`VectorFiniteElement`。 
    2. 对 :class:`~fe_utils.function_spaces.Function` 作必要的修改，
       以便将值插值到向量值函数中，并绘制箭矢图。
    3. 为所选的斯托克斯方程制造解组装并求解所需的混合系统。
    4. 计算混合解相对于解析解的 `L^2` 误差。
    
    代码的收敛性测试见
    ``test/test_13_mastery_convergence.py``。为兼容该测试，你实现的
    :func:`~fe_utils.solvers.mastery.solve_mastery` 应以如下形式的元组返回结果：
    :data:`(u, p), error`。
