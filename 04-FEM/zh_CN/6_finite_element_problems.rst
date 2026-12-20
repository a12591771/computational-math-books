.. default-role:: math

================================================
 组装并求解有限元问题
================================================

.. only:: html

    .. dropdown:: 以下内容的视频录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495444450"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=8f4fd5a1-9bd4-460f-84ea-aca000b6ca27>`__

构造出有限元空间中的函数并在区域上对它们积分后，我们就具备了组装并求解一个简单有限元问题所需的工具。为了避免显式处理边界条件，我们首先选择求解一个 Helmholtz 问题 [#helmholtz]_：在某个有限元空间 `V` 中求 `u`，使得：

.. math::
   :label: helmholtz

   - \nabla^2 u + u = f

   \nabla u \cdot \mathbf{n} = 0 \textrm{ on }\Gamma

其中，`\Gamma` 是区域边界，`\mathrm{n}` 是该边界的外法向量。`f` 是已知函数。为简单起见，我们假设 `f` 属于 `V`。接下来，我们用 `V` 中的一个检验函数乘以该方程，并在整个区域上积分，从而得到它的弱形式。我们对拉普拉斯项分部积分。问题变为：求 `u\in V`，使得：

.. math::
   :label: weak_helmholtz

   \int_\Omega \nabla v \cdot \nabla u + vu\, \mathrm{d} x
   - \underbrace{\int_\Gamma v \nabla u \cdot \mathbf{n}\, \mathrm{d} s}_{=0} = 
   \int_\Omega v f\, \mathrm{d} x \qquad \forall v \in V

记 `\{\phi_i\}_{i=0}^{n-1}` 为 `V` 的一组基。回忆一下，只需保证 :eq:`weak_helmholtz` 对基中的每个函数都成立即可。因此，问题现在变为：求系数 `u_i`，使得：

.. math::
   :label:

   \int_\Omega \sum_{j}\left(\nabla \phi_i \cdot \nabla (u_j\phi_j) + \phi_i u_j\phi_j\right)\, \mathrm{d} x
   = \int_\Omega \phi_i\, \sum_k f_k\phi_k\, \mathrm{d} x \qquad \forall\, 0\leq i < n 

注意，由于 :eq:`weak_helmholtz` 关于 `v = \sum_{i}v_i\phi_i` 是线性的，我们可以消去系数 `v_i`。左端关于标量系数 `u_j` 也是线性的，因此可以将它们移到积分号外：

.. math::
   :label:

   \sum_{j}\left(\int_\Omega \nabla \phi_i \cdot \nabla \phi_j + \phi_i\phi_j\, \mathrm{d} x\, u_j\right)
   = \int_\Omega \phi_i\,\sum_k f_k\phi_k\, \mathrm{d} x \qquad \forall\, 0\leq i < n 

我们可以将其写成矩阵方程：

.. math::
   :label:

   \mathrm{A}\mathbf{u} = \mathbf{f}

其中：

.. math::
   :label: eq_lhs

   \mathrm{A}_{ij} = \int_\Omega \nabla \phi_i \cdot \nabla \phi_j + \phi_i\phi_j\, \mathrm{d} x

.. math::
   :label:

   \mathbf{u}_j = u_j

.. math::
   :label: eq_rhs

   \mathbf{f}_i = \int_\Omega \phi_i\,\sum_k f_k\phi_k\, \mathrm{d} x


组装右端项
------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频讲解可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495726683"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=8d403fd1-d0da-4b1d-a032-aca100aef7b7>`__

组装这些积分时，我们利用了此前用于对有限元空间中的函数积分的同一分解性质。例如，:eq:`eq_rhs` 可以改写为：

.. math::
   :label: rhs_init

   \mathbf{f}_i = \sum_c \int_c \phi_i \,\sum_k f_k\phi_k\,  \mathrm{d} x

认识到每个单元上只有少数基函数不为零后，我们就能看出这种做法的实际意义。这一性质使我们可以高效地组装右端项。假设算法开始时：

.. math::
   :label:

   \mathbf{f}_i = 0.

现在，对每个单元 `c`，执行：

.. math::
   :label:

   \mathbf{f}_{M(c, \hat{i})} \stackrel{+}{=} \int_c \Phi_{\hat{i}}\, \left(\sum_{\hat{k}}\,f_{M(c,\hat{k})}\,\Phi_{\hat{k}}\right)\,|J|\,\mathrm{d} X \qquad \forall 0 \leq \hat{i} < N

其中，`M` 是有限元空间 `V` 的单元—节点映射，`N` 是 `V` 中每个单元的节点数，`\{\Phi_{\hat{i}}\}_{\hat{i}=0}^{N-1}` 是局部基函数。换言之，我们逐个遍历单元，对每个局部基函数计算积分，再将该积分累加到对应的全局基函数的总和中。

选取合适的求积公式 `\{X_q\}, \{w_q\}`，即可将其写成：

.. math::
   :label: rhs_index

   \mathbf{f}_{M(c, \hat{i})} \stackrel{+}{=} \left(\sum_q \Phi(X_q)_{\hat{i}}\, \left(\sum_{\hat{k}}\,f_{M(c,\hat{k})}\,\Phi(X_q)_{\hat{k}}\right)\,w_q\,\right) |J| \qquad \forall 0 \leq \hat{i} < N,\, \forall c


组装左端矩阵
------------------------------------

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495722122"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=38a9908f-1490-4438-a7b4-aca000b67753>`__

左端矩阵的组装遵循类似的模式，但有两个新的难点。首先，我们有两个未绑定的指标（`i` 和 `j`）；其次，积分中包含导数。我们先来讨论导数。


将梯度拉回参考单元
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

在单元 `c` 上，局部基函数与全局基函数之间有一个直接的关系：

.. math::
   :label: pullback

   \phi_{M(c,i)}(x) = \Phi_i(X)

我们还可以像在 :ref:`coordinates` 中所示，用局部坐标 `X` 表示全局坐标 `x`。

那么 `\nabla\phi` 呢？我们可以将梯度算子写成分量形式，再应用 :eq:`pullback`：

.. math::
   :label: 

   \frac{\partial\phi_{M(c,i)}(x)}{\partial x_\alpha} =
   \frac{\partial\Phi_i(X)}{\partial{x_\alpha}}\quad \forall\, 0\leq \alpha < \dim

不过，右侧的表达式包含局部基函数关于全局坐标变量 `x` 的梯度。我们用链式法则将这个梯度改写为关于局部坐标 `X` 的梯度：

.. math::
   :label: 

   \frac{\partial\phi_{M(c,i)}(x)}{\partial x_\alpha} =
   \sum_{\beta=0}^{\dim-1}\frac{\partial X_\beta}{\partial x_\alpha}\frac{\partial\Phi_i(X)}{\partial{X_\beta}}\quad \forall\, 0\leq \alpha < \dim

根据 :ref:`雅可比矩阵的定义 <integration>`，并分别用 `\nabla_x` 和 `\nabla_X` 表示全局梯度算子和局部梯度算子，上式也可以写成：

.. math::
   :label:

   \nabla_x \phi_{M(c,i)}(x) = J^{-\mathrm{T}}\nabla_X\Phi_i(X)

其中，`J^{-\mathrm{T}} = (J^{-1})^\mathrm{T}` 表示单元雅可比矩阵的逆矩阵的转置。

组装算法
~~~~~~~~~~~~~~~~~~~~~~

.. only:: html

    .. dropdown:: 以下内容的录像可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495723338"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

        帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=546633aa-7816-4084-b77f-aca000b64bbd>`__

我们可以先将 :eq:`eq_lhs` 变换到局部坐标（称为*拉回*），再按 :eq:`rhs_init` 至 :eq:`rhs_index` 中右端项所用的算法形式来处理：

.. math::
   :label:

   \mathrm{A}_{ij} = 0.

   \mathrm{A}_{M(c, \hat{i}),M(c, \hat{j})} \stackrel{+}{=}
    \int_c\left( \left(J^{-T}\nabla_X \Phi_{\hat{i}}\right)
      \cdot \left(J^{-T}\nabla_X \Phi_{\hat{j}}\right) + \Phi_{\hat{i}}\Phi_{\hat{j}}\right)|J|\, \mathrm{d} X
      \quad\forall 0\leq \hat{i},\hat{j}< N,\, \forall c

现在，我们采用合适的求积公式 `\{X_q\}, \{w_q\}` 来计算该积分：


.. math::
   :label: lhs_assemble

   \mathrm{A}_{M(c, \hat{i}),M(c, \hat{j})} \stackrel{+}{=}
   \sum_q \bigg(\left(J^{-T}\nabla_X \Phi_{\hat{i}}(X_q)\right)
   \cdot \left(J^{-T}\nabla_X \Phi_{\hat{j}}(X_q)\right) + \Phi_{\hat{i}}(X_q)\Phi_{\hat{j}}(X_q)\bigg)|J|\,w_q
   \quad\forall 0\leq \hat{i},\hat{j}< N,\, \forall c

有些读者可能会发现，按几何维度展开指标记号会更容易理解：


.. math::
   :label: lhs_index

   \mathrm{A}_{M(c, \hat{i}),M(c, \hat{j})} \stackrel{+}{=}
   \sum_q \left(\sum_{\alpha\beta\gamma}J^{-1}_{\beta\alpha}\left(\nabla_X \Phi_{\hat{i}}(X_q)\right)_\beta\,
   J^{-1}_{\gamma\alpha}\left(\nabla_X \Phi_{\hat{j}}(X_q)\right)_\gamma + \Phi_{\hat{i}}(X_q)\Phi_{\hat{j}}(X_q)\right)|J|\,w_q
   \quad\forall 0\leq \hat{i},\hat{j}< N,\, \forall c

矩阵插入说明
~~~~~~~~~~~~~~~~~~~~~~~~~~

对每个单元 `c`，方程 :eq:`lhs_assemble` 和 :eq:`lhs_index` 的右端都有两个自由指标 `\hat{i}` 和 `\hat{j}`。因此，该方程组装出一个局部 `N\times N` 矩阵；对于当前单元上的每一对检验函数和试探函数，该矩阵都对应一个积分。随后，根据单元节点映射 `M(c, \hat{i})` 和 `M(c, \hat{j})` 给出的行、列位置，将该矩阵加到全局矩阵中。

.. _figmatrix-insertion:

.. figure:: global_assembly.*
   :width: 70%

   对每个局部检验函数和试探函数计算积分，会得到一个局部稠密矩阵（本例中为 `3\times 3`）。将该矩阵的各项加到全局矩阵中相应的行、列位置。

.. hint::

   人们可能会天真地认为，如果 ``nodes`` 是当前单元的全局节点编号向量，``m`` 是局部积分值矩阵，而 ``A`` 是全局矩阵，那么 Python 代码可以写成：

       A[nodes, nodes] += m # 不要这样做！

   遗憾的是，:mod:`numpy` 会把这段代码解释为向 ``A`` 的对角线中插入一个向量，并会报错：二维右端数组与一维左端数组不匹配。正确做法是使用 :func:`numpy.ix_` 函数：

       A[np.ix_(nodes, nodes)] += m # 应该这样做！

   将数值加到全局右端项向量中则不会遇到这个问题。如果 ``l`` 是全局右端项向量，``v`` 是局部右端积分向量，那么下面的代码可以正常工作：

       l[nodes] += v


稀疏矩阵
~~~~~~~~~~~~~~~

.. only:: html

    .. dropdown:: 以下内容的视频录制可在此处观看。

        .. container:: vimeo

            .. raw:: html

                <iframe src="https://player.vimeo.com/video/495722732"
                frameborder="0" allow="autoplay; fullscreen"
                allowfullscreen></iframe>

帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=d2f1a287-46ec-47d4-94af-aca000b6594f>`__

全局矩阵的每一行都对应一个全局基函数。该行中非零元素的个数，等于在原基函数非零的那些单元中也非零的其他基函数的个数。每行非零元素的最大个数可能从低阶有限元的几个增加到相当高阶有限元的几百。重要的是，这个数基本上与网格大小无关。这意味着，随着网格中单元数量增加，每行中取值为零的矩阵元素所占比例也会增加。

例如，在 `64\times 64` 的单位正方形三角形网格上定义的 4 次 Lagrange 有限元空间约有 66000 个节点。因此，完整的全局矩阵有超过 40 亿个元素；若每个矩阵元素占 8 字节，存储它大约需要 35 吉字节内存！不过，每行实际上只有约 23 个非零元素，所以矩阵中超过 99.9% 的元素都是零。

稀疏矩阵格式不存储完整矩阵，而只存储其中的非零元素。此外，还需要存储一些元数据，用来说明这些非零元素在矩阵中的位置。现有多种不同的稀疏矩阵格式，它们在内存占用、插入速度以及不同矩阵运算的速度之间作出了不同的权衡。不过，即使保守地假设存储每个非零元素需要 16 字节，而不是 8 字节，我们也会发现，在上面的例子中，存储矩阵所需的内存不到 25 兆字节。求解矩阵方程组所需的时间也会大幅缩短，因为运算可以跳过零元素。

.. hint::

   :mod:`scipy.sparse` 包提供了方便的接口，使 Python 代码能够使用多种稀疏矩阵格式，而所需的操作与稠密矩阵情形基本相同。骨架代码中已经包含了构造空稀疏矩阵以及求解所得线性方程组的命令。你也可以尝试从 :mod:`scipy.sparse` 中选择其他稀疏格式；不过，我们强烈建议你**不要**改用稠密的 numpy 数组——除非你特别喜欢让电脑内存耗尽！


制造解方法
------------------------------------

在科学和工程领域中，有限元方法常用于求解 Helmholtz 问题，此时右端的强迫函数 `f` 由应用数据给定。不过，测试数值方法和软件时，如果能找到某个 `f`，使对应偏微分方程的解析解已知，就会非常有用。事实证明，这个过程有一个简单直接的算法，称为*制造解方法*。它只有两步：

#. 选取一个满足偏微分方程边界条件的函数 `\tilde{u}`。
#. 将 `\tilde{u}` 代入 :eq:`helmholtz` 左端。把计算结果设为 `f`，此时 `\tilde{u}` 就是 :eq:`helmholtz` 的一个解。

为说明这个算法，假设我们想构造一个 `f`，使得：

.. math::
   :label:

   \tilde{u} = \cos(4\pi x_0) x_1^2(1 - x_1)^2

是定义在区域 `\Gamma` 上的 :eq:`helmholtz` 的一个解，其中 `\Gamma` 由单位正方形围成（该正方形的顶点为 `(0,0)`、`(0,1)`、`(1,0)` 和 `(1,1)`）。不难验证，`\tilde{u}` 满足边界条件。接下来注意到：

.. math::
   :label:

   - \nabla^2 \tilde{u} + \tilde{u} = \left((16 \pi^2 + 1) (x_1 - 1)^2 x_1^2 - 12 x_1^2  +12 x_1  - 2\right) \cos(4 \pi x_0)

如果我们选取：

.. math::
   :label: f_def

   f = \left((16 \pi^2 + 1) (x_1 - 1)^2 x_1^2 - 12 x_1^2  +12 x_1  - 2\right) \cos(4 \pi x_0)

那么 `\tilde{u}` 就是 :eq:`helmholtz` 的一个解。


误差与收敛
----------------------

`L^2` 误差
~~~~~~~~~~~~~~~

研究有限元方法时，我们经常关注 `L^2` 范数下的收敛。也就是说，如果 `V` 和 `W` 是定义在同一网格上的有限元空间，且 `f\in V, g\in W`，那么我们需要计算：

.. math::
   :label:

   \sqrt{\int_\Omega (f-g)^2 \mathrm{d} x} = \sqrt{\sum_c\int_c \left(\left(\sum_i f_{M_V(c,i)}\Phi_i\right) - \left(\sum_j g_{M_W(c,j)}\Psi_j\right)\right)^2|J|\mathrm{d} X}
   
其中，`M_V` 是空间 `V` 的单元—节点映射，`M_W` 是空间 `W` 的单元—节点映射。同样，`\{\Phi_i\}` 是 `V` 的局部基，`\{\Psi_j\}` 是 `W` 的局部基。

由于被积函数中含有平方项，要使该积分的求积公式完全精确，其精度阶必须达到 `V` 和 `W` 中较大多项式次数的两倍。


数值估计收敛率
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

根据课程理论部分的近似结果，我们知道，Helmholtz 方程有限元解的误差项预期为 `\mathcal{O}(h^{p+1})`，其中 `h` 是网格间距，`p` 是所用有限元空间中的多项式次数。也就是说，若 `\tilde{u}` 是偏微分方程的精确解，`u_h` 是有限元问题的解，那么当 `h` 充分小时：

.. math::
   :label:

   \|u_h - \tilde{u}\|_{L^2} < c h^{p+1}

其中 `c>0`，且 `c` 与 `h` 无关。事实上，当 `h` 充分小时，存在一个 `c`，使得我们可以写成：

.. math::
   :label:

   \|u_h - \tilde{u}\|_{L^2} \approx c h^{p+1}

假设我们分别对两个不同的（细）网格间距 `h_1` 和 `h_2` 求解有限元问题。那么有：

.. math::
   :label:

   \|u_{h_1} - \tilde{u}\|_{L^2} \approx c h_1^{p+1}

   \|u_{h_2} - \tilde{u}\|_{L^2} \approx c h_2^{p+1}

或者等价地：

.. math::
   :label:

   \frac{\|u_{h_1} - \tilde{u}\|_{L^2}}{\|u_{h_2} - \tilde{u}\|_{L^2}}
   \approx \left(\frac{h_1}{h_2}\right)^{p+1}

对这个等式两边取对数并整理，可得一个公式。给定解析解和两个数值解后，该公式可以估计收敛阶：

.. math::
   :label:

   q = \frac{\ln\left(\displaystyle\frac{\|u_{h_1} - \tilde{u}\|_{L^2}}{\|u_{h_2} - \tilde{u}\|_{L^2}}\right)}
   {\ln\left(\displaystyle\frac{h_1}{h_2}\right)}


实现有限元问题
------------

.. proof:exercise::

   ``fe_utils/solvers/helmholtz.py`` 中包含一个有限元方法的部分实现，用于求解 :eq:`weak_helmholtz`，其中 `f` 取为 :eq:`f_def` 所给的函数。你的任务是使用 :eq:`rhs_index` 和 :eq:`lhs_assemble` 或 :eq:`lhs_index`，实现 :func:`~fe_utils.solvers.helmholtz.assemble` 函数。该函数中的注释对实现步骤提供了一些指引。你也可以参考 :func:`~fe_utils.utils.errornorm` 函数，了解所需代码的结构。

   运行：

      python fe_utils/solvers/helmholtz.py --help

   查看如何使用该脚本显示数值解、解析解以及解的误差。此外，
   ``test/test_11_helmholtz_convergence.py`` 中的测试会检查 Helmholtz 求解器对 1、2 和
   3 次多项式是否以正确的收敛速度收敛。

   .. warning::

      ``test/test_12_helmholtz_convergence.py`` 可能需要运行几十秒，
      甚至一两分钟，因为为了检验收敛性，它必须在一些相当精细的网格上求解。

.. rubric:: 脚注

.. [#helmholtz] 严格来说，这是正定 Helmholtz 问题。改变 `u` 前的符号，就得到
                不定 Helmholtz 问题，后者求解起来要困难得多。
