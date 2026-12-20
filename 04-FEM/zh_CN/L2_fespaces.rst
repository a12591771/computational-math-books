.. default-role:: math

有限元空间：从局部到整体
======================================

本节讨论一般有限元空间的构造。给定区域 `\Omega` 的一个三角剖分 `\mathcal{T}`，有限元空间由以下两方面定义：

#. 函数限制在每个单元上时所具有的形式（通常是多项式；目前讨论的单元是三角形），
#. 函数在不同单元之间的连续性。

我们还需要一种明确构造有限元空间基的方法。首先，我们考察单个单元，这称为局部观点。随后再从整体观点出发，了解如何保证函数在不同单元之间连续。

Ciarlet 有限元
------------------------

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693460"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e79807c3-c73b-42ec-b5f9-ac8d00c7b4c6>`__

Ciarlet 对有限元的定义将第一部分内容形式化。

.. proof:definition:: Ciarlet 有限元

   设

   #. 单元区域 `K\subset \mathbb{R}^n` 是某个有界闭集，其边界分片光滑，
   #. 形函数空间 `\mathcal{P}` 是定义在 `K` 上的有限维函数空间，且
   #. 节点变量集合 `\mathcal{N}=(N_0,\ldots,N_k)` 是对偶空间 `P'` 的一组基。

   此时，`(K,\mathcal{P},\mathcal{N})` 称为一个有限元。

在本课程讨论的情形中，`K` 是多边形区域，例如三角形、正方形、四面体或立方体；`P` 是多项式空间。这里，`P'` 是 `P` 的对偶空间，定义为从 `P` 到 `\mathbb{R}` 的线性函数所组成的空间。以下是 `P` 上的对偶函数的例子：

#. 计算 `p\in P` 在点 `x\in K` 处的值。
#. 计算 `p\in P` 沿 `K` 内一条直线 `l` 的积分。
#. 计算 `p\in P` 在 `K` 上的积分。
#. 计算 `p\in P` 的某个导数分量在点 `x\in K` 处的值。

.. proof:exercise::
   
   证明上述四个例子都是从 `P` 到 `\mathbb{R}` 的线性函数。

.. proof:exercise::
   
   给定区域 `K` 和形函数空间 `P`，下面的泛函是节点变量吗？请说明理由。

   .. math::

      N_0(p) = \int_K p^2 \,d x.
   
Ciarlet 有限元为我们提供了一种定义 `P` 的基的标准方法，这种基称为节点基。

.. dropdown:: 此处提供了以下内容的视频录制。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693258"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=9d432870-a298-4e6e-b495-ac8d00cc6411>`__

.. proof:definition:: （局部）节点基
		      
   设 `(K,\mathcal{P},\mathcal{N})` 是一个有限元。节点基是 `\mathcal{P}` 的一组基 `\{\phi_0,\phi_1,\ldots,\phi_k\}`，它与 `\mathcal{N}` 对偶，即

   .. math::

      N_i(\phi_j) = \delta_{ij}, \quad 0\leq i,j \leq k.

现在我们来介绍第一个 Ciarlet 元。

.. _1d_lagrange:

.. proof:definition:: 一维拉格朗日元
		    
   次数为 `k` 的一维拉格朗日元 `(K,\mathcal{P},\mathcal{N})` 定义如下：

   #. `K` 是区间 `[a,b]`，其中 `-\infty<a<b<\infty`。
   #. `\mathcal{P}` 是 `K` 上次数不超过 `k` 的多项式构成的 `(k+1)` 维空间；
   #. `\mathcal{N}=\{N_0,\ldots,N_k\}`，其中

   .. math::
      
      N_i(v) = v(x_i), \, x_i = a + (b-a)i/k, \quad \forall v\in \mathcal{P},\,
      i=0,\ldots,k.

.. _exe-1d-lagrange-basis:
      
.. proof:exercise:: 

   证明 `\mathcal{P}` 的节点基为
   
   .. math::
      
      \phi_i(x) = \frac{\prod_{j=0,j\ne i}^k (x-x_j)}{\prod_{j=0,j\ne i}^k (x_i-x_j)}, \quad i=0,\ldots,k.

..
  第 2 周内容结束
      
范德蒙德矩阵与唯一确定性
----------------------------------

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490693083"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工的学生也可以在 `Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=f3fb54fb-f83e-41b8-a537-ac8d00d03589>`__

更一般地，从计算角度看，用另一组任意基 `\{\psi_i\}_{i=0}^k` 表示节点基很有用。这种变换可由范德蒙德矩阵表示。

.. _def-vandermonde:

.. proof:definition:: 范德蒙德矩阵

   给定对偶基 `\mathcal{N}` 和基 `\{\psi_i\}_{i=0}^k`，范德蒙德矩阵是系数如下的矩阵 `V`：

   .. math::
  
      V_{ij} = N_j(\psi_i).

下面的引理阐明了这种关系。

.. _lemma-vandermonde:

.. proof:lemma::
      
   将节点基 `\{\phi_i\}_{i=0}^k` 按另一组基 `\{\psi_i\}_{i=0}^k`（属于 `\mathcal{P}`）展开：

   .. math::
   
      \phi_i(x) = \sum_{j=0}^k \mu_{ij}\psi_j(x),

   其系数 `\mu_{ij}`（`0\leq i,j\leq k`）满足

   .. math::
   
      \mu = V^{-1},
      
   其中 `\mu` 为相应的矩阵。

.. proof:proof::
   
   节点基的定义可写为

   .. math::
   
      \delta_{ij} =  N_j(\phi_i) = \sum_{l=0}^k\mu_{il}N_j(\psi_l) = \sum_{l=0}^k \mu_{il}V_{lj} = (\mu V)_{ij},

   其中，`\mu` 是由系数 `\mu_{ij}` 构成的矩阵，`V` 是由系数 `N_j(\psi_i)` 构成的矩阵。

.. dropdown:: 此处提供以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490692882"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=6f9d4bb7-4a90-40f7-8eae-ac8d00ce8ac7>`__

.. proof:exercise::

   考虑以下有限元。

   * `K` 是区间 `[0,1]`。
   * `P` 是 `K` 上的二次多项式空间。
   * 节点变量为：

     .. math::

	N_0[p] = p(0), \, N_1[p]=p(1), \, N_2=\int_0^1 p(x) \,d x.

   求对应的节点基。
    
给定三元组 `(K,\mathcal{P},\mathcal{N})`，必须验证 `\mathcal{N}` 确实是 `\mathcal{P}'` 的一组基，也就是说，Ciarlet 元是良定义的。由构造可知，节点基确实是 `\mathcal{P}` 的一组基。下面的引理提供了一种实用的验证方法。

.. _dual_condition:

.. proof:lemma:: 对偶条件

   设 `K,\mathcal{P}` 如上文所定义，且 `\{N_0,N_1,\ldots,N_k\}\in \mathcal{P}'`。设 `\{\psi_0,\psi_1,\ldots,\psi_k\}` 是 `\mathcal{P}` 的一组基。

   下面三个命题等价。

   #. `\{N_0,N_1,\ldots,N_k\}` 是 `\mathcal{P}'` 的一组基。
   #. 系数为下列元素的范德蒙德矩阵

      .. math::

         V_{ij} = N_j(\psi_i), \, 0\leq i,j\leq k,

      可逆。
   #. 若 `v\in\mathcal{P}` 满足 `N_i(v)=0`，其中 `i=0,\ldots,k`，则 `v\equiv 0`。

.. proof:proof::

   设 `\{N_0,N_1,\ldots,N_k\}` 是 `\mathcal{P}'` 的一组基。这等价于：对于 `\mathcal{P}'` 中任意给定的元素 `E`，都能找到基系数 `\{e_i\}_{i=0}^k\in \mathbb{R}`，使得

   .. math::
	   
      E = \sum_{i=0}^k e_iN_i.

   这又等价于存在一个向量
   `e=(e_0,e_1,\ldots,e_k)^T`，使得

   .. math::
   
      b_i = E(\psi_i) = \sum_{j=0}^k e_j N_j(\psi_i) = \sum_{j=0}^k e_jV_{ij},

   即方程 `V{e}={b}` 有解。因此，(1) 等价于 (2)。

   另一方面，任意 `v\in \mathcal{P}` 都可以展开为

   .. math::
   
      v(x) = \sum_{i=0}^k f_i \psi_i(x).

   于是

   .. math::
  
      N_i(v)=0 \iff \sum_{j=0}^k f_jN_i(\psi_j) = 0, \quad i=0,1,\ldots,k,

   这是由 `N_i` 的线性性得到的。因此，(3) 等价于

   .. math::
   
      \sum_{j=0}^k f_jN_i(\psi_j) = 0, \quad i=0,1,\ldots,k \implies
    f_j=0, \, j=0,1,\ldots,k,

   这等价于 `V^T` 可逆，也等价于 `V` 可逆，因此 (3) 等价于 (2)。
   
.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490692719"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=97d9a7b6-7837-4591-9180-ac8e0099484c>`__
   
由此，我们引入以下术语。

.. proof:definition:: 唯一确定性。

   如果 `\mathcal{N}` 满足 :numref:`引理 {number}<dual_condition>` 的条件 3，我们就说 `\mathcal{N}` 唯一确定 `\mathcal{P}`。此时，我们称 `(K,\mathcal{P},\mathcal{N})` 是唯一确定的。

现在可以直接将这个引理应用于一维拉格朗日元。
   
.. proof:corollary::
   
   一维 `k` 次拉格朗日元是有限元。

.. proof:proof::
   
   设 `(K,\mathcal{P},\mathcal{N})` 是 `k` 次拉格朗日元。我们需要验证 `\mathcal{N}` 能唯一确定 `\mathcal{P}`。取 `v\in \mathcal{P}`，并设对所有 `N_i\in \mathcal{N}` 都有 `N_i(v)=0`。这意味着

   .. math::
   
      v(a+(b-a)i/k)=0, \, i=,0,1,\ldots,k,

   这意味着 `v` 在 `K` 中的 `k+1` 个点处取值为零。由于 `v` 是 `k` 次多项式，根据代数基本定理，`v` 必为零。

.. proof:exercise::

   考虑下面这个拟议的有限元。

   * `K` 是区间 `[0,1]`。
   * `P` 是 `K` 上的线性多项式空间。
   * 节点变量为：

     .. math::

	N_0[p] = p(0.5), N_1=\int_0^1 p(x) \,d x.

这个有限元是唯一确定的吗？请说明理由。

   
二维和三维有限元
-------------------------

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490692347"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e5501a7d-81f1-47f1-8000-ac8d00ce89fb>`__

我们希望构造一些定义域 `K` 为二维和三维区域的有限元。代数基本定理不能直接用于此处，但在这些情况下，下面的引理有助于检验 `\mathcal{N}` 是否能确定 `\mathcal{P}`。

.. proof:lemma::

   设 `p(x):\mathbb{R}^d\to\mathbb{R}` 是一个次数 `k\geq 1`
   的多项式，它在由下式定义的超平面 `\Pi_L` 上取零：

   .. math::
   
      \Pi_L = \left\{ x: L(x)=0\right\},

   其中 `L(x):\mathbb{R}^d\to
   \mathbb{R}` 是非退化仿射函数。那么 `p(x)=L(x)q(x)`，其中
   `q(x)` 是次数为 `k-1` 的多项式。

.. proof:proof::

   通过平移原点并作线性变换，选取坐标使得 `x=(x_1,\ldots,x_d)` 且
   `L(x)=x_d`，因此 `\Pi_L` 由 `x_d=0` 定义。多项式的一般形式为

   .. math::

      P(x_1,\ldots,x_d) = \sum_{i_d=0}^k
      \left(\sum_{|i_1+\ldots+i_{d-1}|\leq
        k-i_d}c_{i_1,\ldots,i_{d-1},i_d} x_d^{i_d}\prod_{l=1}^{d-1}
      x_{l}^{i_l}\right),

   于是，对所有 `(x_1,\ldots,x_{d-1})`，都有
   `p(x_1,\ldots,x_{d-1},0)=0`，因此

   .. math::
   
      0 = \left(\sum_{|i_1+\ldots+i_{d-1}|\leq k}c_{i_1,\ldots,i_{d-1},0} \prod_{l=1}^{d-1}x_{l}^{i_l}\right)

   这意味着

   .. math::
   
      c_{i_1,\ldots,i_{d-1},0} = 0, \quad \forall |i_1+\ldots+i_{d-1}|\leq k.

   因此，我们可以改写为

   .. math::
  
      P(x) = {L(x)}\underbrace{\left(\sum_{i_d=1}^k\sum_{|i_1+\ldots+i_{d-1}|\leq k - i_d}c_{i_1,\ldots,i_{d-1},i_d} x_d^{i_d-1}\prod_{l=1}^{d-1} x_{l}^{i_l}\right)},

      P(x) = \underbrace{x_d}_{L(x)}\underbrace{\left(\sum_{i_d=0}^{k-1}\sum_{|i_1+\ldots+i_{d-1}|\leq k - i_d}c_{i_1,\ldots,i_{d-1},i_d} x_d^{i_d-1}\prod_{l=1}^{d-1} x_{l}^{i_l}\right)}_{Q(x)},

   其中 `\deg(Q)=k-1`。

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490692245"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=b2674f92-8a03-4685-98e7-ac8e00a15a88>`__

.. proof:exercise::

   下面的多项式在直线 `y=1-x` 上恒为零。证明它满足上一个定理的结论。

   .. math::

      x^{5} + 5 x^{4} y - x^{4} + 6 x^{3} y^{2} - 4 x^{3} y - 2 x^{2}
      y^{3} - 2 x^{2} y^{2} - 3 x y^{4} + 4 x y^{3} + y^{5} - y^{4}

有了这个工具，我们可以研究一些二维有限元。

.. proof:definition:: 三角形上的拉格朗日元

   次数为 `k` 的三角形拉格朗日元 `(K,\mathcal{P},\mathcal{N})`，记作 `Pk`，定义如下。

   #. `K` 是一个（非退化）三角形，其顶点为 `z_1`、`z_2`、`z_3`。
   #. `\mathcal{P}` 是 `K` 上次数不超过 `k` 的多项式空间。
   #. `\mathcal{N}=\left\{N_{i,j}:0\leq i \leq k, \, 0\leq j\leq i\right\}`，其中 `N_{i,j}(v)=v(x_{i,j})`，而

   .. math::

      x_{i,j} = z_1 + (z_2-z_1)\frac{i}{k} + (z_3-z_2)\frac{j}{k}.

下面以 `k=1,2` 为例说明。
      
.. proof:example:: 三角形上的 P1 元
		   
   P1 元的节点基由三个顶点处的点值泛函构成。

.. proof:example:: 三角形上的 P2 元
		   
   P2 元的节点基由三个顶点处的点值泛函以及三条边中点处的点值泛函构成。

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490692065"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=1d6a0060-361f-4c03-af32-ac8d00cc637e>`__
   
现在需要验证，次数为 `k` 的拉格朗日单元是一个有限元，也就是说，`\mathcal{N}` 能确定 `\mathcal{P}`。我们先对 `P1` 进行验证。

.. _P1unisolve:

.. proof:lemma::

  三角形 `K` 上的一次拉格朗日单元是有限元。

.. proof:proof::
  
   令 `\Pi_1`、`\Pi_2`、`\Pi_3` 分别为经过顶点 `z_2` 和 `z_3`、`z_1` 和 `z_3`、`z_1` 和 `z_3` 的直线，它们分别由 `L_1=0`、`L_2=0` 和 `L_3=0` 定义。考虑一个在 `z_1`、`z_2` 和 `z_3` 处都为零的线性多项式 `p`。`p` 在 `\Pi_1` 上的限制 `p|_{\Pi_1}` 是一个在两点处为零的线性函数，因此 `p` 在 `\Pi_1` 上恒为零。于是，`p=L_1(x)Q(x)`，其中 `Q(x)` 是零次多项式，也就是常数 `c`。此外，

   .. math::
   
      0 = p(z_1) = cL_1(z_1) \implies c=0,

   因为 `L_1(z_1)\neq 0`，所以 `p(x)\equiv 0`。这说明 `\mathcal{N}` 能确定 `\mathcal{P}`。

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490691995"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

..
  第 3 周材料结束
	    
    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=5fbdc104-9b38-4e7f-9c61-ac8d00c7d4ac>`__

.. proof:exercise::

   设 `K` 是一个矩形，`P` 是由
   `\{1, x, y, xy\}` 张成的多项式空间，`\mathcal{N}` 是与矩形各顶点处的点值求值相对应的对偶元素集合。证明 `\mathcal{N}` 能确定该有限元。

这一技巧还可以推广到 2 次情形。
   
.. proof:lemma::

   2 次拉格朗日元是一个有限元。

.. proof:proof::
   
   设 `p` 是一个次数为 `2` 的多项式，且所有次数为 `2` 的对偶基泛函作用于 `p` 的结果都为零。令 `\Pi_1`、`\Pi_2`、`\Pi_3`、
   `L_1`、`L_2` 和 `L_3` 的定义与引理
   中证明所用的定义相同。`p|_{\Pi_1}` 是一个在 3 个点处为零的二次单变量多项式，因此 `p` 在 `\Pi_1` 上恒为零，故
   `p(x)=L_1(x)Q_1(x)`，其中 `\deg(Q_1)=1`。又有 `0=p|_{\Pi_2}
   =L_1Q_1|_{\Pi_2}`，所以 `Q_1|_{\Pi_2}=0`，由此可得
   `p(x)=cL_1(x)L_2(x)`。最后，`p` 在 `L_3` 的中点处也为零，因此可得
   `c=0`，结论成立。

这一技巧还可以推广到 3 次情形。
   
.. proof:exercise::
   
   证明 3 次拉格朗日元是一个有限元。

当次数高于 3 时，三角形内部会有多个节点变量对应点值求值。为处理这一情形，我们利用拉格朗日三角形的嵌套三角结构。

.. _lem-degk-unisolve:

.. proof:lemma::
   
   对于 `k>3`，`k` 次拉格朗日元是有限元。

.. proof:proof::
   
   我们用归纳法证明。假设 `k-3` 次拉格朗日元是有限元。设 `p` 是一个 `k` 次多项式，且所有次数为 `k` 的对偶基泛函作用于 `p` 的结果都为零。令 `\Pi_1`、`\Pi_2`、`\Pi_3`、`L_1`、`L_2` 和 `L_3` 的定义与证明 :numref:`lemma {number}<P1unisolve>` 中相同。限制 `p|_{\Pi_1}` 是一个一元 `k` 次多项式，它在 `k+1` 个点上为零，因此 `p(x)=L_1(x)Q_1(x)`，其中 `\deg(Q_1)=k-1`。`p` 因而也在 `\Pi_2` 上为零，所以 `Q_1(x)=L_2(x)Q_2(x)`。

   再重复一次这一论证，得到 `p(x)=L_1(x)L_2(x)L_3(x)Q_3(x)`，其中 `\deg(Q_3)=k-3`。`Q_3` 必须在 `K` 内部剩余的点上为零；这些点排列成一个较小的三角形 `K'`，对应于 `K'` 上 `k-3` 次拉格朗日有限元的求值点。根据归纳假设，并结合 `k=1,2,3` 时的结果，我们得出 `Q_3\equiv 0`，因此 `p\equiv 0`，结论成立。

一些较为特殊的有限元
-------------------------

.. dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490691590"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=495e54dd-23b6-4d92-bcdb-ac8e00ab3829>`__

现在我们来考察一些涉及导数求值的有限元。Hermite 元既包含一阶导数的求值，也包含点值求值。

.. proof:definition:: 三角形上的三次 Hermite 元

   三次 Hermite 元定义如下：
   
   #. `K` 是一个（非退化）三角形，
   #. `\mathcal{P}` 是 `K` 上三次多项式构成的空间，
   #. `\mathcal{N}=\{N_1,N_2,\ldots,N_{10}\}` 定义如下：
      
      * `(N_1,\ldots,N_3)`：取 `p` 在各顶点处的值，
      * `(N_4,\ldots,N_9)`：取 `p` 的梯度在三角形三个顶点处的值。
      * `N_{10}`：取 `p` 在三角形中心处的值。

事实证明，Hermite 元不足以保证相邻三角形上的函数具有连续导数。Argyris 元解决了这个问题。
	
.. proof:definition:: 三角形上的五次 Argyris 元
	 
  五次 Argyris 元定义如下：

  #. `K` 是一个（非退化）三角形，
  #. `\mathcal{P}` 是 `K` 上五次多项式构成的空间，
  #. `\mathcal{N}` 定义如下：
     
     * 取 `p` 在三个顶点处的值，
     * 取 `p` 的梯度在三个顶点处的值，
     * 取 `p` 的 Hessian 矩阵在三个顶点处的值，
     * 取 `p` 的梯度沿三角形三条边法向的分量。
       
整体连续性
-----------------

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490691454"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=f384b387-f65a-4f9e-a582-ac8e00b8760e>`__

接下来，我们需要了解如何将有限元拼接起来，从而构造定义在三角剖分（网格）上的函数空间。为此，我们需要建立一套语言，用来描述不同单元区域上的有限元函数之间如何连接。

.. proof:definition:: 有限元空间

   设 `\mathcal{T}` 是由三角形 `K_i` 构成的三角剖分，每个三角形对应一个有限元 `(K_i,\mathcal{P}_i,\mathcal{N}_i)`。若函数空间 `V` 中的每个函数 `u` 对每个 `K_i\in\mathcal{T}` 都满足 `u|_{K_i}\in
   \mathcal{P}_i`，则称 `V` 为 `\mathcal{T}` 上的有限元空间。
   
仅给定有限元集合并不能唯一确定有限元空间，因为我们还需要规定三角形之间的连续性要求；本章将讨论这些要求。

.. proof:definition:: 有限元空间
		      
   若有限元空间 `V` 中的所有函数 `u\in
   V` 都属于 `C^m`，则称 `V` 为 `C^m` 有限元空间。

下面的引理将帮助我们检查有限元函数的连续性。
   
.. _cty:		      
.. proof:lemma:: 连续性引理
		 
   设 `\mathcal{T}` 是 `\Omega` 上的一个三角剖分，`V` 是定义在 `\mathcal{T}` 上的有限元空间。
   以下两个陈述等价。
   
   #. `V` 是 `C^m` 有限元空间。 
   #. 以下两个条件成立。
      
     * 对于 `\mathcal{T}` 中的每个顶点 `z`，设 `\{K_i\}_{i=1}^m` 是包含 `z` 的三角形集合。那么，对所有函数 `u\in V`，都有 `u|_{K_1}(z)=u|_{K_2}(z)=\ldots = u|_{K_m}(z)`；对于所有阶数不超过 `m` 的偏导数，也有同样的结论。
     * 对于 `\mathcal{T}` 中的每条边 `e`，设 `K_1`、`K_2` 是包含 `e` 的两个三角形。那么，对于边 `e` 的所有内点 `z`，都有 `u|_{K_1}(z) = u|_{K_2}(z)`；对于所有阶数不超过 `m` 的偏导数，也有同样的结论。

.. proof:proof::
   
   `V` 在每个三角形 `K` 上都是多项式，因此在每个三角形内部的点处连续，这一点显然。我们只需检查顶点处以及边内部的点处是否连续；这等价于第二个条件的两部分。

这意味着，我们只需保证多项式及其导数在顶点和边上相等（类似的想法也适用于更高维情形）。为此，我们需要把节点变量（及其对应的节点基函数）适当地分配给每个三角形 `K` 的顶点、边等几何实体。首先，我们来介绍相关术语。

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490691352"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=22aab3d8-2041-4c42-9d18-ac8e00be66ab>`__

.. proof:definition:: 局部网格实体与全局网格实体

   设 `K` 是一个三角形。`K` 的局部网格实体包括顶点、边以及 `K` 本身。三角剖分 `\mathcal{T}` 的全局网格实体包括构成 `\mathcal{T}` 的顶点、边和三角形。

给出这个定义后，我们现在可以讨论如何将节点变量分配给几何剖分中的局部网格实体。
   
.. proof:definition:: 局部几何分解

   设 `(K,\mathcal{P},\mathcal{N})` 是一个有限元。如果每个对偶基函数 `N_i` 都能与某个单独的网格实体 `w\in W` 关联，并且对任意 `f\in\mathcal{P}`，都可以通过在 `w` 上取 `f` 及其导数来计算 `N_i(f)`，那么就称该有限元具有一个（局部）几何分解。

.. proof:exercise::

   考虑如下定义的有限元：

   #. `K` 是单位区间 `[0,1]`
   #. `P` 是 `K` 上二次多项式构成的空间，
   #. 节点变量为：

      .. math::
	 
	 N_0[v] = v(0), N_1[v] = v(1), N_2[v] = \int_0^1 v(x)\,d x.

  用单项式基 `\{1, x, x^2\}` 表示 `P` 中对应的节点基。给出该有限元的 `C^0` 几何分解（并证明它确实是 `C^0`）。

   
.. dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490691251"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=9f363ae5-0174-4fe1-94e9-ac8e00e7f271>`__
   
要讨论 `C^m` 连续性，我们还需引入一些关于 `K` 的拓扑结构的术语。
   
.. proof:definition:: 局部网格实体的闭包

   设 `w` 是三角形的一个局部网格实体。`w` 的闭包是包含在 `w` 中的局部网格实体所构成的集合（包括 `w` 本身）。

这样，我们就可以定义局部几何分解的连续性阶数。
   
.. proof:definition:: \(C^m\) 几何分解

   设 `(K,\mathcal{P},\mathcal{N})` 是具有几何分解 `W` 的有限元。若对每个局部网格实体 `w`，都存在 `\mathcal{N}_w \subset \mathcal{N}`，使得

   #. 所有 `N\in \mathcal{N}_w` 都与 `W` 中包含于 `w` 的闭包内的元素相关联；
   #. `(w,\mathcal{P}|_w,\mathcal{N}_w)` 是一个有限元，其中 `\mathcal{P}|_w` 是 `\mathcal{P}` 在 `w` 上的限制，
   则称 `W` 是一个 `C^0` 几何分解。
   
   此外，若对每个局部网格实体 `w`，都存在
   `\mathcal{N}_w \subset \mathcal{N}`，使得
   
   #. 所有 `N\in \mathcal{N}_w` 都与 `W` 中包含于 `w` 的闭包内的元素相关联；
   #. `(w,\nabla\mathcal{P}|_w,\mathcal{N}_w)` 是一个有限元，

   其中 `\nabla\mathcal{P}|_w` 是 `\nabla\mathcal{P}` 在 `w` 上的限制；

  .. math::

     \nabla\mathcal{P} = \{ u : u = \nabla v, \, v \in \mathcal{P}\}.

  这个想法可以用类似的方式推广到 `C^m` 有限元。
     
这个定义背后的想法是：若两个三角形 `K_1` 和 `K_2` 在顶点 $v$ 处相接，且对应的有限元分别为 `(K_1,\mathcal{P}_1, \mathcal{N}_1)` 和 `(K_2,\mathcal{P}_2,
`\mathcal{N}_2)`，那么可以选取节点变量 `\mathcal{N}_{1,v}` 和
`\mathcal{N}_{2,v}`，使得 `f`（当 `m=1` 时，还包括 `f` 的导数）在 `K_1` 和 `K_2` 中于 `v` 处取相同的值。

类似地，若 `K_1` 和 `K_2` 沿边 `e` 相接，那么只要与该边相关联的节点变量 `\mathcal{N}_{1,e}` 和 `\mathcal{N}_{2,e}` 作用于 `u` 时取值相同，`u` 就会在该边两侧达到 `C^m` 连续。我们只需定义这些对应关系。

下面通过几个练习来探讨这个定义。

.. proof:exercise::
   
   证明：`k` 次拉格朗日有限元具有 `C^0` 几何分解。

.. _exer-argyris:
   
.. proof:exercise::
   
   证明 Argyris 元的几何分解是 `C^1` 连续的。
   
.. dropdown:: 此处提供以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490691153"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

..
  第 4 周内容结束
	    
    帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=3d816037-2cb7-4eb2-b441-ac8e00ea1551>`__
   
现在，我们利用几何分解，在整个三角剖分（网格）上构造全局有限元空间。只需定义相邻两个三角形上的有限元节点变量之间何谓“对应”。

我们先考虑在三角形之间不连续的函数空间，再定义 `C^m` 连续子空间。

.. proof:definition:: 不连续有限元空间
   
   设 `\mathcal{T}` 是一个三角剖分，每个三角形 `K_i` 上都有有限元
   `(K_i,P_i,\mathcal{N}_i)`。相应的不连续有限元空间 `V` 定义为
   
   .. math::

      V = \left\{u: u|_{K_i} \in P_i, \, \forall K_i \in \mathcal{T}\right\}.

   这定义了一族不连续有限元空间。
   
.. proof:example:: 不连续 Lagrange 有限元空间

   设 `\mathcal{T}` 是一个三角剖分，并且对每个三角形 `K_i\in
   \mathcal{T}`，都配有次数为 `k` 的拉格朗日单元
   `(K_i,P_i,\mathcal{N}_i)`。相应的不连续有限元空间记为 `Pk` DG，
   称为次数为 `k` 的不连续拉格朗日有限元空间。
   
接下来，我们需要把每个单元中的每个节点变量关联到三角剖分
`\mathcal{T}_h` 的某个顶点、边或三角形上，也就是关联到全局网格实体上。
下面的定义说明如何选取这种关联。

.. proof:definition:: 全局 \(C^m\) 几何分解

    设 `\mathcal{T}` 是一个三角剖分，其有限元为
    `(K_i,\mathcal{P}_i,\mathcal{N}_i)`，且每个有限元都有一个 `C^m` 几何
    分解。假设对于每个全局网格实体 `w`，包含 `w` 的 `n_w` 个三角形各自
    配有有限元 `(K_i,\mathcal{P}_i,\mathcal{N}_i)`，并且每个有限元中都有
    `M_w` 个与 `w` 关联的对偶基函数。此外，可以将这些基函数编号为
    `N^w_{i,j}\in\mathcal{N}_i`，其中 `j=1,\ldots,M_w`，使得对所有函数
    `u\in C^m(\Omega)`，都有
    `N^w_{1,j}(u|_{K_1})=N^w_{2,j}(u|_{K_2})=\ldots =
    N^w_{n_w,j}(u|_{K_n}), \quad, j=1,\ldots,M_w`。

    将 `\mathcal{T}` 上的这些有限元与上述全局网格实体上的对偶基函数编号
    方式结合起来，称为一个全局 `C^m` 几何分解。

现在，我们利用这个全局 `C^m` 几何分解，在该三角剖分上构造有限元空间。
   
.. proof:definition:: 由全局 \(C^m\) 几何分解构造有限元空间

   设 `\mathcal{T}` 是一个三角剖分，其有限元为
   `(K_i,\mathcal{P}_i,\mathcal{N}_i)`，且每个有限元都有一个 `C^m` 几何
   分解；令 `\hat{V}` 为相应的不连续有限元空间。于是，全局 `C^m` 几何
   分解定义了 `\hat{V}` 的一个子空间 `V`，其中包含所有满足下列条件的函数
   `u`：对每个网格实体 `w\in\mathcal{T}`，都有
   `N^w_{1,j}(u|_{K_1})=N^w_{2,j}(u|_{K_2})=\ldots = N^w_{n_w,j}(u|_{K_{n_w}}), \quad j=1,\ldots,M_w`。

下面的结果表明，全局 `C^m` 几何分解是一种有用的定义。
   
.. proof:lemma::

   设 `V` 是由全局 `C^m` 几何分解定义的有限元空间。那么，`V` 是一个 `C^m` 有限元空间。

.. proof:proof::
   
   根据局部 `C^m` 分解，顶点和边上的函数及其至 `m` 阶导数，可由与这些顶点和边关联的对偶基函数唯一确定。根据全局 `C^m` 分解，对偶基函数的取值一致意味着顶点和边上的函数及其至 `m` 阶导数一致。因此，由 :numref:`Lemma {number}<cty>` 可知，这些函数属于 `C^m`。

下面举几个例子，证明可作为练习。
   
.. proof:example::
   
   由次数为 `k` 的拉格朗日元构成的 `C^0` 全局分解所定义的有限元空间，称为次数为 `k` 的连续拉格朗日有限元空间，记作 `Pk`。

.. proof:example::
   
   由五次 Argyris 元构成的 `C^1` 全局分解所定义的有限元空间，称为 Argyris 有限元空间。
   
本节构建了有限元空间的一套理论工具。下一节将研究连续函数能否被有限元函数良好逼近。
