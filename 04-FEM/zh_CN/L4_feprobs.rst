.. default-role:: math

.. _fe_problems:

有限元问题：可解性与稳定性
===================================================

.. dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490671279"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

   帝国理工学院的学生还可以在 Panopto 上`观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=fd348dc9-840d-41ac-8906-ac8f00b77a93>`__。

在第 1 节中，我们看过单位正方形上泊松方程的有限元近似例子，下面重新回顾一下。

.. proof:definition::
  
   泊松方程解 `u_h` 的有限元近似 `u_h \in \mathring{V}_h` 定义为
   
   .. math::
      :label: 
	    
      \int_\Omega \nabla v \cdot \nabla u_h \, d x =
      \int_\Omega vf \, d x, \quad \forall v\in \mathring{V}_h.

一个基本问题是，解 `u_h` 是否存在且唯一。这个问题具有实际意义：如果这些条件不成立，那么由 `u_h` 的基函数系数构成的矩阵—向量方程组就无解。为了回答这个近似（以及相关方程的其他近似）所涉及的问题，我们将运用一些关于定义在希尔伯特空间上的线性问题的一般数学工具。事实证明，这些工具还有助于我们证明近似解 `u_h` 收敛到精确解 `u`，并说明这种收敛的含义。

有限元空间与其他希尔伯特空间
----------------------------------------------

在前几节中，我们介绍了有限元空间的概念。这类空间包含定义在区域 `\Omega` 上的某些函数。有限元空间是向量空间的例子（因此名称中有“空间”一词）。

.. proof:definition:: 向量空间

    实数域 `\mathbb{R}` 上的向量空间是一个集合 `V`，配有加法运算 `+:V\times V\to V` 和数乘运算 `\times:\mathbb{R}\times V \to V`，并满足：

    #. 存在唯一的零元 `e\in V`，使得：
        * 对所有 `k\in\mathbb{R}`，都有 `k\times e = e`；
        * 对所有 `v \in V`，都有 `0\times v = e`；
        * 对所有 `v \in V`，都有 `e+v = v`。

    #. `V` 对加法和数乘封闭，即对所有 `u,v\in V`、`a\in\mathbb{R}`，都有 `a\times u + v\in V`。

.. proof:lemma::

   设 `V` 是有限元空间，则 `V` 是向量空间。

.. proof:proof::
   
   首先注意到，零函数 `u(x):=0` 属于 `V`，并且满足上述性质。进一步，设 `u,v\in V`，且 `a\in\mathbb{R}`。将 `u+av` 限制在每个三角形 `K_i` 上时，都有 `u+av\in P_i`。此外，在每个相邻网格单元共用的网格实体上，两侧三角形对应的节点变量相同。因此，`u+av\in V`。

现在我们来介绍向量空间上的双线性型。双线性型很重要，因为它们将表示线性偏微分方程有限元近似的左端。


.. proof:definition:: 双线性型
		      
   向量空间 `V` 上的双线性型 `b(\cdot,\cdot)` 是映射
   `b:V\times V\to \mathbb{R}`，并满足：

   #. 对任意 `w`，映射 `v\to b(v,w)` 关于 `v` 是线性映射。      
   #. 对任意 `w`，映射 `v\to b(w,v)` 关于 `v` 是线性映射。

  如果还满足对所有 `v,w\in V` 都有 `b(v,w)=b(w,v)`，那么该双线性型称为对称双线性型。

下面给出有限元空间上两个重要的双线性型例子。
  
.. proof:example::

   设 `V_h` 为有限元空间。以下是 `V_h` 上的双线性型：

   .. math::

      b(u,v) &= \int_\Omega u  v \, d x, 

      b(u,v) &= \int_\Omega \nabla u \cdot \nabla v \, d x.

要把向量空间变成希尔伯特空间，我们需要选定一个内积。
   
.. proof:definition:: 内积
		      
   实内积记作 `(\cdot,\cdot)`，它是向量空间 `V` 上的对称双线性型，并满足

   #. `(v,v)\geq 0` `\forall v\in V`，
   #. `(v,v)=0\iff v=0`。

由此可以给出下面的定义。

.. proof:definition:: 内积空间
		      
   配备内积的向量空间 `(V, (\cdot,\cdot))` 称为内积空间。

下面介绍有限元空间中两种重要的内积。

.. proof:definition:: \(L^2\) 内积
		      
   设 `f`、`g` 是 `L^2(\Omega)` 中的两个函数。`f` 与 `g` 的 `L^2` 内积定义为

   .. math::

      ( f,g)_{L^2} = \int_{\Omega} fg \, d x.

如果把 `L^2` 中的函数理解为关于关系 `f\equiv g \iff \int_\Omega (f-g)^2\, d
x=0` 的等价类，那么 `L^2` 内积满足条件 2。

.. proof:definition:: \(H^1\) 内积

   设 `f`、`g` 是两个 `C^0` 有限元函数。`f` 与 `g` 的 `H^1` 内积定义为

   .. math::

      ( f,g)_{H^1} = \int_{\Omega} fg + \nabla f\cdot \nabla g \, d x.

`H^1` 内积满足条件 2，因为

.. math::

   ( f,f)_{L^2} \leq  ( f,f)_{H^1}.

施瓦茨不等式是估计内积大小的有用工具。

.. proof:theorem:: 施瓦茨不等式
		   
   若 `(V,(\cdot,\cdot))` 是内积空间，则

   .. math::

      |(u,v)| \leq (u,u)^{1/2}(v,v)^{1/2}.

   当且仅当存在某个 `\alpha\in\mathbb{R}` 使得 `u=\alpha v` 时，等号成立。

.. proof:proof::

   参见向量空间课程。

我们的可解性条件会用到范数。范数用来度量向量空间中元素的大小（在这里就是有限元函数的大小）。

.. proof:definition:: 范数

   给定向量空间 `V`，范数 `\|\cdot\|` 是一个从 `V` 到 `\mathbb{R}` 的函数，并满足

   #. `\|v\|\geq 0,\,\forall v \in V`,
   #. `\|v\| = 0 \iff v=0`,
   #. `\|cv\|=|c|\|v\| \,\forall c\in \mathbb{R}, v\in V`,
   #. `\|v+w\| \leq \|v\|+\|w\|`.

对于内积空间，有一种自然的范数定义。

.. proof:lemma::
   
   设 `(V,(\cdot,\cdot))` 是内积空间。则 `\|v\|=\sqrt{(v,v)}`
   在 `V` 上定义了一个范数。

.. proof:proof::
   
   由双线性可知

   .. math::

      \|\alpha v\| = \sqrt{(\alpha v,\alpha v)} = \sqrt{\alpha^2( v,v)}=|\alpha|\|v\|,

   因此性质 3 成立。
   
   `\|v\|=( v,v)^{1/2} \geq 0`，因此性质 1 成立。

   若 `0=\|v\|=( v,v)^{1/2} \implies (v,v)=0 \implies v=0`，因此性质 2 成立。

   最后，我们验证三角不等式（性质 4）。

   .. math::

      \|u+v\|^2  &= (u+v,u+v)
      
      &= (u,u) + 2(u,v) + (v,v)
      
      &= \|u\|^2 + 2(u,v) + \|v\|^2
      
      &\leq \|u\|^2 + 2\|u\|\|v\| + \|v\|^2 \quad \mbox{[Schwarz]},
      
      &= (\|u\|+\|v\|)^2,

   因此 `\|u+v\|\leq \|u\|+\|v\|`。

下面引入一个有用的术语。
   
.. proof:definition:: 范数空间

   配备范数 `\|\cdot\|` 的向量空间 `V` 称为赋范向量空间，记作 `(V,\|\cdot\|)`。

为了结束对希尔伯特空间的讨论，我们需要回顾完备性的概念（你可能在分析课程中学过这个概念）。这似乎不太重要，因为有限元空间都是有限维的；但稍后我们会讨论由越来越小的三角形构成的一系列有限元空间，此时完备性就变得重要了。

完备性取决于柯西序列这一概念。

.. proof:definition:: 柯西序列

   赋范向量空间 `(V,\|\cdot\|)` 中的柯西序列是指满足下述条件的序列 `\{v_i\}_{i=1}^{\infty}`：当 `j,k\to \infty` 时，`\|v_j-v_k\|\to 0`。

由此可以定义完备性。

.. proof:definition:: 完备赋范向量空间

   若赋范向量空间 `(V,\|\cdot\|)` 中的每个柯西序列都有极限 `v\in V`，且 `\|v-v_j\|\to 0`（当 `j\to\infty` 时），则称该空间完备。

最后，我们来给出希尔伯特空间的定义。
   
.. proof:definition:: 希尔伯特空间

   如果内积空间 `(V,(\cdot,\cdot))` 所对应的赋范空间 `(V,\|\cdot\|)` 是完备的，那么它就是希尔伯特空间。

所有有限维赋范向量空间都是完备的。因此，配备 `L^2` 或 `H^1` 内积的 `C^0` 有限元空间都是希尔伯特空间。后面我们会把有限元空间视为无限维希尔伯特空间的子空间。

.. _sec-linearforms:

希尔伯特空间上的线性泛函
------------------------------

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490671029"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=723914b3-4d55-476e-a8ef-ac8f00bca305>`__

现在，我们将在希尔伯特空间上建立一些结构，以便讨论其中的变分问题。这些问题包括有限元近似，例如前面讨论过的泊松问题。

线性泛函很重要，因为它们将表示偏微分方程有限元近似的右端项。

.. proof:definition:: 连续线性泛函

   设 `H` 是希尔伯特空间，其范数为 `|\cdot|_H`。

   #. 泛函 `L` 是从 `H` 到 `\mathbb{R}` 的映射。
   #. 若对 `u,v\in H`、`\alpha\in \mathbb{R}`，都有 `L(u+\alpha v)=L(u)+\alpha L(v)`，则泛函 `L:H\to \mathbb{R}` 是线性的。
   #. 若存在 `C>0`，使得

      .. math::

	 |L(u)-L(v)| \leq C\|u-v\|_H \quad \forall u,v\in H.

线性泛函在下面这个意义上是“良好”的。
      
.. proof:definition:: 有界泛函

   若存在 `C>0`，使得

   .. math::

      |L(u)| \leq C\|u\|_H, \quad \forall u\in H.

对于线性泛函，有界性与连续性之间存在如下关系。
      
.. proof:lemma:: 

   设 `L:H\to\mathbb{R}` 是一个线性泛函。那么，`L` 连续，当且仅当它有界。

.. proof:proof::

   若 `L` 有界，则 `L(u)\leq C\|u\|_{H} \implies |L(u)-L(v)| = |L(u-v)| \leq C\|u-v\|_{H} \, \forall u,v\in H,`，即 `L` 连续。

   另一方面，若 `L` 连续，则 `|L(u-v)| \leq C\|u-v\|_{H}
   \quad \forall u,v\in H`。取 `v=0`，则 `|L(u)| = |L(u-0)| \leq
   C\|u-0\|_H = C\|u\|_H`，即 `L` 有界。

我们还可以把有界线性泛函看作向量空间中的元素。

.. proof:definition:: 对偶空间

   设 `H` 是一个希尔伯特空间。对偶空间 `H'` 是由连续（或有界）线性泛函 `L:H\to \mathbb{R}` 构成的空间。

对偶空间还可以赋予一个范数。

.. proof:definition:: 对偶范数

   设 `L` 是 `H` 上的连续线性泛函，则

   .. math:: 

      \|L\|_{H'} = \sup_{0\neq v\in H}\frac{L(v)}{\|v\|_H}.

从 `H` 到 `H'` 有一个简单的映射。

.. proof:lemma:: 

   设 `u\in H`。定义泛函 `L_u:H\to \mathbb{R}`：

   .. math::

      L_u(v) = (u,v), \quad \forall v\in H,

   则该泛函是线性且连续的。

.. proof:proof::

   对于 `v,w\in H` 和 `\alpha\in\mathbb{R}`，有

   .. math::

      L_u(v+\alpha w) = (u,v+\alpha w) = (u,v) + \alpha(u,w) = L_u(v)
      + \alpha L_u(w).

   因此 `L_u` 是线性的。

   由 Schwarz 不等式可知，`L_u` 有界：

   .. math::
      
      |L_u(v)| = |(u,v)| \leq C\|v\|_H \mbox{ with }C=\|u\|_H.

下面这个著名定理说明，反过来也成立。

.. proof:theorem:: Riesz 表示定理

   对于 `H` 上任意连续线性泛函 `L`，都存在 `u\in H`，使得

   .. math::

      L(v) = (u,v)\quad \forall v\in H.

   此外，

   .. math::

      \|u\|_H = \|L\|_{H'}.

.. proof:proof::

   参见希尔伯特空间课程或教材。

希尔伯特空间上的变分问题
--------------------------------------

.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670887"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=bd3cfdc3-746d-42f4-96b5-ac8f00c44327>`__

我们将讨论可以表述为以下形式的有限元方法。

.. proof:definition:: 线性变分问题
		      
   设 `b(u,v)` 是希尔伯特空间 `V` 上的双线性型，`F` 是 `V` 上的线性型。由此定义一个线性变分问题：求 `u\in V`，使得

   .. math::

      b(u,v) = F(v), \quad \forall v\in V.  

下面讨论线性偏微分方程有限元离散中的一些重要例子。
      
.. proof:example:: \(Pk\) 离散化的（修正）Helmholtz 问题（Neumann 边界条件）
		   
   对于某个已知函数 `f`，

   .. math::
   
      b(u,v) &= \int_\Omega uv + \nabla u \cdot \nabla v \, d x,

      F(v) &= \int_\Omega vf \, d x,

   且 `V` 是 `\Omega` 上某个三角剖分对应的连续有限元空间 `Pk`。

.. proof:example:: 泊松方程的 \(Pk\) 离散（部分狄利克雷边界条件）

   对于某个已知函数 `f`，

   .. math::
      
      b(u,v) &= \int_\Omega \nabla u \cdot \nabla v \, d x,

      F(v) &= \int_\Omega vf \, d x,

   且 `V` 是 `\Omega` 上某个三角剖分对应的连续有限元空间的子空间，其中函数在
   `\Gamma_0\subseteq \partial \Omega` 上为零。

.. proof:example:: 泊松方程的 \(Pk\) 离散（纯诺伊曼边界条件）

   对于某个已知函数 `f`，

   .. math::

      b(u,v) &= \int_\Omega \nabla u \cdot \nabla v \, d x,

      F(v) &= \int_\Omega vf \, d x,

   且 `V` 是 `\Omega` 上某个三角剖分对应的连续有限元空间的子空间，其中函数满足

   .. math::

      \int_\Omega u \, d x = 0.

.. dropdown:: 以下内容的视频录像可在此观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670764"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=39973b08-a56a-41e6-b1c8-ac8f00c5b325>`__
      
现在我们介绍双线性型的两个重要性质，它们决定线性变分问题是否可解。第一个性质是连续性。

.. proof:definition:: 连续双线性型

   如果存在常数 `0<M<\infty`，使得

   .. math::

      |b(u,v)| \leq M\|u\|_V\|v\|_V.

第二个性质是强制性。
      
.. proof:definition:: 强制双线性形式
		      
   如果存在常数 `0<\gamma<\infty`，使得

   .. math::

      b(u,u) \geq \gamma\|u\|_V\|u\|_V.

下面的定理将这两个性质结合起来，为线性变分问题的解存在且唯一提供充分条件。

.. proof:theorem:: Lax–Milgram 定理

   设 `b` 是一个双线性形式，`F` 是一个线性泛函，`(V,\|\cdot\|)` 是一个
   Hilbert 空间。如果 `b` 连续且强制，`F` 连续，那么线性变分问题存在唯一解
   `u\in V`，并且

   .. math::

      \|u\|_V \leq \frac{1}{\gamma}\|F\|_{V'}.

.. proof:proof::

   参见 Hilbert 空间相关课程或教材。

我们将用这个结果证明有限元离散问题的可解性。特别是，我们还希望知道，当最大三角形边长 `h` 趋于零时，有限元离散问题仍然可解。这引出了下面的定义。

.. proof:definition:: 稳定性

   考虑一列三角剖分 `\mathcal{T}_h` 及其对应的有限元空间 `V_h`，其中 `h` 表示最大三角形直径。这些空间用于双线性形式为 `b(u,v)`、线性形式为 `L` 的变分问题。每个 `V_h` 都对应一个强制性常数 `\gamma_h`。

   如果 `\gamma_h \to \gamma>0` 且 `\|F\|_{V'_h}\to c <\infty`，那么
   我们称有限元离散是稳定的。

因此，采用与 `h` 无关的 `\|\cdot\|_V` 定义（例如 `L^2` 范数和 `H^1` 范数）很有用，这也是我们引入这些范数的原因。

有限元离散的可解性与稳定性
-----------------------------------------------------------------

本节将介绍一些用于证明双线性形式强制性和连续性的工具，并通过若干线性偏微分方程的有限元近似来说明这些工具的应用。

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670624"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=eca48c8e-3823-4653-8b4e-ac8f00c7c5ce>`__

我们从最简单的例子开始，在这个例子中，连续性和强制性都显而易见。

.. _thm-helm:

.. proof:theorem:: 求解（修正）Helmholtz 问题

   设 `b`、`L` 为 Helmholtz 问题中的双线性形式和线性泛函，且
   `\|f\|_{L^2}<\infty`。设 `V_h` 为定义在三角剖分 `\mathcal{T}` 上的 Pk 连续有限元空间。则有限元近似 `u_h` 存在，且离散格式在
   `H^1` 范数下稳定。

.. proof:proof::
   
   首先证明 `F` 的连续性。我们有

   .. math::

      F(v) = \int_\Omega fv \, d x \leq \|f\|_{L^2}\|v\|_{L^2}
      \leq \|f\|_{L^2}\|v\|_{H^1},

   因为 `\|v\|_{L^2}\leq \|v\|_{H^1}`。

   接下来证明 `b` 的连续性。

   .. math::

      |b(u,v)| = |(u,v)_{H^1}| \leq 1\times\|u\|_{H^1}\|v\|_{H^1},

   由 `H^1` 内积的 Schwarz 不等式可得。
   最后证明 `b` 的强制性。

   .. math::

      b(u,u) = \|u\|^2_{H^1} \geq 1\times\|u\|^2_{H^1},
      
   连续性常数和强制性常数均为 1，且与 `h` 无关，因此该离散格式稳定。

.. proof:exercise::
   
   设 `V` 是 `[0,1]` 上的一个 `C^0` 有限元空间，其定义在一维网格上，网格顶点为 `0=x_0<x_1<x_2<\ldots<x_{n-1}<x_n=1`。证明 `u\in V` 满足微积分基本定理，即

   .. math::

      \int_0^1 u' \, d x = u[1] - u[0],
  
  其中 `u'` 是通常的有限元导数，定义在 `L^2([0,1])` 中：将 `u` 限制到任意子区间 `[x_k,x_{k+1}]` 后，取其通常导数。

.. proof:exercise::
  
  设

  .. math::
     
     a(u,v) = \int_0^1\left(u'v' + u'v + uv\right)\, d x.

  设 `V` 是 `[0,1]` 上的一个 `C^0` 有限元空间，`\mathring{V}` 是由满足 `x=0` 和 `x=1` 处函数值为零的函数组成的子空间。利用上面有限元版本的微积分基本定理，证明

  .. math::

     a(v,v) = \int_0^1\left((v')^2 + v^2\right)\, d x := \|v\|_{H^1}^2, \quad \forall v\in \mathring{V}.

  由此得出，该双线性形式在 `\mathring{V}` 上具有强制性。

.. proof:exercise::

   考虑双线性形式为

   .. math::
   
      a(u,v) = \int_0^1 (u'v' + u'v + uv)\, d x,

   对应的变分问题，其微分方程为

   .. math::
      
      -u'' + u' + u = f.

   证明：相对于 `H^1` 内积，`a(\cdot,\cdot)` 在定义于 `[0,1]` 上的 `C^0` 有限元空间 `V` 上连续且具有强制性。

   提示：证明连续性时，只需使用三角不等式以及 `L^2` 范数与 `H^1` 范数之间的关系。证明强制性时，试着将 `a` 中的被积函数配方。

..
  第 7 周内容结束

对于 Helmholtz 问题，我们有

.. math::
   
   b(u,v) = \int_\Omega uv + \nabla u\cdot \nabla v \, d x = (u,v)_{H^1},

也就是说，`b(u,v)` 是 `u` 和 `v` 的 `H^1` 内积，因此连续性和强制性显然成立。
  
对于泊松问题，有

.. math::

   b(u,u) = \int_\Omega |\nabla u|^2 \, d x = |u|^2_{H^1} \neq \|u\|^2_{H^1},
   
这里回忆一下插值部分定义的 `H^1` 半范数。要证明强制性，还需要一些额外结果，因为 `b(u,u)` 不再等于 `H^1` 范数的平方。半范数具有范数的所有性质，唯独不满足 `|u|= 0 \nRightarrow u=0`；而拉克斯–米尔格拉姆定理恰恰需要这一性质。

.. _exe-pure-neumann:

.. proof:exercise::

   设 `\mathcal{T}_h` 是单位正方形区域 `\Omega` 上的一个三角剖分，`V` 是定义在 `\mathcal{T}_h` 上的 `C^0` 次数为 `k` 的拉格朗日有限元空间。泊松方程的纽曼边界条件有限元离散问题为：求 `u \in V`，使得

  .. math::
     
     \int_{\Omega} \nabla v \cdot \nabla u \, d x = \int_\Omega v f \, d x,
     \quad \forall v \in V,
  
  其中 `f` 是已知函数。证明该问题的双线性形式在 `V` 中不具有强制性。

对于泊松问题，强制性来自下面的均值估计。

.. Dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670529"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e17f74a6-97ec-47fd-bcf4-ac8f00c9b784>`__

.. proof:lemma:: 有限元空间的均值估计

   设 `u` 属于一个 `C^0` 有限元空间，并定义

   .. math::

      \bar{u} = \frac{\int_\Omega u \, d x}{\int_\Omega \, d x}.

   因此，存在正常数 `C`，它与三角剖分无关，但依赖于（凸）`\Omega`，使得 

   .. math::

      \|u-\bar{u}\|_{L^2} \leq C|u|_{H^1}.

.. Dropdown:: 以下材料第一部分的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670428"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=610a0d00-6e89-4e7f-a7d1-ac8f00cc9fe5>`__

.. Dropdown:: 本节第二部分的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670299"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=aac8613a-f8f2-474f-bbe5-ac8f00cdbc26>`__
      
.. proof:proof::

   （证明与平均泰勒多项式估计的证明非常相似。）
   
   取 `\Omega` 中两点 `x` 和 `y`。注意，`f(s)=u(y+s(x-y))` 是关于 `s` 的连续分片多项式函数。设 `s_0 = 0 < s_1 < s_2 < \ldots < s_{k-1} < s_k = 1` 为直线段上的点 `y+s(x-y)` 与三角形边或顶点相交时对应的参数值。于是，将 `f` 限制在每个区间 `[s_i,s_{i+1}]` 上（`i=0,\ldots,k-1`）时，`f` 都是连续函数。这意味着

   .. math::

      f(s_{i+1}) - f(s_i) &= \int_{s_i}^{s_{i+1}} f'(s) \, ds

      &= \int_{s_i}^{s_{i+1}} (x-y)\cdot\nabla u(y+s(x-y)) \, ds,

   其中 `\nabla u` 是 `u` 的有限元导数。将上述结果从 `i=0` 求和到 `i=k-1`，得到

   .. math::
      
      u(x)=u(y) +\int_0^1
      (x-y)\cdot\nabla u(y+s(x-y))\, d s.

   那么

   .. math::
   
      u(x)-\bar{u} &= \frac{1}{|\Omega|}\int_{\Omega}u(x)-u(y)\, d y 

      &= \frac{1}{|\Omega|}\int_{\Omega}(x-y)\cdot \int_{s=0}^1 \nabla u(y + s(x-y)) \, d s\, d y,

   因此

   .. math::

      \|u-\bar{u}\|^2_{L^2(\Omega)}  &=  \frac{1}{|\Omega|^2}\int_{\Omega}
      \left(\int_\Omega (x-y)\cdot\int_{s=0}^1 \nabla u(y + s(x-y))\, d s
      \, d y\right)^2 \, d x,
      
      &\leq  \frac{1}{|\Omega|^2}\int_{\Omega}
      \int_\Omega |x-y|^2 \, d y
      \int_\Omega  \int_{s=0}^1 |\nabla u(y + s(x-y))|^2\, d s
      \, d y \, d x,  

      &\leq  C\int_{\Omega}
      \int_\Omega  \int_{s=0}^1 |\nabla u(y + s(x-y))|^2\, d s
      \, d y \, d x.

   为避免出现奇点，我们将这个积分拆成两部分：

   .. math::

      \|u-\bar{u}\|^2_{L^2(\Omega)} \leq C(I + II),

   其中

   .. math::
   
      I  &= \int_\Omega \int_{s=0}^{1/2} \int_\Omega
      | \nabla u(y+s(x-y))|^2 \, d y \, d s \, d x,
      
      II  &= \int_\Omega \int_{s=1/2}^2 \int_\Omega
      | \nabla u(y+s(x-y))|^2 \, d x \, d s \, d y,

   下面分别估计这两部分。

   为计算 `I`，作变量替换 `y \to y' = y + s(x-y)`，
   记 `\Omega'_s\subset \Omega` 为 `\Omega` 在此变换下的像。于是，

   .. math::

      I &= \int_\Omega \int_{s=0}^{1/2} \frac{1}{(1-s)^2}
      \int_{\Omega'_s} |\nabla u(y')|^2 \, d y' \, d s \, d x,
      
      &\leq \int_\Omega \int_{s=0}^{1/2} \frac{1}{(1-s)^2}
      \int_{\Omega} |\nabla u(y')|^2 \, d y' \, d s \, d x, 

      &= \frac{|\Omega|}{2} |\nabla u|^2_{H^1(\Omega)}.

   为计算 `II`，作变量替换 `x \to x' = y + s(x-y)`，
   记 `\Omega'_s\subset \Omega` 为 `\Omega` 在此变换下的像。于是，

   .. math::
   
      II &= \int_\Omega \int_{s=1/2}^2 \frac{1}{s^2}
      \int_{\Omega'_s} |\nabla u(x')|^2 \, d x' \, d s \, d y, 

      &\leq \int_\Omega \int_{s=1/2}^2 \frac{1}{s^2}
      \int_{\Omega} |\nabla u(x')|^2 \, d x' \, d s \, d y,
   
      &=|\Omega| |\nabla u|^2_{H^1(\Omega)}.

   合并以上结果，

   .. math::
      
      \|u-\bar{u}\|^2_{L^2(\Omega)} \leq C(I + II) = \frac{3C|\Omega|}{2}
      |u|_{H^1(\Omega)}^2,

   这就具有所需的形式。

.. Dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490670236"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=9652e5bd-ef4a-45e8-9a41-ac8f00ceae9d>`__
   
现在可以利用均值估计，证明纯 Neumann 条件下的 Poisson 问题可解。

.. proof:theorem:: 纯 Neumann 条件下的 Poisson 问题求解

   设 `b`、`L`、`V` 是纯 Neumann Poisson 问题对应的双线性形式、线性泛函和函数空间，并设
   `\|f\|_{L^2}<\infty`。令 `V_h` 为定义在三角剖分 `\mathcal{T}` 上的 Pk 连续有限元空间，并定义

   .. math::

      \bar{V}_h = \{u\in V_h:\bar{u}=0\}.
      
   则对 `\bar{V}_h`，有限元近似解 `u_h` 存在，且离散问题在 `H^1` 范数下稳定。

.. proof:proof::
   
   利用均值估计，对 `u\in\bar{V}_h`，有

   .. math::
      
      \|u\|_{L^2}^2=\|u-\underbrace{\bar{u}}_{=0}\|^2_{L^2} \leq C^2|u|_{H^1}^2.

   因而得到强制性结果：

   .. math::
      
      \|u\|_{H^1}^2 = \|u\|_{L^2}^2 + |u|_{H^1}^2 \leq (1+C^2)|u|_{H^1}^2 = (1+C^2)b(u,u).

   由 Schwarz 不等式可得连续性：

   .. math::
      
      |b(u,v)| \leq |u|_{H^1}|v|_{H^1} \leq \|u\|_{H^1}\|v\|_{H^1}.

强制性常数与 `h` 无关，因此该近似是稳定的。

.. Dropdown:: 以下材料的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490669992"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=58a9dd17-1ae8-4b9e-9781-ac8f0101a3c3>`__

要证明具有狄利克雷边界条件或部分狄利克雷边界条件的泊松问题具有强制性，还需要一些额外结果。我们先证明，散度定理同样适用于 `C^0` 有限元函数的有限元导数。

.. proof:lemma:: 有限元散度定理

   设 `\phi` 是一个 `C^1` 向量值函数，
   且 `u\in V` 属于一个 `C^0` 有限元空间。那么

   .. math::

      \int_{\Omega} \nabla\cdot(\phi u)\, d x = \int_{\partial\Omega}
      \phi\cdot n u\, d S,

   其中，`n` 是 `\partial\Omega` 的外法向量。

.. proof:proof::

   .. math::
      
      \int_\Omega\nabla\cdot(\phi u)\, d x  &= \sum_{K\in \mathcal{T}}
      \int_K \nabla\cdot(\phi u)\, d x,
   
      &= \sum_{K\in \mathcal{T}} \int_{\partial K}\phi\cdot n_K u\, d S,

      &= \int_{\partial\Omega} \phi\cdot n u\, d S
      + \underbrace{\int_\Gamma \phi\cdot(n^++n^-)u\, d S}_{=0}.

由此可以证明有限元迹定理。该定理将 `C^0` 有限元函数的 `H^1` 范数与该函数在边界上的限制的 `L^2` 范数联系起来。

.. proof:theorem:: 连续有限元迹定理

   设 `V_h` 是定义在多边形区域 `\Omega` 上、基于三角剖分 `\mathcal{T}` 的连续有限元空间。那么

   .. math::

      \|u\|_{L^2(\partial\Omega)} \leq C\|u\|_{H^1(\Omega)},

   其中，`C` 是一个只依赖于 `\Omega` 几何形状的常数。

.. proof:proof:: 

   第一步是构造一个 `C^1` 函数 `\xi`，使其在 `\Omega` 上满足
   `\xi\cdot n=1`。为此，我们先找一个三角剖分 `\mathcal{T}_0`（它与
   `\mathcal{T}` 无关），并在其上定义一个 `C^1` Argyris 有限元空间
   `V_0`。然后选取 `\xi`，使它的两个笛卡尔分量都属于 `V_0`，并满足边界
   条件。

   于是，

   .. math::
   
      \|u\|_{L^2(\partial\Omega)}^2 &=
      \int_{\partial\Omega} u^2 \, d S  = \int_{\partial\Omega}\xi\cdot n u^2\, d S,

      &= \int_\Omega \nabla\cdot (\xi u^2)\, d x,
      
      &= \int_\Omega u^2 \nabla\cdot \xi + 2u\xi\cdot\nabla u \, d x,
      
      &\leq \|u\|_{L^2}^2\|\nabla\cdot\xi\|_{\infty} + 2|\xi|_{\infty}
      \|u\|_{L^2}|u|_{H^1},

   因此，

   .. math::
   
      \|u\|_{L^2(\partial\Omega)}^2   &\leq \|u\|_{L^2}^2\|\nabla\cdot\xi\|_{\infty} + |\xi|_{\infty}
      \left(\|u\|_{L^2}^2 + |u|_{H^1}^2\right),
      
      &\leq C\|u\|_{H^1}^2,

   这里用到了算术—几何平均不等式 `2ab \leq
   a^2+b^2`。 

.. Dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490669782"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=1bc37dc7-ef3e-43f5-b111-ac8f010287cf>`__
   
现在，我们可以利用迹不等式证明带（全部或部分）狄利克雷条件的泊松问题有解。
      
.. proof:theorem:: 带部分狄利克雷条件的泊松问题的求解
      
   设 `b`、`L`、`V` 是带（部分）狄利克雷条件的泊松问题对应的双线性型和线性泛函，且
   `\|f\|_{L^2}<\infty`。设 `V_h` 是定义在三角剖分 `\mathcal{T}` 上的 Pk 连续有限元空间，并定义

   .. math::

      \mathring{V}_h = \{u\in V_h:u|_{\Gamma_0}\}.

   那么，对 `\mathring{V}_h`，有限元近似解 `u_h` 存在，且离散问题在 `H^1` 范数下是稳定的。

.. proof:proof::

   [证明摘自 Brenner 和 Scott。] 我们有

   .. math::
   
      \|v\|_{L^2(\Omega)}  &\leq \|v-\bar{v}\|_{L^2(\Omega)} + \|\bar{v}\|_{L^2(\Omega)},
      
      &\leq C|v|_{H^1(\Omega)} + \frac{|\Omega|^{1/2}}{|\Gamma_0|}
      \left|\int_{\Gamma_0}\bar{v}\, d S\right|,
 
      &= C|v|_{H^1(\Omega)} + \frac{|\Omega|^{1/2}}{|\Gamma_0|}
      \left(\left|\int_{\Gamma_0}\bar{v} - \underbrace{v}_{=0}\, d S\right|\right).

   我们有

   .. math::
   
      \left|
      \int_{\Gamma_0} (v-\bar{v})\, d s
      \right|
      =\left|
      \int_{\Gamma_0} 1 \times (v-\bar{v})\, d s
      \right|
      \leq |\Gamma_0|^{1/2}\|v-\bar{v}\|_{L^2(\partial\Omega)},
      
      \leq |\Gamma_0|^{1/2}C |v|_{H^1(\Omega)}.

   合并以上结果，得到

   .. math::

      \|v\|_{L^2(\Omega)} \leq C_1|v|_{H^1(\Omega)},

   因而具有强制性，

   .. math::
      
      \|v\|_{H^1(\Omega)}^2 \leq (1+C_1^2)b(v,v).

强制性常数与 `h` 无关，因此该近似是稳定的。

.. proof:exercise::
   
   给定 `f\in L^2(\Omega)`、`\sigma\in C^1(\Omega)`，求下列问题的有限元公式：

   .. math::
   
      -\sum_{i=1}^n \frac{\partial}{\partial x_i}\left(\sigma(x)\frac{\partial u}{\partial x_i}\right) = f, 
      \quad \frac{\partial u}{\partial n}=0\mbox{ on }\partial\Omega.

   若存在 `0<a<b`，使得对所有 `x\in
   \Omega` 都有 `a<\sigma(x)<b`，证明你的公式关于 `H^1` 范数连续且具有强制性。

.. proof:exercise::

   为泊松方程求一个 `C^0` 有限元公式：

   .. math::
      
      -\nabla^2 u = f, \quad u=g \mbox{ on }\partial \Omega,

   其中函数 `g` 属于 `C^2`，且其在
   `\partial\Omega` 上的限制属于 `L^2(\partial\Omega)`。
   推导离散化具有唯一解所需的条件。  

本节中，我们介绍了一些方法，用来证明由有限元离散化得到的亥姆霍兹问题和泊松问题的变分问题具有唯一解，且解在 `H^1` 范数下稳定。这意味着，我们可以放心地在计算机上求解这些问题；随着网格细化，解不会变得奇异。接下来，我们想进一步考察网格细化时数值解的变化：它们收敛到什么？

下一节将讨论这些问题。

..
  第 8 周内容结束