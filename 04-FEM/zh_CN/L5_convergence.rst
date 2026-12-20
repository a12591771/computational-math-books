.. default-role:: math

.. _convergence:

有限元近似的收敛性
============================================

本节介绍证明有限元近似收敛到偏微分方程精确解所需的工具。

.. Dropdown:: 此处可观看以下内容的录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490669563"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=5d2d1721-725f-43ef-bcdd-ac8f01056006>`__

弱导数
----------------

考虑一个三角剖分 `\mathcal{T}`，以及通过递归细化得到的三角剖分 `\mathcal{T}_h` 和相应的有限元空间 `V_h`。给定稳定的有限元变分问题，当 `h\to 0` 时，我们得到一列解 `u_h`，它们满足一个与 `h` 无关的界：

.. math::
      
   \|u_h\|_{H^1(\Omega)} \leq C.

这些解收敛到什么？我们需要找到一个希尔伯特空间，使所有 `V_h` 都包含在其中，并且该空间上的 `H^1` 范数能够延拓到有限元函数在 `h\to 0` 时的极限。

我们的首要任务是定义一种适用于所有有限元函数、且不依赖网格的导数。为此需要先作一些准备定义。我们先考虑一些非常光滑的函数，它们连同导数都在边界附近为零（这样我们就可以任意多次分部积分）。

.. proof:definition:: \(\Omega\) 上的紧支撑

   如果存在 `\epsilon>0`，使得当 `\min_{y\in\partial\Omega}|x-y|<\epsilon` 时 `u(x)=0`，则称函数 `u` 在 `\Omega` 上具有紧支撑。

.. proof:definition:: \(C^\infty_0(\Omega)\)
   
   我们用 `C^\infty_0(\Omega)` 表示 `C^\infty(\Omega)` 的子集，其中的函数在 `\Omega` 上具有紧支集。

接下来，我们将定义一个包含广义导数的空间。

.. proof:definition:: \(L^1_{loc}\)
		      
   对于三角形 `K \subset \mathrm{int}\,(\Omega)`，我们定义

   .. math::

      \|u\|_{L^1(K)} = \int_K |u|\, d x,

   以及

   .. math::

      L^1_K = \left\{u:\|u\|_{L^1(K)}<\infty\right\}.

   那么

   .. math::

      L^1_{loc} = \left\{
      f: f \in L^1(K) \quad \forall K\subset\mathrm{int}\,(\Omega)
      \right
      \}.

最后，我们可以引入导数本身的推广概念了。
      
.. proof:definition:: 弱导数
		      
   函数 `f\in L^1_{loc}(\Omega)` 的弱导数 `D_w^\alpha f\in L^1_{loc}(\Omega)` 定义为

   .. math::
   
      \int_\Omega \phi D_w^\alpha f \, d x = (-1)^{|\alpha|}
      \int_\Omega D^\alpha \phi f \, d x, \quad \forall \phi\in C^\infty_0(\Omega).

注意，这里没有边界项，因为 `\phi` 及其所有导数在边界上都为零。
      
现在我们来验证，这个导数与有限元导数的定义一致。

.. proof:lemma::

   设 `V` 是一个 `C^0` 有限元空间。那么，对 `u\in V`，有限元导数等于 `u` 的弱导数。

.. proof:proof:: 

   任取 `\phi\in C_0^\infty(\Omega)`，有

   .. math::

      \int_\Omega
      \phi \frac{\partial}{\partial x_i}|_{FE}u \, d x  = \sum_{K}\int_K \phi \frac{\partial u}{\partial x_i}\, d x,
      
      &= \sum_K\left(-\int_K \frac{\partial \phi}{\partial x_i} u \, d x + \int_{\partial K}
      \phi n_i u \, d S\right),

      &= -\sum_K\int_K \frac{\partial\phi}{\partial x_i} u \, d x = -\int_\Omega
      \frac{\partial \phi}{\partial x_i} u \, d x,

   如所需。

.. proof:exercise::

   设 `V` 是一个 `C^1` 有限元空间。对于 `u\in V`，证明 u 的有限元二阶导数等于 `u` 的弱二阶导数。

.. proof:exercise::


   设 `V` 是一个不连续有限元空间。对于 `u\in V`，证明弱导数一般不等于有限元导数（请找出一个反例）。
   
.. proof:lemma:: 

   对于 `u\in C^{|\alpha|}(\Omega)`，u 的通常“强”导数 `D^\alpha` 等于 `u` 的弱导数 `D_w^\alpha`。

.. proof:exercise::

   证明这个引理。

由于这些导数彼此等价，对于 `C^0` 有限元函数，我们无须区分强导数、弱导数和有限元一阶导数。从现在起，所有导数均指弱导数。


Sobolev 空间
--------------

.. Dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490880876"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=ab4667ea-fb50-461e-940f-ac8f010c13fa>`__

现在我们可以定义一个包含所有 `C^0` 有限元空间的函数空间。这样，我们就能考察当 `h\to 0` 时有限元近似的极限。

.. proof:definition:: Sobolev 空间 \(H^1\)

   `H^1(\Omega)` 是由下式定义的函数空间：

   .. math::

      H^1(\Omega) = \left\{
      u\in L^1_{loc}: \|u\|_{H^1(\Omega)}<\infty\right\}.

进一步地，Sobolev 空间 `H^k` 是所有具有有限 `H^k` 范数的函数构成的空间。
      
.. proof:definition:: Sobolev 空间 \(H^k\)

   `H^k(\Omega)` 是由下式定义的函数空间：
   
   .. math::

      H^k(\Omega) = \left\{
      u\in L^1_{loc}: \|u\|_{H^k(\Omega)}<\infty\right\}

由于当 `k<l` 时有 `\|u\|_{H^k(\Omega)} \leq \|u\|_{H^l(\Omega)}`，因此当 `k<l` 时，`H^l \subset H^k`。
      
如果我们要考察有限元函数列在这些 Sobolev 空间中的极限，那么这些空间的完备性就很重要；也就是说，极限仍属于这些空间。

.. proof:lemma:: \(H^k\) 空间是希尔伯特空间

   空间 `H^k(\Omega)` 是完备的。

   设 `\{u_i\}` 是 `H^k` 中的柯西序列。那么，`\{D^\alpha u_i\}`
   是 `L^2(\Omega)` 中的柯西序列（而 `L^2(\Omega)` 是完备的），因此对
   `|\alpha|\leq k`，存在 `v^\alpha \in L^2(\Omega)`，使得
   `D^\alpha u_i\to v^\alpha`。若 `w_j\to w` 在 `L^2(\Omega)` 中成立，且 `\phi\in
   C^\infty_0(\Omega)`，则

   .. math::

      \int_\Omega (w_j-w)\phi \, d x \leq \|w_j-w\|_{L^2(\Omega)}\|\phi\|_{L^\infty}\to 0.

   利用这个等式，我们得到

   .. math::
      
      \int_\Omega v^\alpha \phi \, d x  &= \lim_{i\to \infty} \int_\Omega
      \phi D^\alpha u_i \, d x,
      
      &= \lim_{i\to \infty} (-1)^{|\alpha|}\int_\Omega u_i D^\alpha\phi \, d x ,
 
      &= (-1)^{|\alpha|} \int_\Omega v D^\alpha \phi \, d x,

   即 `v^\alpha` 是 `u` 的弱导数，符合要求。

下面不加证明地引用几个深刻得多的结果。

.. proof:theorem:: \(H=W\)

   设 `\Omega` 是任意开集。那么 `H^k(\Omega)\cap C^\infty(\Omega)`
   在 `H^k(\Omega)` 中稠密。

其含义是：对任意函数 `u\in H^k(\Omega)`，都可以找到一个由 `C^\infty` 函数组成的序列 `u_i`，使其收敛到 `u`。这非常有用，因为我们可以用 `C^\infty` 函数计算许多量，再取极限。

.. _sobolev:

.. proof:theorem:: Sobolev 不等式

   设 `\Omega` 是一个具有 Lipschitz 边界的 `n` 维区域，`k` 是满足
   `k>n/2` 的整数。那么存在常数 `C`，使得

   .. math::

      \|u\|_{L^\infty(\Omega)} = \mathrm{ess}\sup_{x\in \Omega}|u(x)|
      \leq C\|u\|_{H^k(\Omega)}.

   此外，`u` 所属的 `L^\infty(\Omega)` 等价类中存在一个 `C^0` 连续函数。

前面我们已经对连续函数见过这个结果。这里的结论适用于 `H^k` 函数，并额外说明其等价类中存在一个 `C^0` 函数。其含义是：如果 `u\in H^k`，那么存在连续函数 `u_0`，使得满足 `u\neq u_0` 的点构成的集合面积／体积为零。

.. proof:corollary:: 导数的 Sobolev 不等式

   设 `\Omega` 是一个具有 Lipschitz 边界的 `n` 维区域，`k` 是满足
   `k-m>n/2` 的整数。那么存在常数 `C`，使得

   .. math::

      \|u\|_{W_\infty^m(\Omega)} :=
      \sum_{|\alpha|\leq m}\|D^\alpha u\|_{L^\infty(\Omega)}
      \leq C\|u\|_{H^k(\Omega)}.

   此外，`u` 所属的 `L^\infty(\Omega)` 等价类中存在一个 `C^m` 连续函数。

.. proof:proof::

   只需将 Sobolev 不等式应用于 `u` 的 `m` 阶导数。


PDE 的变分形式
--------------------------------

.. Dropdown:: 这里可以观看以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490669306"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=4ac5a081-3109-4b2f-86df-ac8f010fa52c>`__

现在，我们可以通过双线性型 `b(u,v)` 和线性型
`F(v)`，考虑定义在 `H^k` 空间上的线性变分问题：给定某个 `H^k`，求
`u\in H^k`，使得

.. math::

   b(u,v) = F(v), \quad \forall v \in H^k.

由于 `H^k` 是 Hilbert 空间，因此可以用 Lax–Milgram 定理分析 `H^k` 上线性变分问题的解是否存在且唯一。

例如，Helmholtz 问题的可解性可直接得到。

.. proof:theorem:: （修正）Helmholtz 问题的适定性

   `H^1` 上的 Helmholtz 变分问题满足 Lax–Milgram 定理的条件。

.. proof:proof::

   `C^0` 有限元空间的证明可直接推广到 `H^1`。

接下来，我们将建立 Helmholtz 变分问题的解与强形式 Helmholtz 方程之间的联系，

.. math::

   u - \nabla^2 u = f, \quad \frac{\partial u}{\partial n} = 0, \mbox{ on } \partial\Omega.

基本思路是：取 Helmholtz 变分问题的一个解，对它分部积分（前提是分部积分有意义），便可看出该解满足强形式方程。对于 `H^k` 中的函数，边界值不易解释，因为这类函数不一定在边界上有定义。我们作如下定义。

.. proof:definition:: \(H^1\) 函数的迹

   设 `u\in H^1(\Omega)`，并取 `u_i\in C^\infty(\Omega)` 使得
   `u_i\to u`。我们将 `u_i` 在 `\partial\Omega` 上的限制的极限定义为
   `\partial\Omega` 上的迹 `u|_{\partial\Omega}`。由极限的唯一性可知，此定义是唯一的。

我们可以将有限元函数的迹不等式直接推广到 `H^1` 函数。

.. proof:lemma:: \(H^1\) 函数的迹定理
		 
   设 `u \in H^1(\Omega)`，其中 `\Omega` 是多边形区域。那么迹
   `u|_{\partial\Omega}` 满足

   .. math::

      \|
      u\|_{L^2(\partial\Omega)} \leq C\|u\|_{H^1(\Omega)}.  

这一结果的含义是：若 `u\in H^1(\Omega)`，则
`u|_{\partial\Omega}\in L^2(\partial\Omega)`。
      
.. proof:proof::
   
   仿照 `C^0` 有限元函数的证明，取 `u\in
   C^\infty(\Omega)`，再令其在 `H^1(\Omega)` 中取极限。

由此可知，何时分部积分公式有意义。
   
.. proof:lemma::
   
   设 `u\in H^2(\Omega)`、`v\in H^1(\Omega)`。则

   .. math::
      \int_\Omega (-\nabla^2 u)v \, d x
      = \int_\Omega \nabla u\cdot\nabla v \, d x - \int_{\partial \Omega}
      \frac{\partial u}{\partial n} v\, d S.

.. proof:proof::

   首先注意到，`u\in H^2(\Omega)\implies \nabla u \in (H^1(\Omega))^d`。
   因此

   .. math

      \| v\nabla u\|_{H^1(\Omega)} \leq  \|v\|_{H^1(\Omega)}\|\nabla u\|_{H^1(\Omega)}
      \implies v\nabla u \in H^1(\Omega).

   然后，取 `v_i\in C^\infty(\Omega)` 和 `u_i\in C^\infty(\Omega)`，使它们分别收敛到 `v` 和 `u`，且 `v_i\nabla u_i\in C^\infty(\Omega)` 收敛到 `v\nabla u`。这些函数满足该等式；对极限取值即可得到结论。

.. Dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490668791"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=11a1d9f5-c1e9-41c1-9207-ac8f01127eac>`__
   
现在，我们已经具备了所需的一切，可以证明强形式方程的解也是变分问题的解。只需代入公式并分部积分即可。
   
.. proof:lemma::

   设 `f\in L^2`，
   且 `u\in H^2(\Omega)` 是下列方程的解

   .. math::
      
      u - \nabla^2 u = f, \quad \frac{\partial u}{\partial n} = 0 \mbox{ on } \partial\Omega,

   这里的解是指在 `L^2` 意义下满足方程，即 `\|u-\nabla^2 u - f\|_{L^2}=0`。那么，
   `u` 是 Helmholtz 方程变分形式的解。

.. proof:proof::
   
   `u\in H^2\implies \|u\|_{H^2}<\infty\implies \|u\|_{H^1}<\infty\implies
   u\in H^1`。用测试函数 `v\in H^1` 乘以方程，并应用前一个命题，得到

   .. math::
      
      \int_\Omega uv + \nabla u\cdot\nabla v\, d x = \int_\Omega fv \, d x, 
      \quad \forall v \in H^1(\Omega),

   这正是所需结论。

现在我们反过来证明：变分问题的解也是强形式方程的解。为此，我们需要对解的光滑性作更强的假设：要求它属于 `H^2`，而不只是 `H^1`。
   
.. proof:theorem::
   
   设 `f\in L^2(\Omega)`，并假设 `u\in H^2(\Omega)` 是多边形区域 `\Omega` 上变分 Helmholtz 方程的解。那么，`u` 也满足带齐次 Neumann 边界条件的强形式 Helmholtz 方程。

.. proof:proof::

   对于 `u\in H^2` 和 `v\in C^\infty_0(\Omega)\in
   H^1`，利用分部积分可得

   .. math::
   
      \int_\Omega (u-\nabla^2 u -f)v\, d x = \int_\Omega uv + \nabla u\cdot\nabla
      v - vf \, d x = 0.

   这是一个标准结论：`C^\infty_0(\Omega)` 在 `L^2(\Omega)` 中稠密（即每个 `L^2` 函数都可以用 `C^\infty_0` 函数任意精确地逼近）。因此，我们可以取一个收敛到 `u-\nabla^2 u - f` 的 `v` 序列，从而得到 `\|u-\nabla^2 u -f \|_{L^2(\Omega)}=0`。

   现在我们来证明边界条件成立。
   有

   .. math::
      0 = \int_\Omega uv + \nabla u \cdot \nabla v - fv \, d x

      &= \int_\Omega uv + \nabla u \cdot \nabla v - (u-\nabla^2u)v \, d x

      &= \int_{\partial\Omega} \frac{\partial u}{\partial n}v\, d S.

   我们可以任取 `v\in L_2(\partial\Omega)`，因此
   `\|\frac{\partial u}{\partial n}\|_{L^2(\partial\Omega)}=0`。

线性变分问题的 Galerkin 逼近
------------------------------------------------------

.. Dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490668756"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    Imperial 的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=63ad7174-ffe3-44bf-bd94-ac8f011498d9>`__

再稍作推广，假设我们有一个定义在 `H^k` 上、适定的线性变分问题，它与某个强形式偏微分方程相对应。现在我们希望对它进行逼近。通常采用 Galerkin 逼近来实现。
   
.. proof:definition:: Galerkin 近似

   考虑如下形式的线性变分问题：

   求 `u \in H^k`，使得

   .. math::

      b(u,v) = F(v), \quad \forall v \in H^k.
		      
   对于有限元空间 `V_h\subset V=H^k(\Omega)`，这个 `H^k` 变分问题的伽辽金近似
   是求 `u_h\in V_h`，使得

   .. math::

      b(u_h,v) = F(v), \quad \forall v \in V_h.

我们只需将试探函数 `u` 和检验函数 `v` 限制在有限元空间中。`C^0` 有限元空间是 `H^1` 的子空间，`C^1` 有限元空间是 `H^2` 的子空间，依此类推。

如果 `b(u,v)` 在 `H^k` 上连续且强制，那么根据子空间性质，它在 `V_h` 上也连续且强制。因此，伽辽金近似存在、唯一且稳定。这意味着我们可以求解相应的矩阵—向量方程。

.. Dropdown:: 此处提供了以下内容的视频录像。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490668557"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以在 `Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=5c5e4671-ddb4-4cf2-afce-ac8f01165ff0>`__

..
  第 9 周内容结束
    
接下来，如果我们能够求解这个方程，就还想知道它是否有用。误差 `u-u_h` 有多大？对于伽辽金近似，这个问题由 Céa 引理来回答。

.. _thm-cea:

.. proof:theorem:: Céa 引理。
   
   设 `V_h\subset V`。令 `u` 是 `V` 上一个线性变分问题的解，`u_h` 是其在 `V_h` 上对应的 Galerkin 近似解。那么

   .. math::
      \|u-u_h\|_V \leq \frac{M}{\gamma}\min_{v\in V_h}
      \|u-v\|_V,

   其中，`M` 和 `\gamma` 分别是 `b(u,v)` 的连续性常数和强制性常数。

.. proof:proof::

   我们有

   .. math::
   
      b(u,v) = F(v) \quad \forall v \in V, 
      b(u_h,v)  = F(v) \quad \forall v \in V_h.

   取 `v\in V_h\subset V`，就可以在两个方程中都使用它。两式相减并利用线性性，得到“Galerkin 正交性”条件

   .. math::
   
      b(u-u_h,v) = 0, \quad \forall v\in V_h.

   对所有 `v\in V_h`，有

   .. math::
      
      \gamma\|u-u_h\|^2_V &\leq b(u-u_h,u-u_h),
   
      &= b(u-u_h,u-v) + \underbrace{b(u-u_h,v-u_h)}_{=0},

      &\leq M\|u-u_h\|_V\|u-v\|_V.

   因此，

   .. math::

      \gamma\|u-u_h\|_V \leq M\|u-v\|_V.
      
   对所有 `v` 取最小值，即完成证明。

`H^k` 空间中的插值误差
-----------------------------------

.. Dropdown:: 以下内容的视频录制可在此观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490668426"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=b473bf39-8d5b-4d2f-b051-ac8f01192b68>`__

Céa 引理的含义是，误差与在 `V_h` 中逼近 `u` 所能达到的最小误差成正比。为此，只需在 Céa 引理中取 `v = \mathcal{I}_hu`，便得到

.. math::
   \|u-u_h\|_V \leq \frac{M}{\gamma}\min_{v\in V_h}
   \|u-v\|_V \leq \frac{M}{\gamma}\|u - \mathcal{I}_hu\|_V.

因此，Céa 引理将估计数值解误差的问题，转化为估计精确解插值误差的问题。我们已经在插值算子一节讨论过这个问题，但当时考虑的是连续函数。问题在于，我们并不知道解 `u` 连续，只知道它属于某个 `H^k` 空间。

现在我们简要回顾插值一节中的结果，并将其推广到 `H^k` 空间。证明大多相同，因此这里只给出更新后的结论，并说明证明应如何修改。

首先回顾平均泰勒多项式。由于其定义只涉及导数的积分，我们可以直接在这里使用弱导数。

.. proof:definition:: 弱导数下的平均泰勒多项式

   设 `\Omega\subset \mathbb{R}^n` 是直径为 `d` 的区域，并且关于一个包含在 `\Omega` 内、半径为 `\epsilon` 的球 `B` 呈星形。对于 `f\in H^{k+1}(\Omega)`，平均泰勒多项式 `Q_{k,B}f\in \mathcal{P}_k` 定义为

   .. math::
   
      Q_{k,B} f(x) = \frac{1}{|B|}\int_{B} T^kf(y,x) \, d y,

   其中 `T^kf` 是 `f` 的 `k` 次泰勒多项式，

   .. math::
      T^k f(y,x) = \sum_{|\alpha|\leq k} D^\alpha f(y)\frac{(x-y)^\alpha}{\alpha!},

   用弱导数计算。

这个定义是合理的，因为泰勒多项式的系数属于 `L^1_{loc}(\Omega)`，因此它们在 `B` 上的积分有定义。

下一步是考察泰勒多项式的误差。

.. proof:theorem::
   
   设 `\Omega\subset \mathbb{R}^n` 是直径为 `d` 的区域，并且相对于半径为 `\epsilon` 且包含于 `\Omega` 的球 `B` 星形。存在常数 `C(k,n)`，使得对 `0\leq |\beta| \leq k+1` 以及所有 `f \in H^{k+1}(\Omega)`，

   .. math::

      \|D^\beta(f-Q_{k,B}f)\|_{L^2} \leq C\frac{|\Omega|^{1/2}}{|B|^{1/2}}
      d^{k+1-|\beta|}\|\nabla^{k+1}f\|_{L^2(\Omega)}.

.. proof:proof::

   为了证明这一点，先假设 `f\in C^\infty(\Omega)`，此时可应用 :numref:`定理 {number}<taylorerror>` 的结论。然后通过用一列 `C^\infty(\Omega)` 函数逼近 `f` 并取极限，得到当前结论。
   
接下来重复下面的推论。

.. proof:corollary::
   
   设 `K_1` 是直径为 `1` 的三角形。
   存在常数 `C(k,n)`，使得

   .. math::
      
      \|f-Q_{k,B}f\|_{H^k(K_1)} \leq C|\nabla^{k+1}f|_{H^{k+1}(K_1)}.

.. proof:proof::

   证明与 :numref:`引理 {number}<unittaylorerr>` 相同。
      
下一步是给出插值算子的界。现在只需将 `C^{l,\infty}` 换成 `W^l_\infty`，因为导数不一定处处存在。


.. proof:lemma::
   
   设 `(K_1,\mathcal{P},\mathcal{N})` 是一个有限元，其中 `K_1` 是直径为 1 的三角形，且 `\mathcal{N}` 中的节点变量只涉及函数值或阶数 `\leq l` 的导数值，并且 `\|N_i\|_{W^l_\infty(K_1)'}
   <\infty`，

   .. math::
   
      \|N_i\|_{W_\infty^l(K_1)'} = \sup_{\|u\|_{W_\infty^l(K_1)}>0}
      \frac{|N_i(u)|}{\|u\|_{W_\infty^l(K_1)}}.

   设 `u\in H^k(K_1)`，且
   `k>l+n/2`。那么

   .. math::

      \|\mathcal{I}_{K_1}u\|_{H^k(K_1)} \leq C\|u\|_{H^k(K_1)}.

.. proof:proof::

   证明与 :numref:`引理 {number}<Ibound>` 相同。将 `C^{l,\infty}`
   替换为 `W^l_\infty`，并使用 :numref:`引理 {number}<sobolev>` 中
   完整形式的 Sobolev 不等式。

接下来的步骤照此进行即可。

.. proof:lemma::
   
   设 `(K_1,\mathcal{P},\mathcal{N})` 是一个有限元，其中
   `K_1` 的直径为 `1`，且 `\mathcal{N}` 中的节点变量只涉及函数值或
   阶数 `\leq l` 的导数值的求值；此外，`\mathcal{P}` 包含所有不超过
   `k` 次的多项式，其中 `k>l+n/2`。设 `u\in
   H^{k+1}(K_1)`。那么当 `i \leq k` 时，局部插值算子满足

   .. math::
      |\mathcal{I}_{K_1}u-u|_{H^i(K_1)} \leq C_1|u|_{H^{k+1}(K_1)}.

.. proof:proof::

   证明与 :numref:`引理 {number}<IerrK1>` 相同。
      
.. proof:lemma::

   设 `(K,\mathcal{P},\mathcal{N})` 是一个有限元，其中
   `K` 的直径为 `d`，且 `\mathcal{N}` 中的节点变量只涉及函数值或
   阶数 `\leq l` 的导数值的求值；此外，`\mathcal{P}` 包含所有不超过
   `k` 次的多项式，其中 `k>l+n/2`。设 `u\in
   H^{k+1}(K)`。那么当 `i \leq k` 时，局部插值算子满足

   .. math::

      |\mathcal{I}_{K}u-u|_{H^i(K)} \leq C_Kd^{k+1-i}|u|_{H^{k+1}(K)}.

   其中 `C_K` 是一个仅取决于 `K` 形状、与其直径无关的常数。

.. proof:proof::

   重复 :numref:`引理 {number}<scaling>` 中的缩放论证。

.. proof:theorem::
   
   设 `\mathcal{T}` 是一个三角剖分，其有限元为
   `(K_i,\mathcal{P}_i,\mathcal{N}_i)`，且三角形 `K_i` 的最小长宽比
   `r` 满足 `r>0`。设节点变量 `\mathcal{N}` 只涉及函数值或次数
   `\leq l` 的导数值，且 `\mathcal{P}` 包含所有次数不超过 `k` 的
   多项式，其中 `k>l+n/2`。设 `u\in H^{k+1}(\Omega)`。令 `h` 为
   所有三角形直径的最大值，且 `0\leq h<1`。设 `V` 为相应的
   `C^r` 有限元空间。则对 `i\leq k` 且 `i \leq r+1`，全局插值算子满足

   .. math::

      \|\mathcal{I}_{h}u-u\|_{H^i(\Omega)} \leq Ch^{k+1-i}|u|_{H^{k+1}(\Omega)}.

.. proof:proof::
   
   证明与 :numref:`Theorem {number}<Iherr>` 相同。

有限元逼近 Helmholtz 问题的收敛性
--------------------------------------------------------------

.. Dropdown:: 以下内容的录像可在此观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490668331"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    Imperial 的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=913ad682-d5b9-4849-8dc8-ac8f0120d5e8>`__

现在我们已经得到了所需的插值算子结果，可以回到 Céa 引理，将其用于证明 Helmholtz 问题的有限元逼近收敛。
   
.. proof:corollary::

   Helmholtz 变分问题的解 `u` 的 `k` 次 Lagrange 有限元近似 `u_h` 满足

   .. math::

      \|u_h-u\|_{H^1(\Omega)} \leq Ch^k\|u\|_{H^{k+1}(\Omega)}.

.. proof:proof::
      
   结合 Céa 引理与前面的估计可得

   .. math::

      \min_{v\in V_h}
      \|u-v\|_{H^1(\Omega)} \leq \|u-\mathcal{I}_hu\|_{H^1(\Omega)}
      \leq Ch^k\|u\|_{H^{k+1}}(\Omega),

   其中取 `i=1`。

.. proof:exercise::

   考虑如下变分问题：求 `u\in H^1([0,1])`，使得

   .. math::

      \int_0^1 vu + v'u' \, d x = \int_0^1 vx \, d x + v(1) - v(0),
      \quad \forall v \in H^1([0,1]).

   将区间 `[0,1]` 等分为 `N` 个单元，并构造 `P1` `C^0` 有限元空间 `V_N` 后，对任意 `N>0`，误差 `\|u-u_h\|_{H^1}=0`。

   解释为什么这一结果是意料之中的。

.. proof:exercise::

   令 `\mathring{H}^1([0,1])` 为 `H^1([0,1])` 的子空间，其中的函数满足 `u(0)=0`。考虑如下变分问题：求 `u \in
   \mathring{H}^1([0,1])`，使得
   
   .. math::

      \int_0^1 v'u' \, d x = \int_0^{1/2} v \, d x, \quad \forall v \in \mathring{H}([0,1]).

   将区间 `[0,1]` 划分为 `2N+1` 个等长单元（其中 `N` 为正整数）。构造 `P2` `C^0` 有限元空间 `V_N` 后，误差 `\|u-u_h\|_{H^1}` 仅以线性速率收敛。解释为什么这一结果是意料之中的。

.. proof:exercise::

   令 `\Omega` 为一个凸的二维多边形区域。考虑以下两个问题。
 
   #. 求 `u \in H^2`，使得

      .. math::

	 \|\nabla^2 u + f\|_{L^2(\Omega)} = 0, \quad
	 \|u\|_{L^2(\partial\Omega)}=0,
      
      我们将其简写为

      .. math::
      
	 -\nabla^2 u = f, \quad u|_{\partial\Omega} = 0.

   #. 求 `u \in \mathring{H}^1(\Omega)`，使得

      .. math::
      
	 \int_\Omega \nabla u \cdot \nabla v \, d x = \int_\Omega f v \, d x,
	 \quad \forall v \in \mathring{H}^1(\Omega),
       
      其中，`\mathring{H}^1(\Omega)` 是 `H^1(\Omega)` 的子空间，由边界迹为零的函数组成。

   在你应当说明的关于 `u` 的假设下，证明问题 (1.) 的解也是问题 (2.) 的解。

   设 `h` 为 `\Omega` 的三角剖分 `T_h` 中三角形直径的最大值，`V_h` 为相应的线性 Lagrange 有限元空间。为上面的问题 (2.) 构造一个有限元近似。简要说明主要论证，解释为什么当 `h\to 0` 时，误差的 `H^1(\Omega)` 范数以关于 `h` 的线性阶趋于零，并给出所需假设。
   
Céa 引理给出了变分问题所在空间的范数下的误差估计；连续性和强制性结论也在这个空间中成立。对于 Helmholtz 问题，这个空间是 `H^1`。我们还希望得到误差的 `L^2` 范数估计，而且结果将表明，当 `h\to 0` 时，这类误差的收敛速度更快。

.. Dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490668178"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=256886bb-d6bd-41fa-916a-ac8f0126b14b>`__

为此，我们不加证明地引用下面的结果。

.. proof:theorem:: 椭圆正则性

   设 `w` 满足方程

   .. math::
      
      w - \nabla^2 w = f, \quad \frac{\partial w}{\partial n}=0 \mbox{ on }\partial\Omega,

   其中，区域 `\Omega` 是凸的（对于其他类型的“良好”区域，结论也成立），且 `f\in L^2`。那么存在常数 `C>0`，使得

   .. math::
      
      |w|_{H^2(\Omega)} \leq C\|f\|_{L^2(\Omega)}.

类似的结论也适用于一般椭圆算子，例如上文讨论过相应边界条件下的 Poisson 方程。椭圆正则性非常有用，因为它表明，只要 `f\in L^2`，`H^1` 变分问题的解实际上属于 `H^2`。

现在利用这一点，并采用 Aubin–Nitsche 技巧，得到以下结果。

.. _thm-L2-estimates:

.. proof:theorem::
   
   Helmholtz 变分问题的解 `u` 的 `k` 次 Lagrange 有限元近似 `u_h` 满足

   .. math::
      
      \|u_h-u\|_{L^2(\Omega)} \leq Ch^{k+1}\|u\|_{H^{k+1}(\Omega)}.

.. proof:proof::
   
   我们采用 Aubin–Nitsche 对偶论证。设 `w` 满足

   .. math::
   
      w - \nabla^2 w = u - u_h,

   并满足与 `u` 相同的 Neumann 边界条件。

   由于 `u - u_h \in H^1(\Omega) \subset L^2(\Omega)`，根据椭圆正则性，`w \in H^2(\Omega)`。
      
   于是（将方程乘以一个测试函数并分部积分），

   .. math::
      
      b(w,v) = (u-u_h,v)_{L^2(\Omega)}, \quad \forall v\in H^1(\Omega),

   因而

   .. math::
      
      \|u-u_h\|^2_{L^2(\Omega)} &= (u-u_h,u-u_h) = b(w,u-u_h), 
      = b(w-\mathcal{I}_hw,u-u_h) \mbox{ (orthogonality) },
      
      &\leq C\|u-u_h\|_{H^1(\Omega)}\|w-\mathcal{I}_h w\|_{H^1(\Omega)}, 

      &\leq Ch\|u-u_h\|_{H^1(\Omega)} |w|_{H^2(\Omega)} 

      &\leq C_1 h^{k+1} |u|_{H^{k+1}(\Omega)\|u-u_h\|_{L^2(\Omega)}}

   两边同除以 `\|u-u_h\|_{L^2(\Omega)}`，即可得到所需结论。

因此，与使用 `H^1` 范数相比，改用 `L^2` 范数可使收敛阶提高一阶。
      
后记
--------
   
至此，我们完成了对 Helmholtz 问题 Galerkin 有限元近似收敛性的分析。按照以下步骤，也可以用类似方法分析其他椭圆型偏微分方程。

#. 找到该偏微分方程的变分形式，其双线性形式在某个 `H^k` 空间上连续且强制（因此由 Lax–Milgram 定理可知问题适定）。
#. 找到有限元空间 `V_h \subset H^k`。若取 `H^1`，则需要 `C^0` 有限元空间；若取 `H^2`，则需要 `C^1` 有限元空间。
#. 将解函数和检验函数都限制在 `V_h` 中，即可得到该变分形式的 Galerkin 近似。
   
#. 由于 `V_h \subset H^k`，Galerkin 近似的连续性和强制性（从而适定性）有保证。这意味着 Galerkin 近似可解且稳定。

#. 关于 `h` 的误差估计来自 Céa 引理和节点插值算子的误差估计。

本课程只介绍有限元方法这一领域的入门内容；该领域的理论与应用研究仍在不断发展。还有许多方法和思路超出了上文介绍的基本 Galerkin 方法，包括：

* 不连续伽辽金方法使用不连续有限元空间，并在单元之间施加跳跃条件，以弥补函数不具备所需连续性的不足。这些问题不属于标准伽辽金框架，因此人们开发了新的方法来推导和分析这类方法。

* 混合有限元方法考虑偏微分方程组，例如泊松方程的一阶形式，

  .. math::

     u - \nabla p = 0, \quad \nabla\cdot u = f.

  与这些方程组对应的变分形式不具有强制性，但问题仍然适定，因此人们开发了其他分析方法。

* 非协调方法，即使 `V_h \not\subset
  H^k`，仍然可以使用。例如，Crouzeix-Raviart 元使用分片线性函数，这些函数只在边的中点连续，因此不属于 `C^0`，也没有弱导数。然而，对于 `H^1` 椭圆问题，在弱形式中使用有限元导数，仍然能得到一个可解且以最优阶收敛的方程组。人们还开发了其他方法来分析这种情形。

* 内罚方法，即使 `V_h \not\subset
  H^k` 也能使用。这类方法用 `H^l` 有限元空间求解 `H^k` 椭圆问题，其中 `l<k`；它们利用跳跃条件获得稳定的离散化。人们还开发了其他技术来分析这类方法。

* 稳定化方法和多尺度方法，用于有限元逼近解具有多种尺度的偏微分方程。例如，解中可能含有边界层、湍流结构或其他现象。要充分解析这些特征，代价往往过高，因此需要找到稳健的方法，使其在解未被充分解析时仍能表现良好。人们还开发了其他技术来分析这类方法。

* 可杂交方法，其通量函数仅支撑在网格单元的面上。
  
* 目前，不连续 Petrov–Galerkin 方法受到广泛关注。这类方法选取最优试验函数，以最大化离散算子的稳定性。因此，它们可用于求解波传播等问题；要为这类问题找到稳定方法，通常颇具挑战。此外，这类方法还配有专门设计的误差估计器，能够从非常粗的网格开始进行自适应剖分。另一个新兴且活跃的领域是虚单元方法，其中基函数不必处处显式定义（例如，可以只在单元边界上定义）。这使得人们可以采用任意多面体作为网格单元，从而灵活选择网格。

这些方法都源于不同物理应用的需求。

有限元研究的其他重要领域包括

* 针对偏微分方程有限元离散化，开发适用于并行计算机的专用高效迭代求解器算法。在这方面，了解离散化的分析性质，有助于设计出迭代次数不依赖于网格参数 `h` 的求解器。

* 自适应网格算法：在求出数值解后，利用解析技术估计或界定数值误差，从而指导对区域中特定部分进行迭代网格细化。

.. 第 10 周内容结束