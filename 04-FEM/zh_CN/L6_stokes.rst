.. default-role:: math

.. _stokes:

Stokes 方程
===============

.. note::

   本节是本模块的重点掌握内容。这里补充了一些课堂上未讲授的材料，考试中的掌握性考题将涉及这些内容。

   本节不属于本模块的三年级版本。

方程的强形式
----------------------------

本节讨论黏性流体的 Stokes 方程的有限元离散：

.. math::
   :label:

   -2\mu\nabla\cdot\epsilon(u) + \nabla p = f, \quad \nabla\cdot u = 0,
    \quad \epsilon(u) = \frac{1}{2}\left( \nabla u + \nabla u^T\right),

其中，`u` 是流体速度（向量值），`p` 是压力，`\mu` 是黏度，`f` 是作用于流体的外力（向量值）。该模型描述了高黏度极限下流体的运动，适用于工业、地质和生物流动问题。对于黏度较低的流体，我们使用 Navier–Stokes 方程；它由 Stokes 方程加上额外的非线性项组成。要理解 Navier–Stokes 方程的离散，必须先理解 Stokes 方程的离散。Stokes 方程有几种相关的边界条件；目前我们考虑整个边界 `\partial\Omega` 上的“无滑移”边界条件 `u=0`。注意，`\nabla u` 是一个二阶张量（即矩阵值函数），且

.. math::
   :label:

   (\nabla u)_{ij} = \frac{\partial u_i}{\partial x_j},
   (\nabla u^T)_{ij} = (\nabla u)_{ji}.

注意，在不可压缩约束 `\nabla\cdot u =0` 下，我们可以写成 `2\nabla\cdot\epsilon(u)=\nabla^2 u`。然而，这会给有限元离散带来各种问题，也会增加施加无应力边界条件的难度。

在无滑移边界条件下，压力 `p` 在 Stokes 方程中只以梯度的形式出现，因此我们只能期望将 `p` 解到一个加法常数的精度。为确定这个常数，在无滑移边界条件下，我们还要求

.. math::
   :label:

   \int_\Omega p d\,x = 0.

方程的变分形式
-----------------

为了进行有限元离散，我们需要为斯托克斯方程找到合适的变分形式。定义
`V=(\mathring{H}^1(\Omega))^n`（即物理维数为 `n` 的向量值函数空间，其中每个笛卡尔分量都属于 `\mathring{H}^1(\Omega)`；后者是 `H^1(\Omega)` 的子空间，由边界上取零值的函数组成），并定义 `Q=\mathring{L}^2(\Omega)`，其中

.. math::
   :label:

   \mathring{L}^2(\Omega)=
   \left\{p\in L^2(\Omega): \int_\Omega p = 0\right\}.

.. _weak_stokes:

.. proof:definition::

   斯托克斯方程的变分形式是：求 `(u,p)\in
   V\times Q`，使得

   .. math::
      :label:

      a(u,v) + b(v, p) & = \int_\Omega f\cdot v d\, x,
      
      b(u,q) & = 0, \quad \forall (v,q) \in V\times Q,

   其中

   .. math::
      :label:

      a(u,v) = 2\mu\int_\Omega \epsilon(u):\epsilon(v)d\, x,

      b(v,q) = -\int_\Omega q \nabla\cdot v d\, x.

.. proof:exercise::

   证明：如果 `(u,p)` 是斯托克斯方程变分形式的解，且进一步有 `u\in H^2(\Omega)`、`p\in
   H^1(\Omega)`，那么 `(u,p)` 也是斯托克斯方程强形式的解。

我们把这类问题称为定义在“混合函数空间” `V\times Q` 上的“混合问题”，因为我们要同时求解 `u\in
V` 和 `p\in Q`。定义 `X=V\times Q`，并令 `U=(u,p)\in X`（同样令 `W=(v,q)\in X`），就可以更抽象地将问题写成：求 `U\in X`，使得

   .. math::
      :label: eqn_general

      c(U,W) = F(W),
      
对于斯托克斯方程，

   .. math::
      :label:

      c(U,W) = a(u,v) + b(v,p) + b(u,q), \quad F(W)=\int_{\Omega}f\cdot v d\, x.


斯托克斯方程面临的一个困难是它不具有强制性，也就是说，不存在常数 `C>0` 使得

   .. math::
      :label:
   
      \|U\|^2_X \leq Cc(U,U), \quad \forall U\in X,

这里我们采用乘积范数

   .. math::
      :label:

      \|U\|^2_X = \|u\|_{H^1(\Omega)}^2 + \|p\|_{L^2(\Omega)}^2.

这意味着，我们不能用拉克斯–米尔格拉姆定理证明变分形式或其任一有限元离散问题的解存在且唯一，也不能用塞亚引理估计有限元离散中的数值误差。我们必须改用更一般的工具——inf-sup 定理。

.. proof:exercise::

   通过考察 `v=0` 的情形，证明双线性形式 `c(\cdot,\cdot)` 不具有强制性。


上确界—下确界条件
---------------------

.. tip::

   要理解本节和下一节，关键是要牢记前面
   :ref:`sec-linearforms` 一节中给出的对偶空间和对偶空间范数的定义。继续学习之前，最好回去复习一下那一节。

混合问题中的关键工具是定义在 `V\times Q` 上的双线性形式所满足的上确界—下确界条件。该条件要求存在 `\beta>0`，使得

   .. math::
      :label:

      \inf_{0\neq q\in Q}\sup_{0 \neq v\in V} \frac{b(v,q)}{\|v\|_V\|q\|_Q}
      \geq \beta.

为简洁起见，在后续公式中我们省略条件 `\neq 0`。
为了理解这个条件，我们考虑映射 `B:V\to Q'`，其定义如下：

   .. math::
      :label:

      Bv[p] = b(v,p), \, \forall p \in Q,

再考虑转置算子 `B^*:Q\to V'`，其定义如下：

   .. math::
      :label:

      B^*p[v] = b(v,p), \quad \forall v \in V.

这里，`Bv` 表示映射 `B` 作用于 `v` 的结果：`Bv` 是对偶空间 `Q'` 中的一个元素，它本身将 `Q` 中的元素映射到 `\mathbb{R}`。`B^*p` 表示映射 `B^*` 作用于 `p` 的结果：`B^*p` 是对偶空间 `V'` 中的一个元素，它本身将 `V` 中的元素映射到 `\mathbb{R}`。

`B^*q` 的范数为

   .. math::
      :label:

      \|B^*q\|_{V'} = \sup_{v\in V}\frac{b(v,q)}{\|v\|_V}.

由此可将上确界—下确界条件改写为

   .. math::
      :label:

      \inf_{q\in Q} \frac{\|B^*q\|_{V'}}{\|q\|_Q} \geq \beta,

这也等价于

   .. math::
      :label:

      \|B^*q\|_{V'} \geq \beta\|q\|_Q, \, \forall q\in Q.

这说明映射 `B^*` 是单射：如果存在 `q_1,q_2` 使得 `B^*q_1=B^*q_2`，那么 `B^*(q_1-q_2)=0
\implies 0 = \|B^*(q_1-q_2)\|_V \geq \beta\|q_1-q_2\|_Q`，因此 `q_1=q_2`。

在有限维空间中（例如我们的有限元空间），根据秩—零度定理，`B^*` 是单射等价于 `B` 是满射。在无限维空间中，例如我们为斯托克斯方程考虑的 `\mathring{H}^1\times \mathring{L}^2`，情况则更复杂，需由闭值域定理来刻画（这里提及该定理，但不陈述也不证明）。该定理指出，对于希尔伯特空间和连续双线性形式 `b(v,q)`，`B^*` 是单射确实等价于 `B` 是满射。

闭值域定理（以及它的有限维版本——秩-零化度定理）还可以用正交补空间来刻画这些映射。

.. proof:definition:: 正交补空间

   对于希尔伯特空间 `Q` 的子空间 `Z\subset Q`，`Z` 在 `Q` 中的正交补空间 `Z^\perp` 定义为

      .. math::
	 :label:

	 Z^{\perp} = \left\{ q\in Q: \langle q,p \rangle_Q = 0, \,
	 \forall p \in Z\right\}.

在有限维情形下，`B^*` 将 `(\mathrm{Ker}B^*)^\perp\subset Q`（即 `B^*` 的核 `\mathrm{Ker}B^*` 的正交补空间）一一映射到 `\mathrm{Im}(B^*)`（即 `B^*` 的像空间）。在满足闭值域定理条件的无限维情形下，这一结论同样成立。

这意味着，对于任意 `F\in \mathrm{Im}(B^*)`，都能找到 `q
\in (\mathrm{Ker}B^*)^\perp`，使得 `B^*q=F`。此外，我们还有

   .. math::
      :label:

      \|F\|_{V'} \geq \beta\|q\|_Q,

由 inf-sup 条件可得。

最后，我们还需要刻画 `\mathrm{Im}(B^*)`。在 `\mathbb{R}^n` 中，我们熟悉秩-零化度定理给出的结论：`\mathrm{Im}(B^*)=(\mathrm{Ker} B^*)^\perp`。然而，这里 `B^*` 的值域是 `V'`，而不是 `V`，所以这个等式在此处没有意义。考虑对偶空间之间的映射时，我们必须将这一想法推广到极空间。

.. proof:definition:: 极空间

   设 `Z` 是希尔伯特空间 `Q` 的一个子空间。极空间 `Z^0` 是 `Q'` 中所有在 `Z` 上为零的连续线性泛函构成的子空间，即

      .. math::
	 :label:

	 Z^0 = \left\{ F\in Q': F[q]=0\, \forall q\in Z\right\}.

于是，对偶空间版本的秩-零化度定理（以及无限维希尔伯特空间的闭值域定理）告诉我们

   .. math::
      :label:

      \mathrm{Im}(B^*) = (\mathrm{Ker} B)^0.

有了这个工具，我们就可以考察混合问题的可解性。
      
混合问题的可解性
------------------------------

对于两个变量的对称混合问题，Franco Brezzi 的以下结果给出了问题有解的充分条件。

.. _brezzi:

.. proof:theorem:: Brezzi 条件

   设 `a(u,v)` 是定义在 `V\times V` 上的连续双线性形式，
   `b(v,q)` 是定义在 `V\times Q` 上的连续双线性形式。
   考虑关于 `(u,p)\in V\times Q` 的变分问题：

   .. math::
      :label:

      a(u,v) + b(v,p) = F[v], \, \forall v \in V,

      b(u,q) = G[q], \, \forall q\in Q,

   其中，`F` 和 `G` 分别是定义在 `V` 和 `Q` 上的连续线性泛函。
   
   定义核空间
   `Z`：

   .. math::
      :label:

      Z = \left\{u\in V: b(u,q)=0 \forall q\in Q\right\}.

   假设满足以下条件：

   #. `a(u,v)` 在核空间 `Z` 上具有强制性，强制性常数为
      `\alpha`。
   
   #. 存在 `\beta>0`，使得 `b(v,q)` 满足 inf-sup 条件。

   则变分问题存在唯一解 `(u,p)`，并且有如下稳定性界：

      .. math::
	 :label:

	 \|u\|_V  \leq \frac{1}{\alpha}\|F\|_{V'}
	 + \frac{2M}{\alpha\beta}\|G\|_{Q'},

	 \|p\|_Q \leq \frac{2M}{\alpha\beta}\|F\|_{V'} +
	 \frac{2M^2}{\alpha\beta^2} \|G\|_{Q'},

   其中，`M` 是 `a` 的连续性常数。

.. proof:proof::

   为证明存在性，先注意到，inf-sup 条件蕴含 `B` 是满射，因此总能找到 `u_g\in V`，使得
   `Bu_g = g`。现在令 `u=u_g+u_Z`，于是得到下面的混合问题：

      .. math::
	 :label:

	 a(u_Z,v) + b(v,p) = F[v] - a(u_g, v), \, \forall v \in V,

	 b(u_Z,q) = 0.

   因此，`Bu_Z=0`，也就是说，`u_Z\in Z`。取 `v\in Z\subset V`，得到

      .. math::
	 :label: uZ
	    
	 a(u_Z,v) = F'[v] = F[v] - a(u_g,v), \, \forall v\in Z,

   其中 `u_Z \in Z`。由于 `a(u,v)` 在 `Z` 上强制，且 `F'` 连续（由 `F` 和 `a(u,v)` 的连续性可知），Lax–Milgram 定理保证 `u_Z\in Z` 存在且唯一。现在注意到

      .. math::
	 :label:
	 
	 L[v] = F[v] - a(u_g+u_Z,v) = 0 \forall v\in Z,

   因此，`L[v]\in Z^0 = (\mathrm{Ker} B)^0=\mathrm{Im} B^*`。这意味着存在 `p\in Q`，使得 `B^*p = L`。于是，我们找到了满足混合变分问题的 `(u,p)`。

   为证明唯一性，需要证明：如果 `(u_1,p_1)` 和 `(u_2,p_2)` 都是混合变分问题的解，那么 `(u,p)=(u_1-u_2,p_1-p_2)=0`。为此，将两个解对应方程相减，得到

      .. math::
	 :label:

	 a(u,v) + b(v,p) = 0, \, \forall v\in V,

	 b(u,q) = 0, \forall q\in Q。

   我们的目标是证明 `(u,p)=0`。同样有 `u\in Z`，取 `v=u` 得到

      .. math::
	 :label:

	 0 = a(u,u) \geq \alpha\|u\|_V^2 \implies u=0。

   将其代入 `(u,p)` 满足的问题，得到

      .. math::
	 :label:

	 b(v,p) = 0, \, \forall v\in V。

   由于 `b` 是单射，这意味着 `p=0`，符合要求。

   已经证明 `(u,p)` 存在且唯一，接下来我们要推导稳定性估计。现在假设 `(u,p)` 是变分问题的解。首先利用 `B` 的满射性，找到满足 `Bu_g=G` 的 `u_g`。这意味着

   .. math::
      :label:

      b(q,u_g) = G[q], \forall q \in Q,

   于是，对所有 `q\in Q`，

   .. math::
      :label:

      \|G\|_{Q'} = \sup_{q\in Q}\frac{b(q,u_g)}{\|q\|_Q}

      = \sup_{q\in Q}\frac{b(q,u_g)}{\|q\|_Q\|u_g\|_V}\|u_g\|_V
      
      \geq \beta \|u_g\|,

   由 inf-sup 条件可得。

   对 :eq:`uZ` 应用 Lax–Milgram 定理，得到

      .. math::
	 :label:

	 \|u_Z\|_V \leq \frac{1}{\alpha}\left(\|F\|_{V'} +
	 \sup_{v\in V}\frac{a(u_g,\cdot)}{\|v\|_V}\right)

	 \leq \frac{1}{\alpha} \|F\|_{V'} + \frac{M}{\alpha}\|u_g\|_{V}

	 \leq \frac{1}{\alpha}\|F\|_{V'} + \frac{M}{\alpha\beta}\|G\|_{Q'},

   其中，`M` 是 `a(\cdot,\cdot)` 的连续性常数。

   因此，

      .. math::
	 :label:

	 \|u\|_V = \|u_Z + u_g \|_V \leq \|u_Z\|_V + \|u_g\|_V,

	 \leq \frac{1}{\alpha}\|F\|_{V'} + \frac{M}{\alpha\beta}\|G\|_{Q'}
	 + \frac{1}{\beta}\|G\|_{Q'},

	 \leq \frac{1}{\alpha}\|F\|_{V'} + \frac{2M}{\alpha\beta}\|G\|_{Q'},

   这里用到了 `M>\alpha`（对任意 `u \in V`，都有 `\alpha \|u\|^2 \leq a(u,u) \leq M\|u\|^2`）。由此得到
   `\|u\|_V` 的估计。
   
   为了估计 `\|p\|_Q`，我们对变分问题重新整理，得到

      .. math::
	 :label:

	 b(p,v) = F'[v] = F[v] - a(u, v), \quad \forall v \in V.

   如前所述，`F'\in Z^0`，因此这个方程可解出
   `p`，并且有

      .. math::
	 :label:

	 \|F'\|_{V'} \geq \beta\|p\|_Q,

   因此，

     .. math::
	:label:

	\|p\|_Q\leq \frac{1}{\beta}\|F\|_{V'} + \frac{M}{\beta}\|u\|_V,

	\leq \frac{1}{\beta}\|F\|_{V'} + \frac{M}{\beta}
	\left(\frac{1}{\alpha}\|F\|_{V'} + \frac{2M}{\alpha\beta}\|G\|_{V'}
	\right),

	\leq \frac{2M}{\alpha\beta}\|F\|_{V'} + \frac{2M^2}{\alpha\beta^2}
	\|G\|_{Q'},

   其中再次用到了 `M>\alpha`，于是得证。

斯托克斯方程的可解性
--------------------------------------------------

现在回到斯托克斯方程的变分形式，并考察它是否满足 Brezzi 条件。对于斯托克斯问题，算子 `B^*` 是散度算子。可以证明（这超出了本课程的范围），此时 `B^*` 将整个 `V` 映满到 `Q`，因此满足 inf-sup 条件。还可以证明，`a` 在整个 `V` 上具有强制性，即存在 `\alpha>0`，使得

   .. math::
      :label:

      a(v,v) \geq \alpha \|v\|^2_V.

这个结果称为 Korn 恒等式（同样超出了本课程的范围）。因此，`a` 当然也在无散度子空间 `Z` 上具有强制性。于是立刻可得斯托克斯变分问题有解。

斯托克斯方程的离散化
----------------------------------

要离散斯托克斯方程，我们需要选取有限元空间 `V_h \subset V` 和 `Q_h \subset Q`。然后采用 Galerkin 近似，将数值解 `(u_h,p_h)` 和检验函数 `(v_h,q_h)` 都限制在 `V_h\times Q_h` 中。如果双线性形式 `c(X,Y)` 具有强制性，我们就能立即得到有限元离散问题的存在性、唯一性和稳定性。但这里并非如此。因此，尤其是 `p_h` 可能不唯一。为了控制这些问题，我们需要选取 `V_h` 和 `Q_h`，使离散 inf-sup 条件成立：

   .. math::
      :label:

      \inf_{q\in {Q_h}}\sup_{v\in {V_h}}
      \frac{b(v,q)}{\|v\|_{V}\|q\|_{Q}} \geq \beta_h,

其中 `\beta_h>0`。注意，一般来说 `\beta_h\neq \beta`，但只要 `\beta_h` 与网格尺寸参数 `h` 无关，就没有影响。

若离散 inf-sup 条件成立，我们还只需检验 `a(\cdot,\cdot)` 在离散核 `Z_h` 上是否强制。`Z_h` 的定义如下：

   .. math::
      :label:

      Z_h = \left\{u\in V_h:b(u,q)=0 \,\forall q\in Q_h\right\}.

注意，一般来说 `Z_h\not\subset Z`（除非我们专门选取 `V_h` 和 `Q_h`，使这一包含关系成立）。不过，具体细节并不重要，因为我们已经指出，`a(\cdot,\cdot)` 在整个 `V` 上都是强制的，因此在 `Z_h\subset V` 上也必然强制。由此，只要离散 inf-sup 条件成立，就可以直接由定理 :ref:`brezzi` 得到 Stokes 方程有限元近似解的存在唯一性，以及 `(u_h,p_h)` 的稳定性估计；其中 `\beta` 要替换为 `\beta_h`。

现在，我们可以用一种与 Céa 引理非常相似的方法估计有限元近似的误差。

.. proof:theorem::

   设 `V_h\subset V` 和 `Q_h\subset Q` 是一对有限元空间，并满足离散 inf-sup 条件，且相应的常数 `\beta_h>0`。那么，

      .. math::
	 :label:

	 \|u_h - u\|_V \leq  \frac{4MM_b}{\alpha\beta_h}E_u + \frac{M_b}{\alpha}E_p,

	 \|p_h - p\|_V \leq \frac{3M^2M_b}{\alpha\beta_h^2}E_u
	 + \frac{3MM_b}{\alpha\beta_h}E_p.

   其中，`M_b` 是 `b(\cdot,\cdot)` 的连续性常数；`E_u` 和 `E_p` 分别是 `u` 和 `p` 在 `V_h` 和 `Q_h` 中的最佳逼近误差：

      .. math::
	 :label:

	 E_u = \inf_{u_I\in V_h}\|u-u_I\|_V,

	 E_p = \inf_{p_I\in Q_h}\|p-p_I\|_Q.

.. proof:proof::

   由于 `V_h\subset V` 且 `Q_h\subset Q`，我们可以在原变分问题和有限元变分问题中都取 `(v,q)\in
   V_h\times Q_h`，再将两个问题的等式相减，得到

      .. math::
	 :label:

	 a(u_h-u,v) + b(v,p_h-p) = 0, \quad \forall v\in V_h,

	 b(u_h-u,q) = 0, \quad \forall q\in Q_h.

   这就是我们在课程前面见过的混合有限元版伽辽金正交性。对任意 `(u_I,p_I)\in V_h\times Q_h`，代入 `u=u-u_I+u_I` 和 `p=p-p_I+p_I`，并整理可得
   
      .. math::
	 :label:

	 a(u_h-u_I,v) + b(v,p_h-p_I) = F_{u_I,p_I}[v] := a(u-u_I,v) + b(v,p-p_I), \quad \forall v\in V_h,

	 b(u_h-u_I,q) = G_{u_I}[q] := b(u-u_I,q), \quad \forall q\in Q_h.

   因此，由稳定性估计可得

      .. math::
	 :label:

	 \|u_h-u_I\|_V  \leq \frac{1}{\alpha}\|F_{u_I,p_I}\|_{V'}
	 + \frac{2M}{\alpha\beta_h}\|G_{u_I}\|_{Q'},

	 \|p_h-p_I\|_Q \leq \frac{2M}{\alpha\beta_h}\|F_{u_I,p_I}\|_{V'} +
	 \frac{2M^2}{\alpha\beta_h^2} \|G_{u_I}\|_{Q'}.

   利用 `a(\cdot,\cdot)` 和 `b(\cdot,\cdot)` 的连续性，得到

      .. math::
	 :label:

	 \|F_{u_I,p_I}\|_{V'} \leq \sup_{v\in V}\frac{a(u-u_I,v)}{\|v\|_{V}}
	 + \sup_{v\in V}\frac{b(v,p-p_I)}{\|v\|_V}
	 \leq M\|u-u_I\|_V + M_b\|p-p_I\|_Q,

	 \|G_{u_I}\|_{Q'} = \sup_{p\in Q}\frac{b(u-u_I,p)}{\|p\|_Q}
	 \leq M_b\|u-u_I\|_V.

   代入后得到 

      .. math::
	 :label:

	 \|u_h-u_I\|_V  \leq \frac{1}{\alpha}\left(M\|u-u_I\|_V +
	 M_b\|p-p_I\|_Q\right)
	 + \frac{2M}{\alpha\beta_h}M_b\|u-u_I\|_V.
	 
   我们有

      .. math::
	 \beta_h \leq \inf_{q\in Q_h}\sup_{v\in V_h}\frac{b(v,q)}{\|q\|_Q\|v\|_V} \leq M_b,

   因此，

      .. math::
	 :label:

	 \|u_h-u_I\|_V\leq \frac{3MM_b}{\alpha\beta_h}\|u-u_I\|_V + \frac{M_b}{\alpha}
	 \|p-p_I\|_Q,

   并且

      .. math::
	 :label:
	   
	 \|p_h-p_I\|_Q \leq \frac{2M}{\alpha\beta_h}
	 \left(M\|u-u_I\|_V +
	 M_b\|p-p_I\|_Q\right)
	 +
	 \frac{2M^2}{\alpha\beta_h^2}M_b\|u-u_I\|_V

	 \leq \frac{3M^2M_b}{\alpha\beta_h^2}\|u-u_I\|_V
	 + \frac{2MM_b}{\alpha\beta_h}\|p-p_I\|_Q.
	 
   接着利用三角不等式，得到

      .. math::
	 :label:

	 \|u-u_h\|_V \leq \|u-u_I\|_V + \|u_h-u_I\|_V,

	 \leq  \frac{4MM_b}{\alpha\beta_h}\|u-u_I\|_V + \frac{M_b}{\alpha}
	 \|p-p_I\|_Q,
   
      .. math::
	 :label:

	 \|p-p_h\|_Q \leq \|p-p_I\|_Q + \|p_h-p_I\|_Q,

	 \leq \frac{3M^2M_b}{\alpha\beta_h^2}\|u-u_I\|_V
	 + \frac{3MM_b}{\alpha\beta_h}\|p-p_I\|_Q.

   最后，对所有 `u_I\in V` 和 `p_I\in Q` 取下确界，即得结论。

这个定理告诉我们：如果能在 `V_h\times Q_h` 中很好地逼近解 `(u,p)`，那么有限元逼近误差也会很小。

对于课程前面讨论过的 Poisson 方程这类标量 `H^1` 椭圆问题，找到合适的 `V_h` 很容易，因为任意连续有限元空间都可以。相比之下，对 Stokes 方程来说，要找到满足离散 inf-sup 条件的有限元空间对 `V_h\times Q_h` 并不容易。例如，最简单的想法是令 `Q_h` 为 P1（即三角形上的线性 Lagrange 元），令 `V_h` 为 `(P1)^d`（即速度的每个笛卡尔分量都采用线性 Lagrange 元，分量数从 1 到维数 `d`），但通常行不通。我们把这种组合称为 P1-P1。

.. proof:exercise::

   考虑一个正方形区域，将其划分为 4 个相等的小正方形，再将每个小正方形分成直角三角形，使所有斜边在中心相交（类似英国国旗）。证明存在 `p\in Q_h`，使得对所有 `v\in V_h` 都有 `b(v,p)=0`。
   （别忘了考虑 `V_h` 的边界条件以及 `p` 的零均值条件。）由此得出 inf-sup 条件不成立。

下面讨论一些满足 inf-sup 条件，且 `\beta_h>0` 与 `h` 无关的有限元空间对。

MINI 元
--------

一般来说，采用 P1-P1 会导致 `\beta_h\to 0`（当 `h\to 0` 时），也就是说，离散不稳定。这意味着，将散度作用于 `V_h` 所得到的像不会在 `h\to 0` 时收敛到 `Q`。解决办法是丰富速度空间 `(P1)^d`，从而扩大其像。对于 MINI 元，具体做法是采用下面这个有限元空间：P1+B3。

.. proof:definition:: P1+B3

   P1+B3 元 `(K,P,\mathcal{N})` 的定义如下：

   #. `K` 是一个三角形。

   #. 形函数是线性函数与三次“泡”函数的线性组合；泡函数在 `K` 的边界上为零。

   #. 节点变量是在各顶点处以及三角形中心处的函数值。

我们取 `V_h` 为连续有限元空间 `(P1+B3)^d`（也就是说，`V_h` 中函数的每个笛卡尔分量都属于 `P1+B3`）。取 `Q_h=P1`。

为了证明 MINI 元满足 inf-sup 条件，我们使用下面的结果。

.. proof:lemma::  福廷技巧

   假设双线性形式 `b(v,q)` 在 `V\times Q` 上满足 inf-sup 条件，且 inf-sup 常数为 `\beta>0`。
   若存在一个线性算子 `\Pi_h:V\to V_h`，使得

      .. math::
	 :label:

	 b(v-\Pi_hv,q) = 0, \quad \forall v\in V,\,q\in Q_h,

	 \|\Pi_hv\|_V \leq C_{\Pi}\|v\|_V,

   则离散 inf-sup 条件成立。

.. proof:proof::

   对任意 `q_h\in Q_h`，有

      .. math::
	 :label:
	 
	 \sup_{v_h\in V_h}\frac{b(v_h,q_h)}{\|v_h\|_V}
	 \geq \sup_{v\in V}\frac{b(\Pi_hv,q_h)}{\|\Pi_h v\|_V}
	 = \sup_{v\in V}\frac{b(v,q_h)}{\|\Pi_hv\|_V}
	 \geq \sup_{v\in V}\frac{b(v,q_h)}{C_{\Pi}\|v\|_V}
	 \geq \frac{\beta}{C_\Pi}\|q_h\|_Q,

   整理后，再对 `q_h\in Q_h` 取下确界，得到

      .. math::
	 :label:

	 \inf_{q_h\in Q_h}\sup_{v_h\in V_h}\frac{b(v_h,q_h)}{\|q_h\|_Q\|v_h\|_V}
	 =\beta_h := \frac{\beta}{C_\Pi}.

下面的引理给出一种构造 `\Pi_h` 的实用方法。

.. proof:lemma::

   假设存在两个映射 `\Pi_1,\Pi_2:V\to V_h`，满足

      .. math::
	 :label: pi1pi2

	 \|\Pi_1v\|_V \leq c_1\|v\|_V, \, \forall v\in V,

	 \|\Pi_2(I-\Pi_1)v\|_V \leq c_2\|v\|_V, \, \forall v\in V,

	 b(v-\Pi_2v,q_h) = 0,\, \forall v\in V,\,q_h\in Q_h,

   其中常数 `c_1` 和 `c_2` 与 `h` 无关。则按下式定义的算子 `\Pi_h`

      .. math::
	 :label:

	 \Pi_hu = \Pi_1 u + \Pi_2(u - \Pi_1u),

   满足 Fortin 技巧的条件。

.. proof:proof::

   有

      .. math::
	 :label:

	 b(\Pi_hw, q_h) = b(\Pi_2(w-\Pi_1)w, q_h) + b(\Pi_1w,q_h),

	 = b(w-\Pi_1w,q_h) + b(\Pi_1w,q_h)

	 = b(w,q_h),

   由此得到 Fortin 技巧的第二个条件，并且

      .. math::
	 :label:

	 \|\Pi_hw\|_V \leq
	 \|\Pi_2(w-\Pi_1w)\|_V + \|\Pi_1w\|_V \leq (c_1+c_2)\|w\|_V.

对于连续有限元空间，克莱门特算子（此处不作介绍）满足关于 `\Pi_1` 的条件。事实上，克莱门特算子通常满足

   .. math::
      :label: clement

      |v-\Pi_1v|_{H^m(K)} \leq c\left(\sum_{\bar{K'} \cap \bar{K}\neq
      0}h_{K'}^{1-m} \|v\|_{H^1(K)}\right)

其中 `\bar{K}` 是任意三角形 `K` 的闭包，求和遍及所有与三角形 `K` 共享边或顶点的三角形 `K'`。
	 
现在我们用这一技巧证明 MINI 元满足离散 inf-sup 条件。

.. proof:theorem::

   MINI 元满足离散 inf-sup 条件。

.. proof:proof::

   对于 `\Pi_1`，我们可以使用 Clement 算子。`\Pi_2:V \to
   (B_3)^2\subset V_h`（也就是 `V_h` 中在所有顶点（因而也在所有边）上取零的函数构成的子空间）定义如下：

      .. math::
	 :label:

	 0 = b(\Pi_2v-v,q_h), \, \forall q_h\in Q_h.

   这个定义是良定的，因为

      .. math::
	 :label:

	 b(\Pi_2v-v,q_h) = -\int_{\Omega} q_h\nabla\cdot(\Pi_2v-v)d\,x

	 = -\int_\Omega (v-\Pi_2v)\nabla q_h d\, x,

   由于 `v,\Pi_2v,q_h` 都属于 `H^1(\Omega)`，我们可以分部积分。由此可见，只需选取 `(B_3)^2` 中满足下式的函数作为 `\Pi_2v`，就能满足上述定义：

      .. math::
	 :label:

	 \int_K \Phi_2v d\, x x = \int_K v d\, x x,

   对每个三角形 `K` 都成立。

   利用逆不等式可以证明（这里不再详述），

      .. math::
	 :label:

	 \|\Pi_2v\|_{H^r(K)} \leq ch_K^{-r}\|v\|_{L^2(K)}, \,
	 \forall v \in V, \, r=0,1.

   将这一结果与公式 :eq:`clement` 结合，便得到公式 :eq:`pi1pi2`，因此我们已经证明 `\Pi_h` 具备使用 Fortin 技巧所需的性质。
