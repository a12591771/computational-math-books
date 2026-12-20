.. default-role:: math
.. default-role:: math
		  
插值算子
=======================

.. dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490673290"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=f3b6a076-d90c-42c5-90a4-ac8e00ed6b79>`__

本节将研究如何用有限元函数逼近连续函数。我们先从局部入手，考察单个有限元，再转向全局，研究三角剖分上的函数空间。

局部与全局插值算子
----------------------------------------

.. proof:definition:: 局部插值算子

   给定一个有限元 `(K,\mathcal{P},\mathcal{N})`，以及相应的节点基 `\{\phi_i\}_{i=0}^k`。设函数 `v` 满足对所有 `i`，`N_i(v)` 均有定义。局部插值算子 `\mathcal{I}_K` 将 `v` 映射到 `\mathcal{P}`，并满足

   .. math::
      
      (I_Kv)(x) = \sum_{i=0}^kN_i(v)\phi_i(x).

下面讨论局部插值算子的若干有用性质。
      
.. _Ilinear:

.. proof:lemma:: 
  
   算子 `I_K` 是线性的。

.. proof:exercise::

   证明 :numref:`引理 {number}<Ilinear>`。

.. _I_same_nodes:
   
.. proof:lemma::

   .. math::
      
      N_i(I_K(v)) = N_i(v), \, \forall\,  0\leq i\leq k.

.. proof:exercise::

   证明 :numref:`引理 {number}<I_same_nodes>`。
      
.. _I_projection:

.. proof:lemma::
      
   将 `I_K` 限制在 `\mathcal{P}` 上时，它是恒等算子。

.. proof:exercise::

   证明 :numref:`引理 {number}<I_projection>`。

将三角剖分中每个三角形上的局部插值算子组合起来，就得到到有限元空间的全局插值算子。
   
.. proof:definition:: 全局插值算子

   设 `V_h` 是由三角剖分
   `\mathcal{T}_h` 构造的有限元空间，其有限元为
   `(K_i,\mathcal{P}_i,\mathcal{N}_i)`，且每个有限元都具有 `C^m` 几何
   分解。全局插值算子 `\mathcal{I}_h` 定义为满足下述条件的
   `\mathcal{I}_hu \in V_h`：
   
   .. math::

      \mathcal{I}_hu|_K = I_Ku

   对每个 `K \in \mathcal{T}_h` 都成立。

插值误差的度量
------------------------------

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490673157"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=e811ac32-0c1c-43ee-b661-ac8e00ee051e>`__

接下来，我们考察插值算子对连续函数的逼近效果，也就是要度量逼近误差 `\mathcal{I}_h u - u`。我们关注积分形式，因此希望用积分量来度量误差。前面已经介绍过 `L^2` 范数。度量误差时，把导数也考虑进去同样很有用。为了讨论高阶导数，我们先引入多重指标。

.. proof:definition:: 多重指标

   对于 `d` 维空间，多重指标 `\alpha=(\alpha_1,\ldots,\alpha_d)` 指定了每个笛卡尔方向上的偏导数个数。
   记 `|\alpha|=\sum_{i=1}^d\alpha_i`。

这样就可以写出混合偏导数。例如，若 `\alpha=(1,2)`，则

.. math::

   D^\alpha u = \frac{\partial^3 u}{\partial x\partial y^2}.

现在可以定义一些包含导数的范数，用来度量误差。

.. proof:definition:: \(H^k\) 半范数与范数

   `H^k` 半范数定义为

   .. math::

      |u|_{H^k}^2 = \sum_{|\alpha|=k}\int_\Omega |D^\alpha u|^2 \, dx,

   其中求和遍历所有大小为 `k` 的多重指标，也就是说，所有导数的阶数都是 `k`。
   
   `H^k` 范数定义为

   .. math::

      \|u\|_{H^k}^2 = \sum_{i=0}^k |u|_{H^i}^2.

   这里按惯例记 `|u|_{H^0}=\|u\|_{L^2}`。

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490673099"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=efbbb34b-ae76-4150-98e2-ac8e00f12d27>`__
   
为了估计插值误差，我们引用下面这个重要结果（稍后还会详细讨论）。

.. proof:theorem:: Sobolev 不等式（连续函数）

   设 `\Omega` 是一个具有 Lipschitz 边界的 `n` 维区域，`u` 是具有 `k` 阶连续导数的连续函数，即 `u \in C^{k,\infty}(\Omega)`。
   设
   `k` 是满足 `k>n/2` 的整数。那么存在一个常数
   `C`（仅依赖于 `\Omega`），使得

   .. math::

      \|u\|_{C^\infty(\Omega)} = \max_{x \in \Omega}|u(x)|
      \leq C\|u\|_{H^k(\Omega)}.

.. proof:proof::

   参见泛函分析课程或教材。

这个结果非常有用，因为它表明，我们可以通过积分来计算 `H^k` 范数，并由此得到 `u` 在每一点取值的上界。如果 `\|u\|_{C^\infty(\Omega)}<\infty`，我们就说 `u` 属于 `C^\infty(\Omega)`。Sobolev 不等式告诉我们，只要 `\|u\|_{H^k(\Omega)}<\infty`，这一条件就成立。

这个结果也可以很容易地推广到导数。

.. proof:corollary:: 导数的 Sobolev 不等式（连续函数）

   设 `\Omega` 是一个具有 Lipschitz 边界的 `n` 维区域，且
   `u \in C^{k,\infty}(\Omega)`。
   设
   `k` 是满足 `k-m>n/2` 的整数。那么存在一个常数
   `C`（仅依赖于 `\Omega`），使得

   .. math::

      \|u\|_{C^{m,\infty}(\Omega)} :=
      \sum_{|\alpha|\leq m}\max_{x \in \Omega}|D^\alpha u(x)|
      \leq C\|u\|_{H^k(\Omega)}.

.. proof:proof::

   只需对 `u` 的 `m` 阶导数应用 Sobolev 不等式。

用平均 Taylor 多项式进行逼近
--------------------------------------------

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490673003"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=62d286c0-1efd-4b8a-9570-ac8e00f3835d>`__

分析连续函数的插值误差，基本工具是 Taylor 级数。我们关心的是积分量，因此与其在单个点处展开 Taylor 级数，不如考虑在每个单元内部某个区域上的平均 Taylor 级数。等到我们开始研究只在积分意义下存在的更一般的导数时，这一点就会变得很重要。

.. _def-averaged-taylor:

.. proof:definition:: 平均 Taylor 多项式

   设 `\Omega\subset \mathbb{R}^n` 是直径为 `d` 的区域，且关于包含在 `\Omega` 内的某个球 `B` 星形。对于 `f\in C^{k,\infty}`，平均 Taylor 多项式 `Q_{k,B}f\in \mathcal{P}_k` 定义为

   .. math::
      
      Q_{k,B} f(x) = \frac{1}{|B|}\int_{B} T^kf(y,x) \, d y,

   其中，`T^kf` 是 `f` 的 `k` 次 Taylor 多项式，

   .. math::
      
      T^k f(y,x) = \sum_{|\alpha|\leq k} D^\alpha f(y)\frac{(x-y)^\alpha}{\alpha!},

      \alpha! = \prod_{i=1}^n \alpha_i!,
      
      x^\alpha = \prod_{i=1}^n x_i^{\alpha_i}.

.. proof:exercise::

   证明
   
   .. math::
  
      D^\beta Q_{k,B} f = Q_{k-|\beta|,B}  D^\beta f,
  
  其中，`Q^l_B` 是 `f` 的 `l` 次平均泰勒多项式，`D^\beta` 是 `\beta` 阶导数，`\beta` 为多重指标。
      
..
  第 5 周内容结束
   
现在我们来估计误差 `T^kf - f`。

.. dropdown:: 以下内容的第一段录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490672898"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=80896f93-3f64-421e-846e-ac8e00f12c99>`__

.. dropdown:: 以下内容的第二段录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490672679"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=cb47271d-b53f-46fc-805b-ac8f00a28be7>`__

.. _taylorerror:

.. proof:theorem::
   
   设 `\Omega\subset \mathbb{R}^n` 是直径为 `d` 的区域，且 `\Omega` 关于包含在 `\Omega` 中的球 `B` 星形。则存在常数 `C(k,n)`，使得对于 `0\leq |\beta| \leq k+1` 以及所有 `f \in C^{k+1,\infty}(\Omega)`，

   .. math::
      
      \|D^\beta(f-Q_{k,B}f)\|_{L^2(\Omega)} \leq C\frac{|\Omega|^{1/2}}{|B|^{1/2}}
      d^{k+1-|\beta|}|f|_{H^{k+1}(\Omega)}.
      
.. proof:proof::

   泰勒余项定理（见微积分教材）给出

   .. math::
      
      f(x) - T_kf(y,x) = 
      (k+1)\sum_{|\alpha|=k+1}\frac{(x-y)^\alpha}{\alpha!}
      \int_0^1 D^\alpha f(ty + (1-t)x)t^k\, d t,

   其中 `f \in C^{k+1,\infty}`。

   对 `y` 在 `B` 上积分，再除以 `|B|`，得到

   .. math::
      
      f(x) - Q_{k,B}f(x) = \frac{k+1}{|B|}\sum_{|\alpha|=k+1}
      \int_B\frac{(x-y)^\alpha}{\alpha!}\times 
      \int_0^1 D^\alpha f(ty + (1-t)x)t^k\, d t \, d y.

   于是

   .. math::
      
      \int_\Omega |f(x)-Q_{k,B}f(x)|^2\, d x
      &\leq C\frac{d^{2(k+1)}}{|B|^2}
      \sum_{|\alpha|=k+1}\int_\Omega
      \left(
      \int_B\int_0^1 |D^\alpha f(ty+(1-t)x)|t^k \, d t\, d y\right)^2\, d x,
      
      &\leq C_0\frac{d^{2(k+1)}}{|B|^2}
      \sum_{|\alpha|=k+1}\int_\Omega
      \int_B\int_0^1 |D^\alpha f(ty+(1-t)x)|^2 \, d t\, d y 
      \int_B\int_0^1 t^{2k}\, d t\, d y\,\, d x.

   于是

   .. math::
   
      \int_\Omega |f(x)-Q_{k,B}f(x)|^2\, d x 
      \leq C_1\frac{d^{2(k+1)}}{|B|^2}
      \sum_{|\alpha|=k+1}\int_\Omega
      \int_B\int_0^1 |D^\alpha f(ty+(1-t)x)|^2 \, d t\, d y \, d x.

   通过换元并交换 `t`、`y` 和 `x` 的积分次序，即可得到所需结果。为避免 `t=0` 或 `t=1` 时出现奇点，对于每一项 `\alpha`，我们可以将 `t` 的积分拆分为 `[0,1/2]` 和 `[1/2,1]` 两部分。分别记为 I 和 II。

   记 `g_\alpha` 为 `D^\alpha f` 在 `\mathbb{R}^n` 上的零延拓。于是

   .. math::
      
      I &=  \int_B \int_0^{1/2} \int_{\mathbb{R}^n} |g_\alpha(ty+(1-t)x)|^2
      \, d x \, d t\, d y,
      
      &=  \int_B \int_0^{1/2} \int_{\mathbb{R}^n} |g_\alpha((1-t)x)|^2\, d x \, d t
      \, d y,
      
      &=  \int_B \int_0^{1/2} \int_{\mathbb{R}^n} |g_\alpha(z)|^2
      (1-t)^{-n}
      \, d z \, d t
      \, d y,
   
      &\leq  2^{n-1}|B|\int_\Omega |D^\alpha f(z)|^2\, d z.

   同理，对于 `II`，

   .. math::
      
      II &=  \int_\Omega \int_{1/2}^1 \int_{\mathbb{R}^n} |g_\alpha(ty+(1-t)x)|^2
      \, d x \, d t\, d y,
      
      &=  \int_\Omega \int_{1/2}^1 \int_{\mathbb{R}^n} |g_\alpha(ty)|^2\, d x \, d t
      \, d y, 

      &=  \int_\Omega \int_{1/2}^1 \int_{\mathbb{R}^n} |g_\alpha(z)|^2
      t^{-n}
      \, d z \, d t
      \, d y,
      
      &\leq  2^{n-1}|\Omega|\int_\Omega |D^\alpha f(z)|^2\, d z.


   因此，利用 `|\Omega|\geq |B|`，我们便得到了 `|\beta|=0` 时所需的估计。对于更高阶导数，我们利用以下事实：

   .. math::

      D^\beta Q_{k,B} f(x) = Q_{k-|\beta|,B}D^\beta f(x),

   这立即给出 `|\beta|>0` 时的估计。

现在，我们将这一结果推广为一个估计，使其依赖于待插值三角形的直径。

.. _unittaylorerr:

.. proof:corollary::

   设 `K_1` 是直径为 `1` 的三角形。
   存在常数 `C(k,n)`，使得

   .. math::
      
      \|f-Q_{k,B}f\|_{H^k(K_1)} \leq C|f|_{H^{k+1}(K_1)}.

.. proof:proof::

   取左端各导数项对应常数的最大值，其中 `d=1`，再应用前面的结果。

局部与整体插值误差
-------------------------------------

.. dropdown:: 以下内容的视频录制可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490672385"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生还可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=de44e00c-6a67-43ac-88e1-ac8e00ee04aa>`__

下面的练习给出了本节插值误差结果的一个具体例子，但不直接使用前面的估计（因为这里专门讨论 `L^2`、一维情形和线性单元）。

.. proof:exercise::

   设 `w\in C^2([0,1])`，且 `w(0)=w(1)=0`。证明

   .. math::
      
      \int_0^1 w(x)^2 \,d x \leq c\int_0^1 (w''(x))^2 \,d x.

   提示：使用施瓦茨不等式，

   .. math::

      \left(\int_0^1 f(x)g(x) \, dx\right)^2 \leq \left(\int_0^1 f(x)^2 \, dx\right)
      \left(\int_0^1 g(x)^2 \, dx\right),

   （我们将在第 4 节更一般地讨论），再结合罗尔定理。

.. proof:exercise::

   利用上一题，证明对所有 `u\in C^2([0,1])`，都存在常数 `c`，使得

   .. math::

      \int_0^1 (u(x)-\mathcal{I}_{[0,1]}u(x))^2 \, dx
      \leq c\int_0^1 u''(x)^2 \, dx,

   其中，`\mathcal{I}_{[0,1]}` 是有限元 `K=[0,1]`、`P` 为 `K` 上线性多项式空间的插值算子，节点变量为 `N_0[p]=p(0)` 和 `N_1[p]=p(1)`。

.. proof:exercise::

   利用上一题，证明对所有 `u\in C^2([a,b])`，都存在常数 `c`，使得

   .. math::

      \int_a^b (u(x)-\mathcal{I}_{[a,b]}u(x))^2 \, dx
      \leq c(b-a)^4\int_a^b u''(x)^2 \, dx,

   其中，`\mathcal{I}_{[a,b]}` 是有限元 `K=[a,b]`、`P` 为 `K` 上线性多项式空间的插值算子，节点变量为 `N_0[p]=p(a)` 和 `N_1[p]=p(b)`。

.. proof:exercise::

   利用上一题，证明：对于定义在区间 `[a,b]` 上、最大网格单元宽度为 `h` 的 P1 有限元空间，存在常数 `c`，使得

   .. math::

      \int_a^b (u(x)-\mathcal{I}_{h}u(x))^2 \, dx
      \leq ch^4 \int_a^b u''(x)^2 \, dx,

   其中，`\mathcal{I}_h` 是 P1 有限元空间的全局节点插值算子。

.. proof:exercise::
   
   在上一题的相同假设下，证明下面这个有限元版本的索伯列夫不等式：

   .. math::

      \|v\|^2_{C^0} \leq C\int_0^1 (v')^2 \, dx,

   对所有 `v \in V` 均成立，其中 `V` 是定义在区间 `[0,1]` 的某个剖分上的 P1 有限元空间的子空间，由所有满足 `v(0)=0` 的函数组成。
    
现在，我们将利用泰勒多项式估计推导局部插值算子的误差估计。先考察直径为 1 的三角形，再通过缩放论证得到关于直径 `h` 的误差估计。首先推导下面这个界。

.. _Ibound:

.. proof:lemma::

   设 `(K_1,\mathcal{P},\mathcal{N})` 是一个有限元，其中
   `K_1` 是直径为 1 的三角形，并且 `\mathcal{N}` 中的节点变量
   只涉及函数取值或次数 `\leq l` 的导数取值，且
   `\|N_i\|_{C^{l,\infty}(K_1)'} <\infty`，

   .. math::

      \|N_i\|_{C^{l,\infty}(K_1)'} = \sup_{\|u\|_{C^{l,\infty}(K_1)}>0}
      \frac{|N_i(u)|}{\|u\|_{C^{l,\infty}(K_1)}} \qquad \qquad
      (\mbox{Dual norm of }N_i)

   设 `k-l > n/2`，且 `u\in C^{k,\infty}(\Omega)`。
   则

   .. math::

      \|\mathcal{I}_{K_1}u\|_{H^k(K_1)} \leq C\|u\|_{H^k(K_1)}.

.. proof:proof::
   
   令 `\{\phi_i\}_{i=1}^n` 为 `\mathcal{P}` 的节点基。则
   
   .. math::
      
      \| \mathcal{I}_{K_1}u\|_{H^k(K_1)} &\leq \sum_{i=1}^k \|\phi_i\|_{H^k(K_1)}|N_i(u)|
      
      &\leq \underbrace{\sum_{i=1}^k \|\phi_i\|_{H^k(K_1)}\|N_i\|_{C^{l,\infty}(K_1)'}}_{C_0}\|u\|_{C^{l,\infty}(K_1)},
      
      &\leq C \|u\|_{H^k(K_1)},

   最后一行用到了 Sobolev 不等式。
   
.. dropdown:: 以下内容的视频录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490672190"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=7eecb6d2-3a85-4a5a-b748-ac8f00addb0d>`__
    
现在，我们可以直接将这一结果用于直径为 1 的三角形上的插值算子误差估计。这里用的是一个标准技巧：加上再减去某个量；在此处，这个量就是泰勒多项式。

.. _IerrK1:

.. proof:lemma::
   
   设 `(K_1,\mathcal{P},\mathcal{N})` 是一个有限元，其中
   `K_1` 的直径为 `1`，`\mathcal{N}` 中的节点变量只涉及函数值或
   阶数 `\leq l` 的导数值，且 `\mathcal{P}` 包含所有次数不超过 `k`
   的多项式，其中 `k>l+n/2`。设 `u\in
   C^{k+1,\infty}(K_1)`。那么，对于 `i \leq k`，局部插值算子满足

   .. math::

      |\mathcal{I}_{K_1}u-u|_{H^i(K_1)} \leq C_1|u|_{H^{k+1}(K_1)}.

.. proof:proof::

   .. math::

      |\mathcal{I}_{K_1}u-u|_{H^i(K_1)} &\leq \|\mathcal{I}_{K_1}u-u\|_{H^k(K_1)}
      
      &=
      \|\mathcal{I}_{K_1}u-Q_{k,B}u + Q_{k,B}u - u\|_{H^k(K_1)}
      
      &\leq \|Q_{k,B}u-u\|_{H^k(K_1)} + \|\mathcal{I}(u-Q_{k,B}u)\|_{H^k(K_1)},
 
      &\leq \|Q_{k,B}u-u\|_{H^k(K_1)} + C\|Q_{k,B}u-u\|_{H^k(K_1)},
      
      &\leq (1+C)|u|_{H^{k+1}(K_1)},

   第二行用到了 `\mathcal{I}_{K_1}Q_{k,B}u = Q_{k,B}u`，第三行用到了
   前一个引理。

.. dropdown:: 以下内容的视频录像见此处。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490671682"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

..
  第 6 周内容结束
	    
    Imperial 学生也可以`在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=0269bbf5-8928-453a-83c7-ac8f00ad2f1a>`__
   
现在，我们用尺度变换论证将这一结果推广到直径为 `h` 的三角形。

.. _scaling:

.. proof:lemma:: 

   设 `(K,\mathcal{P},\mathcal{N})` 是一个有限元，其中
   `K` 的直径为 `d`，`\mathcal{N}` 中的节点变量只涉及函数值或阶数
   `\leq l` 的导数值，且 `\mathcal{P}` 包含所有次数不超过 `k` 的
   多项式，其中 `k>l+n/2`。
   设 `u\in
   C^{k+1,\infty}(K)`。
   那么，对于 `i \leq k`，局部插值算子满足

   .. math::

      |\mathcal{I}_{K}u-u|_{H^i(K)} \leq C_Kd^{k+1-i}|u|_{H^{k+1}(K)}.

   其中 `C_K` 是一个取决于 `K` 的形状、但与其直径无关的常数。

.. proof:proof::
   
   作变量替换 `x \to \phi(x)=x/d`。该映射将 `K` 映到直径为 1 的 `K_1`。于是

   .. math::

      \int_K |D^\beta(I_Ku-u)|^2 \, d x  &= d^{-2|\beta|+n}\int_{K_1}|D^\beta(I_{K_1}
      u\circ \phi - u\circ \phi)|^2 \, d x,
      
      &\leq C_1^2d^{-2|\beta|+n}\sum_{|\alpha|=k+1}\int_{K_1} |D^\alpha u\circ \phi|^2\, d x, 

      &\leq C_1^2d^{-2|\beta|+2(k+1)}\sum_{|\alpha|=k+1}\int_{K} |D^\alpha u|^2
      \, d x,
      
      &= C_1^2d^{2(-|\beta| + k + 1)}|u|^2_{H^{k+1}(K)},

   再取平方根即可得到结论。

.. dropdown:: 以下内容的录像可在此处观看。
		  
    .. container:: vimeo

        .. raw:: html

            <iframe src="https://player.vimeo.com/video/490671577"
            frameborder="0" allow="autoplay; fullscreen"
            allowfullscreen></iframe>

    帝国理工学院的学生也可以 `在 Panopto 上观看此视频 <https://imperial.cloud.panopto.eu/Panopto/Pages/Viewer.aspx?id=c1e7b2ce-4169-4fd7-a730-ac8f00b06e45>`__
   
到目前为止，我们只推导了单个三角形上局部插值算子的误差估计。现在，我们将其推广到定义在整个三角剖分上的有限元空间。

.. _Iherr:

.. proof:theorem::

   设 `\mathcal{T}` 是 `\Omega` 的一个三角剖分，其有限元为 `(K_i,\mathcal{P}_i,\mathcal{N}_i)`。假设三角形 `K_i` 的最小形状比 `\gamma` 满足 `\gamma>0`；节点变量 `\mathcal{N}` 只涉及函数值或次数 `\leq l` 的导数值，并且 `\mathcal{P}` 包含所有次数不超过 `k` 的多项式，其中 `k>l+n/2`。设 `u\in C^{k+1,\infty}(K_1)`。令 `h` 为所有三角形直径中的最大值，且 `0\leq h<1`。那么，当 `i\leq k` 时，全局插值算子满足

   .. math::

      \|\mathcal{I}_{h}u-u\|_{H^i(\Omega)} \leq Ch^{k+1-i}|u|_{H^{k+1}(\Omega)}.

   （回顾一下：在 `\Omega` 上对 `\mathcal{I}_hu` 的范数求导时，我们采用有限元的“分片”导数。）
      
.. proof:proof::
   
   .. math::
      
      \|\mathcal{I}_{h}u-u\|_{H^i(\Omega)}^2 &=
      \sum_{K\in\mathcal{T}}\|\mathcal{I}_{K}u-u\|_{H^i(K)}^2,
      
      &\leq \sum_{K\in\mathcal{T}}C_Kd_K^{2(k+1-i)}|u|_{H^{k+1}(K)}^2,
      
      &\leq C_{\max}h^{2(k+1-i)}\sum_{K\in\mathcal{T}}|u|_{H^{k+1}(K)}^2,
      
      &= C_{\max}h^{2(k+1-i)}|u|_{H^{k+1}(\Omega)}^2,

   其中，`C_{\max}=\max_KC_K<\infty` 的存在性源于形状比的下界。
   
本节为将函数插值到有限元空间中建立了一套理论工具。下一节将研究有限元近似的可解性。