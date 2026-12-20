.. default-role:: math

==================
非线性问题
==================

有限元方法也可用于数值求解*非线性*偏微分方程。为此，我们可以采用求解非线性方程组的经典方法：使用牛顿法等迭代格式，构造一系列线性问题，使这些问题的解逐步收敛到非线性问题的正确解。

.. warning::

    本章在某些年份曾列为掌握性学习材料，但目前已不再如此。此处仅供参考。

一个模型问题
---------------

作为非线性偏微分方程的一个简单例子，我们可以考虑稳态非线性扩散方程。它与泊松问题类似，只是扩散率现在取决于解的取值：

.. math::
   :label: diffusion

   -\nabla\cdot\left((u+1)\nabla u\right) = g

   u = b \textrm{ on } \Gamma

其中，`g` 和 `b` 分别是定义在 `\Omega` 和 `\Gamma` 上的已知函数。
   
对 :eq:`diffusion` 分部积分，并将边界条件纳入考虑，即可得到其弱形式。问题变为：求 `u\in V`，使得：

.. math::
   :label: weakdiffusion

   \int_\Omega \nabla v_0 \cdot (u + 1) \nabla u \, \mathrm{d} x = \int_\Omega v_0g \, \mathrm{d} x \qquad \forall v_0 \in V_0

   u_\Gamma = b.

同样，`V_0` 是由边界上取值为零的基函数张成的 `V` 的子空间，`V = V_0 \oplus V_\Gamma`，且 `u = u_0 + u_\Gamma`，其中 `u_0\in V_0`，`u_\Gamma\in V_\Gamma`。这与我们已经见过的泊松方程弱形式完全对应。不过，:eq:`weakdiffusion` 关于 `u` 仍是非线性的，因此不能简单地代入 `u = u_i\phi_i`，以得到待求解的线性矩阵方程组。
   
残量形式
-------------

非线性问题的一般弱形式为：求 `u\in V`，使得：

.. math::
   :label:

   f(u; v) = 0 \qquad \forall v \in V

通常用分号表示：假设 `f` 关于分号之后的变量是线性的，但关于分号之前的变量可能是非线性的。在这里，`f` 关于 `u` 可能是非线性的，但根据构造，它关于 `v` 是线性的。

函数 `f` 称为非线性方程组的*残差*。本质上，`f(u; v) = 0 \ \forall v\in V` 当且仅当 `u` 是该偏微分方程的弱解。由于残差关于 `v` 是线性的，只需对 `V` 的基中的每个 `\phi_i` 定义残差即可。对于 `\phi_i\in V_0`，残差就是方程的弱形式；但在边界上该怎么办呢？简单来说，我们需要一个线性泛函：当边界条件在这个检验函数处得到满足时，泛函取零；否则，泛函取非零值。这样的泛函最简单的例子是：

.. math::
   :label:

   f(u; \phi_i) = \phi^*_i(u) - \phi^*_i(b)

其中，`\phi^*_i` 是与基函数 `\phi_i` 对应的节点。对于点值节点，`\phi^*_i(u)` 是所提出解在第 `i` 个节点处的值，而 `\phi^*_i(b)` 就是边界条件在同一点处的取值。

因此，对于我们的模型问题，现在可以用基函数 `\phi_i` 完整地写出残差：

.. math::
   :label: residual

   f(u; \phi_i) = \begin{cases}
      \displaystyle\int_\Omega \nabla \phi_i \cdot \left((u + 1) \nabla u\right) - \phi_i g \, \mathrm{d} x & \phi_i\in V_0\\
      \phi^*_i(u) - \phi^*_i(b) & \phi_i\in V_\Gamma
   \end{cases}

.. hint::
   
   要计算残差，必须在边界节点处计算边界条件。一种简单（尽管效率稍低）的做法是，将边界条件插值到函数 `\hat{b}\in V` 上。

   
   
线性化与 Gâteaux 导数
-------------------------------------

将偏微分方程写成残差形式后，接下来需要对问题进行线性化，从而采用牛顿法等技术。要线性化残差，就需要对它关于 `u` 求导。由于 `u` 不是实数标量变量，而是 `V` 中的一个函数，因此应采用 Gâteaux 导数，其定义为：

.. math::
   :label:
      
   J(u; v, \hat{u}) = \lim_{\epsilon\rightarrow 0}\frac{f(u+\epsilon\hat{u}; v)-f(u; v)}{\epsilon}.

这里，新参数 `\hat{u}\in V` 表示求导的“方向”。下面来推导模型问题残差的 Gâteaux 导数。先假设 `v\in V_0`。于是：

.. math::
   :label:

   \begin{split}
   J(u; v, \hat{u}) &= \lim_{\epsilon\rightarrow 0}\frac{\displaystyle\int_\Omega \nabla v \cdot \left((u +\epsilon\hat{u} + 1) \nabla (u + \epsilon\hat{u})\right) - vg \, \mathrm{d} x - \displaystyle\int_\Omega \nabla v \cdot \left((u + 1) \nabla u\right) - vg \, \mathrm{d} x}{\epsilon}\\
   &= \lim_{\epsilon\rightarrow 0}\frac{\displaystyle\int_\Omega \nabla v \cdot \left(\epsilon\hat{u} \nabla u + (u + 1) \nabla (\epsilon\hat{u}) + \epsilon\hat{u} \nabla (\epsilon\hat{u})\right) \, \mathrm{d} x}{\epsilon}\\
   &= \int_\Omega \nabla v \cdot \left(\hat{u} \nabla u + (u + 1) \nabla \hat{u} \right) \, \mathrm{d} x.\\
   \end{split}

注意，正如预期，`J` 关于 `\hat{u}` 是线性的。

接下来，令 `v=\phi_i`，其中 `\phi_i` 是 `V_\Gamma` 的一个基函数，由此计算边界情形：

.. math::
   :label:

   \begin{split}
   J(u; \phi_i, \hat{u}) &= \lim_{\epsilon\rightarrow 0}\frac{\phi^*_i(u+\epsilon\hat{u}) - \phi^*_i(b) - \left(\phi^*_i(u) - \phi^*_i(b)\right)}{\epsilon}\\
   &= \phi^*_i(\hat{u}) \qquad \textrm{since } \phi^*_i(\cdot) \textrm{ is linear.}
   \end{split}

我们再次看到，`J` 关于 `\hat{u}` 是线性的。事实上，若取 `\hat{u} = \phi_j`，其中 `\phi_j` 是 `V` 的一个基函数，那么根据节点基的定义可得：

.. math::
   :label:

   J(u; \phi_i, \phi_j) = \delta_{ij}

泰勒展开与牛顿法
--------------------------------------

现在，我们已经求得残差关于候选解 `u` 的扰动的导数，因此可以写出泰勒级数的前几项，用来近似扰动后解 `u+\hat{u}` 处的残差值：

.. math::
   :label:

   f(u+\hat{u}; v) = f(u; v) + J(u; v, \hat{u}) +\ldots \qquad \forall v\in V.

与标量情形一样，牛顿法用前两项近似函数（即残差），并求出一个更新量，使这两项之和为零。换言之：

.. math::
   :label:

   u^{n+1} = u^n + \hat{u}

其中，`\hat{u} \in V` 是下列问题的解：

.. math::
   :label: newton_update

   J(u^n; v, \hat{u}) = - f(u^n; v) \qquad \forall v \in V.

事实上，:eq:`newton_update` 就是一个线性有限元问题！为了明确这一点，我们可以用基函数 `\{\phi_i\}_{i=0}^{n-1} \in V` 展开 `v` 和 `\hat{u}`，即 `v = \sum_{i}v_i\phi_i`，`\hat{u} = \sum_{j}\hat{u}_j\phi_j`。和前面一样，我们可以省去系数 `v_i`，得到：

.. math::
   :label:

   \sum_{j} J(u^n; \phi_i, \phi_j) \hat{u}_j = - f(u^n; \phi_i) \qquad \forall\, 0\leq i < n .

对于我们的非线性扩散问题，矩阵 `J` 为：

.. math::
   :label:

   J_{ij} = 
   J(u^n; \phi_i, \phi_j) =
   \begin{cases}
   \displaystyle\int_\Omega \nabla \phi_i \cdot \left(\phi_j \nabla u^n + (u^n + 1) \nabla \phi_j \right) \, \mathrm{d} x & \phi_i\in V_0\\
   \delta_{ij} & \phi_i \in V_\Gamma,
   \end{cases}

右端向量 `f` 由 :eq:`residual` 给出。矩阵 `J` 称为 `f` 的*雅可比矩阵*。

牛顿法的停止准则
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

牛顿法是一种迭代算法，它会生成一列近似解，希望这列近似解收敛到原非线性问题的正确解。我们怎样才能判断何时接受当前解并终止算法？

答案是，牛顿法每一步计算出的修正量 `\hat{u}` 本身就是解中误差的近似。因此，当这个误差估计在 `L^2` 范数下足够小时，就可以停止牛顿法。

细心的读者会注意到，`\hat{u}` 实际上估计的是上一步的误差。确实如此：牛顿步既估计上一步的误差，也用于修正该误差。不过，既然已经算出了误差估计，就完全没有理由不应用相应的修正。

.. note::

   注意！
   
   另一种常用的停止判据是考察残差 `f` 的大小。然而，残差实际上不是 `V` 中的函数，而是 `V^*` 中的线性算子。通常的做法是，直接把 `f` 与一个函数等同起来：取系数与 `f` 的系数相同的函数。然后计算该函数的 `L^2` 或 `l^2` 范数，并用所得数值判断算法何时收敛。

   这种做法实际上假设 `V` 上的 Riesz 映射是一个平凡算子，只需将基函数系数对应起来即可。若 `V` 上的内积是 `l^2` 点积，这样做是合理的。然而，`V` 上的内积由积分定义，因此网格分辨率实际上编码在 `f` 中。这意味着，这种做法得到的收敛速率会随网格加密程度而变化。
   
   要避免这种对网格的依赖，就必须计算算子范数；等价地说，必须求解一个线性系统，以找到 `f` 在 `V` 中的 Riesz 表示元。不过，上文给出的误差估计方法既能实际估计解的误差，又不需要额外求解线性系统，因此应当优先采用。有关牛顿法的全面论述，参见 :cite:`Deuflhard2011`。


停止阈值
~~~~~~~~~~~~~~~~~~~~~~~~~

那么，误差估计小到什么程度才算足够小？通常有两种做法：

相对容差
   当误差估计与首次计算得到的误差估计相比足够小时，就认为迭代已经收敛。这通常是更站得住脚的做法，因为它考虑了整个解的尺度。`10^{-6}` 是一个较常见的相对容差。

绝对容差
   计算机采用有限精度算术，因此最终能够达到的精度存在上限。这个上限很难估计，因为它取决于算法所执行运算的数量和性质。一种常见做法是先把绝对容差设得很小（例如 `10^{-50}`），以便尽量确保先达到相对容差阈值。只有当问题显然处于机器精度构成限制的情形时，才会调高绝对容差。

需要认识到，这两项判据都涉及对可容忍误差尺度作出实质上带有任意性的判断。此外，容忍的误差水平与执行大量牛顿迭代步的代价之间存在明显的权衡。因此，对于实际问题，通常需要也往往必须针对具体情形调整收敛判据。

作出这些判断时，还应记住，牛顿求解器引入的误差只是计算中的多种误差来源之一。如果这一部分的误差会被计算过程中其他环节产生的更大误差所掩盖，那么再花费计算资源试图把它降得很低，就毫无意义。

失败情形
~~~~~~~~~~~~~

与标量问题的牛顿法一样，牛顿迭代并不保证对所有非线性问题或所有初始猜测都能收敛。如果牛顿法未能收敛，那么目前给出的算法就会陷入无限循环。因此，我们需要规定若干情形，让算法在未找到解时终止。常用的情形有两种：

最大迭代次数
   一个合理的经验判断是：如果牛顿法需要的迭代次数非常多，就认为它已经失败。多少次算“太多”仍有些主观，不过，如果迭代了几十次，就应该重新考虑求解方案！

误差估计发散
   牛顿法不保证迭代过程中误差会单调减小。不过，如果误差估计已增至初始值的数百倍甚至数千倍，就有理由让算法终止。

请注意，这些失败情形都是经验性的：算法因这些原因终止，实际上是在提醒用户重新审视问题、求解器和初始猜测。


实现一个非线性问题
--------------------------------

.. note::

   本题的表述有意比前面的题目更为宽泛。你需要自行决定代码结构，推导制造解法，并设计收敛性测试来验证你的解是否正确。

.. warning::

   本题目前不属于帝国理工学院课程的考核内容。此处列出仅供参考。

.. proof:exercise::

   :math:`p`-拉普拉斯算子是拉普拉斯算子的一种推广：它将二阶导数推广到任意阶导数。当 :math:`p\neq2` 时，它是非线性的。

   实现 :func:`~fe_utils.solvers.mastery.solve_mastery`，使其在单位正方形区域上使用一次拉格朗日有限元求解以下问题：

   .. math::
      :label: mastery

      -\nabla\cdot\left(|\nabla u|^{p-2} \nabla u\right) = g

      u = b \textrm{ on } \Gamma

      p = 4

   选取解 `u=e^{xy}`，并计算所需的强迫项 `g`，使该解满足方程。请确保边界条件函数 `b` 与所选解一致！

   对这个问题，不能用零函数作为牛顿法的初始猜测。更好的做法是把 2-拉普拉斯算子看作 4-拉普拉斯算子的近似，因此先求解泊松方程，为 4-拉普拉斯问题取得一个较好的初始猜测。
   
   你提交的答案应包括：

   1. 书面部分，推导以下内容：

      a. :eq:`mastery` 的弱形式；以及 

      b. 雅可比矩阵；以及

      c. 由指定的人工构造解所确定的强迫项；以及

      d. 说明为什么不能用零函数作为解的初始猜测。

      手写工整或打字提交均可。

   2. 实现该解法的代码。你应将代码放在实现中的
      ``fe_utils.solvers.mastery.py`` 文件里。代码的收敛性测试已提供，位于
      ``test/test_12_mastery_convergence.py``。

      你需要通过 Blackboard 提交 mastery 练习的作业。事实上，整个实现练习也都要通过 Blackboard 提交。请提交一份 PDF，其中包含上述推导，并提供你希望评分的那次提交的 git sha1。

   .. hint::

      调试时，让 Newton 迭代在每次迭代中都打印误差范数的值和迭代次数，会非常有帮助。如果你想在运行测试时查看打印输出，可以给 ``py.test`` 传入 ``-s`` 选项。

   .. hint::

      你可以用 `p` 参数化代码。令 `p=2`，问题就化为线性情形。你可以先用线性情形测试代码，再令 `p=4` 完成本练习。注意，在线性情形下，Newton 方法恰好经过一次迭代就会收敛（不过，你的算法实际上必须计算两步，才能判断已经收敛）。
