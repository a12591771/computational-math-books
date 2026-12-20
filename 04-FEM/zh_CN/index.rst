.. only:: latex

   ============================================
   有限元、分析与实现
   ============================================

   .. raw:: latex

      \frontmatter
      \mainmatter
      \part{数值分析}

.. .. only:: latex

..     .. toctree::
..         :numbered:
..         :maxdepth: 2

..         L1_introduction
..         L2_fespaces
..         L3_interpolation
..         L4_feprobs
..         L5_convergence
.. 	L6_stokes

.. only:: html

   这是 `帝国理工学院数学系
   <http://www.imperial.ac.uk/maths>`__ MATH60022/MATH70022《有限元：数值分析与实现》课程的网页。这里有一段课程简介视频，`点击此处在线观看
   <https://player.vimeo.com/video/426777950?autoplay=1>`__。

   欢迎其他人使用这里的
   教材。作者欢迎反馈意见；如果您在任何地方使用这些材料进行教学，尤其希望您能发一封`电子邮件 <mailto:david.ham@imperial.ac.uk>`__告知。

   .. toctree::

      practicalities

   每周学习内容
   ---------------

   课程的数值分析和实现部分同步进行。两部分的讲义中都嵌有视频和练习。下表列出了每周应完成的各部分内容。

   .. list-table::
        :widths: 10 45 45
        :header-rows: 1

        *   - 周次
            - 数值分析
            - 实现
        *   - 1
            - 学到:numref:`练习
              {number}<def-robin>`（含）。
            - 完成 :doc:`tools` 和 :doc:`implementation` 中的背景教程和安装工作。
        *   - 2
            - 学到:numref:`练习
              {number}<exe-1d-lagrange-basis>`（含）。
            - 学到:numref:`quadrature` 结束。
        *   - 3
            - 学到:numref:`定义 {number}<P1unisolve>`（含）。
            - 学到:numref:`练习 {number}<ex-vandermonde>`（含）。
        *   - 4
            - 学到:numref:`练习 {number}<exer-argyris>`（含）。
            - 学到:numref:`练习 {number}<ex-tabulate>`（含）。
        *   - 5
            - 学到:numref:`定义
              {number}<def-averaged-taylor>`（含）。
            - 学到:numref:`secfinitelement` 结束。
        *   - 6
            - 学到:numref:`引理 {number}<IerrK1>`（含）。
            - 学到:numref:`练习 {number}<ex-local>`（含）。
        *   - 7
            - 学到:numref:`练习 {number}<exe-pure-neumann>`（含）。
            - 学到:numref:`secfunctionspaces` 结束。
        *   - 8
            - 学到:numref:`fe_problems` 结束。
            - 学到:numref:`secfunctions` 结束。
        *   - 9
            - 学到:numref:`定理 {number}<thm-cea>`（含）。
            - 学到:numref:`secdirichlet` 结束。
        *   - 10
            - 学到:numref:`convergence` 结束。硕士生、四年级 MSci 学生和 MRes 学生请阅读进阶内容。
            - 完成进阶练习；三年级学生可利用这段时间补上进度。

   .. image:: _static/brenner_scott.png
      :align: right
      :width: 20ex

   课程讲义的 PDF 版本`可在此处获取
   <Finiteelementcourse.pdf>`_。

   第一部分：数值分析
   --------------------------

   本模块的理论部分由 `Colin Cotter 教授
   <http://www.imperial.ac.uk/people/colin.cotter>`__ 主讲。课程内容以一套讲义的形式呈现，讲义中穿插了课程视频。 

   本模块这一部分的教材是 Brenner 和 Scott 所著的 *The
   Mathematical Theory of Finite Element Methods*。幸运的是，帝国理工学院已购买本书的 PDF 阅读权限，因此可通过帝国理工学院网络访问 `Springer Link
   <http://link.springer.com/book/10.1007%2F978-0-387-75934-0>`__。

   不过，本课程对材料顺序作了调整，以便讲义内容与编程练习更好地同步。
   
   讲义：
   ~~~~~~~~~~~~~~

.. toctree::
    :numbered:
    :maxdepth: 2

    L1_introduction
    L2_fespaces
    L3_interpolation
    L4_feprobs
    L5_convergence
    L6_stokes

.. only:: html

   往年试卷
   ~~~~~~~~~~~~~~~~
   请注意，2015—2018 年的考试没有掌握性考核部分，因此试卷共有四道题。从 2019 年起，试卷包含四道题，另加一道面向四年级本科生／硕士学位学分的掌握性考核题。2024 年掌握性考核题的主题与 2021—2023 年相同，即 Stokes 方程的有限元方法。往年该题的主题则有所不同。 

   * `2018 年试卷 <_static/FEExam-2018.pdf>`__ 和 `答案 <_static/FEExam-2018-soln.pdf>`__
   * `2019 年试卷 <_static/FEExam-2019.pdf>`__ 和 `答案 <_static/FEExam-2019-solns.pdf>`__
   * `2020 年试卷 <_static/FEExam-2020.pdf>`__ 和 `答案 <_static/FEExam-2020-solns.pdf>`__
   * `2021 年试卷 <_static/FEExam-2021.pdf>`__ 和 `答案 <_static/FEExam-2021-solns.pdf>`__（请注意，这是新冠疫情期间举行的远程开卷考试。）
   * `2022 年试卷 <_static/FEExam-2022.pdf>`__ 和 `答案 <_static/FEExam-2022-soln.pdf>`__
   * `2023 年试卷 <_static/FEExam-2023.pdf>`__ 和 `答案 <_static/FEExam-2023-solns.pdf>`__
   * `2024 年试卷 <_static/FEExam-2024.pdf>`__ 和 `答案 <_static/FEExam-2024-solns.pdf>`__
   * `2025 年试卷 <_static/FEExam-2025.pdf>`__ 和 `答案 <_static/FEExam-2025-solns.pdf>`__

.. only:: html

    第二部分：实现
    ----------------------

    本模块的实现部分旨在让学生通过编写软件，求解一维和二维有限元问题，从而加深对有限元方法的理解。

    本模块的这一部分由 `David Ham 教授
    <http://www.imperial.ac.uk/people/david.ham>`__ 授课。这部分的核心是在整个学期中逐步构建一个可运行的有限元实现，从而获得对该方法的实践认识。

    实现部分从框架代码开始。这是一套用 Python 编写的简单有限元库的骨架，其中许多关键算法尚未实现。你需要在整个学期中逐步完成这些算法。

    实现部分的每一章都介绍有限元方法某个环节的实现过程。文中还穿插了视频，用来讲解正文或演示其中介绍的算法。此外，文中也穿插了一些练习，通常要求你实现刚刚介绍的算法。稍后我们会更详细地说明如何完成这些练习。



    .. toctree::
        :maxdepth: 3

        tools
        implementation

    实现练习目录：

.. raw:: latex
         
   \part{实现练习}
   \setcounter{chapter}{-1}

.. only:: latex

   .. include:: implementation.rst

.. toctree::
   :numbered:
   :maxdepth: 2

   1_quadrature
   2_finite_elements
   3_meshes
   4_function_spaces
   5_functions
   6_finite_element_problems
   7_boundary_conditions
   8_nonlinear_problems
   9_mixed_problems
   zbibliography

.. only:: html

    .. toctree:: 
        :maxdepth: 1

        Skeleton code documentation <fe_utils>
