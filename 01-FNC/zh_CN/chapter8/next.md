(section-krylov-next)=

# 后续学习

大型线性方程组的迭代求解是一门内容广博且颇具难度的学科。{cite}`saadIterativeMethods2003` 对这一主题作了广泛而细致的介绍，其中还包括本章未提及的雅可比法和 Gauss–Seidel 方法等经典内容。{cite}`vandervorstIterativeKrylov2003` 则专门介绍了 Krylov 方法。

共轭梯度法最初是作为直接法提出的。理论上，如果有 $n$ 个未知量，且计算完全精确，那么只需 $n$ 步就能得到答案。然而，在浮点运算中，这一结论不再成立。问题在于，随着算法推进，后续搜索方向会越来越接近线性相关，这会给条件数和浮点计算带来问题。直到人们将它视为一种迭代法，并在得到合理近似解后停止迭代，它才真正取得成功。Hestenes 和 Stiefel 分别独立发现了这一方法，后来两人携手发表了广受引用的论文 {cite}`hestenesMethodsConjugate1952`。这项工作是早期一项计算研究计划的一部分，该计划由当时称为美国国家标准局（National Bureau of Standards）、现称美国国家标准与技术研究院（National Institute of Standards and Technology）的机构主持。直到 20 世纪 70 年代，这一方法才作为计算方法逐渐得到认可（{cite}`golubHistoryConjugate1989`）。感兴趣的读者可以访问 SIAM 历史项目的文章 http://history.siam.org/hestenes.htm，阅读 Hestenes 对这一发现的回顾（转载自 {cite}`nashHistoryScientific1990`）。

使用 Newton 法求解非线性方程组时，会遇到矩阵无关迭代的一个重要实例。关键步骤是求解一个以 Jacobian 矩阵为系数矩阵的线性方程组，而计算这个矩阵的代价可能很高。不过，将 Jacobian 作用于一个向量，等价于沿该向量方向求导；这一导数可以用一次有限差分近似。由此便产生了 *Newton–Krylov* 方法。{cite}`knollJacobianfreeNewton2004` 对这一主题作了很好的介绍。

对于没有预条件经验的人来说，预条件似乎多少有些像一门艺术。效果最好的方法往往取决于具体应用。{cite}`quarteroniNumericalMathematics2007` 和 {cite}`trefethenNumericalLinear1997` 总结了其中一些方法。
