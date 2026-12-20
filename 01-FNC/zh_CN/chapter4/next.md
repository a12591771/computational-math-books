(section-nonlineqn-next)=

# 后续阅读

不动点迭代常用于证明收敛性结果；更多详情见 {cite}`quarteroniNumericalMathematics2007`。不动点迭代的一个有趣推广是 *Anderson 加速*，它可以大幅加快收敛。{cite}`walkerAndersonAcceleration2011` 对此作了很好的介绍。

求解非线性方程组是一项复杂的任务。关于这一主题的经典著作包括 {cite}`ortegaIterativeSolution2014`、{cite}`kelleyIterativeMethods1995` 等。

再来看非线性最小二乘。广泛使用的 Levenberg–Marquardt 算法与作者所在的机构颇有渊源。Donald Marquardt 于 1956 年在特拉华大学获得数学与统计学硕士学位，学位论文题为“数字计算机在统计学中的应用”。他在杜邦公司的实验室工作期间提出了这一方法；他于 1953 年至 1991 年在杜邦任职。由于需要一种更好的方法来拟合杜邦实验所得的数据，他便提出了这样一种方法。该方法于 1963 年发表于《工业与应用数学学会杂志》（*Journal of the Society for Industrial and Applied Mathematics*），见 {cite}`marquardtAlgorithmLeastSquares1963`。他在论文末尾的注记中感谢一位审稿人指出 Levenberg 曾在别处发表过相关思想，并引用了那篇论文 {cite}`levenbergMethodSolution1944`。他还公开提供了一个 FORTRAN 程序，其中实现了该方法。这给有志于设计数学软件的人一个启示：如果希望别人使用你的算法或方法，就把实现它的软件免费提供出来！访谈 {cite}`hahnConversationDonald1995` 还生动地讨论了 Marquardt 在杜邦任职期间计算技术的发展。

优化也与非线性方程求解密切相关。相关内容还可参见 {cite}`strangComputationalScience2007`、{cite}`quarteroniNumericalMathematics2007` 和 {cite}`connIntroductionDerivativeFree2009` 等文献。

最后，我们谈谈多项式。多项式十分常见，求多项式的根也是一项经常遇到的任务。不过，正如第 1 章所见，多项式求根问题的条件数可能很大，而且复根的存在也会带来挑战。事实证明，通用求根方法虽然可以用于多项式，但采用针对这一任务设计的方法会更快、更稳健。一种最著名的方法是将问题转化为求某个相关矩阵的特征值。美国工业与应用数学学会（SIAM）曾为一篇关于这一主题的近期论文颁发杰出论文奖（{cite}`aurentzFastBackward2015`）；该文巧妙地结合了伴随矩阵与专用 QR 分解，提出了一种快速且后向稳定的方法。文中还对现代多项式求根方法作了很好的比较。
