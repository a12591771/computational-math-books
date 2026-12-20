(section-leastsq-next)=

# 后续学习

最小二乘问题经过了广泛研究和应用。在数据量不断增长的当下，这个问题似乎只会变得愈发重要。数值方法方面的优秀参考资料见 {cite}`bjorckNumericalMethods1996`。{cite}`highamAccuracyStability2002` 中介绍了一些理论结果；{cite}`golubMatrixComputations1996` 中则有简短而深入的讨论。

统计学领域也有大量相关文献，讨论所谓的*数据回归*，或简称*回归*。第 4 章将讨论用于数据拟合的非线性最小二乘方法。

在现代应用中，我们可能需要处理所谓的在线拟合问题：新数据必须不断并入旧数据。较新的资料讨论了相关问题，例如 {cite}`hansenLeastSquares2013` 和 {cite}`teunissenDynamicData2001`。{cite}`strangLinearAlgebra1997` 对大地测量与 GPS 定位问题作了较详细的讨论；针对这些应用，作者说明了如何通过更新最小二乘解来实现卡尔曼滤波。
