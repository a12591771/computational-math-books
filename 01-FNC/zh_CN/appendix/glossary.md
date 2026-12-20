# 术语表

:::{glossary}
绝对稳定性
: 线性初值问题（IVP）的数值解在 $t\to\infty$ 时保持有界。(@definition-absolutestability)

邻接矩阵
: 非零元素表示图中节点之间连接关系的矩阵。(@definition-adjacency-matrix)

伴随矩阵
: 复矩阵的共轭转置。(@definition-adjoint)

对流方程
: 典型的双曲型偏微分方程，用于描述输运现象。(@definition-advectionequation)

代数收敛
: 一个数列，其数列项与极限之差随步长或节点数的增大渐近地按整数次幂减小；在双对数收敛图上，这表现为一条直线。(@definition-algebraicconvergence)

算法
: 将数据转换为结果的一系列指令。(@section-intro-algorithms)

Arnoldi 迭代
: 用于求嵌套 Krylov 子空间的标准正交基的稳定算法。(@definition-arnoldi-iteration)

渐近关系
: 表示两个函数在某个极限过程中具有相同主导行为的关系。(@definition-asymptotic-notation)

后向误差
: 为得到非精确算法所求出的结果，问题输入所需的改变量。(@definition-backward-error)

回代
: 求解系数矩阵为上三角矩阵的线性方程组的一种系统方法。@eq-backsub

带宽
: 主对角线周围含有非零元素的对角线数目。(@definition-bandwidth)

重心插值公式
: 将插值多项式表示为有理项之比的一种便于计算的表达式。@bary2

大 O 记号
: 表示一个函数在某个极限过程中被另一个函数的常数倍从上方界定的关系。(@definition-asymptotic-notation)

边值问题
: 一种微分方程问题，其中在定义域边界上的多个点给出了关于解的部分信息。(@definition-tpbvp)

基数函数
: 在一个节点处取值为 1、在其余所有节点处取值为 0 的插值函数。(@definition-cardinalfunction)

Cholesky 分解
: 对称正定矩阵的 LU 分解的对称形式。(@theorem-cholesky-factorization)

配点法
: 在一组节点上近似满足微分方程，从而求解该方程的方法。@fdlinnobc

条件数
: 函数输出的变化量与导致该变化的输入变化量之比。(@definition-condition-number)

三次样条
: 分段三次函数，具有两个全局连续的导数，最常用于插值或逼近。(@definition-cubicspline)

可对角化矩阵
: 存在特征值分解的矩阵，也称为*非亏损矩阵*。(@definition-evd)

微分矩阵
: 将函数值向量映射为近似导数值向量的矩阵。(@definition-diffmat)

狄利克雷条件
: 指定解的取值的边界条件。(@definition-bctypes)

依赖域
: 偏微分方程定义域中可能影响给定点处解的部分。(@definition-domaindependence, @definition-domaindependencenum)

主特征值
: 绝对值最大的特征值（实数情形下即绝对值最大者）。(@definition-dominanteigenvalue)

双精度
: 浮点数表示中常用的标准，使用 64 位，以达到约 16 位十进制有效数字的精度。@doubleprec

特征值
: 对于方阵 $\mathbf{A}$ 和非零向量 $\mathbf{x}$，满足 $\mathbf{A}\mathbf{x} = \lambda \mathbf{x}$ 的标量 $\lambda$。(@definition-eigenvalue)

特征值分解
: 将方阵表示为特征向量矩阵与对角特征值矩阵的乘积。简称 EVD。(@definition-evd)

特征向量
: 矩阵作用在该向量上，实质上等同于一维作用的向量。(@definition-eigenvalue)

欧拉法
: 各类初值问题求解方法的原型。它假设解在很短的时间区间内导数保持不变。(@definition-eulerivp)

演化型偏微分方程
: 一个自变量为时间或与时间密切相关的量的偏微分方程。(@definition-evolutionarypde)

外推
: 利用多个离散化取值，消去误差展开中的主导项。(@section-integration-extrapolation)

有限差分公式
: 函数值的线性组合，用于近似函数在某点处的导数值。(@definition-finitedifference)

有限元法（FEM）
: 通过分片积分建立线性方程组，以求边值问题的近似解。(@section-galerkin-fem)

不动点迭代
: 反复应用一个函数，希望迭代收敛到不动点。(@definition-fpiteration)

不动点问题
: 求给定函数的一个取值，使输入值与输出值相同；这与求根问题等价。(@definition-fpproblem)

浮点数
: 机器计算中用来代替实数的有限集合，记作 $\mathbb{F}$。(@definition-float)

浮点运算
: 对浮点数进行的一次算术运算，常用作衡量计算机运行时间的指标。(@definition-flop)

前代法
: 求解下三角矩阵线性方程组的系统方法。@forwardsub

弗罗贝尼乌斯范数
: 将矩阵视为向量后，对该向量取 2-范数所得的矩阵范数。(@definition-frobenius)

伽辽金条件
: 可用于定义边值问题近似解的积分条件。@galerkin

高斯–牛顿法
: 非线性最小二乘问题中牛顿法的推广。(@definition-gaussnewton)

高斯消去法
: 通过行变换将线性方程组化为等价的三角形方程组。(@section-lu-gausselim)

生成多项式
: 一对多步初值问题方法的系数多项式。(@definition-generatingpolynomials)

全局误差
: 初值问题数值方法在整个解的时间区间上产生的误差。(@definition-globalerror)

GMRES
: 在嵌套的 Krylov 子空间上求解稳定的最小二乘问题，从而迭代求解线性方程组。(@section-gmres-derivation)

图
: 将网络表示为由节点和边组成的集合。(@definition-adjacency-matrix)

帽函数
: 分段线性插值的基数函数。@hatfun

热方程
: 描述扩散现象的典型抛物型偏微分方程。(@definition-heatequation)

共轭转置
: 转置与逐元素复共轭的组合。也称 {term}`伴随`。(@definition-adjoint)

厄米矩阵
: 等于自身伴随的矩阵。也称 *自伴矩阵*。(@definition-symmetric-matrix)

HPD 矩阵
: 特征值严格为正的厄米矩阵；是 SPD 矩阵在复数情形下的对应形式。(@definition-HPDmatrix)

齐次边界条件
: 取值为零的边界条件。(@definition-bctypes)

单位矩阵
: 对角线元素为 1、其余元素为 0，并作为乘法单位元的矩阵。(@definition-identity-matrix)

病态
: 条件数很大，表明结果对数据变化高度敏感。(@section-conditioning-errors)

隐式
: 仅间接定义某个量的公式，例如将该量定义为某个非线性方程的解。(@definition-multistep)

诱导矩阵范数
: 将矩阵视为线性算子后计算得到的范数。(@definition-inducednorm)

初值问题
: 常微分方程（可以是向量值方程）连同一个初始条件。简称 IVP。(@definition-scalarivp, @definition-vectorivp)

内积
: 一对向量的标量积或点积，或将其推广到一对函数所得的运算。(@eq-innerprod, @definition-funinnerproduct)

插值
: 构造一个经过给定数据点的函数。(@definition-polyinterp, @definition-interpolation)

逆迭代
: 先减去一个位移量，再对矩阵求逆；在幂迭代中用它将最接近目标值的特征值变换为主特征值。(@definition-inviter)

雅可比矩阵
: 由一阶偏导数组成的矩阵，用于定义向量值函数的线性化。(@definition-jacobian)

克罗内克积
: 一种替代的矩阵乘法，适用于张量积区域上的问题。(@definition-kron)

克ry洛夫子空间
: 由方阵的各次幂生成的向量空间，常用于降低大型问题的维数。(@definition-krylov)

拉格朗日公式
: 插值多项式的一种在理论上很有用的表达式。(@theorem-lagrangeinterp)

兰索斯迭代
: 阿诺尔迪迭代在厄米矩阵（或实对称矩阵）情形下的特例。@lanczos

拉普拉斯方程
: 描述稳态的典型椭圆型偏微分方程。(@definition-laplace)

线性收敛
: 一个数列的数值与其极限之差渐近地逐项按固定因子缩小；在对数—线性图上，这种收敛表现为一条直线。(@definition-linearconvergence)

线性最小二乘问题
: 对超定线性系统，最小化残差的 2-范数。(@definition-leastsq)

局部截断误差
: 初值问题（IVP）求解方法在一个时间步中产生的离散误差。(@definition-eulerlte, @definition-multisteplte)

LU 分解
: 将一个方阵分解为单位下三角矩阵与上三角矩阵的乘积。(@definition-lu)

机器精度
: 1 与大于 1 的下一个浮点数之间的距离。也称单位舍入误差或机器精度，但不同参考资料中的用法并不一致。(@definition-macheps)

矩阵条件数
: 矩阵的范数与其逆矩阵的范数之积；它等于求解线性系统时的条件数。(@definition-matrixcond)

线法
: 求解演化型偏微分方程的一种技术，分别对每个自变量进行离散。也称半离散化。(@section-methodlines-semidiscretization)

多步法
: 利用多个时间步上的信息推进解的公式。(@definition-multistep)

诺伊曼条件
: 指定解的导数的边界条件。(@definition-bctypes)

牛顿法
: 一种求根迭代方法，它利用给定函数的线性化来确定下一个根的近似值。(@definition-newtonsmethod)

节点
: 插值函数取值被指定的自变量值。(@definition-interpolation)

非线性最小二乘问题
: 对依赖于某个向量的函数的残差 2-范数进行最小化。(@definition-nlsq)

范数
: 用于定义向量或矩阵大小的量。(@definition-vectornorms, @definition-frobenius, @definition-inducednorm)

正规矩阵
: 在{term}`特征值分解`中，其特征向量构成一组{term}`酉矩阵`的矩阵。(@definition-normalmatrix)

正规方程
: 与线性最小二乘问题等价的方形线性方程组。(@definition-normaleqns)

数值积分公式
: 通过组合被积函数的函数值来估算定积分，而不是求原函数。(@definition-integrationformula)

单步初值问题方法
: 只利用一个时间层的信息推进到下一时间层的初值问题求解方法。(@definition-ivponestep)

ONC 矩阵
: 列向量为正交归一向量的矩阵。（本书特有的术语。）(@definition-onc)

精度阶
: 截断误差关于离散尺度参数的首项幂次。(@definition-algebraicconvergence, @definition-orderfd, @definition-truncationint, @definition-orderonestep, @definition-multisteplte)

正交向量
: 内积为零的非零向量。(@definition-orthogonalvectors)

正交矩阵
: 方形 ONC 矩阵，即转置矩阵等于其逆矩阵的矩阵。(@definition-orthogonalmatrix)

正交多项式
: 一族多项式，其中任意两个不同成员的积分内积都为零，例如勒让德多项式和切比雪夫多项式。(@definition-legendrepoly, @definition-chebyshevpoly)

正交归一向量
: 彼此正交且 2-范数均为 1 的向量。(@definition-orthogonalvectors)

外积
: 两个向量相乘，得到一个秩为 1 的矩阵。@definition-outerprod

超定
: 约束数多于可用自由度的情形。(@definition-leastsq)

分段线性
: 在每对相邻节点之间为线性、但斜率可能在节点处跳变的函数。(@definition-pwlinear)

PLU 分解
: 带行主元选取的 LU 分解。(@definition-plu)

泊松方程
: 带有非零强迫函数的 {term}`Laplace equation` 的推广。(@definition-laplace)

幂迭代
: 反复将矩阵作用于向量，并在每次作用后进行归一化；所得向量序列收敛到对应于主导特征值的特征向量。(@definition-poweriteration)

预条件器
: 一个近似矩阵或其逆，用于提高线性方程组的 Krylov 迭代收敛速度。(@definition-preconditioner)

伪逆
: 将数据映射为线性最小二乘问题解的矩形矩阵，是矩阵逆的推广。(@definition-pseudoinverse)

QR 分解
: 将矩阵表示为一个正交矩阵与一个上三角矩阵的乘积。(@theorem-qr-QR, @definition-thinqr)

二次收敛
: 一个序列的误差（序列项与极限之差）渐近地按前一项误差的平方乘以某个常数递减。(@definition-quadraticconvergence)

拟牛顿法
: 用来克服牛顿法中雅可比矩阵计算困难和缺乏全局收敛性问题的求根方法。(@section-nonlineqn-quasinewton)

拟矩阵
: 一组函数（如正交多项式），其代数性质与矩阵的列相对应。(@definition-quasimatrix)

瑞利商
: 一个向量函数；输入某个特征值对应的特征向量时，函数值等于该特征值。(@definition-rayleighquotient)

约化 QR 分解
: 参见 {term}`thin QR`。

约化 SVD
: 参见 {term}`thin SVD`。

残差
: 对于线性方程组，残差是向量 $\mathbf{b}$ 与计算所得解的近似值 $\tilde{\mathbf{x}}$ 经矩阵 $\mathbf{A}$ 作用后的结果 $\mathbf{A}\tilde{\mathbf{x}}$ 之差。更一般地，残差是某个量的实际值；精确解会使该量为零。(@definition-linresidual, @definition-residual)

重启
: GMRES 中使用的一种技术，用于防止每次迭代的计算量和总存储量不受控制地增长。(@section-gmres-restart)

求根问题
: 对给定函数，寻找使函数值为零的输入值。(@definition-rootproblem, @definition-vectorroot)

行主元选取
: LU 分解过程中重新排列各行，以确保分解存在且能够稳定地计算。(@definition-pivoting)

龙格现象
: 随着次数增加，等距节点上的多项式插值出现的不稳定现象。(@section-stability-runge)

龙格–库塔法
: 用于初值问题的一步法；它在推进一个步长时会多次计算解的导数。@rk

割线法
: 一种标量拟牛顿法，用割线而非切线来确定根的估计值。(@definition-secant)

打靶法
: 求解边值问题的一种不稳定技术，其中通过求根算法寻找初值。@shoot-resid

相似矩阵
: 通过{term}`相似变换`联系起来的矩阵，因此它们具有相同的特征值集合。(@definition-similar)

相似变换
: 对可逆矩阵 $\mathbf{S}$，映射 $\mathbf{A} \to \mathbf{S}\mathbf{A}\mathbf{S}^{-1}$。该变换保持特征值不变，但不保持特征向量不变。(@definition-similar)

单根
: 函数在其导数非零处的根；也就是说，重数为 1 的根。(@definition-rootproblem-simple)

奇异值分解
: 将矩阵表示为两个正交矩阵或酉矩阵与一个非负对角矩阵的乘积。（简称 SVD。）(@definition-svd)

稀疏矩阵
: 由于结构原因，绝大多数元素为零的矩阵。(@section-structure-banded, @section-krylov-structure)

SPD 矩阵
: 对称正定矩阵，因此可以进行 Cholesky 分解。在复数情形下，相应地称为 HPD 矩阵。(@definition-SPDmatrix)

谱收敛
: 随着插值节点数增加，误差呈指数级快速下降；例如，切比雪夫多项式插值和三角插值中都能观察到这种现象。(@theorem-spectral)

稳定区域
: 复平面中的一个区域，用来描述线性初值问题的数值解何时具有{term}`绝对稳定性`。(@definition-stabilityregion)

步长
: 数值初值问题求解器中，相邻两个解值对应的时间增量。@nodes-euler

刚性微分方程
: 指一种初值问题：对许多求解方法来说，稳定性比精度带来的限制更严格，因此通常更适合采用隐式时间步进方法。(@demo-implicit-stiff, @section-diffusion-stiffness)

相减消去
: 两个数相加或相减后，所得结果的量级远小于两个操作数时，相对误差会增大；也称为*有效数字损失*或*消去误差*。@condadd

超线性收敛
: 一种序列，其渐近收敛速度快于任何线性收敛速度。(@definition-superlinearconvergence)

对称矩阵
: 与其转置矩阵相等的方阵。(@definition-symmetric-matrix)

张量积区域
: 一种区域，可以用取值于逻辑矩形或长方体中的变量来参数化；也就是说，每个变量都在某个区间内独立变化。(@definition-tensordomain)

瘦 QR 分解
: QR 分解的一种变体，它舍弃了完整表示原矩阵所不需要的信息。(@definition-thinqr)

瘦 SVD
: 奇异值分解的一种变体，它舍弃了完整表示原矩阵所不需要的信息。@thinSVD

梯形公式
: 由分段线性插值函数积分得到的数值积分方法。(@definition-trapezoidint, @table-adams)

三角矩阵
: 主对角线以上（下三角矩阵）或以下（上三角矩阵）的元素全为零的矩阵。(@section-linsys-triangular, @definition-diagonalmatrix)

三对角矩阵
: 只有主对角线及其两侧相邻对角线上可能有非零元素的矩阵。(@definition-bandwidth)

三角多项式
: 以某个基频的整数倍为频率的实三角函数或复三角函数的线性组合。(@definition-trigpoly)

截断误差
: 精确值与近似值之差，例如截断无穷级数得到的近似值与精确值之差。(@definition-truncationfd, @definition-truncationint, @definition-eulerlte)

单位三角矩阵
: 主对角线上的每个元素均为 1 的三角矩阵。(@definition-unittriangular)

单位向量
: 范数等于 1 的向量。(@definition-unitvector)

酉矩阵
: 列向量组正交归一的复方阵。(@definition-complexmatrix)

不稳定
: 数据扰动对结果造成的影响远大于问题的条件数所能解释的范围。(@section-intro-stability)

上 Hessenberg 矩阵
: 只有上三角部分和第一条下对角线上可能有非零元素的矩阵。(@definition-upperhessenberg)

迎风
: 与演化型偏微分方程中信息传播方向相反的方向。(@definition-upwind)

范德蒙德矩阵
: 各列由给定向量的逐元素幂构成的矩阵，在多项式插值和数据逼近中具有重要作用。(@definition-vandermonde)

波动方程
: 能够使波向各个方向等速传播的演化型偏微分方程。@wavepde

权重
: 在有限差分方法或积分方法中，函数值线性组合所用的系数。(@definition-finitedifference, @definition-integrationformula, @definition-barycentricweights)

零稳定
: 具有有界性这一收敛所必需性质的多步方法的描述。(@definition-zerostability)

:::
