# FNC · 中文阅读目录

Tobin A. Driscoll · Richard J. Braun<br>
[原书网站](https://fncbook.com/) · [原始版本](https://github.com/fncbook/fnc/tree/ba680e51de177c25983e5ae6921e3979dbb80850) · [使用说明](zh_CN/usage.md) · [CC BY-SA 4.0](zh_CN/LICENSE)

非官方中文译本，按原书 CC BY-SA 4.0 许可保留署名并相同方式共享。译文由 CPA `gpt-6-luna` 一次成稿，按 `myst.yml` 顺序列出。配套代码和媒体保留原有权利及许可。

MyST 源文件中的交互组件、嵌入示例和数学指令不一定能在 GitHub 预览中直接显示。

## 章节

- 01 · [home.md](zh_CN/home.md)
- 02 · [如何使用本书](zh_CN/usage.md)

### frontmatter

- 03 · [原版序言](zh_CN/frontmatter/preface-original.md)
- 04 · [Julia 版序](zh_CN/frontmatter/preface.md)
- 05 · [语言的主要差异](zh_CN/frontmatter/differences.md)

### chapter1

- 06 · [1. 引言](zh_CN/chapter1/overview.md)
- 07 · [浮点数](zh_CN/chapter1/floating-point.md)
- 08 · [问题与条件数](zh_CN/chapter1/conditioning.md)
- 09 · [算法](zh_CN/chapter1/algorithms.md)
- 10 · [稳定性](zh_CN/chapter1/stability.md)
- 11 · [后续学习](zh_CN/chapter1/next.md)

### chapter2

- 12 · [2. 线性方程组](zh_CN/chapter2/overview.md)
- 13 · [多项式插值](zh_CN/chapter2/polyinterp.md)
- 14 · [矩阵计算](zh_CN/chapter2/matrices.md)
- 15 · [线性方程组](zh_CN/chapter2/linear-systems.md)
- 16 · [LU 分解](zh_CN/chapter2/lu.md)
- 17 · [矩阵计算的效率](zh_CN/chapter2/efficiency.md)
- 18 · [行主元选取](zh_CN/chapter2/pivoting.md)
- 19 · [向量范数与矩阵范数](zh_CN/chapter2/norms.md)
- 20 · [线性方程组的条件性](zh_CN/chapter2/condition-number.md)
- 21 · [利用矩阵结构](zh_CN/chapter2/structure.md)
- 22 · [后续阅读](zh_CN/chapter2/next.md)

### chapter3

- 23 · [3. 超定线性系统](zh_CN/chapter3/overview.md)
- 24 · [将函数拟合到数据](zh_CN/chapter3/fitting.md)
- 25 · [正规方程](zh_CN/chapter3/normaleqns.md)
- 26 · [QR 分解](zh_CN/chapter3/qr.md)
- 27 · [计算 QR 分解](zh_CN/chapter3/house.md)
- 28 · [后续学习](zh_CN/chapter3/next.md)

### chapter4

- 29 · [4. 非线性方程的根](zh_CN/chapter4/overview.md)
- 30 · [求根问题](zh_CN/chapter4/rootproblem.md)
- 31 · [不动点迭代](zh_CN/chapter4/fixed-point.md)
- 32 · [牛顿法](zh_CN/chapter4/newton.md)
- 33 · [基于插值的方法](zh_CN/chapter4/secant.md)
- 34 · [非线性方程组的牛顿法](zh_CN/chapter4/newtonsys.md)
- 35 · [拟牛顿法](zh_CN/chapter4/quasinewton.md)
- 36 · [非线性最小二乘](zh_CN/chapter4/nlsq.md)
- 37 · [后续阅读](zh_CN/chapter4/next.md)

### chapter5

- 38 · [5. 分片插值](zh_CN/chapter5/overview.md)
- 39 · [插值问题](zh_CN/chapter5/interpolation.md)
- 40 · [分段线性插值](zh_CN/chapter5/pwlin.md)
- 41 · [三次样条](zh_CN/chapter5/splines.md)
- 42 · [有限差分](zh_CN/chapter5/finitediffs.md)
- 43 · [有限差分的收敛性](zh_CN/chapter5/fd-converge.md)
- 44 · [数值积分](zh_CN/chapter5/integration.md)
- 45 · [自适应积分](zh_CN/chapter5/adaptive.md)
- 46 · [后续内容](zh_CN/chapter5/next.md)

### chapter6

- 47 · [6. 常微分方程初值问题](zh_CN/chapter6/overview.md)
- 48 · [初值问题基础](zh_CN/chapter6/basics.md)
- 49 · [欧拉方法](zh_CN/chapter6/euler.md)
- 50 · [初值问题组](zh_CN/chapter6/systems.md)
- 51 · [龙格–库塔方法](zh_CN/chapter6/rk.md)
- 52 · [自适应 Runge–Kutta 方法](zh_CN/chapter6/adaptive-rk.md)
- 53 · [多步法](zh_CN/chapter6/multistep.md)
- 54 · [多步法的实现](zh_CN/chapter6/implicit.md)
- 55 · [多步法的零稳定性](zh_CN/chapter6/zerostability.md)
- 56 · [后续阅读](zh_CN/chapter6/next.md)

### chapter7

- 57 · [7. 矩阵分析](zh_CN/chapter7/overview.md)
- 58 · [从矩阵到洞见](zh_CN/chapter7/insight.md)
- 59 · [特征值分解](zh_CN/chapter7/evd.md)
- 60 · [奇异值分解](zh_CN/chapter7/svd.md)
- 61 · [对称性与定性](zh_CN/chapter7/symm-eig.md)
- 62 · [降维](zh_CN/chapter7/dimreduce.md)
- 63 · [后续学习](zh_CN/chapter7/next.md)

### chapter8

- 64 · [8. 线性代数中的 Krylov 方法](zh_CN/chapter8/overview.md)
- 65 · [稀疏性与结构](zh_CN/chapter8/structure.md)
- 66 · [幂迭代](zh_CN/chapter8/power.md)
- 67 · [逆迭代](zh_CN/chapter8/inviter.md)
- 68 · [克雷洛夫子空间](zh_CN/chapter8/subspace.md)
- 69 · [GMRES](zh_CN/chapter8/gmres.md)
- 70 · [MINRES 与共轭梯度法](zh_CN/chapter8/minrescg.md)
- 71 · [无矩阵迭代](zh_CN/chapter8/matrixfree.md)
- 72 · [预条件](zh_CN/chapter8/precond.md)
- 73 · [后续学习](zh_CN/chapter8/next.md)

### chapter9

- 74 · [9. 全局函数逼近](zh_CN/chapter9/overview.md)
- 75 · [多项式插值](zh_CN/chapter9/polynomial.md)
- 76 · [重心公式](zh_CN/chapter9/barycentric.md)
- 77 · [多项式插值的稳定性](zh_CN/chapter9/stability.md)
- 78 · [正交多项式](zh_CN/chapter9/orthogonal.md)
- 79 · [三角插值](zh_CN/chapter9/trig.md)
- 80 · [谱精度积分](zh_CN/chapter9/spectral-integration.md)
- 81 · [反常积分](zh_CN/chapter9/improper.md)
- 82 · [后续阅读](zh_CN/chapter9/next.md)

### chapter10

- 83 · [10. 边值问题](zh_CN/chapter10/overview.md)
- 84 · [两点边值问题](zh_CN/chapter10/tpbvp.md)
- 85 · [射击法](zh_CN/chapter10/shooting.md)
- 86 · [微分矩阵](zh_CN/chapter10/diffmats.md)
- 87 · [线性问题的配点法](zh_CN/chapter10/linear.md)
- 88 · [非线性与边界条件](zh_CN/chapter10/nonlinear.md)
- 89 · [伽辽金方法](zh_CN/chapter10/galerkin.md)
- 90 · [后续阅读](zh_CN/chapter10/next.md)

### chapter11

- 91 · [11. 扩散方程](zh_CN/chapter11/overview.md)
- 92 · [Black–Scholes 方程](zh_CN/chapter11/blackscholes.md)
- 93 · [线法](zh_CN/chapter11/methodlines.md)
- 94 · [绝对稳定性](zh_CN/chapter11/absstab-diffusion.md)
- 95 · [刚性](zh_CN/chapter11/stiffness.md)
- 96 · [边界](zh_CN/chapter11/boundaries.md)
- 97 · [后续阅读](zh_CN/chapter11/next.md)

### chapter12

- 98 · [12. 对流方程](zh_CN/chapter12/overview.md)
- 99 · [交通流](zh_CN/chapter12/traffic.md)
- 100 · [迎风格式与稳定性](zh_CN/chapter12/upwind.md)
- 101 · [绝对稳定性](zh_CN/chapter12/absstab-advection.md)
- 102 · [波动方程](zh_CN/chapter12/wave.md)
- 103 · [后续学习](zh_CN/chapter12/next.md)

### chapter13

- 104 · [13. 二维问题](zh_CN/chapter13/overview.md)
- 105 · [张量积离散化](zh_CN/chapter13/tensorprod.md)
- 106 · [二维扩散与平流](zh_CN/chapter13/diffadv.md)
- 107 · [拉普拉斯方程与泊松方程](zh_CN/chapter13/laplace.md)
- 108 · [非线性椭圆型偏微分方程](zh_CN/chapter13/nonlinear.md)
- 109 · [后续学习](zh_CN/chapter13/next.md)

### appendix

- 110 · [线性代数回顾](zh_CN/appendix/linear-algebra.md)

- 111 · [参考文献](zh_CN/refs.md)

### julia

- 112 · [本书的 Julia 环境配置](zh_CN/julia/setup.md)
- 113 · [第 1 章](zh_CN/julia/chapter1.md)
- 114 · [第 2 章](zh_CN/julia/chapter2.md)
- 115 · [第 3 章](zh_CN/julia/chapter3.md)
- 116 · [第 4 章](zh_CN/julia/chapter4.md)
- 117 · [第 5 章](zh_CN/julia/chapter5.md)
- 118 · [第 6 章](zh_CN/julia/chapter6.md)
- 119 · [第 7 章](zh_CN/julia/chapter7.md)
- 120 · [第 8 章](zh_CN/julia/chapter8.md)
- 121 · [第 9 章](zh_CN/julia/chapter9.md)
- 122 · [第 10 章](zh_CN/julia/chapter10.md)
- 123 · [第 11 章](zh_CN/julia/chapter11.md)
- 124 · [第 12 章](zh_CN/julia/chapter12.md)
- 125 · [第 13 章](zh_CN/julia/chapter13.md)

### matlab

- 126 · [本书的 MATLAB 环境配置](zh_CN/matlab/setup.md)
- 127 · [第 1 章](zh_CN/matlab/chapter1.md)
- 128 · [第 2 章](zh_CN/matlab/chapter2.md)
- 129 · [第 3 章](zh_CN/matlab/chapter3.md)
- 130 · [第 4 章](zh_CN/matlab/chapter4.md)
- 131 · [第 5 章](zh_CN/matlab/chapter5.md)
- 132 · [第 6 章](zh_CN/matlab/chapter6.md)
- 133 · [第 7 章](zh_CN/matlab/chapter7.md)
- 134 · [第 8 章](zh_CN/matlab/chapter8.md)
- 135 · [第 9 章](zh_CN/matlab/chapter9.md)
- 136 · [第 10 章](zh_CN/matlab/chapter10.md)
- 137 · [第11章](zh_CN/matlab/chapter11.md)
- 138 · [第 12 章](zh_CN/matlab/chapter12.md)
- 139 · [第 13 章](zh_CN/matlab/chapter13.md)

### python

- 140 · [为本书配置 Python](zh_CN/python/setup.md)
- 141 · [第 1 章](zh_CN/python/chapter1.md)
- 142 · [第 2 章](zh_CN/python/chapter2.md)
- 143 · [第 3 章](zh_CN/python/chapter3.md)
- 144 · [第 4 章](zh_CN/python/chapter4.md)
- 145 · [第 5 章](zh_CN/python/chapter5.md)
- 146 · [第 6 章](zh_CN/python/chapter6.md)
- 147 · [第 7 章](zh_CN/python/chapter7.md)
- 148 · [第 8 章](zh_CN/python/chapter8.md)
- 149 · [第 9 章](zh_CN/python/chapter9.md)
- 150 · [第 10 章](zh_CN/python/chapter10.md)
- 151 · [第 11 章](zh_CN/python/chapter11.md)
- 152 · [第 12 章](zh_CN/python/chapter12.md)
- 153 · [第13章](zh_CN/python/chapter13.md)

### appendix

- 154 · [术语表](zh_CN/appendix/glossary.md)

- 155 · [索引](zh_CN/genindex.md)

## 配套文件

[参考文献](zh_CN/FNC.bib) · [原书版权说明](https://github.com/fncbook/fnc/blob/ba680e51de177c25983e5ae6921e3979dbb80850/usage.md#L11)

- [FNCFunctions.jl](zh_CN/julia/FNCFunctions/) · [许可](zh_CN/julia/FNCFunctions/LICENSE) · [上游版本](https://github.com/fncbook/FNCFunctions.jl/tree/3bfe3ebfa4889aceaf16747e144b9b1924cffb57)
- [FNC-matlab](zh_CN/matlab/FNC-matlab/) · [许可](zh_CN/matlab/FNC-matlab/LICENSE) · [上游版本](https://github.com/fncbook/FNC-matlab/tree/2a393e6ad8386c45c99ff8bd236b9983dd220d6d)
- [fncbook.py](zh_CN/python/fncbook/) · [许可](zh_CN/python/fncbook/LICENSE) · [上游版本](https://github.com/fncbook/fncbook.py/tree/dec1a18199609966acdf96f90fdfc92fe98831f8)

### 官网配套视频

视频来自原书网站，按官方页面的 `data-canonical-url` 存放。

- [_static/FNC-usage.mp4](zh_CN/_static/FNC-usage.mp4) · [来源](https://fncbook.com/build/FNC-usage-a69c821264a59c6e9c49d148043e4e5d.mp4)
- [julia/figures/2d-advdiff.mp4](zh_CN/julia/figures/2d-advdiff.mp4) · [来源](https://fncbook.com/build/2d-advdiff-7fa43ff1180898b6cbea8d6a12104ca2.mp4)
- [julia/figures/2d-heat.mp4](zh_CN/julia/figures/2d-heat.mp4) · [来源](https://fncbook.com/build/2d-heat-705964b8910c1e1650b467fbd8eddc8b.mp4)
- [julia/figures/2d-wave.mp4](zh_CN/julia/figures/2d-wave.mp4) · [来源](https://fncbook.com/build/2d-wave-928e1ac47523cbbefd29235fe7287d70.mp4)
- [julia/figures/advection-inflow.mp4](zh_CN/julia/figures/advection-inflow.mp4) · [来源](https://fncbook.com/build/advection-inflow-917e69c04e4b91aae2a9f7b7a79be2b7.mp4)
- [julia/figures/advection-outflow.mp4](zh_CN/julia/figures/advection-outflow.mp4) · [来源](https://fncbook.com/build/advection-outflow-327ed41410b5abebc474f41503a8eeb0.mp4)
- [julia/figures/advection-periodic.mp4](zh_CN/julia/figures/advection-periodic.mp4) · [来源](https://fncbook.com/build/advection-periodic-20f3c15231d5994a0ca33b72f257d616.mp4)
- [julia/figures/black-scholes-6.mp4](zh_CN/julia/figures/black-scholes-6.mp4) · [来源](https://fncbook.com/build/black-scholes-6-02626a00cfd1b12008774ec26ae30a07.mp4)
- [julia/figures/black-scholes-8.mp4](zh_CN/julia/figures/black-scholes-8.mp4) · [来源](https://fncbook.com/build/black-scholes-8-487db53c9508a7d71a013ac5bd33bbd1.mp4)
- [julia/figures/boundaries-bs.mp4](zh_CN/julia/figures/boundaries-bs.mp4) · [来源](https://fncbook.com/build/boundaries-bs-2a8bd8443508bb70c4f08da0b06a3c97.mp4)
- [julia/figures/boundaries-heat.mp4](zh_CN/julia/figures/boundaries-heat.mp4) · [来源](https://fncbook.com/build/boundaries-heat-8f7ec05bbe1ce343aaa920bd91a1bc37.mp4)
- [julia/figures/boundaries-source.mp4](zh_CN/julia/figures/boundaries-source.mp4) · [来源](https://fncbook.com/build/boundaries-source-25fd340c7de23c7b27f415c3be3cfc21.mp4)
- [julia/figures/diffusionBE.mp4](zh_CN/julia/figures/diffusionBE.mp4) · [来源](https://fncbook.com/build/diffusionBE-9a1b637cb2fec16272a7aa923725768e.mp4)
- [julia/figures/diffusionFE.mp4](zh_CN/julia/figures/diffusionFE.mp4) · [来源](https://fncbook.com/build/diffusionFE-56fbf7e7e8a6b2bdc4ba3bd3332d003a.mp4)
- [julia/figures/diffusionRK23.mp4](zh_CN/julia/figures/diffusionRK23.mp4) · [来源](https://fncbook.com/build/diffusionRK23-9d6c916bcf9fc86c8a9e33d3af2ede32.mp4)
- [julia/figures/pendulums-strong.mp4](zh_CN/julia/figures/pendulums-strong.mp4) · [来源](https://fncbook.com/build/pendulums-strong-66f61c4b87de6ebda8abf98147cf09b8.mp4)
- [julia/figures/pendulums-weak.mp4](zh_CN/julia/figures/pendulums-weak.mp4) · [来源](https://fncbook.com/build/pendulums-weak-85f59947459f1f8b03cf82c064db4b94.mp4)
- [julia/figures/predator-prey.mp4](zh_CN/julia/figures/predator-prey.mp4) · [来源](https://fncbook.com/build/predator-prey-4c031817038362221b1eb47ee098d245.mp4)
- [julia/figures/traffic-jam.mp4](zh_CN/julia/figures/traffic-jam.mp4) · [来源](https://fncbook.com/build/traffic-jam-c3a8a9d5701e9f44db8c23476d38eab3.mp4)
- [julia/figures/traffic-small.mp4](zh_CN/julia/figures/traffic-small.mp4) · [来源](https://fncbook.com/build/traffic-small-1d1e3c6cf54506b20c6351489d922b24.mp4)
- [julia/figures/wave-boundaries.mp4](zh_CN/julia/figures/wave-boundaries.mp4) · [来源](https://fncbook.com/build/wave-boundaries-7217e594f1f16b6bd277f372eea6a065.mp4)
- [julia/figures/wave-speed.mp4](zh_CN/julia/figures/wave-speed.mp4) · [来源](https://fncbook.com/build/wave-speed-e639921ec2d4524d513ca9476f2fc0ff.mp4)
- [matlab/figures/2d-advdiff.mp4](zh_CN/matlab/figures/2d-advdiff.mp4) · [来源](https://fncbook.com/build/2d-advdiff-f6ed8ada1b66d10b8dcb88d0c9293165.mp4)
- [matlab/figures/2d-heat.mp4](zh_CN/matlab/figures/2d-heat.mp4) · [来源](https://fncbook.com/build/2d-heat-c8d5156521446b6d5a32ffeef6fb0234.mp4)
- [matlab/figures/2d-wave.mp4](zh_CN/matlab/figures/2d-wave.mp4) · [来源](https://fncbook.com/build/2d-wave-e4ef1cf9b3136884f4eed025d72a3b33.mp4)
- [matlab/figures/advection-inflow.mp4](zh_CN/matlab/figures/advection-inflow.mp4) · [来源](https://fncbook.com/build/advection-inflow-350232bc6c8a1b4ba72d980ae050223f.mp4)
- [matlab/figures/advection-outflow.mp4](zh_CN/matlab/figures/advection-outflow.mp4) · [来源](https://fncbook.com/build/advection-outflow-5191401bd1ba82f25d810685c4eff05d.mp4)
- [matlab/figures/advection-periodic.mp4](zh_CN/matlab/figures/advection-periodic.mp4) · [来源](https://fncbook.com/build/advection-periodic-9d719f068e0606f9279781bfc7dd44a1.mp4)
- [matlab/figures/black-scholes-6.mp4](zh_CN/matlab/figures/black-scholes-6.mp4) · [来源](https://fncbook.com/build/black-scholes-6-d0f0de7350318dcb203d1d641b6a0397.mp4)
- [matlab/figures/black-scholes-8.mp4](zh_CN/matlab/figures/black-scholes-8.mp4) · [来源](https://fncbook.com/build/black-scholes-8-8ee8802a23bbff4daf9c1c034e50899f.mp4)
- [matlab/figures/boundaries-bs.mp4](zh_CN/matlab/figures/boundaries-bs.mp4) · [来源](https://fncbook.com/build/boundaries-bs-6b69d4a74f4da9744ef41718ae9bd2e6.mp4)
- [matlab/figures/boundaries-heat.mp4](zh_CN/matlab/figures/boundaries-heat.mp4) · [来源](https://fncbook.com/build/boundaries-heat-2825fb25b28169d34c68a2a33a74bad0.mp4)
- [matlab/figures/boundaries-source.mp4](zh_CN/matlab/figures/boundaries-source.mp4) · [来源](https://fncbook.com/build/boundaries-source-4f316f12c23f080bd6cf13de4d4876f4.mp4)
- [matlab/figures/diffusionBE.mp4](zh_CN/matlab/figures/diffusionBE.mp4) · [来源](https://fncbook.com/build/diffusionBE-4950b0930bacce81fad1b4b816db0518.mp4)
- [matlab/figures/diffusionFE.mp4](zh_CN/matlab/figures/diffusionFE.mp4) · [来源](https://fncbook.com/build/diffusionFE-8cbe1b00e9a5a00a659612b218ef6bee.mp4)
- [matlab/figures/pendulums-strong.mp4](zh_CN/matlab/figures/pendulums-strong.mp4) · [来源](https://fncbook.com/build/pendulums-strong-ffea614c54f8498a752b5f8ef92fb939.mp4)
- [matlab/figures/pendulums-weak.mp4](zh_CN/matlab/figures/pendulums-weak.mp4) · [来源](https://fncbook.com/build/pendulums-weak-b6d0694df9bf2c6a5162a125a0d7cc56.mp4)
- [matlab/figures/predator-prey.mp4](zh_CN/matlab/figures/predator-prey.mp4) · [来源](https://fncbook.com/build/predator-prey-690084f1df21a5f3d8b89a79fdc4f784.mp4)
- [matlab/figures/traffic-jam.mp4](zh_CN/matlab/figures/traffic-jam.mp4) · [来源](https://fncbook.com/build/traffic-jam-060ee7824097ef7852fed0178596e3d6.mp4)
- [matlab/figures/traffic-small.mp4](zh_CN/matlab/figures/traffic-small.mp4) · [来源](https://fncbook.com/build/traffic-small-6de6213ec36bc4684cb0f0de272cda82.mp4)
- [matlab/figures/wave-boundaries.mp4](zh_CN/matlab/figures/wave-boundaries.mp4) · [来源](https://fncbook.com/build/wave-boundaries-e0e4e6fb9e2f9534f1673c8b3232f95d.mp4)
- [matlab/figures/wave-speed.mp4](zh_CN/matlab/figures/wave-speed.mp4) · [来源](https://fncbook.com/build/wave-speed-f75e1af62c6bb59046813c1f02d492c1.mp4)
- [python/advdiff-2d.mp4](zh_CN/python/advdiff-2d.mp4) · [来源](https://fncbook.com/build/advdiff-2d-adf34217873ad3508fe68eb52f7fac90.mp4)
- [python/advection-inflow.mp4](zh_CN/python/advection-inflow.mp4) · [来源](https://fncbook.com/build/advection-inflow-6f12153e0258a4aa4372dcaf53d5c96c.mp4)
- [python/advection-outflow.mp4](zh_CN/python/advection-outflow.mp4) · [来源](https://fncbook.com/build/advection-outflow-fca5390d0283fe188ee1bbb23c9aacea.mp4)
- [python/advection-periodic.mp4](zh_CN/python/advection-periodic.mp4) · [来源](https://fncbook.com/build/advection-periodic-f5cfe85d0daaae2a09b3b80f87861997.mp4)
- [python/black-scholes-6.mp4](zh_CN/python/black-scholes-6.mp4) · [来源](https://fncbook.com/build/black-scholes-6-3f8d8485ca1b915d3b34c2f1880182be.mp4)
- [python/black-scholes-8.mp4](zh_CN/python/black-scholes-8.mp4) · [来源](https://fncbook.com/build/black-scholes-8-c9cebdc889a70f85686457208d1a938d.mp4)
- [python/boundaries-bs.mp4](zh_CN/python/boundaries-bs.mp4) · [来源](https://fncbook.com/build/boundaries-bs-6b930e83a242a56a531388960e73d13c.mp4)
- [python/boundaries-heat.mp4](zh_CN/python/boundaries-heat.mp4) · [来源](https://fncbook.com/build/boundaries-heat-c249df2273d4215554c16e832b55e149.mp4)
- [python/boundaries-source.mp4](zh_CN/python/boundaries-source.mp4) · [来源](https://fncbook.com/build/boundaries-source-bdd8299efb767e07e59336a1adfe4ec7.mp4)
- [python/diffusionBE.mp4](zh_CN/python/diffusionBE.mp4) · [来源](https://fncbook.com/build/diffusionBE-00e4ec7731c074521eea130562daef30.mp4)
- [python/diffusionFE.mp4](zh_CN/python/diffusionFE.mp4) · [来源](https://fncbook.com/build/diffusionFE-298cbd18cb335a0b13ccfc8e40078eac.mp4)
- [python/heat-2d.mp4](zh_CN/python/heat-2d.mp4) · [来源](https://fncbook.com/build/heat-2d-7e90ef2bb21a4356fafe463acae8d96c.mp4)
- [python/pendulums-strong.mp4](zh_CN/python/pendulums-strong.mp4) · [来源](https://fncbook.com/build/pendulums-strong-27203fa7af22efcfc5224ce638aad3ad.mp4)
- [python/pendulums-weak.mp4](zh_CN/python/pendulums-weak.mp4) · [来源](https://fncbook.com/build/pendulums-weak-23c728786a1aecec9e04effac26f55de.mp4)
- [python/predator-prey.mp4](zh_CN/python/predator-prey.mp4) · [来源](https://fncbook.com/build/predator-prey-0b59caddc7e70ef21a3c2ef7257d0f65.mp4)
- [python/traffic-jam.mp4](zh_CN/python/traffic-jam.mp4) · [来源](https://fncbook.com/build/traffic-jam-dde93f808d288fd6222908c31310a7ba.mp4)
- [python/traffic-small.mp4](zh_CN/python/traffic-small.mp4) · [来源](https://fncbook.com/build/traffic-small-95bcf7e7a24bdca9a97bac593037a71e.mp4)
- [python/wave-2d.mp4](zh_CN/python/wave-2d.mp4) · [来源](https://fncbook.com/build/wave-2d-780a7ce85ee9902394c6c92d3a9f59ad.mp4)
- [python/wave-boundaries.mp4](zh_CN/python/wave-boundaries.mp4) · [来源](https://fncbook.com/build/wave-boundaries-02751ad53397be77c21dbb8a9aec797e.mp4)
- [python/wave-speed.mp4](zh_CN/python/wave-speed.mp4) · [来源](https://fncbook.com/build/wave-speed-5fc3b365734806374481dd761a62c812.mp4)
