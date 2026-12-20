---
numbering: false
site:
  hide_outline: true
  hide_title_block: true
---
# 如何使用本书

## 印刷版

装订印刷版可在 SIAM 书店购买，分为 [MATLAB](https://epubs.siam.org/doi/10.1137/1.9781611975086) 版和 [Julia](https://epubs.siam.org/doi/10.1137/1.9781611977011) 版。相关内容的版权归应用与工业数学学会（SIAM）所有。

```{warning}
本书与印刷版有一些差异。例如，习题编号可能不一致，有些章节也已更新。
```

## 所有读者

```{tip}
所有内容都由页面上展示的代码生成。这里展示的操作，你也应该能自己实现。
```

首先，配置好你的计算环境：

`````{tab-set}
````{tab-item} Julia
:sync: julia
[Julia 环境配置](#section-setup-julia)
```` 

````{tab-item} MATLAB
:sync: matlab
[MATLAB 环境配置](#section-setup-matlab)
```` 

````{tab-item} Python
:sync: python
[Python 环境配置](#section-setup-python)
````
`````

本书中穿插了大量计算机示例，例如：

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-usage-julia
:::
````

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-usage-matlab
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-usage-python
````
`````

上面的输出并非手动粘贴，而是由上方的代码单元插入的。将鼠标悬停在该代码单元上时，右上角会出现一个图标，点击后即可将代码复制到剪贴板。阅读本书时，你很可能会经常这样操作。许多习题主要是对正文示例稍作改动。

书中给出的关键算法实现代码不必复制；安装相关内容后，你就能使用这些代码。安装方法见上面的链接。[^goodlook]

[^goodlook]: 你没跳过“先做这件事”那部分吧？那样可不太体面。

下面简要介绍本书的主要特色。

![使用视频](_static/FNC-usage.mp4)

---

## 报告问题

如果你发现错误或有建议，请在 GitHub 上[提交问题](https://github.com/fncbook/fnc/issues/new/choose)。

## 支持作者

本资源免费提供。我们希望它能展示网络教材有哪些印刷教材无法比拟的优势。如果你觉得本书对你有帮助，请考虑[小额捐赠](https://buymeacoffee.com/tobydriscoll)，以示支持！（特拉华大学的学生不必捐赠，因为我们不希望自己的学生觉得有压力，认为必须付钱给我们。）

## 致教师

如果你发现错误或有改进建议，请[提交问题](https://github.com/fncbook/fnc/issues/new/choose)。

我的出版商 SIAM 对这类文本会如何影响印刷版的销量持谨慎态度。如果你是教师，请考虑[直接支持我们](https://buymeacoffee.com/tobydriscoll)，或购买 [MATLAB 版](https://epubs.siam.org/doi/10.1137/1.9781611975086)或 [Julia 版](https://epubs.siam.org/doi/10.1137/1.9781611977011)的印刷本，这样我们就能向他们证明，这类资源也能在经济上站得住脚。

本书的目录与印刷版相同，内容也大体一致。后面几章中的一些 MATLAB 函数经过了更新，以便表达得更清楚。练习基本相同，但印刷版中的练习有所更新、修改和增补，因此请务必查阅在线版，确认练习编号和具体内容。

第 1–6 章可以作为一学期数值方法导论课程的教材，第 7–13 章则可用于后续课程。许多小节的内容与后续内容有关联；如果您想知道哪些小节可以略过而对其他小节影响最小，我们建议考虑以下内容：

- [第 3.4 节](#section-leastsq-house)：Householder QR 分解
- [第 4.7 节](#section-nonlineqn-nlsq)：非线性最小二乘
- [第 5.3 节](#section-localapprox-splines)：三次样条
- [第 5.7 节](#section-localapprox-adaptive)：自适应积分
- [第 6.8 节](#section-ivp-zerostability)：常微分方程方法的零稳定性
- [第 7.5 节](#section-matrixanaly-dimreduce)：降维
- [第 8.7 节](#section-krylov-matrixfree)：无矩阵线性代数
- [第 8.8 节](#section-krylov-precond)：预条件
- [第 9.4 节](#section-globalapprox-orthogonal)：正交多项式
- [第 9.7 节](#section-globalapprox-improper)：反常积分
- [第 10.6 节](#section-bvp-galerkin)：Galerkin 方法
- [第 12.4 节](#section-advection-wave)：波动方程
