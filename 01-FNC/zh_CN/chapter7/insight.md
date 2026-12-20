---
numbering:
  enumerator: 7.1.%s
---
(section-matrixanaly-insight)=

# 从矩阵到洞见

任何一个二维数值数组都可以解释为矩阵。对于某个具体应用而言，这是否是唯一重要的视角，姑且不论；但这种解释确实引出了某些类型的分析。与之相关的数学和计算工具普遍适用，用途也十分广泛。

## 将表格视为矩阵

表格用来表示某个量随两个变量变化的情况。这两个变量可以分别编码为矩阵的行和列。

````{prf:example}
*语料库*是由文本文件组成的集合。*词项—文档矩阵*的每一列对应一个文档，每一行对应语料库中出现的一个不同词项。矩阵的 $(i,j)$ 项表示词项 $i$ 在文档 $j$ 中出现的次数。也就是说，矩阵的第 $j$ 列是一个词频向量，用来统计各词项在文档中的出现次数。我们可以用一个新文档的词频向量来表示该文档，并将它与矩阵的各列进行比较。或者，也可以统计一个新词项在所有文档中的出现次数，用相应的向量表示它，并将它与矩阵的各行进行比较。

事实证明，对词项—文档矩阵求{ref}`奇异值分解 <section-matrixanaly-svd>`，就能提取语料库中最显著的模式；这些模式往往对应于我们所理解的文本含义。这种方法称为*潜在语义分析*。
````

::::{prf:example}
美国国会的每一次投票记录都[可供下载](https://www.congress.gov/roll-call-votes)。我们可以将国会议员列为矩阵的列、法案列为行，并用数字记录“赞成”“反对”“未投票”等选项。对该矩阵作{ref}`奇异值分解 <section-matrixanaly-svd>`，可以客观且可重复地分析每位议员的党派倾向与合作情况。
::::

````{prf:example}
2006 年，在线视频服务 Netflix 发起了一项公开竞赛，奖金为 100 万美元。Netflix 提供了一个数据集，其中包含 480,189 名用户对 17,770 部电影给出的 100,480,507 条评分（1 至 5 星）。每条评分都对应一个 17,770×480,189 矩阵中的一个元素。竞赛的目标是预测用户对尚未评分的电影会给出什么评分。这类问题称为*矩阵补全问题*。（一名参赛者仅用 6 天就改进了 Netflix 的专有算法；2009 年，奖金颁给了一个将算法性能提高了 10% 以上的团队。）
````

## 图作为矩阵

```{index} ! graph, ! adjacency matrix
```

::::{prf:definition} 图与邻接矩阵
:label: definition-adjacency-matrix
{term}`图`或*网络*由节点集合 $V$ 和边集合 $E$ 组成，其中每条边都是一对有序节点。若存在边 $(v_i,v_j)$，就称节点 $i$ 与节点 $j$ **相邻**。如果对每条边 $(v_i,v_j)$，节点对 $(v_j,v_i)$ 也构成一条边，则该图是**无向图**；否则，该图是**有向图**。

含有 $n$ 个节点 $V$、边集为 $E$ 的图的{term}`邻接矩阵`是一个 $n\times n$ 矩阵，其元素定义为

```{math}
:label: adjmat
A_{ij} =
\begin{cases}
1 & \text{if $(v_i,v_j)\in E$ (i.e., node $i$ is adjacent to node $j$)},\\
0 & \text{otherwise}.
\end{cases}
```

::::

:::{note}
在无向图中，边 $(v_i,v_j)$ 和 $(v_j,v_i)$ 等价；视具体语境而定，可以将它们视为同一条边。
:::

图可以用来表示许多对象之间的链接结构，例如社交网络、航空路线、电网、运动队和网页。自然的理解是，边 $(v_i,v_j)$ 表示从节点 $i$ 指向节点 $j$ 的链接，此时称节点 $i$ 与节点 $j$ **相邻**。通常用点表示节点，用箭头或线段表示边，以此绘制小型图。

下面给出一些关于邻接矩阵的基本结论。

::::{prf:theorem}
:label: theorem-insight-adjmat
对于任意具有{term}`邻接矩阵` $\mathbf{A}$ 的{term}`图`，

1. 图是无向图，当且仅当 $\mathbf{A}$ 是对称矩阵；并且
2. 对任意正整数 $k$，$\mathbf{A}^k$ 的第 $(i,j)$ 个元素等于从节点 $i$ 出发，恰好沿着 $k$ 条边游走到节点 $j$ 的方法数。
::::

::::{prf:proof}
:enumerated: false

第 1 条由定义立即可得。第 2 条在 $k=1$ 时显然成立。假设它在 $k-1$ 时成立。从节点 $i$ 到节点 $j$ 的每条长度为 $k$ 的游走，都必须先从节点 $i$ 游走 $k-1$ 步到节点 $p$，再从节点 $p$ 游走 1 步到节点 $j$。因此，这类游走的总数为

$$
\sum_{p=1}^n [\mathbf{A}^{k-1}]_{ip} \cdot A_{pj},
$$

这正是 $\mathbf{A}^k$ 的第 $(i,j)$ 个元素。
::::

::::{prf:example} 邻接矩阵
:label: demo-insight-graph

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-insight-graph-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-insight-graph-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-insight-graph-python
:::
```` 
`````

::::

用邻接矩阵表示图，可以对图开展多种分析。例如，我们可以考察节点能否自然地划分为若干簇。也可以根据某些客观标准，按节点对网络的重要程度为它们排序。谷歌的 PageRank 算法让这种应用广为人知；从数学上说，这类问题可表述为一个{ref}`特征值 <section-matrixanaly-evd>`问题。

## 图像作为矩阵

```{index} image (as a matrix)
```

计算机通常用矩形像素数组表示图像，每个像素的颜色由白光中红（R）、绿（G）、蓝（B）三个分量的数值决定。这些数值通常是介于 0（无颜色）和 255（全强度）之间的整数。因此，一幅由 $m$ 行、$n$ 列像素组成的图像，可以存储为一个 $m$-by-$n$-by-3 的整数数组。在 Julia 中，我们可以使用一个 $m\times n$ 矩阵，其中每个元素都是表示一种完整颜色的三维向量。

::::{prf:example} 将图像表示为矩阵
:label: demo-insight-image

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-insight-image-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-insight-image-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-insight-image-python
:::
```` 
`````

::::

将图像表示为矩阵后，我们就可以用线性代数来描述一些常见的图像操作。例如，在 {numref}`section-matrixanaly-svd` 中，我们将使用奇异值分解来压缩信息；在 {numref}`section-krylov-matrixfree` 中，我们将介绍如何施加和消除模糊效果。

## 习题

``````{exercise}
:label: problem-insight-terms
✍ 考虑“数值”“分析”和“有趣”这几个词。请写出以下“文档”语料库对应的词项—文档矩阵。

1. 数值分析是最有趣的分析类型。

2. 计算圆周率各位数字的数值很有趣。

3. 复分析是数学中一个美丽的分支。
``````

`````{exercise}
:label: problem-insight-adjacency1
✍ 写出下图所示六个节点的图的邻接矩阵。

```{image} littlegraph.png
:alt: 小图
:width: 500px
:align: center
```
``````

``````{exercise}
:label: problem-insight-adjacency2
✍ 下面给出了一个图的邻接矩阵。

```{math}
:numbered: false
\begin{bmatrix}
0 & 1 & 0 & 1 & 0 & 1 & 0 \\
1 & 0 & 1 & 0 & 0 & 1 & 0 \\
0 & 1 & 0 & 0 & 1 & 0 & 1 \\
1 & 0 & 0 & 0 & 0 & 0 & 0 \\
0 & 0 & 1 & 0 & 0 & 1 & 0 \\
1 & 1 & 0 & 0 & 1 & 0 & 0 \\
0 & 0 & 1 & 0 & 0 & 0 & 0   
\end{bmatrix}
```

**(a)** 与顶点 5 相邻的顶点有几个？（假设节点编号从 1 开始。）

**(b)** 这个图是有向图还是无向图？

**(c)** 图中有多少条边？

**(d)** 画出该图。 
``````

``````{exercise}
:label: problem-insight-image
⌨ 请参阅 @demo-insight-image，了解如何加载和显示图像。任选一张测试图像。

**(a)** 将测试图像上下颠倒后显示。

**(b)** 将图像左右镜像后显示。 

**(c)** 裁剪图像，只显示主体的一部分。 

``````

``````{exercise}
:label: problem-insight-actors
⌨ 本题需要下载并导入数据：
`````{tab-set}
````{tab-item} Julia
:sync: julia
点击链接下载 [actors.mat](actors.mat) 并保存（可能需要修改文件名）。
``` julia
using MAT
A = matread("actors.mat")["A"]
```
```` 

````{tab-item} MATLAB
:sync: matlab
点击链接下载 [actors.mat](actors.mat) 并保存（可能需要修改文件名）。
``` matlab
load actors
```
```` 

````{tab-item} Python
:sync: python
点击链接下载 [actors.mtx](actors.mtx) 并保存（可能需要修改文件名）。
``` python
import scipy.io as spio
A = spio.mmread("actors.mtx")
```
```` 
`````

根据圣母大学自组织网络数据库提供的数据，矩阵 `A` 记录了 [互联网电影资料库](wiki:IMDb) 中 127,823 部电影的 392,400 名演员的出演情况。若演员 $j$ 出演了电影 $i$，则 $A_{ij}=1$；其余元素均为零。

**(a)** 一部电影最多有多少名演员出演？

**(b)** 有多少名演员恰好出演了三部电影？

**(c)** 定义 $\mathbf{C}=\mathbf{A}^T\mathbf{A}$。矩阵 $\mathbf{C}$ 有多少个非零元素？$C_{ij}$ 有什么含义？
``````