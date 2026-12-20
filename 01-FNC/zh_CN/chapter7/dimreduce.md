---
numbering:
  enumerator: 7.5.%s
---
(section-matrixanaly-dimreduce)=

# 降维

```{index} singular value decomposition
```

```{index} dimension reduction
```

SVD 还有一项重要性质，在许多应用中都非常有用。设 $\mathbf{A}$ 是一个实 $m\times n$ 矩阵，其 SVD 为 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^T$，并暂且假设 $m\ge n$。SVD 的薄型形式还可以写成

````{math}
:label: svdsum
\begin{split}
  \mathbf{A} = \hat{\mathbf{U}}\hat{\mathbf{S}}\mathbf{V}^T &=
  \begin{bmatrix}
    \rule[-0.3em]{0pt}{1em} \mathbf{u}_1 & \mathbf{u}_2 & \cdots & \mathbf{u}_n
  \end{bmatrix} \:
  \begin{bmatrix}
    \sigma_1 & & \\
    & \ddots & \\
    & & \sigma_n
  \end{bmatrix} \: 
        \begin{bmatrix}
          \mathbf{v}_1^T \\ \vdots \\ \mathbf{v}_n^T
        \end{bmatrix}\ \\
  &=
  \begin{bmatrix}
    \rule[-0.3em]{0pt}{1em} \sigma_1\mathbf{u}_1  & \cdots & \sigma_n\mathbf{u}_n
  \end{bmatrix}\:
  \begin{bmatrix}
    \mathbf{v}_1^T \\ \vdots \\ \mathbf{v}_n^T
  \end{bmatrix} \\
  &= \sigma_1 \mathbf{u}_{1}\mathbf{v}_{1}^T + \cdots + \sigma_r \mathbf{u}_{r}\mathbf{v}_{r}^T = \sum_{i=1}^r \sigma_i \mathbf{u}_{i}\mathbf{v}_{i}^T,
\end{split}
````

其中 $r$ 是 $\mathbf{A}$ 的秩。最后这个公式对 $m<n$ 的情形也成立。

每个外积 $\mathbf{u}_{i}\mathbf{v}_{i}^T$ 都是一个 2-范数为 1 的秩 1 矩阵。由于奇异值按大小排序，式 {eq}`svdsum` 将 $\mathbf{A}$ 表示为一系列重要性递减的贡献之和。由此，对 $1\le k \le r$，定义

```{math}
:label: svdlowrank
\mathbf{A}_k = \sum_{i=1}^k \sigma_i \mathbf{u}_{i}\mathbf{v}_{i}^T = \mathbf{U}_k \mathbf{S}_k \mathbf{V}_k^T,
```

其中，$\mathbf{U}_k$ 和 $\mathbf{V}_k$ 分别是 $\mathbf{U}$ 和 $\mathbf{V}$ 的前 $k$ 列，$\mathbf{S}_k$ 是 $\mathbf{S}$ 左上角的 $k\times k$ 子矩阵。

矩阵和的秩总是不超过各矩阵秩之和，因此 $\mathbf{A}_k$ 是 $\mathbf{A}$ 的一个秩为 $k$ 的近似。事实证明，按矩阵 2-范数衡量，$\mathbf{A}_k$ 是 $\mathbf{A}$ 的*最佳*秩-$k$ 近似。

::::{prf:theorem}
:label: theorem-best-rank-k
设 $\mathbf{A}$ 的秩为 $r$，且 $\mathbf{A}=\mathbf{U}\mathbf{S}\mathbf{V}^T$ 是一个 SVD。令 $\mathbf{A}_k$ 如式 {eq}`svdlowrank` 所示，其中 $1\le k < r$。则

1. $\| \mathbf{A} - \mathbf{A}_k \|_2 = \sigma_{k+1}, \quad k=1,\ldots,r-1$；并且
2. 若 $\mathbf{B}$ 的秩不超过 $k$，则 $\| \mathbf{A}-\mathbf{B} \|_2\ge \sigma_{k+1}$。
::::

::::{prf:proof}
:enumerated: false

（仅证明第 1 条）注意，式 {eq}`svdlowrank` 与式 {eq}`svdsum` 完全相同，只是将 $\sigma_{k+1},\ldots,\sigma_r$ 全部置为零。这意味着
  
```{math}
\mathbf{A} - \mathbf{A}_k = \mathbf{U}(\mathbf{S}-\hat{\mathbf{S}})\mathbf{V}^T,
```

此时，$\mathbf{S}-\hat{\mathbf{S}}$ 的对角线元素变为 $0,\ldots,0,\sigma_{k+1},\ldots,\sigma_r$。因此，上式（经过一次无关紧要的置换以调整顺序）就是 $\mathbf{A} - \mathbf{A}_k$ 的一个 SVD，其最大奇异值为 $\sigma_{k+1}$。这就证明了第一条结论。
::::

## 压缩

如果 $\mathbf{A}$ 的奇异值衰减得足够快，那么当 $k$ 取相对较小的值时，$\mathbf{A}_{k}$ 就可能捕捉到矩阵最重要的特征。

```{index} image (as a matrix)
```

::::{prf:example} 图像压缩
:label: demo-dimreduce-hello

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-dimreduce-hello-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-dimreduce-hello-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-dimreduce-hello-python
:::
```` 
`````

::::

## 捕捉主要趋势

低秩 SVD 近似所提供的降维方法，作用远不止缩短计算时间。通过分离矩阵中最重要的贡献，降维能够揭示深层的联系和趋势；这些联系和趋势往往会被较弱的效应和噪声掩盖。

量化奇异值衰减程度的一种实用方法是计算

```{math}
:label: sing-val-decay
s_k = \sum_{i=1}^k \sigma_i^2, \quad \tau_k = \frac{s_k}{s_r}, \quad k=1,\ldots,r.
```

显然，$0\le \tau_k \le 1$，并且 $\tau_k$ 随 $k$ 单调不减。我们可以把 $\tau_k$ 看作截至第 $k$ 个奇异值（包括第 $k$ 个）所包含的能量比例（用统计学术语来说，就是方差比例）。[^expvar]

[^expvar]: 在统计学中，可以把这个量解释为解释方差的比例。

::::{prf:example} 投票记录中的降维
:label: demo-dimreduce-voting

`````{tab-set}
````{tab-item} Julia
:sync: julia
:::{embed} #demo-dimreduce-voting-julia
:::
```` 

````{tab-item} MATLAB
:sync: matlab
:::{embed} #demo-dimreduce-voting-matlab
:::
```` 

````{tab-item} Python
:sync: python
:::{embed} #demo-dimreduce-voting-python
:::
```` 
`````

::::

并非所有数据集都能有效地降到较低维度。不过，正如 @demo-dimreduce-voting 所示，有时降维能揭示与现实世界认知相符的信息。

## 练习

``````{exercise}
:label: problem-dimreduce-distance
✍ 设 $\mathbf{A}$ 是一个 $n\times n$ 矩阵。说明为什么 $\sigma_n$ 是 $\mathbf{A}$ 到所有奇异矩阵构成的集合的距离（按 2-范数计）。
``````

``````{exercise}
:label: problem-dimreduce-rank
✍ 设 $\mathbf{A}$ 是一个 $7\times 4$ 矩阵，且 $\mathbf{A}^*\mathbf{A}$ 的特征值为 3、4、7 和 10。按 2-范数计，$\mathbf{A}$ 距离下列矩阵有多远？(a) 秩为 3 的矩阵；(b) 秩为 2 的矩阵。
``````

``````{exercise}
:label: problem-dimreduce-rank1
**(a)** ⌨ 求与下列矩阵距离最近的秩为 1 的矩阵：

$$
\mathbf{A}=\displaystyle \begin{bmatrix}
1 & 5 \\ 5 & 1
\end{bmatrix},
$$

按 2-范数计。

**(b)** ⌨ 对下列矩阵重复 (a) 的步骤：

$$
\mathbf{A}=\displaystyle \begin{bmatrix}
1 & 5 \\ 0 & 1
\end{bmatrix}.
$$
``````

``````{exercise}
:label: problem-dimreduce-rank1b
✍ 求与下列矩阵距离最近的秩为 1 的矩阵：

$$
\mathbf{A}=\displaystyle \begin{bmatrix}
1 & b \\ b & 1
\end{bmatrix},
$$

按 2-范数计，其中 $b>0$。已知 $\mathbf{A}$ 的特征值分解为

```{math}
:numbered: false
\left(
\frac{1}{2}
\begin{bmatrix}
1 & 1 \\ 1 & -1
\end{bmatrix}
\right)
\begin{bmatrix}
1 + b & 0 \\ 0 & 1 - b
\end{bmatrix}
\begin{bmatrix}
1 & 1 \\ 1 & -1
\end{bmatrix}.
```
``````

``````{exercise}
:label: problem-dimreduce-image
⌨ 参照 @demo-dimreduce-hello，载入“mandrill”测试图像，并将其转换为由浮点像素灰度强度构成的矩阵。使用奇异值分解，分别显示秩为 5、10、15 和 20 的最佳近似所对应的图像。
``````
