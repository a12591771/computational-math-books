---
numbering: false
title: Python setup
---
(section-setup-python)=
# 为本书配置 Python

Python 以及本书依赖的所有软件包都是免费、开源的。核心功能之外的许多功能通过软件包提供，每个系统只需安装一次。

## 安装 Python

安装 Python 的方法和指南数不胜数。[Anaconda](https://www.anaconda.com/download) 是一种很受欢迎的发行版，预装了许多软件包。免费版就足够了；虽然对本书来说功能有些过剩，但对初学者而言是个可靠的选择。使用命令行的读者不妨考虑 [Mamba](https://mamba.readthedocs.io/en/latest/installation/mamba-installation.html)，它是 Anaconda 的快速版本。如果你使用 VS Code，也可以直接在编辑器中安装 Python。

## 安装本书所需的函数

本书使用的函数通过一个 [PyPI 软件包](https://pypi.org/project/fncbook/)发布。你可以在命令提示符下输入 `pip install fncbook` 来安装，也可以按照适用于你的安装方式的说明操作。

## 使用软件包

Python 使用 `import` 导入软件包。本书中的所有演示都通过以下语句导入相应软件包：

``` python
import fncbook as FNC
```

（选择 `FNC` 是为了与 Julia 版本的代码保持一致。你也可以选择任意名称。）随后即可通过 `FNC.horner` 等方式访问其中的函数。你还可以输入 `FNC.`，然后按 {kbd}`Tab` 键，查看可用函数列表。

## 本书使用的软件包

为避免反复编写信息量不大的代码，本书的演示会使用几个已安装并始终导入的软件包：

``` python
from numpy import *
from matplotlib.pyplot import *
from numpy.linalg import norm
from prettytable import PrettyTable
from timeit import default_timer as timer
```

请注意，许多资料不建议使用 `import *`，因为这可能造成所谓的命名空间污染。不过，本书会频繁使用 `numpy` 和 `pyplot`，因此这样导入很方便。 

其他软件包会按需导入，包括：

- `scipy`
- `scikit-image`
- `networkx`
- `rogues`

只有 `scipy` 是必需的。其余软件包用于少数应用和示例。

## 编程环境

你*可以*只在提示符下（也称为 REPL）输入 Python 命令，再把结果粘贴到文字处理器中，但还有好得多的做法。使用 Julia 最流行的方式有：

- **[Jupyter lab](https://jupyter.org)**。这是基于笔记本的界面，可以混合使用文本单元格和代码单元格，并显示文本和图形输出。本书完全采用笔记本架构。你可以在网页浏览器中编写和运行代码，而文件保存在本地。
- **[VS Code](https://code.visualstudio.com)**。这是一款功能齐全的代码编辑器，可通过大量[面向 Python 的工具](https://code.visualstudio.com/docs/languages/python)扩展功能。它也能编写和运行 Jupyter 笔记本。本书（至少你现在读到的这个版本）就是用 VS Code 编写的。