软件工具
==============

完成本模块需要一些基本软件工具。随着模块内容的展开，我们还会安装几个 Python 包，但现在不必安装。你需要的基本工具如下：

    1. 较新版本的 Python。建议使用 Python 3.11 或更高版本，因为解释器在代码崩溃时提供的反馈已大幅改进。
    2. Git（我们将使用的版本控制系统）。
    3. 支持 Python 的文本编辑器。推荐使用 Visual Studio Code，本课程的所有说明都将以你使用该编辑器为前提。

各种操作系统下这些软件的安装说明链接，可在教材《:doc:`面向数学专业学生的 Python 面向对象编程
<pop:installation>`》的网站上找到。

Python 
......

你的实现将以提供的代码框架为基础，用 Python 编写。因此，你需要对 Python 语言有一定的了解。不过别担心！Python 很容易上手。本模块将使用 Python 3。

如果你从未接触过 Python，请学习 `Python 官方教程 <https://docs.python.org/3/tutorial/index.html>`__。如果你学过一点 Python，但对类等面向对象特性还不太熟悉，可以参考在线教材 `面向数学专业学生的 Python 面向对象编程
<https://object-oriented-python.github.io>`__。本课程会大量使用类。

Python 中类似 Matlab 的数组功能由 `Numpy
<https://www.numpy.org/>`__ 提供；这里有一份 `实用教程
<https://numpy.org/devdocs/user/quickstart.html>`__。此外，还有一份方便的 `Matlab 用户指南
<https://numpy.org/devdocs/user/numpy-for-matlab-users.html>`__。在本课程中，提供的代码始终使用 Numpy 数组，而不会使用 Numpy 矩阵。

Git
...

版本控制是一种记录和管理不断变化的软件不同版本的机制。它可以跟踪改动，帮助调试代码；多人共同参与同一项目时，也有助于管理冲突。版本控制还可以与在线托管结合，提供安全备份，并让你能在不同地点处理代码。

在本模块中，你将使用版本控制来获取框架文件，并在这些文件发生变化时更新它们。你还将使用同一版本控制系统记录自己随时间所做的修改，并提交作业以供反馈，最终接受评分。

我们将使用版本控制系统 `git <http://git-scm.com/>`_。它代表了当前的先进水平，并得到广泛采用。我们还将把 git 与在线托管服务 `GitHub <http://github.org>`_ 结合使用。

.. proof:exercise::

    安装 Git，并完成《面向数学专业学生的 Python 面向对象编程》中的 :doc:`Git 附录 <pop:a2_git>`。

    接下来，前往 Software Carpentry 完成 `Git 教程 <https://swcarpentry.github.io/git-novice/>`_。

.. hint::

   如果你对计算机比较熟悉，可以进一步设置 git，通过 ssh（安全外壳）来使用。这样可以省去频繁输入密码的麻烦，但这并非必需；如果你对计算机不太熟悉，可以跳过这一步。GitHub 提供了 `使用 ssh 配合 git 的说明
   <https://help.github.com/articles/generating-an-ssh-key/>`__。


Visual Studio Code
..................

Visual Studio Code 是一款支持 Python 的集成开发环境（IDE）。这意味着，除了编辑文件，它还集成了其他编程功能，例如 :ref:`调试 <debugging>`、Git 支持，以及内置的 :ref:`终端 <terminal-vscode>`。

命令行
............

本模块中的许多日常操作都要在命令行中执行。例如，使用版本控制系统时就需要用到命令行。

.. proof:exercise:: 

    如果你不熟悉 Linux 命令行，请至少跟着 `Software Carpentry Unix Shell 课程
    <https://swcarpentry.github.io/shell-novice/>`__ 的前两节逐步练习。该指南介绍的是 Bash shell，但 zsh 和 Windows PowerShell 使用的命令也非常相似。
