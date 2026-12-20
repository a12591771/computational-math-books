---
numbering: false
---
(section-setup-julia)=

# 本书的 Julia 环境配置

Julia 以及本书依赖的所有程序包都免费且开源。核心功能之外的许多功能通过程序包提供，每台计算机只需安装一次。

## 安装 Julia

要安装 Julia，请访问 [Julia 网站](https://julialang.org/downloads/)，并按照网站上的说明下载适用于你操作系统的版本。任何 1.x 系列中不低于 1.11 的版本都可以。我强烈建议使用 `juliaup` 版本管理器。

使用 Julia 最简单的方法是双击应用程序图标，或者打开终端/命令窗口并输入 `julia`。无论采用哪种方法，最后都应该会看到一个带有 `julia>` 提示符的控制台；你可以在其中输入命令并获得结果，这就是读取—求值—打印循环（REPL）。不过，接着往下看……

## 编程环境

*你可以*只在 REPL 中输入 Julia 代码，再把结果粘贴到文字处理软件里，但还有更好的方法。使用 Julia 最流行的两种方式是：

- **[Jupyter lab](https://jupyter.org)**。这是一个基于笔记本的界面，可以混合使用文本单元格和代码单元格，并显示文本和图形输出。你可以在网页浏览器中编写并运行代码，实时查看计算结果。代码在你自己的计算机上运行并保存。如果你曾在计算机上安装过 Python，可能已经有可用的 Jupyter 副本。
- **[VS Code](https://code.visualstudio.com)**。这是一款免费且功能齐全的代码编辑器，可以通过安装免费的 [Julia 专用工具](https://code.visualstudio.com/docs/languages/julia)来扩展功能。安装后，你可以使用“Julia: 启动 REPL”命令，也可以直接在应用程序中编写和运行 Jupyter 笔记本。VS Code 与微软的 Copilot AI 深度集成。本书（至少你现在读到的这个版本）就是用 VS Code 编写的。

## 安装本书的函数

Julia 的大多数功能都包含在软件包中。其中少数软件包构成 *标准库*，随 Julia 一同安装。其余软件包则由 Julia 的包管理器 `Pkg` 下载并安装。

本书中的函数分发在名为 `FNCFunctions` 的软件包中。要运行所有演示和代码示例，还需要安装若干由其他人独立维护的软件包。要一次性完成所有安装，请打开 Julia 提示符，然后将下面的代码块复制到那里并执行：

```julia
import Pkg
Pkg.add(
    [
    "FNCFunctions", "Arpack", "BoundaryValueDiffEq", "Dierckx", "FFTW", "GraphRecipes", "IJulia", "Images", "IncompleteLU", "IterativeSolvers", "JLD2", "LaTeXStrings", "LinearMaps", "MAT", "MatrixDepot", "NLsolve", 
    "OrdinaryDiffEq", "OrdinaryDiffEqLowOrderRK", "OrdinaryDiffEqRosenbrock", "Plots", "Polynomials", 
    "Preconditioners", "PrettyTables", "QuadGK", "SpecialFunctions", "TestImages"
    ]
)
Pkg.precompile() 
Pkg.build("IJulia")
```

这需要几分钟才能完成。安装完成后，就不必再重复这一步。除了安装复现示例所需的软件包，上面的代码还会让 Julia 可以通过 Jupyter 笔记本运行，前提是你的计算机上已经安装了 Jupyter。

如果这一步无法完成，请参阅 @section-packages。

## 使用软件包

安装软件包（或确认它属于标准库）后，每次启动 Julia 时都必须加载它，才能使用其中的函数。Julia 提供 `import` 和 `using` 两种加载软件包的方式。二者的区别在于，`import` 会将软件包加载到自己的命名空间中，因此调用其中的函数时必须加上前缀。例如：

``` julia-repl
julia> import Statistics

julia> mean
ERROR: UndefVarError: `mean` not defined in `Main`
Suggestion: check for spelling errors or missing imports.
Hint: a global variable of this name also exists in Statistics.

julia> Statistics.mean
mean (generic function with 6 methods)
```

如果用 `using` 而不是 `import` 加载软件包，该软件包还可能将其中的一些函数放入全局命名空间。例如：

``` julia-repl
julia> using Statistics

julia> mean
mean (泛型函数，共有 6 个方法)
```

对于经常调用的函数，这种做法很方便。

本书使用的 `FNCFunctions` 包不会把函数放入全局命名空间。这是有意为之，目的是提醒你，这些函数仅供学习，不适合用于正式工作。不过，该包定义了一个名为 `FNC` 的别名，因此你可以写 `FNC.lufact`，而不必写 `FNCFunctions.lufact`。

(section-packages)=

## 本书使用的包

为避免重复展示信息量不大的代码，本书的演示代码均使用几个预先安装并始终导入的包：

- `FNCFunctions`
- `Printf`、`LinearAlgebra`（属于 Julia 的默认安装）
- `Plots`、`PrettyTables`、`LaTeXStrings`（外部包）

在这些外部包中，`Plots` 是完成习题所必需的；其他包则用于让书中的结果看起来更美观。

在本书的演示代码中，我们还会根据需要加载其他外部包，包括：

- `Arpack`
- `BoundaryValueDiffEq`
- `Dierckx`
- `FFTW`
- `GraphRecipes`
- `Images`
- `IncompleteLU`
- `IterativeSolvers`
- `JLD2`
- `LinearMaps`
- `MatrixDepot`
- `MAT`
- `NLsolve`
- `OrdinaryDiffEq`
- `OrdinaryDiffEqLowOrderRK`
- `OrdinaryDiffEqRosenbrock`
- `Polynomials`
- `Preconditioners`
- `QuadGK`
- `SpecialFunctions`
- `TestImages`

这些包的未来版本可能会导致本书的一些示例出错；这在软件使用中并不少见，也常令人沮丧。为应对这种情况，Julia 的包管理器可以重现生成本书时使用的所有包的相同版本。你只需额外完成几个步骤。

1. 在计算机上创建一个文件夹（目录）。这里为方便说明，将其命名为 `FNC-class`。你需要知道该文件夹的完整系统路径；下面以 `/path/to/folder/FNC-class` 为例。
2. 下载 [Project.toml](/Project.toml) 和 [Manifest-v1.12.toml](/Manifest-v1.12.toml)，并将它们以这两个确切的文件名保存到 `FNC-class` 文件夹中。
3. 安装 Julia 1.12 版。（任何 1.12.x 版本都应该可以。）
4. 在终端窗口或空白的 Jupyter 笔记本中启动 Julia，然后输入以下内容：

```julia
import Pkg
Pkg.activate("/path/to/folder/FNC-class")
Pkg.instantiate()
Pkg.precompile()
```

这应当会按保存的状态下载并安装所有内容。
5. 每次启动 Julia，都需要运行上面的 `import Pkg` 和 `Pkg.activate` 两行。如果忘了运行，在运行之前就无法加载这些程序包。