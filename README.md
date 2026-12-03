# KUQCD

## 🔥RELEASE-NOTES
- [2026/03] KuQCD 项目首次上线，支持HISQ dslash的Multishift CG求解器。

## 🚀概述

鲲鹏量子格点色动力学加速库（Kunpeng Unified Lattice Quantum Chromodynamics Library，以下简称KuQCD）是基于鲲鹏平台的格点量子色动力学加速库，采用C/C++实现，目前仅支持在鲲鹏920新型号上使用，依赖KUPL，支持毕昇编译器和gcc编译器。本加速库提供inverter等LQCD领域基础功能模块，可选不同求解算法和dslash，充分发挥鲲鹏处理器硬件特性，提供高性能基础接口。

## 📝版本配套

- 运行平台
    - 鲲鹏 920 专业版
- 系统规格
    - openEuler 22.03（LTS-SP4）AArch64

## ⚡️编译安装

KuQCD 依赖 KUPL 与 BiSheng（或GCC） 等组件，这些均由 HPCKit 提供，因此需先完成 HPCKit 安装，并克隆本仓库源码。整体编译安装流程为：

1. 准备依赖。获取并安装 HPCKit，并完成环境依赖项检查  
2. 获取源码。克隆 git 代码仓，形成 KuQCD 主目录  
3. 加载环境。执行 `module use`，依次加载编译器、HMPI 与 KUPL  
4. 编译验证。编译 KuQCD 源码，运行测试，完成安装 

### 1. 前提条件

#### 1.1 获取并安装 HPCKit
请从 [HPCKit 下载页面](https://www.hikunpeng.com/developer/hpc/hpckit-download) 获取软件包，上传至安装节点并完成安装。**推荐使用 HPCKit 26.1.RC1。**

安装时须选择安装 **BiSheng 或 GCC 编译器（二选一，推荐使用 BiSheng 编译器）** 以及 KuQCD 所需组件：KUPL、HMPI，建议使用交互式安装按需勾选。

- 获取软件包：[获取 HPCKit 软件包](https://www.hikunpeng.com/document/detail/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_007.html)  
- 安装方式总览：[安装方式介绍](https://www.hikunpeng.com/doc_center/source/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_025.html)  
- 交互式安装：[安装 HPCKit（交互式）](https://www.hikunpeng.com/document/detail/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_020.html)  
- 非交互式安装：[安装 HPCKit（非交互式）](https://www.hikunpeng.com/document/detail/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_012.html)  

#### 1.2 环境依赖项检查
编译前请确认本机已安装 **module** 与 **cmake**（建议 ≥ 3.18）。

**检查 module：**

```
module --version
```

若已安装，回显中会给出 Modules 版本号。若提示 `command not found`，安装并加载：

```
yum install -y environment-modules
source /etc/profile.d/modules.sh
```

也可参考上游安装说明：[Installing Modules on Unix](https://modules.readthedocs.io/en/latest/INSTALL.html)。

**检查 cmake：**

```
cmake --version
```

若已安装，回显中会给出 cmake 版本号（如 `cmake version 3.20.x`）。若提示 `command not found`，或版本低于 3.18，安装或升级：

```
yum install -y cmake
```

也可从 CMake 官方获取安装包：[CMake Download](https://cmake.org/download/)。

#### 1.3 克隆 KuQCD 代码仓
HPCKit 与环境依赖就绪后，克隆本开源仓以形成 KuQCD 主目录（头文件、源码均在仓库中，后续编译、测试均在该目录下执行）：

```
git clone https://atomgit.com/kunpengcompute/kuqcd.git
cd kuqcd
ls
```

克隆成功时，`ls` 回显中应包含 `include`、`src`、`test`、`build.sh`、`CMakeLists.txt` 等目录与文件。此时当前路径即为 `[KuQCD主目录]`。

### 2. KuQCD 编译安装
需预先加载 BiSheng（或GCC）、HMPI 和 KUPL，具体版本号根据 HPCKit 实际情况调整。这里以 **26.1.RC1** 版本 HPCKit 为例。下列命令中的 `[HPCKit安装目录]` 须替换为 1.1 节实际安装路径。

#### 确认编译器类型与版本
KuQCD 支持 BiSheng 与 GCC，任选其一即可，**推荐使用 BiSheng 编译器**。

1. 查看可用编译器：

```
module use [HPCKit安装目录]/HPCKit/latest/modulefiles
module avail
```
回显示例（模块名中的数字即为版本号；两者都没有则需先在 HPCKit 中安装其一）：
```
#若安装BiSheng
bisheng/compiler5.2.0/bishengmodule    ...

#若安装GCC
gcc/compiler12.3.1/gccmodule             ...
```

2. 加载后确认版本与路径（`which` 应落在对应的 `compiler/bisheng/bin` 或 `compiler/gcc/bin` 下）：
- 若使用 BiSheng：

```
module load bisheng/compiler5.2.0/bishengmodule
which clang && clang --version
```

- 若使用 GCC：

```
module load gcc/compiler12.3.1/gccmodule
which gcc && gcc --version
```

确认后按下文（1）或（2）继续加载同系列 HMPI 和 KUPL 并编译。

#### （1）BiSheng编译KuQCD
##### 加载 module
将 HPCKit 的 modulefiles 加入 module 搜索路径：

```
module use [HPCKit安装目录]/HPCKit/latest/modulefiles
echo $?
```

成功时：`module use` 通常无额外输出，`echo $?` 回显为 `0`，表示 modulefiles 路径已生效。建议再执行 `module avail` 确认能看到 `bisheng/...` 相关模块，例如：

```
---------------------- [HPCKit安装目录]/HPCKit/latest/modulefiles -----------------------
bisheng/compiler5.2.0/bishengmodule  bisheng/hmpi26.1.RC1/release  bisheng/kupl26.1.RC1/release
```

回显含义：列表中出现 `bisheng` 开头的模块名，说明该路径下的 BiSheng 相关 module 可被 `module load` 加载。

失败时常见表现与处置：
- `module: command not found`：尚未安装或未加载 environment-modules，请先按前文安装 module 工具并执行 `source /etc/profile.d/modules.sh`。
- `module use` 后 `echo $?` 非 0，或 `module avail` 看不到 `bisheng` 模块：检查 `[HPCKit安装目录]` 是否写对、HPCKit 是否安装完整、`.../HPCKit/latest/modulefiles` 目录是否存在；修正路径后重新执行 `module use`。

##### 加载编译器环境变量（编译器版本号根据实际情况调整）
```
module load bisheng/compiler5.2.0/bishengmodule
module list
```

成功回显示例（`module list` 中应包含已加载的编译器模块）：

```
Currently Loaded Modulefiles:
  1) bisheng/compiler5.2.0/bishengmodule
```

回显含义：列出当前已加载模块；出现上述编译器模块即表示 BiSheng 编译器环境已注入。

失败回显示例与处置：

```
ERROR: Unable to locate a modulefile for 'bisheng/compiler5.2.0/bishengmodule'
```

表示模块名或版本与当前 HPCKit 不一致，或未先执行成功的 `module use`。请执行 `module avail` 查看实际可用的 `bisheng/compiler...` 模块名后重新 `module load`；若列表中无该模块，需回到 HPCKit 安装流程确认已安装 BiSheng 编译器。

##### 加载HMPI环境变量（HMPI版本号根据实际情况调整）
```
module load bisheng/hmpi26.1.RC1/release
module list

export CPATH=[HPCKit安装目录]/HPCKit/latest/hmpi/bisheng/release/hmpi/include:$CPATH
export LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/bisheng/release/hmpi/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/bisheng/release/hmpi/lib:$LD_LIBRARY_PATH
```

成功时：`module list` 中应同时看到编译器与 HMPI 模块，例如：

```
Currently Loaded Modulefiles:
  1) bisheng/compiler5.2.0/bishengmodule
  2) bisheng/hmpi26.1.RC1/release
```

失败时若出现 `ERROR: Unable to locate a modulefile for 'bisheng/hmpi...'`，用 `module avail` 核对实际 HMPI 模块名与版本后再加载；确认模块加载成功后再设置上述 `CPATH` / `LIBRARY_PATH` / `LD_LIBRARY_PATH`。

##### 加载KUPL环境变量（KUPL版本号根据实际情况调整）
```
module load bisheng/kupl26.1.RC1/release
module list
```

成功回显示例：

```
Currently Loaded Modulefiles:
  1) bisheng/compiler5.2.0/bishengmodule
  2) bisheng/hmpi26.1.RC1/release
  3) bisheng/kupl26.1.RC1/release
```

回显含义：KUPL 模块已与编译器、HMPI 一并加载，可进入后续编译步骤。

失败时同样根据 `Unable to locate a modulefile` 用 `module avail` 核对 `bisheng/kupl...` 实际名称；若无该模块，需在 HPCKit 中安装对应 KUPL 组件后再加载。

##### 编译KuQCD源码
进入 KuQCD 主目录后执行：

```
cd [KuQCD主目录]
sh build.sh
```

脚本将调用 `cmake` 与 `make`。编译成功后，主目录下生成 `build` 目录，动态库输出至 `build/lib`。检查示例：

```
ls build/lib
# 回显中应包含 libkuqcd 相关动态库文件
```

若 `cmake`或`make` 报错，检查编译器、HMPI、KUPL 是否已按上文加载，以及 `[HPCKit安装目录]` 相关环境变量是否正确。

#### （2）GCC编译KuQCD
##### 加载 module
将 HPCKit 的 modulefiles 加入 module 搜索路径：

```
module use [HPCKit安装目录]/HPCKit/latest/modulefiles
echo $?
```

成功时：`module use` 通常无额外输出，`echo $?` 回显为 `0`，表示 modulefiles 路径已生效。建议再执行 `module avail` 确认能看到 `gcc/...` 相关模块，例如：

```
---------------------- [HPCKit安装目录]/HPCKit/latest/modulefiles -----------------------
gcc/compiler12.3.1/gccmodule  gcc/hmpi26.1.RC1/release  gcc/kupl26.1.RC1/release
```

回显含义：列表中出现 `gcc` 开头的模块名，说明该路径下的 GCC 相关 module 可被 `module load` 加载。

失败时常见表现与处置：
- `module: command not found`：尚未安装或未加载 environment-modules，请先按前文安装 module 工具并执行 `source /etc/profile.d/modules.sh`。
- `module use` 后 `echo $?` 非 0，或 `module avail` 看不到 `gcc` 模块：检查 `[HPCKit安装目录]` 是否写对、HPCKit 是否安装完整、`.../HPCKit/latest/modulefiles` 目录是否存在；修正路径后重新执行 `module use`。

##### 加载编译器环境变量（编译器版本号根据实际情况调整）
```
module load gcc/compiler12.3.1/gccmodule
module list
```

成功回显示例：

```
Currently Loaded Modulefiles:
  1) gcc/compiler12.3.1/gccmodule
```

回显含义：出现上述编译器模块即表示 GCC 编译器环境已注入。

失败回显示例与处置：

```
ERROR: Unable to locate a modulefile for 'gcc/compiler12.3.1/gccmodule'
```

表示模块名或版本与当前 HPCKit 不一致，或未先执行成功的 `module use`。请执行 `module avail` 查看实际可用的 `gcc/compiler...` 模块名后重新 `module load`；若列表中无该模块，需回到 HPCKit 安装流程确认已安装 GCC 编译器。

##### 加载HMPI环境变量（HMPI版本号根据实际情况调整）
```
module load gcc/hmpi26.1.RC1/release
module list

export CPATH=[HPCKit安装目录]/HPCKit/latest/hmpi/gcc/release/hmpi/include:$CPATH
export LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/gcc/release/hmpi/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/gcc/release/hmpi/lib:$LD_LIBRARY_PATH
```

成功时：`module list` 中应同时看到编译器与 HMPI 模块，例如：

```
Currently Loaded Modulefiles:
  1) gcc/compiler12.3.1/gccmodule
  2) gcc/hmpi26.1.RC1/release
```

失败时若出现 `ERROR: Unable to locate a modulefile for 'gcc/hmpi...'`，用 `module avail` 核对实际 HMPI 模块名与版本后再加载；确认模块加载成功后再设置上述路径环境变量。

##### 加载KUPL环境变量（KUPL版本号根据实际情况调整）
```
module load gcc/kupl26.1.RC1/release
module list
```

成功回显示例：

```
Currently Loaded Modulefiles:
  1) gcc/compiler12.3.1/gccmodule
  2) gcc/hmpi26.1.RC1/release
  3) gcc/kupl26.1.RC1/release
```

回显含义：KUPL 模块已与编译器、HMPI 一并加载，可进入后续编译步骤。

失败时同样根据 `Unable to locate a modulefile` 用 `module avail` 核对 `gcc/kupl...` 实际名称；若无该模块，需在 HPCKit 中安装对应 KUPL 组件后再加载。

##### 编译KuQCD源码
进入 KuQCD 主目录后执行：

```
cd [KuQCD主目录]
sh build.sh
```

脚本将调用 `cmake` 与 `make`。编译成功后，主目录下生成 `build` 目录，动态库输出至 `build/lib`。检查示例：

```
ls build/lib
# 回显中应包含 libkuqcd 相关动态库文件
```

若 `cmake`或`make` 报错，检查编译器、HMPI、KUPL 是否已按上文加载，以及 `[HPCKit安装目录]` 相关环境变量是否正确。

### 3. 测试
判定标准：求解结果相对参考解的平均绝对误差 `diff` 小于容差 `tol`（默认 `1e-6`）即为通过。`run.sh` 会回显 `diff`、`tol` 及通过或失败原因；出现 `PASSED (diff < tol)` 且汇总行为 `1 tests ran, 1 tests PASSED, 0 tests FAILED` 表示测试通过。

#### （1）编译运行测试程序(BiSheng)
在已经编译了KuQCD源码后，在KuQCD主目录执行相应的命令：
```
cd test

module load bisheng/hmpi26.1.RC1/release

sh build.sh

sh run.sh
```
#### （2）编译运行测试程序(GCC)
在已经编译了KuQCD源码后，在KuQCD主目录执行相应的命令：
```
cd test

module load gcc/hmpi26.1.RC1/release

sh build.sh

sh run.sh
```

## 📖学习教程

若您已学习编译安装，对本项目有一定认知，并希望深入了解和体验项目，请访问下述详细教程。

[KuQCD开发指南](docs/zh/KuQCD开发指南.md): 介绍了 KuQCD 中基本数据结构（包括时空格点和格点场），以及求解器相关函数。

## 🔍目录结构

```
├── include                            # 项目工程头文件
├── src                                # 项目源码目录
├── test                               # 项目测试工程目录
├── build.sh                           # 项目工程编译脚本
├── CMakeLists.txt                     # 项目编译配置文件
├── LICENSE                            # LICENSE 文件
└── README.md                          # readme
```

## 🤝联系我们

本项目功能和文档正在持续更新和完善中，建议您关注最新版本。

- **问题反馈**：通过 [【Issues】](https://atomgit.com/kunpengcompute/kuqcd/issues)提交问题。
- **社区互动**：通过 [【鲲鹏论坛（HPC专区）】](https://www.hikunpeng.com/forum/forum-0187135482144798003-1.html)参与交流。
- **技术专栏**：通过 [【鲲鹏社区】](https://www.hikunpeng.com/developer/techArticles) 获取技术文章，如系列化教程、优秀实践等。
