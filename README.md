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

KuQCD 依赖 KUPL 与 BiSheng/GCC 等组件，这些均由 HPCKit 提供，因此需先完成 HPCKit（含编译器）安装，并克隆本仓库源码。

### 0. 安装流程总览

1. 下载 HPCKit 软件包 → 上传至安装节点 → 在节点上校验  
2. 解压并用 `install.sh` 安装 HPCKit
3. 准备环境：配置 yum 源、安装 module 工具、安装 cmake  
4. 克隆 git 代码仓，形成 KuQCD 主目录  
5. `module use` → 加载编译器 → 加载 HMPI → 加载 KUPL  
6. 编译 KuQCD 源码 → 运行测试 → 安装完成  

### 1. 前提条件

#### 1.1 获取并校验 HPCKit 软件包
1. 从 [HPCKit 下载页面](https://www.hikunpeng.com/developer/hpc/hpckit-download) 获取软件包；页面提供对应 **SHA256** 校验码。
2. 使用 WinSCP（或同类工具）将软件包上传至 HPCKit **安装节点**。
3. 在安装节点上校验软件包完整性：

```
sha256sum HPCKit_26.2.0_Linux-aarch64.tar.gz
# 回显应与下载页 SHA256 一致
```

详情参见：[获取 HPCKit 软件包](https://www.hikunpeng.com/document/detail/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_007.html)。

#### 1.2 安装 HPCKit 与编译器
登录 HPCKit 安装节点后，先解压软件包（版本号按实际修改）：

```
tar xvf HPCKit_26.2.0_Linux-aarch64.tar.gz
```

再任选一种安装方式。KuQCD 支持 BiSheng 与 GCC，只需任选其一安装并用于后续编译，不要混用。组件须安装 KUPL、HMPI，其他可按需选择。

交互式：

```
sh HPCKit_26.2.0_Linux-aarch64/install.sh
```

非交互式（将 `[HPCKit安装目录]` 替换为实际绝对路径）：

```
sh HPCKit_26.2.0_Linux-aarch64/install.sh -y --prefix=[HPCKit安装目录]
```

编译 KuQCD 时建议使用交互式安装，只选一种编译器及所需组件。安装方式总览见 [安装方式介绍](https://www.hikunpeng.com/doc_center/source/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_025.html)；步骤详见 [交互式安装](https://www.hikunpeng.com/document/detail/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_020.html)、[非交互式安装](https://www.hikunpeng.com/document/detail/zh/kunpenghpcs/hpckit/instg/KunpengHPCKit_install_012.html)。

> 安装路径提示：若节点采用 PXE 部署，或系统盘、本地临时盘存在重装、刷新、格式化风险，HPCKit 安装到易丢失路径将导致编译器与组件环境不可用。建议将 `[HPCKit安装目录]` 指定为个人目录或持久化共享目录（例如 `/home/user/HPCKit`、NFS 家目录下路径）。

#### 1.3 克隆 KuQCD 代码仓
HPCKit 与编译器就绪后，克隆本开源仓以形成 KuQCD 主目录（头文件、源码均在仓库中；后续编译、测试均在该目录下执行）：

```
git clone https://atomgit.com/kunpengcompute/kuqcd.git
cd kuqcd
ls
```

克隆成功时，`ls` 回显中应包含 `include`、`src`、`test`、`build.sh`、`CMakeLists.txt` 等目录与文件。此时当前路径即为 `[KuQCD主目录]`。

> 源码路径提示：KuQCD 主目录若位于 PXE 节点本地盘或会被格式化/刷新的分区，节点重装后源码与 `build` 产物将丢失。建议克隆至个人目录或持久化共享目录。

#### 1.4 配置 yum 源、module 与 cmake

**配置 yum 源**

执行以下命令检查节点 YUM 源是否已配置，确保回显中有 OS 对应的 YUM 源。
```
yum list | grep kernel
```

成功回显示例（版本与仓库名以本机为准）：

```
kernel.aarch64                    5.10.0-xxx.oe2203sp4         @OS
kernel-tools.aarch64              5.10.0-xxx.oe2203sp4         @OS
```

若无上述回显，或出现 `Could not resolve host`、`No matching Packages` 等错误，则按集群规范或 openEuler 官方镜像，在 `/etc/yum.repos.d/` 中配置与当前系统版本及 AArch64 架构匹配的 `.repo` 文件，并执行：

```
yum clean all
yum makecache
yum list | grep kernel
```

直至回显中出现带仓库标识的 `kernel` 软件包列表。若节点 yum 源已由管理员统一配置，按站点文档维护，避免覆盖现有 `.repo`。

**安装 module 工具**

执行以下命令检查是否已安装 module 工具：

```
yum list installed | grep environment-modules.aarch64
```

已安装时回显示例：

```
environment-modules.aarch64                        5.0.1-3.oe2203sp1                @OS
```

若未安装：

```
yum install -y environment-modules
source /etc/profile.d/modules.sh
```

**安装 cmake**

```
yum install -y cmake
cmake --version
```

### 2. KuQCD 编译安装
需预先加载 BiSheng/GCC、HMPI 和 KUPL，具体版本号根据 HPCKit 实际情况调整。这里以 26.2.0 版本 HPCKit 为例。下列命令中的 `[HPCKit安装目录]` 须替换为 1.2 节实际安装路径。

#### 确认编译器类型与版本

1. 查看可用编译器（模块名中的数字即为版本号；两者都没有则需先在 HPCKit 中安装其一）：

```
module use [HPCKit安装目录]/HPCKit/latest/modulefiles
module avail
```

```
# 回显示例（版本以实际为准）
bisheng/compiler5.1.0.2/bishengmodule    ...
gcc/compiler12.3.1/gccmodule             ...
```

2. 加载后确认版本与路径（`which` 应落在对应的 `compiler/bisheng/bin` 或 `compiler/gcc/bin` 下）：

```
# BiSheng
module load bisheng/compiler5.1.0.2/bishengmodule
which clang && clang --version

# 或 GCC
module load gcc/compiler12.3.1/gccmodule
which gcc && gcc --version
```

确认后按下文（1）或（2）继续加载同系列 HMPI/KUPL 并编译。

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
bisheng/compiler5.1.0.2/bishengmodule  bisheng/hmpi26.2.0/release  bisheng/kupl26.2.0/release
```

回显含义：列表中出现 `bisheng` 开头的模块名，说明该路径下的 BiSheng 相关 module 可被 `module load` 加载。

失败时常见表现与处置：
- `module: command not found`：尚未安装或未加载 environment-modules，请先按前文安装 module 工具并执行 `source /etc/profile.d/modules.sh`。
- `module use` 后 `echo $?` 非 0，或 `module avail` 看不到 `bisheng` 模块：检查 `[HPCKit安装目录]` 是否写对、HPCKit 是否安装完整、`.../HPCKit/latest/modulefiles` 目录是否存在；修正路径后重新执行 `module use`。

##### 加载编译器环境变量（编译器版本号根据实际情况调整）
```
module load bisheng/compiler5.1.0.2/bishengmodule
module list
```

成功回显示例（`module list` 中应包含已加载的编译器模块）：

```
Currently Loaded Modulefiles:
  1) bisheng/compiler5.1.0.2/bishengmodule
```

回显含义：列出当前已加载模块；出现上述编译器模块即表示 BiSheng 编译器环境已注入。

失败回显示例与处置：

```
ERROR: Unable to locate a modulefile for 'bisheng/compiler5.1.0.2/bishengmodule'
```

表示模块名或版本与当前 HPCKit 不一致，或未先执行成功的 `module use`。请执行 `module avail` 查看实际可用的 `bisheng/compiler...` 模块名后重新 `module load`；若列表中无该模块，需回到 HPCKit 安装流程确认已安装 BiSheng 编译器。

##### 加载HMPI环境变量（HMPI版本号根据实际情况调整）
```
module load bisheng/hmpi26.2.0/release
module list

export CPATH=[HPCKit安装目录]/HPCKit/latest/hmpi/bisheng/release/hmpi/include:$CPATH
export LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/bisheng/release/hmpi/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/bisheng/release/hmpi/lib:$LD_LIBRARY_PATH
```

成功时：`module list` 中应同时看到编译器与 HMPI 模块，例如：

```
Currently Loaded Modulefiles:
  1) bisheng/compiler5.1.0.2/bishengmodule
  2) bisheng/hmpi26.2.0/release
```

失败时若出现 `ERROR: Unable to locate a modulefile for 'bisheng/hmpi...'`，用 `module avail` 核对实际 HMPI 模块名与版本后再加载；确认模块加载成功后再设置上述 `CPATH` / `LIBRARY_PATH` / `LD_LIBRARY_PATH`。

##### 加载KUPL环境变量（KUPL版本号根据实际情况调整）
```
module load bisheng/kupl26.2.0/release
module list
```

成功回显示例：

```
Currently Loaded Modulefiles:
  1) bisheng/compiler5.1.0.2/bishengmodule
  2) bisheng/hmpi26.2.0/release
  3) bisheng/kupl26.2.0/release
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

若 `cmake`/`make` 报错，检查编译器、HMPI、KUPL 是否已按上文加载，以及 `[HPCKit安装目录]` 相关环境变量是否正确。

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
gcc/compiler12.3.1/gccmodule  gcc/hmpi26.2.0/release  gcc/kupl26.2.0/release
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
module load gcc/hmpi26.2.0/release
module list

export CPATH=[HPCKit安装目录]/HPCKit/latest/hmpi/gcc/release/hmpi/include:$CPATH
export LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/gcc/release/hmpi/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=[HPCKit安装目录]/HPCKit/latest/hmpi/gcc/release/hmpi/lib:$LD_LIBRARY_PATH
```

成功时：`module list` 中应同时看到编译器与 HMPI 模块，例如：

```
Currently Loaded Modulefiles:
  1) gcc/compiler12.3.1/gccmodule
  2) gcc/hmpi26.2.0/release
```

失败时若出现 `ERROR: Unable to locate a modulefile for 'gcc/hmpi...'`，用 `module avail` 核对实际 HMPI 模块名与版本后再加载；确认模块加载成功后再设置上述路径环境变量。

##### 加载KUPL环境变量（KUPL版本号根据实际情况调整）
```
module load gcc/kupl26.2.0/release
module list
```

成功回显示例：

```
Currently Loaded Modulefiles:
  1) gcc/compiler12.3.1/gccmodule
  2) gcc/hmpi26.2.0/release
  3) gcc/kupl26.2.0/release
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

若 `cmake`/`make` 报错，检查编译器、HMPI、KUPL 是否已按上文加载，以及 `[HPCKit安装目录]` 相关环境变量是否正确。

### 3. 测试
在 KuQCD 源码编译成功后，进入测试目录编译并运行测试程序。测试汇总行含义如下：

| 回显 | 含义 |
|------|------|
| `1 tests ran, 1 tests PASSED, 0 tests FAILED` | 执行 1 项测试且通过 |
| `1 tests ran, 1 tests FAILED, 0 tests PASSED` | 执行 1 项测试且未通过 |

通过标准：出现 `end test kuqcd_solve_multishift PASSED`，且汇总行为 `1 tests ran, 1 tests PASSED, 0 tests FAILED`。此时可判定功能验证通过，KuQCD 安装完成。

未通过时：出现 `end test kuqcd_solve_multishift FAILED`，或汇总行中 `FAILED` 非 0。按下列项排查后重新编译源码并再跑测试：

- 主目录 `build/lib` 是否已生成 KuQCD 动态库  
- 当前会话是否已加载与编译时一致的编译器、HMPI、KUPL  
- `LD_LIBRARY_PATH` 是否包含 `build/lib` 及 HMPI/KUPL 库路径  
- 是否在鲲鹏 920 对应环境执行（测试编译脚本按 CPU 型号判断）

#### （1）编译运行测试程序（BiSheng）
在 KuQCD 主目录下执行（HMPI 版本号按实际调整）：

```
cd [KuQCD主目录]/test
module load bisheng/hmpi26.2.0/release
sh build.sh
```

`sh build.sh` 调用 `mpicxx` 生成可执行文件 `test_solver`。成功后目录中存在该文件：

```
ls test_solver
```

运行测试：

```
sh run.sh
```

通过时回显示例：

```
start test kuqcd_solve_multishift
end test kuqcd_solve_multishift PASSED
1 tests ran, 1 tests PASSED, 0 tests FAILED
```

失败时回显示例：

```
start test kuqcd_solve_multishift
end test kuqcd_solve_multishift FAILED
1 tests ran, 1 tests FAILED, 0 tests PASSED
```

#### （2）编译运行测试程序（GCC）
在 KuQCD 主目录下执行（HMPI 版本号按实际调整）：

```
cd [KuQCD主目录]/test
module load gcc/hmpi26.2.0/release
sh build.sh
ls test_solver
sh run.sh
```

回显判定标准与 BiSheng 路径相同：通过时为 `PASSED` 且 `0 tests FAILED`；失败时为 `FAILED` 且汇总行中 `FAILED` 非 0，按本节开头排查项处理后重试。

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
