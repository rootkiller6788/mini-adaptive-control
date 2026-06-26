# Mini Adaptive Control（迷你自适应控制）

一套**从零构建、零外部依赖的 C 语言实现**，覆盖自适应控制理论从经典自校正调节器到现代鲁棒与极值搜索方法的完整知识体系。每个模块与 MIT、Stanford、UCSB 等顶尖大学的课程对齐，将教材方程和稳定性证明转化为可运行的 C 代码，架起理论与实践的桥梁。

## 子模块

| 子模块 | 主题 | 对应课程 |
|--------|------|----------|
| [mini-discrete-adaptive](mini-discrete-adaptive/) | ARMAX 模型、递推最小二乘估计、确定性等价原理、直接/间接离散时间自适应控制、极点配置 | MIT 6.231、Stanford AA 203 |
| [mini-extremum-seeking](mini-extremum-seeking/) | 无模型实时优化、扰动法极值搜索、Newton 法极值搜索、离散时间极值搜索、多变量极值搜索 | UCSB ME 269、MIT 6.832 |
| [mini-gain-scheduling](mini-gain-scheduling/) | LPV 系统、工作点线性化、局部控制器设计、调度变量插值 | MIT 6.241J、Stanford AA 203 |
| [mini-mrac-design](mini-mrac-design/) | MIT 规则、基于 Lyapunov 的自适应律、误差模型、参考模型设计、SPR/KYP 引理、Barbalat 引理 | MIT 6.231、UCSB ECE 271A |
| [mini-multivariable-adaptive](mini-multivariable-adaptive/) | MIMO MRAC、MIMO STR、输入输出解耦、MIMO 参数估计、分散自适应控制 | ETH 227-0216、Stanford AA 203 |
| [mini-persistent-excitation](mini-persistent-excitation/) | 持续激励条件分析、收敛性保证、PE 检测与监测、非线性/时变/随机 PE | MIT 6.231、Stanford AA 203 |
| [mini-robust-adaptive-control](mini-robust-adaptive-control/) | σ 修正、e 修正、参数投影、死区修正、归一化、切换多模型自适应 | UCSB ECE 271A、MIT 6.231 |
| [mini-self-tuning-regulator](mini-self-tuning-regulator/) | 间接/直接 STR、丢番图方程求解、极点配置、广义最小方差控制、递推最小二乘 | MIT 6.231、Stanford AA 203 |

## 设计理念

- **零外部依赖** — 纯 C 语言（C99/C11），仅依赖 `libc` 和 `libm`
- **模块独立自洽** — 每个目录包含独立的 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`、`docs/`
- **理论到代码的映射** — 每个模块的 `docs/` 目录包含教材参考文献、定理对齐和知识层次体系（L1–L9）
- **实用演示** — 太阳能 MPPT、生物反应器优化、无人机飞行包线保护、机器人自适应运动控制等

## 构建

每个模块独立构建。进入模块目录并运行：

```bash
cd mini-discrete-adaptive
make all    # 构建全部
make test   # 运行测试
```

从顶层目录构建并测试所有子模块：

```bash
make test           # 运行全部子模块测试
make integration    # 构建跨模块集成演示
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-adaptive-control/
├── .gitignore                          # 构建产物、IDE 文件、操作系统文件
├── Makefile                            # 顶层构建编排
├── integration/                        # 跨模块集成演示
├── mini-discrete-adaptive/             # 离散时间自适应控制（ARMAX、RLS、STR）
├── mini-extremum-seeking/              # 无模型极值搜索控制（扰动法、Newton 法、多变量）
├── mini-gain-scheduling/               # 基于 LPV 和工作点插值的增益调度
├── mini-mrac-design/                   # 模型参考自适应控制（MIT 规则、Lyapunov、SPR）
├── mini-multivariable-adaptive/        # 多变量/MIMO 自适应控制（MRAC、STR、解耦）
├── mini-persistent-excitation/         # 持续激励条件分析与检测
├── mini-robust-adaptive-control/       # 鲁棒修正方法（σ、e、投影、死区、切换）
└── mini-self-tuning-regulator/         # 自校正调节器（间接、直接、丢番图、GMV）
```

## 许可证

MIT
