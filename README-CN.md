# Mini Network Science（迷你网络科学）

**从零开始、零依赖的 C 语言实现**，涵盖网络科学的理论与算法。每个模块对应 MIT、Stanford、Cornell 等顶尖大学的课程，将图论基础与流行病建模、网络可控性、多层网络分析等前沿理论转化为可运行的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|--------|-------------|
| [mini-community-detection-modularity](mini-community-detection-modularity/) | Girvan-Newman、Louvain、CNM、谱二分、Leiden 算法、模块度优化、分辨率极限 | Cornell INFO 7470, Stanford CS224W |
| [mini-network-controllability-liu](mini-network-controllability-liu/) | 结构可控性、最大匹配（Hopcroft-Karp）、驱动节点、Gramian 可控性、控制中心度、Kalman 秩判据 | MIT 6.241J, NEU PHYS 5116 |
| [mini-percolation-robustness-fragility](mini-percolation-robustness-fragility/) | 点/边逾渗、Molloy-Reed 判据、生成函数法、Motter-Lai 级联失效、相依网络脆弱性、有限尺寸标度 | Cornell INFO 7470, Bar-Ilan |
| [mini-random-graphs-erdos-renyi](mini-random-graphs-erdos-renyi/) | G(n,p) 与 G(n,M) 模型、阈值函数、相变、巨分量涌现、图论度量 | Cambridge Part III, MIT 6.207 |
| [mini-scale-free-barabasi-albert](mini-scale-free-barabasi-albert/) | 优先连接、幂律度分布 P(k)~k^{-3}、网络增长、超小世界、度指数普适性 | NEU PHYS 5116, Cornell INFO 7470 |
| [mini-small-world-watts-strogatz](mini-small-world-watts-strogatz/) | 环状晶格重连、小世界系数 σ、聚类系数、特征路径长度、小世界性分类 | MIT 6.207, Cornell INFO 7470 |
| [mini-spreading-epidemics-info](mini-spreading-epidemics-info/) | SIR/SIS/SEIR 房室模型、基于网络的 DBMF/HMF 流行病模型、流行病阈值、R0 计算、Gillespie 随机模拟、疫苗接种策略、信息级联、影响力最大化（ICM、线性阈值） | ETH 363-0541, Imperial College |
| [mini-temporal-multilayer-networks](mini-temporal-multilayer-networks/) | 多层网络、超邻接矩阵、四维邻接张量、超 Laplacian 扩散、超扩散区制、多重网络中心度、时序快照 | Bar-Ilan, NEU PHYS 5116 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明和论文引用
- **根植经典文献** — 代码直接翻译自 Barabási、Newman、Watts-Strogatz、Pastor-Satorras & Vespignani、Kivelä 等作者的基础性论文中的公式

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-community-detection-modularity
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-network-science/
├── mini-community-detection-modularity/   # 基于模块度优化的社区发现
├── mini-network-controllability-liu/      # 结构可控性（Liu-Slotine-Barabási 2011）
├── mini-percolation-robustness-fragility/ # 逾渗理论与网络鲁棒性
├── mini-random-graphs-erdos-renyi/        # Erdős–Rényi 随机图模型
├── mini-scale-free-barabasi-albert/       # 无标度网络与优先连接
├── mini-small-world-watts-strogatz/       # 小世界模型与网络度量
├── mini-spreading-epidemics-info/         # 流行病、信息级联与干预策略
└── mini-temporal-multilayer-networks/     # 时序、多重与多层网络
```

## 许可证

MIT
