# 科研计算复现的验收范围

## 复算从哪里开始

通用入口 `python scripts/liverbio.py repro` 接受有样本注释的基因表达矩阵、原始整数计数或估计计数，也提供两个 GEO Series Matrix 解析示例。分析从登记的本地输入起算。数据库、注释和查询记录需要独立取得并按授权保存。仓库不附带研究队列、数据库下载、训练模型、图件或离线依赖归档。

先按[复现指南](../reproducibility/README.md)恢复隔离环境。无需实际研究数据即可核对安装和基本统计设计。

```sh
python scripts/run_repro.py --help
python scripts/run_repro.py design --study reproducibility/example-study.json
python scripts/run_repro.py demo --output ../synthetic-input
```

保存第三条命令返回的 `snapshot_sha256`，在已核对的计算环境中用它替换下面的 `PIN`。输出目录必须是源码目录以外的新路径。

```sh
python scripts/run_repro.py verify --snapshot ../synthetic-input --sha256 PIN
python scripts/run_repro.py replay --profile bulk --snapshot ../synthetic-input --sha256 PIN --output ../synthetic-run
```

每个进程独立还原输入和拟合模型。每套运行需要 7 份分析与作图数据、4 张 PNG 和 4 份 PDF。两轮均成功且 15 份输出逐项一致后，才会生成 `review.zip`。保管运行返回的 `report_sha256` 和 `review_sha256`，据此用 `check-run` 与 `check-package` 查验转移后的文件。

## 公开代码实测

Windows x64、CPython 3.11.9、R 4.5.1，使用 `replay` 依赖配置。每个输入执行两次，随后重新读取结果并验证两轮文件、代码清单及复核包。表内分母为预先指定的输出文件数。

| 输入 | 核对目标 | 逐字节一致 |
| --- | --- | ---: |
| 合成计数矩阵 | 两中心、连续协变量、加权差异模型、样本量不足提示 | 15/15 |
| GSE89632 | 健康对照与 NAFLD 的探索性比较 | 15/15 |
| GSE49541 | 病内轻度与重度纤维化的探索性比较 | 15/15 |

后两个示例的终点不同。仅有样本编号时，独立受试者数与样本量充分性保留为未知。不得将两组计算直接解读为相互独立的临床验证。示例快照依赖用户本地登记的注释和通路数据，重新下载的数据库版本可能产生不同结果。

## 持续集成与历史版本

Windows 和 Ubuntu 运行 Python 测试及 R 脚本解析，另外使用合成计数检验 pseudobulk 与混杂设计。持续集成用于软件回归。复算验收仍以独立运行生成的输出和校验记录为准。

历史冻结管线的指纹包含 Windows 路径分隔符。两种系统均按原始路径格式逐文件重算并核对冻结记录。历史执行器在 Linux 上按本机路径计算指纹时会拒绝放行，这一限制保留。通用 `repro` 单独记录输入与源码，不继承历史执行器的验收状态。

## 哪些问题需要单独判断

- **统计设计**　先固定主终点、样本单位、配对、中心、协变量、效应量依据及计划样本量。避免事后用观察效应替代设计假设。单终点样本量不能保证高维筛选的检出力。
- **模型**　通用 bulk 输入根据配对及协变量设置构建设计矩阵。独立的整合管线主模型仍为简单分组，正式质控会检查受试者登记表、实际拟合样本、公式、方向、样本量和结果文件指纹。不能由该模型估计的正式方案将无法通过。
- **统计结果**　以预设背景和检验家族计算 BH 调整值，保留零命中的合格通路。绘图用调整后的值。差异表中的 95% 区间按逐项估计解释，不能解读为同时置信区间。
- **跨系统**　Windows 与 Linux、不同处理器和字体环境应各自先完成双跑，再用 `compare` 复核。数值一致但图件文件变化仍要求视觉检查。容器配置供构建和验证使用，上表只报告本次公开代码的 Windows 实测。
- **投稿**　复核包包含英文方法草稿、图例、差异与通路补充表、图件、来源清单及校验信息。投稿前核对研究终点、效应方向、缺失信息、使用权限与可能暴露身份的自由文本。

更多说明见[离线 R 库迁移](../reproducibility/portable_r.md)和[模型图件回归测试](../reproducibility/model_check.md)。
