# 科研计算复现指南

本入口回答三个问题。输入和依赖有没有变过？同一份代码能否在两个新目录重算出同一批图表？数据与统计设计能否支持预定的解释？这三项分别验收。

| 入口 | 输入 | 可自动比对的范围 |
|---|---|---|
| `bulk` | 基因矩阵与样本注释，或指定的 GEO Series Matrix 和固定注释 | 15 项。模型输入、设计与结果、通路、作图数据及 PCA、差异、表达聚类、通路四图的 PNG/PDF |


参阅[实测范围与限制](../docs/computational_replay.md)和[合成数据模型回归测试](model_check.md)。

## 在新机器恢复

从仓库根目录执行。`python scripts/liverbio.py repro` 和 `python scripts/run_repro.py` 共用同一套命令。除解释器和明确授权的输入外，下文输出均用源码树之外的**新路径**。保存源代码、可信的清单摘要及运行记录。输入从表达矩阵或系列矩阵起算。原始读段、模型泛化能力和第三方计算引擎需要单独验证。

### Windows x64 示例

预装 CPython 3.11.9、R 4.5.1 UCRT，将目标版本的 `Rscript` 放在 PATH 首位。使用空白虚拟环境目录，RDKit 的 Windows 路径选 ASCII，R 的安装目录、包库和临时目录建议采用无空格的 ASCII 路径，以免本地编码干扰 R 启动。下例使用 Windows 离线包目录。无缓存的联网部署去掉 `--wheelhouse` 和 `--offline`，保留 `--cache`。

```powershell
$homeDir = 'D:\study'
$cache = 'D:\transfer\windows-amd64'
$py = "$homeDir\venv\Scripts\python.exe"
$env:TEMP = $env:TMP = $env:TMPDIR = "$homeDir\tmp"
New-Item -ItemType Directory -Force $env:TEMP | Out-Null
$env:PYTHONUTF8 = '1'
$env:PYTHONNOUSERSITE = '1'
$env:LIVER_DATA_ROOT = "$homeDir\data"
python -B scripts/run_repro.py restore-python --venv "$homeDir\venv" --wheelhouse $cache
if ($LASTEXITCODE) { throw 'Python restore failed' }
$lib = "$homeDir\R-replay"
& $py -B scripts/run_repro.py restore-r --profile replay --library $lib --cache $cache --offline
if ($LASTEXITCODE) { throw 'R restore failed' }
$env:R_LIBS = $env:R_LIBS_USER = $env:R_LIBS_SITE = $lib
$env:R_BIOC_VERSION = '3.22'
$env:BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS = 'FALSE'
& $py -B scripts/run_repro.py env --profile replay --report "$homeDir\env.json"
if ($LASTEXITCODE) { throw 'Check env.json' }
```

- `replay` 使用完整分析 Python 锁及 9 个按归档 SHA-256 固定的 R 包。`analysis` 需要 R 4.5.1、Bioconductor 3.22 和 [renv.lock](renv.lock) 的 370 个包。完整库推荐按[Windows 离线迁移](portable_r.md)导入。联网可尝试 `restore-r --profile analysis --library D:\study\R-full --cache D:\study\cache`，依赖上游归档、编译工具和系统库。切换三个 R 库环境变量，重新执行 `env --profile analysis`，单独记录结果。R 还会列出附加包，应检查是否混入全局库。
- `env --profile python` 单独验证计算 Python。Windows 和 Linux x86_64 glibc 分别锁 96 和 95 个分发包。`restore-python --profile desktop` 在另一个目录安装 Windows 图形界面依赖的 11 个包，用该解释器运行 `env --profile desktop`。以上会检查版本、重复项、额外 Python 包、模块加载及 `pip check`。单独维护安装工具锁，`pdbfixer` 通过校验的源码包构建。避免将 `openbabel-wheel` 混入已锁定 `openbabel` 的环境。
- 修改依赖需独立评审。参考 [uv 的依赖编译](https://docs.astral.sh/uv/pip/compile/)、[renv 快照](https://rstudio.github.io/renv/reference/snapshot.html)及[恢复说明](https://rstudio.github.io/renv/reference/restore.html)。[R 快照脚本](snapshot.R)与 [R 依赖入口](r-roots.txt)供维护者使用。不要在复现过程中覆盖锁。Vina、GROMACS、Schrödinger、GPU 驱动及授权另行登记。

## 先用人工数据核查安装

```powershell
$demo = "$homeDir\demo"
$out = "$homeDir\double-run"
$pin = (& $py -B scripts/run_repro.py demo --output $demo | ConvertFrom-Json).snapshot_sha256
if ($LASTEXITCODE -or !$pin) { throw 'Snapshot failed' }
& $py -B scripts/run_repro.py verify --snapshot $demo --sha256 $pin
if ($LASTEXITCODE) { throw 'Input mismatch' }
$run = & $py -B scripts/run_repro.py replay --profile bulk --snapshot $demo --sha256 $pin --output $out | ConvertFrom-Json
if ($LASTEXITCODE -or !$run.matched) { throw 'Replay failed' }
$run | ConvertTo-Json -Depth 12 | Set-Content "$homeDir\receipt.json" -Encoding utf8
& $py -B scripts/run_repro.py check-run --directory $out --sha256 $run.report_sha256
& $py -B scripts/run_repro.py check-package --package "$out\review.zip" --sha256 $run.review_sha256
```

演示数据有 64 个基因、24 名模拟受试者、两个中心和一个连续变量。`replay` 会独立读入两份数据，在两个新进程中拟合、绘图，比较指定的输出，同时记录代码指纹、环境和随机种子。`review.zip` 含方法草稿、图例、图件、补充表、来源与校验清单。默认不打包原始样本表。对外使用前仍须检查自由文本、队列使用条件和图件中的可识别信息。`check-run` 按**首轮独立保存**的摘要核对两个结果树中的规定文件、源码清单与投稿包。请勿用事后重新计算出的摘要替代原始凭据。

## 冻结真实项目输入

新建 `sources.json`。每份文件用一条记录。以下是可单独归档的示例，批量分析需要补齐下表中的条目。

```json
{
  "schema": 1,
  "files": [
    {"file": "expression.csv", "path": "expression.csv", "role": "raw", "source": "Cohort A", "release": null, "retrieved": null, "access": "local_only"},
    {"file": "sets.gmt", "path": "sets.gmt", "role": "database", "source": "Gene sets", "release": "v1", "retrieved": null, "access": "local_only"}
  ]
}
```

`file` 指向本地文件，相对路径以清单所在目录为准。`path` 是快照内可移植路径。`source` 用简短的公开标识。`database` 和 `annotation` 必须标明实际版本或可追溯的捕获标识。下载日期用 `YYYY-MM-DD`，未知用 `null`。可填上游 `sha256`，可用 `query_file` 指向清单中角色为 `protocol` 的查询记录。只有确认可分发才标为 `redistributable`。`local_only` 记录访问约束，不能代替权限管理。

```powershell
& $py scripts/run_repro.py freeze --sources D:\study\input\sources.json --output D:\study\frozen
# 保存返回的 snapshot_sha256。需取出输入时再执行 restore
& $py scripts/run_repro.py restore --snapshot D:\study\frozen --sha256 $savedPin --output D:\study\restored
```

| 通用 bulk 输入 | 角色及约定 |
|---|---|
| `expression.csv` | `raw`，首列唯一基因，后续列为样本。`counts` 用原始整数计数，`estimated_counts` 用明确来源的估计计数，`log_expression` 用已处理的 log2 表达值 |
| `metadata.csv` | `raw`，首列 `sample_id`。样本与矩阵一一对应，含分组、独立受试者、中心及预设协变量。可核查受试者来源时才标 `unit_source=annotated` |
| `protocol.json` | `protocol`，包含 `input_type`、`gene_sets`、`mode`、整数 `seed` 与 `study` 对象。可从演示快照还原模板 |
| `sets.gmt` | `database`，`gene_sets=gmt`，每行以制表符分隔条目 ID、名称与基因。采用 `kegg_human` 时替换为 `hgnc_complete_set.txt` 注释以及 `kegg_human_pathway_genes.tsv`、`kegg_human_pathway_names.tsv`、`kegg_pathway_version.txt` 三份数据库文件 |

分析快照严格匹配文件与角色。更大的档案和查询记录可另外冻结。内置 `GSE89632`、`GSE49541` 两个示例用各自 `*_series_matrix.txt.gz` 和 `GPL*_probe_to_symbol.csv` 替代矩阵和样本表，固定为探索性比较，省略 `study`。前者比较 NAFLD 与健康对照，后者比较病内重度与轻度纤维化。两者不能相互充当同一终点的独立验证集。

## 统计设计与正式分析

先复制 [example-study.json](example-study.json) 到外部课题目录，替换示例假设及依据。先验设计与实际样本核验分别执行。

```powershell
& $py scripts/run_repro.py design --study D:\study\study.json --report D:\study\plan.json
& $py scripts/run_repro.py design --study D:\study\study.json --metadata D:\study\metadata.csv --report D:\study\observed.json
```

- 单位按受试者认定。核验配对、重复、分组、中心、协变量、满秩与剩余自由度。`center` 写中心列名，`covariates` 写协变量列名列表，连续变量同时列入 `continuous_covariates`。完整配对每人每组一份，重复技术测量应按预定规则汇总。`reference` 为参照组，效应方向为 `case - reference`。
- `two_sample_t` 用最小有意义差异和组内标准差，`paired_t` 用配对差值的标准差，均按双侧非中心 t 分布。`two_proportions` 用预设两率和双侧正态近似，稀少事件需另行设计。`sensitivity_specificity` 用已固定阈值下 Wilson 区间最坏半宽，分别规划阳性和阴性人数，`comparisons` 至少为 2。可参照 [R 均值设计](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/power.t.test.html)、[R 比例设计](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/power.prop.test.html)和 [NIST 区间说明](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm)。
- `alpha / comparisons` 分配预设检验的显著性水平。区分可分析人数和按 `attrition` 上调的招募人数。仅独立两样本均值支持不等分配。不可用实测差异回填事前效应量，也不能将单一主终点的规划解释为全转录组 BH 检出力或模型开发样本量保证。
- 批量矩阵的 `formal` 模式要求设计可估计、单位可信、数量达标且为适用的连续终点。`exploratory` 仍校验矩阵、分组与可估计性。计数经表达过滤、归一化、voom 加权和 limma 拟合，调整时将目标比较直接设为系数，避免对相关加权设计近似计算标准误，参见 [limma 的 contrasts.fit 说明](https://bioconductor.org/packages/devel/bioc/manuals/limma/man/limma.pdf)。区间为逐项 95% 区间，差异和通路依各自完整检验家族 BH 校正，以 `p.adjust < 0.05` 判断富集，图中用 `-log10(p.adjust)`。探索与显著性单独标记。
- 通用分析管线可用 `qc_gate.formal=true` 启用正式核验。在 `qc_gate.study_design` 填写研究设计，并用 `metadata_file` 指定注册表的绝对路径，另配至少一项可核实的 QC 指标。正式 QC 另核对实际拟合样本、分组、比较方向、公式及结果哈希。其主模型仍是 `~ condition`。需要配对、跨中心或协变量调整的正式方案不能在该模型下通过。旧输出缺少拟合证据时需重算。细胞数量不能代替生物学重复数。

## Linux CPU 容器与集群

[Dockerfile](Dockerfile)固定两个基础镜像的 digest，构建上下文采用白名单。容器覆盖 `design` 和 `bulk` 复算，使用 `replay` 的 R 依赖。项目研究数据只通过运行时只读目录挂载。以下命令在 Linux x86_64 的外部源码副本根目录执行。`/data/snapshot` 为可读的快照，输出目录需要对容器 uid 10001 可写。`PIN` 取自独立保存的快照清单摘要。

```sh
set -eu
: "${PIN:?set trusted snapshot sha256}"
docker build -f reproducibility/Dockerfile -t liverbio:local .
docker run --rm --network none --read-only --tmpfs /tmp liverbio:local env --profile replay
docker run --rm --network none --read-only --tmpfs /tmp \
  -v /data/snapshot:/input:ro -v /data/docker-out:/work liverbio:local \
  replay --profile bulk --snapshot /input --sha256 "$PIN" --output /work/check
docker save -o /data/image.tar liverbio:local
sha256sum /data/image.tar
# 核实并保存上一步的摘要，设置 IMAGE_SHA256
sh reproducibility/build_apptainer.sh /data/image.tar "$IMAGE_SHA256" /data/sif
(cd /data/sif && sha256sum -c SHA256SUMS)
apptainer exec --cleanenv --containall \
  --bind /data/snapshot:/input:ro --bind /data/sif-out:/work \
  /data/sif/liverbio.sif /opt/venv/bin/python -B /opt/liverbio/scripts/run_repro.py \
  replay --profile bulk --snapshot /input --sha256 "$PIN" --output /work/check
```

离线构建时把 Linux 归档放入**外部构建副本**的 `reproducibility/archives/`，另备两个基础镜像。`docker build` 加 `--network none --build-arg OFFLINE=1`，本地镜像仓库可用 `--build-arg REGISTRY=主机:端口`。转换脚本只读本地 Docker 归档，写入新目录。参见 [Docker 构建与版本锁定](https://docs.docker.com/build/building/best-practices/)和 [Apptainer 使用 OCI 镜像](https://apptainer.org/docs/user/latest/docker_and_oci.html)。

## 比较两次交付

```sh
python scripts/run_repro.py compare \
  --left /data/docker-out/check --left-sha256 "$LEFT_REPORT_SHA" \
  --right /data/sif-out/check --right-sha256 "$RIGHT_REPORT_SHA" \
  --report /data/comparison.json
```

两个摘要对应各自的 `replay.json`。先复核两份交付，再要求同一输入、代码、种子与分析类型。bulk 表格的连续值相对容差为 1e-8、绝对容差为 1e-10，概率的绝对容差为零。差异与通路表按唯一键对齐，其他表保留顺序，另核对标签、缺失、效应方向和显著性判断。图件有字节变化时，`visual_review_required` 会要求人工核对，即使 `numeric_match` 成立也不会自动给出总体通过。命令返回码 0 表示该项通过，1 表示未通过或需要复核，2 表示参数、环境或运行错误。
