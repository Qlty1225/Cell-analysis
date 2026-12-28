# Windows 完整 R 库离线迁移

[portable_r.py](portable_r.py) 供团队在受控的 Windows x64 环境内转移已安装的包。两台机器都需预先配好 R 4.5.1 UCRT、Python 3.11 和相同版本的项目代码。容器及 Linux 主机见[复现指南](README.md)。

导出按 [renv.lock](renv.lock) 选择 370 个包，排除库根目录的 `.renv` 缓存和锁外包。已安装包必须有可核对的名称、原始版本字符串、GitHub 提交（适用时）及 Windows R 4.5 系列构建记录。构建补丁号允许不同，运行时固定为 4.5.1。压缩包包括这些包附带的数据库与其他资源，不含 R 程序本身。仅在有权使用和传递的环境中操作。导出前检查源包目录中的本地文件、许可和潜在私有路径。

## 从可信源库导出

在源机器的项目根目录运行 PowerShell。以下均为示例路径，目标使用新文件。

```powershell
$r = 'D:\R\R-4.5.1\bin\Rscript.exe'
$lib = 'D:\study\R-library'
$zip = 'D:\transfer\r-library-win64.zip'
python -B reproducibility/portable_r.py probe --library $lib --rscript $r
if ($LASTEXITCODE) { throw 'R probe failed' }
$record = python -B reproducibility/portable_r.py export --library $lib --archive $zip --rscript $r
if ($LASTEXITCODE) { throw 'Export failed' }
$record
($record | ConvertFrom-Json).sha256
```

保管完整的 JSON 报告，单独记录并可信传递压缩包的 SHA-256。哈希可检查传输过程中是否改变，源库本身的来源与安全性仍须审核。导出过程中不要更新源包。目录链接、文件链接和硬链接会被拒绝。

## 在目标机器还原

在同版项目根目录执行。`$expected` 填写从源机独立取得的 64 位十六进制摘要。不要用收件文件临时算出的摘要取代该记录。

```powershell
$r = 'D:\R\R-4.5.1\bin\Rscript.exe'
$zip = 'D:\transfer\r-library-win64.zip'
$new = 'D:\study\R-restored'
$expected = Read-Host 'SHA-256'
python -B reproducibility/portable_r.py restore --archive $zip --sha256 $expected --library $new --rscript $r
if ($LASTEXITCODE) { throw 'Restore failed' }
python -B reproducibility/portable_r.py probe --library $new --rscript $r
if ($LASTEXITCODE) { throw 'R probe failed' }
$env:R_LIBS = $new
$env:R_LIBS_USER = $new
$env:R_LIBS_SITE = $new
```

`restore` 在写入前验证外部摘要、平台、两份锁定文件的摘要及压缩包目录。逐文件落盘后回读大小、SHA-256 和包版本，全部通过才发布到新的外部目录。全程不修改 R 全局库。最后三项环境变量仅对当前 PowerShell 及其子进程有效。使用项目主命令前还需确认 `Get-Command Rscript` 指向同一个 R 安装。

`probe` 在新 R 进程中检查锁定包各自的 DESCRIPTION，逐一加载 [46 个直接依赖](r-roots.txt)，核对已载入命名空间的真实路径，输出 `loaded_roots`、`loaded_locked_namespaces`、`builds` 和 `system_extras`。最后一项为 R 安装目录中非基础、非推荐包的数量。独立性复核优先使用此值为 0 的专用 R 安装。终端保留包加载警告，需结合目标分析继续核查。通过探测仅表示依赖与载入检查通过，仍要运行对应的独立复算。
