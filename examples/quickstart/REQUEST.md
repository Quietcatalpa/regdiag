# Reviewer quick start / 评审快速上手

## English

Fit an OLS model with an intercept to estimate how `wage` varies with education (`educ`) and
experience (`exper`). Use HC3 standard errors and check the report for missing values and
heteroskedasticity.

The input `wage.csv` contains the header and first 30 synthetic records from the repository's
`examples/wage.csv`, distributed under the project's MIT license. [Source CSV](../wage.csv)
[request.txt](request.txt) holds the CLI arguments on one line. The model uses `wage` as the
response, `educ,exper` as predictors, and `hc3` as the covariance option.

1. Install MoonBit and confirm that `moon version` works in your terminal. This example was
   verified with `moon 0.1.20261207` (2026-12-07). [MoonBit download](https://www.moonbitlang.com/download)
   On a new installation, run `moon update` once to fetch the package index.
2. In the `regdiag` repository root, run `sh examples/quickstart/run.sh` on macOS or Linux, or
   `.\examples\quickstart\run.ps1` in PowerShell on Windows. Both scripts read `request.txt` and
   run the command below.

   ```text
   moon run cmd/main -- --data examples/quickstart/wage.csv --y wage --x educ,exper --robust hc3
   ```

3. A successful run prints `OK: output matches expected_output.txt`. The full report is in
   [expected_output.txt](expected_output.txt). It should show 29 observations after dropping one
   row with missing `wage`, an `educ` coefficient of `0.326255` with HC3 standard error `0.204014`,
   and R² of `0.112720`. The Breusch–Pagan and White p-values are `0.1842` and `0.2926`, so neither
   rejects constant error variance at the 5% level. Both scripts convert CRLF to LF in the
   expected report and command output before comparing them.

## 中文

用带截距的 OLS 模型估计工资 `wage` 与受教育年限 `educ`、工作经验 `exper` 的关系。
使用 HC3 稳健标准误，并查看报告中的缺失值记录与异方差检验结果。

输入文件 `wage.csv` 取自仓库的 `examples/wage.csv`，保留表头和前 30 条合成记录，按项目的 MIT 许可证分发。
[数据来源](../wage.csv)

[request.txt](request.txt) 一行记录完整的 CLI 参数，指定因变量 `wage`、自变量 `educ,exper`
和稳健标准误类型 `hc3`。

1. 安装 MoonBit，在终端运行 `moon version` 确认命令可用。本示例使用 `moon 0.1.20261207`（2026-12-07）验证。
   [MoonBit 下载](https://www.moonbitlang.com/download)
   新装的 MoonBit 先运行一次 `moon update` 获取包索引。
2. 在 `regdiag` 仓库根目录运行脚本。macOS 或 Linux 用 `sh examples/quickstart/run.sh`，
   Windows PowerShell 用 `.\examples\quickstart\run.ps1`。脚本读取 `request.txt` 并执行以下命令。

   ```text
   moon run cmd/main -- --data examples/quickstart/wage.csv --y wage --x educ,exper --robust hc3
   ```

3. 看到 `OK: output matches expected_output.txt` 即为跑通。完整报告见
   [expected_output.txt](expected_output.txt)。剔除一条 `wage` 缺失的记录后，有效样本数为 29，
   `educ` 的系数为 `0.326255`，HC3 标准误为 `0.204014`，R² 为 `0.112720`。
   Breusch–Pagan 和 White 检验的 p 值分别为 `0.1842` 和 `0.2926`，两项检验在 5% 水平下均未拒绝同方差假设。
   两份脚本都会先把预期报告和命令输出的 CRLF 转成 LF，再逐字比较。
