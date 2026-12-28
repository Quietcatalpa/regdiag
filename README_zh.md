# regdiag

[English](README.md) · [评审任务](examples/quickstart/REQUEST.md) · [更新记录](CHANGELOG.md)

用 MoonBit 拟合 OLS、WLS 和两阶段最小二乘模型，生成可读的回归报告或 JSON。OLS 报告同时给出设定、异方差、自相关、共线性和异常观测诊断。

## 评审快速上手

用教育年限和工作经验解释工资。样例有 30 条记录，其中一人的工资缺失。程序应保留 29 人，用 HC3 计算标准误，并把有影响的观测映射回原始数据行。

安装 [MoonBit](https://www.moonbitlang.com/download)（用 `moon version --all` 检查，编译器至少为 `moonc v1.0.0-rc1`，rc2 和 rc3 均已测试），下载[仓库源码](https://github.com/Quietcatalpa/regdiag)，进入包含 `moon.mod` 的根目录。按所用终端选一组命令运行，首次运行需要联网。`moon update` 获取包索引，装好 MoonBit 后运行一次即可。

```bash
moon update
sh examples/quickstart/run.sh
```

```powershell
moon update
.\examples\quickstart\run.ps1
```

脚本把 [request.txt](examples/quickstart/request.txt) 中的参数传给命令行程序，统一换行符后，逐字比较[预期输出](examples/quickstart/expected_output.txt)。成功时显示 `OK: output matches expected_output.txt`。要查看原始结果，直接运行下方命令。

```bash
moon run cmd/main -- --data examples/quickstart/wage.csv --y wage --x educ,exper --robust hc3
```

先看 `Included observations: 29`，再看教育年限的系数 0.326255 和 HC3 标准误 0.204014。这里换用 HC3 会改变推断，OLS 系数保持不变。报告标记了第 28 条记录，建议核查数据并比较保留和剔除该观测的结果。

### 换一个输入，复核结果

在相同样本上切换 HC3 和常规标准误，回归系数应保持不变。把唯一一条缺失工资补为 6.00 后，有效观测数应从 29 增至 30。

安装 MoonBit、Python 3.9 以上及 Node.js 22 以上后，在仓库根目录运行以下命令。无需安装 pip 或 npm 包。

```bash
python scripts/review.py
```

出现三行 `PASS` 表示评审样例、命令行退出状态和浏览器计算入口均通过检查。程序会重新构建 [MoonBit 浏览器入口](examples/browser/browser.mbt)，再用[独立断言](scripts/review.mjs)验证结果。完整测试的运行方法见下文。无效请求打印 `error:` 并以状态码 2 退出，帮助及正常请求返回 0。

## 作为依赖安装

在自己的 MoonBit 项目根目录运行 `moon add Quietcatalpa/regdiag`。对应的已发布版本为 `0.4.0`，评审脚本请在仓库源码中运行。离线使用时，在 `moon.mod` 的 `import` 中声明 `"Quietcatalpa/regdiag@0.4.0"`，并在 `moon.work` 中列出当前项目、仓库和已缓存的 x 模块路径，详见[本地工作区配置](README.md#use-a-local-checkout-offline)。

将下列依赖合并到 `cmd/main/moon.pkg`。

```moonbit
import {
  "Quietcatalpa/regdiag" @regdiag,
  "Quietcatalpa/regdiag/data" @data,
}

pkgtype(kind: "executable")
```

### 最小示例

将下面的程序保存到 `cmd/main/main.mbt`，在自己的项目根目录运行 `moon run cmd/main`。

```moonbit
///|
fn main {
  let csv =
    #|y,x,label
    #|2,0,a
    #|4,1,b
    #|NA,2,c
    #|8,3,d
    #|9,4,e
    #|12,5,f
    #|14,6,g
    #|21,7,h
  let df = @data.parse_csv(csv, columns=["y", "x"])
  let (model, cases) = @regdiag.Ols::from_frame(df, "y", ["x"])
  println(
    model.summary(
      cov=@regdiag.CovType::HC3,
      y_name="y",
      missing_note=cases.summary(),
      rows=cases.kept,
    ),
  )
}
```

报告开头如下。

```text
Dependent Variable: y
Method: Least Squares
Included observations: 7
Missing values: 1 of 8 rows dropped for missing values (y: 1)
Coefficient covariance: HC3 (heteroskedasticity-robust)
Confidence level: 95%
```


## 模型与诊断

| 要解决的问题 | 入口或选项 | 如何读结果 |
|---|---|---|
| 条件均值的线性关系 | `Ols::from_frame`、`Ols::fit` | 默认含截距的命令行模型可用 `--no-intercept` 改为过原点 |
| 方差随观测而变 | `--robust hc0` 至 `hc3` | 调整协方差矩阵，稳健推断使用正态近似 |
| 误差可能同时存在异方差和序列相关 | `--robust hac --hac-lags 4` | 按完整样本的行序计算 Bartlett 加权的 Newey–West 协方差，不做小样本修正 |
| 已知相对精度 | `--weights VAR` | WLS 要求权重有限且严格为正，支持 HC 和 HAC |
| 解释变量内生 | `--endog X --instruments Z` | `--x` 指定外生变量，自动进入两阶段，没有外生变量时可以省略。第一阶段 F 小于 10 时给出提示，不能据此确定工具变量有效 |
| 已知断点 | `--chow-break N`，可配 `--chow-sort VAR` | 用完整样本前 N 行和其余各行比较系数，每段观测数须超过系数个数 |

`--alpha` 默认为 0.05。OLS 的 Breusch–Pagan 和 White 检验针对异方差，Goldfeld–Quandt 可用 `--gq-sort` 指定排序变量。Breusch–Godfrey 可用 `--bg-lags` 指定滞后阶数。RESET 检查函数形式，Jarque–Bera 检查残差正态性。VIF 超过 10 或 Cook 距离超过 4/n 时提示复核。诊断结果受样本大小和模型设定影响。

HAC 的滞后阶数必须小于完整观测数，设为 0 等价于 HC0。省略时按 `floor(4*(n/100)^(2/9))` 选阶并限制在 n−1 以内。单独给出 `--instruments` 会报错。

### 在仓库内试用

以下三个例子分别演示异方差与自相关诊断、HAC 推断和已知断点检验。加上 `--json` 可读取结构化结果。

```bash
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --gq-sort exper --bg-lags 2
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --robust hac --hac-lags 4
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --chow-break 260 --chow-sort educ
```

### CSV 与错误处理

CSV 须为 UTF-8 编码，首行是列名。中文 Windows 上的 Excel 默认把“CSV”存成 GBK，遇到这种文件程序会提示另存为“CSV UTF-8（逗号分隔）”。支持 UTF-8 BOM、双引号、引号内换行和 CRLF。程序只转换选中的列，未使用的文本列可以保留。空值、`NA`、`N/A`、`NaN`、`nan`、`.`、`NULL`、`null` 默认视为缺失，`--na` 可替换标记集合。缺失值按模型变量整行剔除。列数不符、非法数值、未知选项和未给值的选项会报错。

在库中使用 `cases.kept` 对照原数据行。`RegError` 区分共线性、样本量不足和维度错误，`WeightError` 报告权重长度或取值异常。详见[接口](pkg.generated.mbti)与[数据读取](data/pkg.generated.mbti)。

### Durbin–Watson 临界值

对带截距模型，`durbin_watson_test` 在指定显著性水平计算正一阶自相关检验的上下界。统计量低于下界时支持正自相关，高于上界时证据不足，两界之间无法判定。程序用 Imhof 积分、Gauss–Kronrod 求积和求根计算精确临界值，不查表，也不做正态近似。

积分需要对全部 n−k 个特征值 2(1−cos(πj/n)) 求和。这组特征值对应的连乘积是一个三对角 Toeplitz 矩阵的行列式，有闭式解，所以每个积分点只需 O(k) 次运算，任意样本量都在毫秒级完成。k'=3 时，n=5,000 的上下界从 0.3.0 版的 8,047 毫秒降到 5 毫秒，结果一致。推导见[英文版](README.md#exact-durbin-watson-bounds)。

### 2SLS 稳健标准误（仓库源码版）

用外生变量 w 和工具变量 z1、z2 预测内生变量 x，再估计 x 对 y 的系数。合成样例包含 10 行，以下命令输出 JSON。

```bash
moon run cmd/main -- --data examples/iv.csv --y y --x w --endog x --instruments z1,z2 --robust hc3 --json
```

x 的系数约为 1.998377，HC3 标准误约为 0.032741。去掉 `--robust hc3` 可查看经典标准误。稳健选项改变标准误、检验和区间，系数及第一阶段常规 F 检验保持不变。经典推断使用 t 分布，HC0–HC3 和 HAC 使用渐近正态分布。

计算使用结构残差 y − Xb。HC2 和 HC3 用第二阶段投影设计矩阵计算杠杆值。若杠杆值为 1，修正量无定义，JSON 相应字段为 null。详见[计算公式](README.md#two-stage-least-squares-2sls)。

## 验证

CI 在 wasm-gc、js、wasm、native 四个后端上各跑一遍完整测试。Windows 和 ARM 架构的 Linux（含 native）上也会跑评审脚本和测试。常规测试直接使用仓库内的参照数据，无须安装 Python。在源码根目录运行以下检查。

```bash
moon fmt --check
moon check --deny-warn
moon build
moon test --target wasm-gc
moon test --target js
moon test --target wasm
```

[随机对照数据](testdata/golden/random/)覆盖 84 个 OLS、72 个 WLS 和 60 个 2SLS 设计，种子为 20261212。与 statsmodels 0.15.0 和 SciPy 1.15.3 对照，常规数值检查采用相对容差 1e-9 并处理接近零的值，DW 临界值容差为 1e-8。自由度和判定逐项精确比较。

## 数值精度

[NIST 统计参考数据集](https://www.itl.nist.gov/div898/strd/lls/lls.shtml)是检验回归软件精度的通行标准，附有 15 位认证值，其中几道题专门用来难倒软件。下表是全部系数、全部标准误中正确有效数字最少的位数，满分 15。

| 数据集 | 系数：regdiag | statsmodels | 标准误：regdiag | statsmodels |
|---|---:|---:|---:|---:|
| Norris | 13.3 | 13.0 | 13.9 | 13.8 |
| Pontius | 12.2 | 6.2 | 12.7 | 9.2 |
| NoInt1 | 14.7 | 14.7 | 15.0 | 15.0 |
| NoInt2 | 15.0 | 15.0 | 15.0 | 14.8 |
| Filip | 7.5 | 0.0 | 7.4 | 0.0 |
| Longley | 13.0 | 10.9 | 12.3 | 12.6 |
| Wampler1 | 9.5 | 9.4 | – | – |
| Wampler2 | 12.6 | 10.2 | – | – |
| Wampler3 | 9.5 | 9.4 | 13.6 | 10.2 |
| Wampler4 | 7.8 | 8.0 | 13.6 | 10.2 |
| Wampler5 | 5.8 | 6.0 | 13.6 | 10.2 |

Wampler1、Wampler2 是完全拟合，标准误为零。Filip 是十次多项式。运行 `python tools/nist_strd.py` 可复现，脚本从 NIST 官网下载数据，仓库不转载。常规测试另有八个病态设计，参照值由有理数精确算出，不依赖任何统计软件。

## 性能

安装[指定版本的 Python 依赖](tools/requirements.txt)后，在源码根目录运行 `python tools/compare.py`。[保留的实测结果](tools/compare/results.csv)按毫秒计。作者的 Windows 笔记本使用 Moon 0.1.20261207、Node 24.15.0、NumPy 2.2.6、SciPy 1.15.3 和 statsmodels 0.15.0。MoonBit 用 release 构建，Python 端限制 BLAS 单线程。两端使用相同的合成样本，预热一次，取三次中位数。

计时覆盖含截距的 k 列 OLS、BP、White、DW 统计量、BG（10 阶）、RESET（三次）、JB、VIF 和影响诊断。两端都用闭式公式计算删一观测的影响量，Python 端借助 NumPy。排除数据生成、编译、启动、报告排版及参照库未提供的精确 DW 上下界。每组先比对 10 个代表性数值。

| n | k | statsmodels (ms) | wasm-gc (ms) | JS (ms) |
|---:|---:|---:|---:|---:|
| 1000 | 5 | 8.3317 | 3.4682 | 8.6010 |
| 1000 | 10 | 17.7038 | 6.5933 | 28.8916 |
| 10000 | 5 | 37.7865 | 30.1598 | 68.7739 |
| 10000 | 10 | 129.0427 | 98.8865 | 242.0142 |
| 100000 | 5 | 403.9591 | 287.9513 | 713.5767 |
| 100000 | 10 | 1498.5149 | 1491.4285 | 2600.9986 |

这次测量中，各种规模下 wasm-gc 都不慢于 statsmodels。样本较大时两者接近，先后会随机器负载变化。JS 用时最多约为 Python 的两倍。单独筛查 Cook 距离的计时见[英文版](README.md#cooks-distance-screening-benchmark)。

## 适用范围与参考

QR 主元低于列范数的 1e-10 时判作共线，statsmodels 的伪逆处理可能给出不同结果。G-Q 排序遇到相同值时保留原顺序。

G-Q 单侧检验的 p 值与 statsmodels 0.15.0 不同。统计量是 s₂²/s₁²，零假设下服从 F(第二段自由度, 第一段自由度)。statsmodels 的两个单侧 p 值把两个自由度写反了，它自己返回的 `df_fval` 和双侧 p 值用的是正确顺序。两段样本等长时结果相同。两段分别有 10 和 16 个观测、三个系数、F=2.5 时，正确的 p 值是 0.114，statsmodels 给出 0.073。

mooncakes 上的 [`moonbitstack/moonstat`](https://mooncakes.io/docs/moonbitstack/moonstat) 提供通用统计功能，包括分布、假设检验、广义线性模型和 OLS/WLS 拟合。regdiag 关注拟合之后的问题：模型假设是否成立，不成立时怎样修正推断，以及工具变量估计。

暂不支持面板固定效应、聚类标准误、非线性模型或 ARIMA 等时间序列模型。

实现及示例使用 [MIT 许可证](LICENSE)。算法依据包括 Newey 与 West（1987）、Imhof（1961）、Savin 与 White（1977），完整[文献、数据来源及开发说明](README.md#development-notes-references-and-license)见英文版。

## 第三方项目与许可证

本项目独立实现，没有复制下列项目的源代码。

| 项目 | 许可证 | 用途 |
|---|---|---|
| [statsmodels 0.15.0](https://github.com/statsmodels/statsmodels/tree/v0.15.0) | [BSD-3-Clause](https://github.com/statsmodels/statsmodels/blob/v0.15.0/LICENSE.txt) | 统计量的定义和默认设置、`testdata/golden/` 里的参照结果，以及公有领域的 `longley` 数据 |
| [SciPy 1.15.3](https://github.com/scipy/scipy/tree/v1.15.3) | [BSD-3-Clause](https://github.com/scipy/scipy/blob/v1.15.3/LICENSE.txt) | 各分布的参照值和分位数 |
| [NumPy 2.2.6](https://github.com/numpy/numpy/tree/v2.2.6) | [BSD-3-Clause](https://github.com/numpy/numpy/blob/v2.2.6/LICENSE.txt) | 用固定种子生成合成数据 |
| [Python `csv`](https://docs.python.org/3/library/csv.html) | [PSF-2.0](https://docs.python.org/3/license.html) | 对照 CSV 的记录切分 |
| [QUADPACK `qk15`](https://www.netlib.org/quadpack/) | 公有领域 | `dw_bounds.mbt` 中 Gauss–Kronrod 公式的节点和权重 |
| [MoonBit core](https://github.com/moonbitlang/core)、[`moonbitlang/x` 0.5.10](https://mooncakes.io/docs/moonbitlang/x) | [Apache-2.0](https://github.com/moonbitlang/core/blob/main/LICENSE) | 运行时依赖 |
