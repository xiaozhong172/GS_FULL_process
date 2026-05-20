# GS_full_process 流程说明

`GS_full_process` 是一套从原始表型和基因型数据出发，依次完成 BLUP 计算、特征提取、GS 建模、结果汇总和可视化的完整流程。

默认约定如下：

- `inpute_file/` 只放输入文件
- `result/` 只放所有中间结果和最终结果
- `local_paths.R` 只手动填写本机的 `Rscript` 和 `python` 路径

如果你只是想先把流程跑通，直接运行 `00_run_all_full_process.R` 即可。

## 1. 流程总览

1. 根据原始表型计算 BLUP
2. 从基因型和注释文件中提取 CDS、PCA 和 GWAS 输入特征
3. 使用 7 套输入特征进行 GS 建模和 10 折交叉验证
4. 汇总模型结果并生成论文可用表格和图形

## 2. 目录结构

```text
GS_full_process/
  local_paths.R
  00_run_all_full_process.R
  01_calculate_blup.R
  run_feature_extraction.R
  process_mrMLM_summary_file.R
  GS_code.R
  make_publication_summary_7sets.R
  make_gs_metric_visuals.R
  gs_common.R
  extract_cds_hmp_matrix.py
  extract_pca_hmp_stream.py
  mrmlm_extract_features.py
  inpute_file/
    trait.txt
    HN408hmp_data.txt
    glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3
    mrMLM结果汇总.txt
  result/
    ZJ_blup.tsv
    ZJ_blup_report.txt
    Feature_sets/
    GS_7model_CV/
    Publication/
    Publication/GS_metric_visuals/
```

说明：

- `inpute_file/` 是固定的输入目录名，请不要改拼写
- `result/` 下会自动生成所有结果目录
- `Feature_sets/` 中包含 7 套输入特征：1 套 CDS、1 套 PCA、5 套 GWAS 阈值特征

## 3. 你需要准备什么

### 3.1 执行器路径

编辑 `local_paths.R`，只保留并填写你自己电脑上的真实路径：

```r
rscript_exe <- "D:/path/to/Rscript.exe"
python_exe  <- "D:/path/to/python.exe"
```

如果你的 `Rscript` 已经加入系统 PATH，也可以直接填可执行文件路径。`python_exe` 请填写你实际要调用的 Python 解释器路径。

### 3.2 输入文件

把下面 4 个文件放到 `inpute_file/`：

- `trait.txt`
- `HN408hmp_data.txt`
- `glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3`
- `mrMLM结果汇总.txt`

建议 `inpute_file/` 里只保留这些必需文件，避免后续脚本误读其他文本文件。

### 3.3 文件格式要求

`trait.txt`

- 这是原始表型文件
- 支持宽表和长表两种常见格式
- 样本 ID 必须能被脚本识别，并且后续要与基因型文件中的样本名一致

宽表示例：

```text
ID    Env1    Env2    Env3
HN002 9       13      12
HN003 7       4       10
HN004 12      16      14
```

长表示例：

```text
genotype  env   trait
HN002     Env1  9
HN002     Env2  13
HN003     Env1  7
HN003     Env2  4
```

`HN408hmp_data.txt`

- 这是 HapMap 格式基因型文件
- 前 11 列是元信息
- 从第 12 列开始是样本基因型列
- 样本名必须与 BLUP 文件中的 `genotype` 完全一致

`glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3`

- 这是基因注释文件
- 必须包含 `CDS` 注释行，因为 CDS 特征就是从这里提取的

`mrMLM结果汇总.txt`

- 这是 GWAS 汇总结果文件
- 脚本会读取其中的候选 QTL，并按 `-log10(P) > 3, 3.5, 4, 4.5, 5` 构建 5 套 GWAS 特征
- 每个候选 QTL 会连同上下游 90 kb 范围内的位点一起纳入特征
- 如果你以后替换成其他 GWAS 汇总文件，建议保持同样的列结构

## 4. 运行方式

### 4.1 推荐方式

建议使用 `Rscript` 直接运行，不建议在 RStudio 里对这些脚本直接 `source()`。  
原因是脚本需要通过 `--file=` 识别自身位置，直接 `source()` 可能拿不到这个信息。

先进入工作目录：

```powershell
cd D:\Desktop\GS\ZJ\GS_full_process
```

然后运行总脚本：

```powershell
& "<你的Rscript路径>" ".\00_run_all_full_process.R"
```
`例如我的Rscript路径为"D:\R\R-4.4.2\bin\x64\Rscript.exe"，那么我的完整代码为：& "D:\R\R-4.4.2\bin\x64\Rscript.exe" ".\00_run_all_full_process.R"`
如果你的 `Rscript.exe` 已经在 PATH 里，也可以直接写 `Rscript`。

### 4.2 分步运行

如果你想先单独检查每一步，可以按下面顺序运行：

```powershell
& "<你的Rscript路径>" ".\01_calculate_blup.R"
& "<你的Rscript路径>" ".\run_feature_extraction.R"
& "<你的Rscript路径>" ".\process_mrMLM_summary_file.R"
& "<你的Rscript路径>" ".\GS_code.R"
& "<你的Rscript路径>" ".\make_publication_summary_7sets.R"
& "<你的Rscript路径>" ".\make_gs_metric_visuals.R"
```

## 5. 各步骤输入输出

### 5.1 BLUP

输入：

- `inpute_file/trait.txt`

输出：

- `result/ZJ_blup.tsv`
- `result/ZJ_blup_report.txt`

作用：

- 把原始表型转换成后续 GS 使用的响应变量 `blup`

### 5.2 CDS 和 PCA 特征

输入：

- `inpute_file/HN408hmp_data.txt`
- `inpute_file/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3`

输出：

- `result/Feature_sets/HN408_CDS_features.cds_matrix.tsv`
- `result/Feature_sets/PCA_95_features.tsv`
- `result/Feature_sets/PCA_variance_profile.tsv`

作用：

- `CDS` 特征用于表示基因结构相关信息
- `PCA` 特征用于提取群体结构信息

### 5.3 GWAS 阈值特征

输入：

- `inpute_file/hmp格式的基因型文件`
- `inpute_file/mrMLM结果汇总.txt`'注意：本研究采取的是mrMLM定位到的位点，其他模型定位到的位点也是可以接受的，但是建议对定位位点进行去重'

输出：

- `result/Feature_sets/mrMLM_summary_file_combined_90kb/GWAS_thr3_features.tsv`
- `result/Feature_sets/mrMLM_summary_file_combined_90kb/GWAS_thr3_5_features.tsv`
- `result/Feature_sets/mrMLM_summary_file_combined_90kb/GWAS_thr4_features.tsv`
- `result/Feature_sets/mrMLM_summary_file_combined_90kb/GWAS_thr4_5_features.tsv`
- `result/Feature_sets/mrMLM_summary_file_combined_90kb/GWAS_thr5_features.tsv`
- `result/Feature_sets/mrMLM_summary_file_combined_90kb/GWAS_threshold_summary.tsv`
- `result/Feature_sets/mrMLM_summary_file_combined_90kb/threshold_overview.tsv`

作用：

- 按 5 个阈值构建 5 套 GWAS 输入特征
- 顺便输出每个阈值下的位点数量概览，便于比较不同阈值的严格程度

### 5.4 GS 建模

输入：

- `result/ZJ_blup.tsv`
- `result/Feature_sets/` 下的 7 套输入特征

输出：

- `result/GS_7model_CV/Model_Summary_All_Features.tsv`
- `result/GS_7model_CV/Best_Model_By_Feature.tsv`
- `result/GS_7model_CV/Fold_Accuracy_*.tsv`
- `result/GS_7model_CV/Fold_MSE_*.tsv`
- `result/GS_7model_CV/Fold_Metrics_*.tsv`
- `result/GS_7model_CV/Predictions_*.tsv`

作用：

- 对每个输入特征分别跑 7 个模型并做 10 折交叉验证
- 比较不同模型的预测精度和稳定性
- 同时比较同一模型在不同输入特征下的表现

### 5.5 论文汇总表

输出：

- `result/Publication/GS_publication_table.tsv`
- `result/Publication/GS_publication_full_summary.tsv`
- `result/Publication/GS_publication_metrics_table.tsv`
- `result/Publication/GS_publication_heatmap.*`
- `result/Publication/GS_publication_best_model_overview.*`
- `result/Publication/GS_publication_fold_stability.*`

作用：

- 给论文正文和补充材料提供直接可用的汇总表和图

### 5.6 详细可视化

输出：

- `result/Publication/GS_metric_visuals/GS_metric_association_grid.*`
- `result/Publication/GS_metric_visuals/GS_metric_error_grid.*`
- `result/Publication/GS_metric_visuals/GS_metric_model_grid.*`
- `result/Publication/GS_metric_visuals/GS_metric_bidirectional_compare.*`
- `result/Publication/GS_metric_visuals/GS_metric_bias_heatmap.*`
- `result/Publication/GS_metric_visuals/GS_metric_correlation_heatmap.*`
- `result/Publication/GS_metric_visuals/GS_metric_best_model_tradeoff.*`

作用：

- 从不同角度展示相关性、误差、偏差、模型间差异和特征间差异
- 适合用于结果展示和讨论部分

## 6. 结果怎么读

### 6.1 BLUP 文件

`result/ZJ_blup.tsv` 里最重要的是 `blup` 列，它是后续 GS 的响应变量。

常见列含义：

| 列名 | 含义 |
|---|---|
| `genotype` | 样本 ID |
| `n_obs` | 该样本参与计算的观测次数 |
| `mean_trait` | 原始表型均值 |
| `geno_u` | 基因型随机效应 |
| `intercept` | 模型截距 |
| `blup` | 最终 BLUP 值 |

### 6.2 GS 主结果表

`result/GS_7model_CV/Model_Summary_All_Features.tsv` 是最核心的 GS 汇总表。它主要回答两个问题：

1. 哪一种输入特征更好
2. 在同一种输入特征下，哪一个模型更好

常用指标方向如下：

| 指标 | 解释 |
|---|---|
| `R`、`Spearman_rho`、`R2`、`CCC` | 越大越好 |
| `MSE`、`RMSE`、`MAE`、`MedAE`、`NRMSE`、`AbsBias` | 越小越好 |
| `Bias` | 越接近 0 越好 |

### 6.3 论文常用表和图

| 文件 | 用途 |
|---|---|
| `GS_publication_table.tsv` | 论文正文里最简洁的对照表 |
| `GS_publication_full_summary.tsv` | 全部模型和特征组合的完整结果 |
| `GS_publication_metrics_table.tsv` | 更详细的评价指标表 |
| `GS_publication_heatmap.*` | 快速查看每种特征和模型的整体表现 |
| `GS_publication_best_model_overview.*` | 查看每种特征对应的最佳模型 |
| `GS_publication_fold_stability.*` | 查看最佳模型在 10 折中的稳定性 |

### 6.4 更细的可视化

| 文件 | 主要看什么 |
|---|---|
| `GS_metric_association_grid.*` | 相关性类指标的整体表现 |
| `GS_metric_error_grid.*` | 误差类指标的整体表现 |
| `GS_metric_model_grid.*` | 同一模型在不同输入特征下的表现 |
| `GS_metric_bidirectional_compare.*` | 模型之间、特征之间的双向对比 |
| `GS_metric_bias_heatmap.*` | 偏差方向和偏差大小 |
| `GS_metric_correlation_heatmap.*` | 各评价指标之间的相关结构 |
| `GS_metric_best_model_tradeoff.*` | 精度与误差之间的权衡关系 |

## 7. 常见问题

### 7.1 为什么一定要叫 `inpute_file`？

因为代码就是按这个目录名读取输入文件。请保持拼写不变。

### 7.2 为什么 `mrMLM结果汇总.txt` 要固定这个名字？

这样脚本不用猜哪个 `.txt` 才是汇总文件，也不容易误读其他文本文件。

### 7.3 如果我已经有旧的 `result/`，怎么办？

可以直接覆盖运行，也可以先删除旧结果再重跑。输入文件不要放到 `result/` 里。

### 7.4 如果脚本报“找不到文件”，先检查什么？

优先检查下面三点：

1. `local_paths.R` 里的 `rscript_exe` 和 `python_exe` 是否写对
2. `inpute_file/` 里的文件名是否完全一致
3. `trait.txt`、`HN408hmp_data.txt`、`gff3`、`mrMLM结果汇总.txt` 是否都已经放好

### 7.5 如果 `python` 路径写错了会怎样？

特征提取步骤常见会直接报 `9009` 或类似的无法启动错误。通常重新检查 `local_paths.R` 里的 `python_exe` 即可。

### 7.6 如果我只想先跑通流程，先做什么？

按这个顺序最稳妥：

1. 检查 `local_paths.R`
2. 确认 `inpute_file/` 中 4 个输入文件都已放好
3. 直接运行 `00_run_all_full_process.R`
