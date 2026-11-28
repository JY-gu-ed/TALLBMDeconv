# 三个模块的使用指南

本指南对应0.1.3版；已发布的v0.1.2保持不动。

## 先作三个选择

| 模块 | 直接使用已有配置 | 使用自己的资料 |
|---|---|---|
| 单细胞参考 | 加载单独获授权的默认参考 | 加载自己的RDS，或从计数、注释和患者编号建立参考 |
| 配对验证与校准 | 没有本地配对数据时使用默认参数 | 评价预设配置；需要时比较配置，由用户选定，再用另一批配对患者验证 |
| 流式辅助 | 不提供流式，运行RNA-only | 提供自己核定的比例、下限或区间；缺失保留未知 |

三个模块可以组合使用。这里的anchor指同一患者的单细胞—bulk配对资料，
不是Seurat整合anchor对象。代码包不包含项目患者的参考矩阵或流式比例。

## 模块一：选择参考

默认参考的数据与代码分开提供。拿到授权资源目录后：

```r
Sys.setenv(TALLBMDECONV_REFERENCE_DIR="/secure/reference_bundle")
ref <- tall_load_reference()
```

加载自己的参考：

```r
ref <- tall_load_reference(path="/secure/my_reference.rds")
```

从自己的单细胞数据建立参考：

```r
ref <- tall_build_reference(scrna_counts, cell_annotations, patient_ids,
  reference_id="my_reference_v1", save_path="/secure/my_reference.rds")
```

`scrna_counts`是基因×细胞的原始整数计数矩阵；`cell_annotations`至少含
`cell_id`和`group`；`patient_ids`标明每个细胞所属的生物学患者。
使用者先完成身份注释及群体对应；R包保留这些定义。

## 模块二：默认参数、只评价，或比较配置

### A．直接使用默认参数

```r
cfg <- list()
```

默认配置来自既有benchmark的评估与固定参数。新患者不需要提供单细胞，
也不会套用其他患者的流式比例。

### B．加入自己的配对资料，只作评价

```r
assessment <- tall_benchmark(paired_bulk, paired_truth, ref,
  split="independent", flow=paired_flow_or_NULL,out_dir="new_assessment")
```

`paired_truth`通常是含`counts`、`cell_annotations`、`patient_ids`的list。
bulk列名应与单细胞患者编号对应；细胞`group`应对应参考的成分ID。
有效样本数按群体及评价目标分别报告，评价本身不会改变参数。

### C．比较配置，显式选择后再评价

```r
cal <- tall_calibrate(development_bulk, development_truth, ref,
  configs=list(without_flow=list(flow_strength=0),with_flow=list(flow_strength=1)),
  flow=development_flow,split="independent",out_dir="new_calibration")
cal$composition_comparison
cal$expression_comparison
cfg <- cal$configurations[["with_flow"]]  # 示例：用户显式选择
```

`tall_calibrate`运行预先声明的配置，不生成网格、不自动挑选“最佳算法”。
参考、基因、配对患者及种子一致，每个配置保留自己的benchmark结果。
表达表同时列出覆盖率、各自可用患者的误差、所有候选均可评价患者的误差。
没有共同可评价患者时，相关误差为NA。

选定后保存配置、参考哈希和选择理由，再用另一批配对患者评价：

```r
saveRDS(list(config=cfg,reference_hash=ref$reference_hash,
  selection_reason="填写开发集选择理由"),"selected_profile.rds")
final_check <- tall_benchmark(separate_bulk,separate_truth,ref,
  config=cfg,flow=separate_flow_or_NULL,split="independent",out_dir="new_test")
```

开发集用于选择配置；另一批患者用于选择后的最终评价。
参考留出方式是另一个选择：

| `split` | 用途 |
|---|---|
| `independent` | 配对患者已经不在参考中 |
| `holdout` | 从参考中一次性排除全部配对患者 |
| `lopo` | 每次排除被评价的一位患者 |

组成和表达分别评价。输入流式群体的校准单列；父群约束也可能影响子群。
表达恢复同时看误差与覆盖率，并保留参考均值基线。

## 模块三：是否加入自己的流式

```r
rna_only <- tall_deconv(bulk_raw_counts,ref,config=list(),out_dir="new_rna_only")
assisted <- tall_add_flow(rna_only,my_audited_flow,out_dir="new_user_flow")
```

这里输入的是核定后的比例表，不是直接输入FCS文件。字段包含
`sample_id`、`group`、`kind`、`denominator_scope`、`original_denominator`、
`gate_identity`和正的`measurement_error`，按类型提供`value`或`lower/upper`。
比例用0–1，分母及群体身份先核定。

| 选择 | 实际行为 |
|---|---|
| `flow=NULL` | 无流式拟合 |
| 提供比例表，`flow_strength>0` | 在拟合中加入这些观测 |
| 提供比例表，`flow_strength=0` | 保留输入审计，观测不参与拟合 |
| 某群体未测量 | 省略该行或标为`unknown`，不编成实测0 |

`tall_add_flow`默认沿用父结果参数。父结果关闭了流式时，可明确重新开启：

```r
enabled <- tall_add_flow(disabled_result,my_audited_flow,
  config=list(flow_strength=1),out_dir="new_enabled")
```

覆盖参数记录在`metadata/parent_run.json`。正式患者队列使用统一配置，
无流式与有流式结果分开保存，不逐患者拼成一套主矩阵。

## 可运行示例

在新的可写目录中执行：

```r
loadNamespace("BayesPrism")
library(TALLBMDeconv)
source(system.file("examples","THREE_MODULES_SYNTHETIC.R",package="TALLBMDeconv"))
```

合成示例演示自定义参考、开发集比较、另一组配对评价，以及流式的无输入、
自带、关闭及重新开启。短迭代用于软件功能检查。
同目录的`USER_THREE_MODULES_TEMPLATE.R`可改成自己的数据调用。

RNA贡献和细胞比例分别输出；`expression`为组内CPM。
用`tall_extract`读取、`tall_qc`核查数值、`tall_verify`核对完整性。
