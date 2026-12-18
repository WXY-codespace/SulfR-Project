# SulfR-Project

本项目包含 CKD 队列物种及基因丰度分析、代谢物相关性分析，以及 JGI SulfR-H/T MAG 的地理分布、生态组成和生境富集分析。

## 复现方法

项目使用 R 4.5.1，依赖包及其版本记录在 `renv.lock` 中。在新环境中，先进入本项目目录，再在 R 控制台运行：

```r
install.packages("renv")
renv::activate()
renv::restore()
```

恢复依赖后，在本目录下运行：

```bash
Rscript script/run_all.R
```

也可以在原项目根目录直接执行：

```bash
Rscript CKD-Project/script/run_all.R
```

## 输出与脚本

| 脚本                           | 输出                                                                                     |
| ------------------------------ | ---------------------------------------------------------------------------------------- |
| script/Fig_a.R                 | Figure a.pdf                                                                             |
| script/Fig_b.R                 | Figure b.pdf                                                                             |
| script/Fig_c.R                 | Figure c.pdf                                                                             |
| script/Fig_d.R                 | Figure d.pdf                                                                             |
| script/JGI/00.map.R            | SulfR_positive_mags_map.pdf                                                              |
| script/JGI/01.ecosystem.R      | SulfR_HT_ecosystem_pie.pdf、SulfR_HT_positive_mag_annotations.tsv                        |
| script/JGI/02.eco_enrichment.R | SulfR_HT_ecosystem_category_type_enrichment.pdf、SulfR_HT_cluster_habitat_enrichment.tsv |

## 输入数据

| 文件                                 | 内容                                                     |
| ------------------------------------ | -------------------------------------------------------- |
| data/cohort_metadata.csv             | 按 SampleID 合并的队列元数据、临床指标、血清和粪便代谢物 |
| data/species.csv                     | 两种目标物种（E. coli、B. wadsworthia）的丰度            |
| data/uniref_abundance.tsv            | UniRef 功能丰度                                          |
| data/clusters_function_idmapping.txt | UniRef 功能映射                                          |
| data/JGI/mag_screening.tsv           | MAG ID、原始筛查状态和全量 MAG 质量等级                  |
| data/JGI/SulfR_HT_conservation.tsv   | SulfR-H/T 查询的保守位点判定                             |
| data/JGI/SulfR_HT_taxonomy.tsv       | SulfR-H/T 命中 MAG 的分类及原分类表质量等级              |
| data/JGI/metagenome_ecology.tsv      | 宏基因组生态注释及坐标                                   |
